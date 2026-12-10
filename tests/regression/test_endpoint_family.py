from pathlib import Path

import pytest
from scipy.stats import t as student
from scipy.stats import ttest_ind, ttest_rel

from pharmacoweave.core.entities import DataClass
from pharmacoweave.core.study import PharmacologyStudy
from pharmacoweave.errors import AnalysisError
from pharmacoweave.pd_models.controlled_endpoint import EndpointDefinition, EndpointDesign
from pharmacoweave.pd_models.endpoint_family import EndpointFamilyDesign, compare_endpoint_family

DATA = Path(__file__).resolve().parents[2] / "examples/data/mk8245_liver_tg"


@pytest.fixture
def case():
    # Synthetic allocation and readings: pairs/cages were never reported for the published animals.
    template = PharmacologyStudy.from_mapping(DATA / "ingest_mapping.yaml")
    d = EndpointDesign.model_validate_json((DATA / "design.json").read_bytes())
    e = EndpointDefinition.model_validate(d.model_dump(exclude={"experimental_unit"}))
    rows = [
        o.model_copy(update={"numeric_value": float(i % 8 + (i % 3) * 0.5 + 2 * (i >= 8))})
        for i, o in enumerate(template.observations)
    ]
    study = template.model_copy(
        update={
            "metadata": template.metadata.model_copy(update={"data_class": DataClass.SYNTHETIC}),
            "observations": rows,
        }
    )
    study.attach_source_files([])
    return study, e


def test_pair_assignments_and_prespecified_unavailable_endpoint_remain_in_family(case):
    study, endpoint = case
    early = endpoint.model_copy(
        update={"endpoint_window": endpoint.endpoint_window.model_copy(update={"start_h": 1, "end_h": 2})}
    )
    spec = EndpointFamilyDesign(
        design="matched_pairs",
        assignment_source="Synthetic randomization sheet",
        endpoints={"post": endpoint, "early": early},
        subject_to_unit={s.subject_id: s.subject_id.split("-")[-1] for s in study.subjects},
    )
    res = compare_endpoint_family(study, spec)
    assert res.family_size == 2 and res.contrasts["early"].simultaneous_ci95 is None
    a = [o.numeric_value for o in study.observations[8:]]
    b = [o.numeric_value for o in study.observations[:8]]
    independent = ttest_rel(a, b)
    comparison = res.contrasts["post"]
    assert comparison.simultaneous_ci95 == pytest.approx(independent.confidence_interval(0.975))
    assert comparison.p_bonferroni == pytest.approx(2 * independent.pvalue)
    assert comparison.n_treatment_units == comparison.n_control_units == 8
    partial = study.model_copy(update={"observations": study.observations[1:]})
    part = compare_endpoint_family(partial, spec).contrasts["post"]
    assert part.n_treatment_units == part.n_control_units == 7
    assert part.units[0].exclusion_reason == "incomplete_randomization_unit"


def test_cage_means_are_equal_weighted_and_cannot_cross_arms(case):
    study, e = case
    alloc = {s.subject_id: s.group_id + ("-1" if i % 8 < 3 else "-2") for i, s in enumerate(study.subjects)}
    spec = EndpointFamilyDesign(
        design="cage_randomized", assignment_source="synthetic cages", endpoints={"TG": e}, subject_to_unit=alloc
    )
    con = compare_endpoint_family(study, spec).contrasts["TG"]
    vals = [o.numeric_value for o in study.observations]
    test = ttest_ind(
        [sum(vals[8:11]) / 3, sum(vals[11:]) / 5], [sum(vals[:3]) / 3, sum(vals[3:8]) / 5], equal_var=False
    )
    assert con.n_treatment_units == con.n_control_units == 2
    assert con.simultaneous_ci95 == pytest.approx(test.confidence_interval())
    assert con.degrees_of_freedom == pytest.approx(test.df)
    assert student.sf(0, con.degrees_of_freedom) == 0.5
    with pytest.raises(AnalysisError, match="crosses"):
        compare_endpoint_family(study, spec.model_copy(update={"subject_to_unit": alloc | {"MK-1": "AAV-1"}}))
    with pytest.raises(AnalysisError, match="cover"):
        compare_endpoint_family(study, spec.model_copy(update={"subject_to_unit": {}}))
