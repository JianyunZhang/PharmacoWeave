import json
from datetime import UTC, datetime, timedelta
from pathlib import Path

import pytest
from pydantic import ValidationError

from pharmacoweave.cli import main
from pharmacoweave.core.bundle_verify import verify_bundle
from pharmacoweave.core.entities import Biosample, DataClass, DoseEvent, EndpointSample, ObservationStatus, Route
from pharmacoweave.core.study import PharmacologyStudy
from pharmacoweave.errors import AnalysisError
from pharmacoweave.ingestion.tabular import write_study_directory
from pharmacoweave.pd_models.controlled_endpoint import EndpointDesign, Window, compare_endpoint

DATA = Path(__file__).resolve().parents[2] / "examples/data/mk8245_liver_tg"


@pytest.fixture
def case():
    return PharmacologyStudy.from_mapping(DATA / "ingest_mapping.yaml"), EndpointDesign.model_validate_json(
        (DATA / "design.json").read_bytes()
    )


def test_real_wu_figure8i_matches_independent_scipy_reference_with_original_units(case, tmp_path, capsys):
    study, _ = case
    directory = tmp_path / "study"
    bundle = tmp_path / "result"
    write_study_directory(study, directory, file_format="parquet")
    assert (
        main(["compare-endpoint", str(directory), "--design", str(DATA / "design.json"), "--bundle", str(bundle)]) == 0
    )
    result = json.loads(capsys.readouterr().out)
    for arm in ("treatment", "control"):
        assert [result[arm][key] for key in ("n_assigned", "n_quantified", "n_included")] == [8, 8, 8]
    assert result["difference"] == pytest.approx(-19.115, abs=1e-12)
    assert result["ci95"] == pytest.approx([-36.18006941508115, -2.049930584918812], abs=2e-9)
    assert result["degrees_of_freedom"] == pytest.approx(10.203016315544618)
    assert result["design"]["unit"] == "mg/g"
    assert result == json.loads((bundle / "analysis/endpoint_comparison.json").read_bytes())
    assert verify_bundle(bundle).is_valid
    assert (bundle / "experimental/endpoint_samples.parquet").is_file()
    assert any(row["relative_path"] == "figure8i.csv" for row in result["sources"])


def test_technical_replicates_missing_and_excluded_animals(case):
    study, design = case
    rows = study.observations.copy()
    first = rows[0]
    rows[0] = first.model_copy(update={"replicate_id": "r1"})
    rows.append(first.model_copy(update={"replicate_id": "r2", "observation_id": "duplicate"}))
    rows[1] = rows[1].model_copy(update={"status": ObservationStatus.MISSING, "numeric_value": None})
    design = design.model_copy(update={"excluded_subjects": {"AAV-3": "protocol deviation"}})
    result = compare_endpoint(study.model_copy(update={"observations": rows}), design)
    assert (result.control.n_assigned, result.control.n_quantified, result.control.n_included) == (8, 7, 6)
    assert [s.analysis_value for s in result.subjects[:3]] == [136.38, None, None]
    assert result.subjects[1].rows[0].reason == "missing"
    assert result.subjects[2].exclusion_reasons == ["protocol deviation"]
    rows[-1] = rows[-1].model_copy(update={"replicate_id": "r1"})
    result = compare_endpoint(study.model_copy(update={"observations": rows}), design)
    assert result.subjects[0].rows[0].reason == "ambiguous_technical_replicates"
    assert result.control.n_included == 5


def test_untreated_and_baseline_design_do_not_require_fictitious_doses(case):
    study, design = case
    samples = [
        EndpointSample.model_validate(s.model_dump() | {"intervention": "untreated", "administration_ref": None})
        if s.intervention == "vehicle"
        else s
        for s in study.endpoint_samples
    ]
    baseline = [s.model_copy(update={"sample_id": "b-" + s.sample_id, "elapsed_time": 0}) for s in samples[:-1]]
    rows = [
        o.model_copy(
            update={"sample_id": "b-" + o.sample_id, "observation_id": "b-" + o.observation_id, "numeric_value": 30.0}
        )
        for o in study.observations[:-1]
    ]
    design = EndpointDesign.model_validate(
        design.model_dump()
        | dict(control_kind="untreated", baseline="change_from_baseline", baseline_window={"start_h": 0, "end_h": 0})
    )
    case_study = study.model_copy(
        update={"endpoint_samples": samples + baseline, "observations": study.observations + rows}
    )
    result = compare_endpoint(case_study, design)
    assert result.control.mean == pytest.approx(116.79375 - 30)
    assert result.treatment.n_included == 7 and result.treatment.n_quantified == 8
    assert result.subjects[-1].exclusion_reasons == ["no_baseline_observation_in_window"]
    with pytest.raises(AnalysisError, match="intervention conflicts"):
        compare_endpoint(study, design)
    with pytest.raises(ValidationError, match="administration"):
        EndpointSample.model_validate(samples[0].model_dump() | {"administration_ref": "dose"})


def test_eligibility_and_non_estimable_intervals(case):
    study, design = case
    one = study.model_copy(update={"observations": [study.observations[0], study.observations[-1]]})
    result = compare_endpoint(one, design)
    assert result.difference is not None and result.ci95 is None
    assert result.interval_reason.startswith("fewer_than_two")
    all_equal = [o.model_copy(update={"numeric_value": 5.0}) for o in study.observations]
    result = compare_endpoint(study.model_copy(update={"observations": all_equal}), design)
    assert result.difference == 0 and result.ci95 is None and result.interval_reason == "zero_within_arm_variance"
    result = compare_endpoint(study, design.model_copy(update={"endpoint_window": Window(start_h=0, end_h=1)}))
    assert result.difference is None and result.subjects[0].rows[0].reason == "outside_window"
    with pytest.raises(AnalysisError, match="matching unit"):
        compare_endpoint(study, design.model_copy(update={"unit": "percent"}))


def test_dose_linked_treated_animals_and_vehicle_share_an_explicit_index(case):
    source, design = case
    doses, samples, vehicle = [], [], []
    start = datetime(2020, 1, 1, tzinfo=UTC)
    for sample in source.endpoint_samples:
        if sample.intervention == "vehicle":
            vehicle.append(
                sample.model_copy(
                    update=dict(
                        timing_basis="actual", time_origin="index_intervention", elapsed_time=1, elapsed_time_unit="h"
                    )
                )
            )
        else:
            dose = DoseEvent(
                dose_event_id=sample.subject_id,
                subject_id=sample.subject_id,
                compound_id=design.compound_id,
                absolute_time=start,
                dose_value=1,
                dose_unit="mg",
                route=Route.ORAL,
            )
            doses.append(dose)
            samples.append(
                Biosample(
                    sample_id=sample.sample_id,
                    subject_id=sample.subject_id,
                    collection_time_absolute=start + timedelta(hours=1),
                    time_since_dose=1,
                    time_since_dose_unit="h",
                    dose_event_id=dose.dose_event_id,
                    matrix="liver",
                    timebase_id=design.timebase_id,
                )
            )
    study = source.model_copy(
        update=dict(
            metadata=source.metadata.model_copy(update={"data_class": DataClass.SYNTHETIC}),
            dose_events=doses,
            biosamples=samples,
            endpoint_samples=vehicle,
        )
    )
    design = design.model_copy(
        update=dict(timing_basis="actual", time_origin="index_intervention", endpoint_window=Window(start_h=1, end_h=1))
    )
    assert compare_endpoint(study, design).difference == pytest.approx(-19.115)
    assert compare_endpoint(study, design.model_copy(update={"time_origin": "protocol_reference"})).difference is None
    invalid = doses[0].model_copy(update={"dose_event_id": "cross", "subject_id": vehicle[0].subject_id})
    with pytest.raises(AnalysisError, match="dose.*conflicts"):
        compare_endpoint(study.model_copy(update={"dose_events": doses + [invalid]}), design)


def test_multiple_specimens_and_rejected_method_do_not_enter_subject_value(case):
    study, design = case
    extra = study.endpoint_samples[0].model_copy(update={"sample_id": "extra"})
    row = study.observations[0].model_copy(update={"sample_id": "extra", "observation_id": "extra"})
    result = compare_endpoint(
        study.model_copy(
            update={"endpoint_samples": [*study.endpoint_samples, extra], "observations": [*study.observations, row]}
        ),
        design,
    )
    assert result.subjects[0].exclusion_reasons == ["multiple_endpoint_specimens_in_window"]
    assay = type(study.assays[0]).model_validate(study.assays[0].model_dump() | {"qc_status": "rejected"})
    result = compare_endpoint(study.model_copy(update={"assays": [assay]}), design)
    assert result.treatment.n_quantified == 8 and result.treatment.n_included == 0
    assert result.subjects[0].rows[0].reason == "assay_rejected"
