import json
import math
from datetime import timedelta
from pathlib import Path

import numpy as np
import pytest
from examples.iv_bolus_case import build_study

from pharmacoweave.core.entities import AnalyteForm, ObservationStatus
from pharmacoweave.core.study import PharmacologyStudy
from pharmacoweave.errors import AnalysisError
from pharmacoweave.population_pk.mixed import PopulationDesign, fit_population_pk

ROOT = Path(__file__).resolve().parents[2]
EXAMPLES = ROOT / "examples/data/mechanistic_models"
TRUTH = json.loads(Path(__file__).with_name("mechanistic_reference.json").read_bytes())


def read(name):
    return json.loads((EXAMPLES / name).read_bytes())


def synthetic_iv():
    study = build_study()
    subjects, doses, samples, rows = [], [], [], []
    source = next(o for o in study.observations if o.status == ObservationStatus.QUANTIFIED)
    for i, offset in enumerate([-0.5, -0.25, 0, 0.25, 0.5]):
        sid = f"S{i}"
        subjects.append(study.subjects[0].model_copy(update={"subject_id": sid}))
        dose = study.dose_events[0].model_copy(
            update=dict(
                subject_id=sid,
                dose_event_id=sid,
                dose_value=10,
                dose_unit="mg",
                body_weight_normalized_value=None,
                body_weight_normalized_unit=None,
            )
        )
        doses.append(dose)
        for t, e in zip([1, 2, 3, 4], [0.1, -0.1, -0.1, 0.1], strict=True):
            key = f"{sid}-{t}"
            samples.append(
                study.biosamples[0].model_copy(
                    update=dict(
                        subject_id=sid,
                        sample_id=key,
                        dose_event_id=sid,
                        collection_time_absolute=dose.absolute_time + timedelta(hours=t),
                        time_since_dose=t,
                        time_since_dose_unit="h",
                        is_predose=False,
                    )
                )
            )
            rows.append(
                source.model_copy(
                    update=dict(
                        observation_id=key,
                        sample_id=key,
                        analyte_form=AnalyteForm.TOTAL,
                        numeric_value=5 * math.exp(offset - 0.2 * t + e),
                        unit="mg/L",
                    )
                )
            )
    study = study.model_copy(
        update=dict(subjects=subjects, dose_events=doses, biosamples=samples, observations=rows, identity_links=[])
    )
    design = PopulationDesign(
        study_id=study.metadata.study_id,
        compound_id=dose.compound_id,
        assay_id=source.assay_id,
        analyte_form="total",
        route="iv_bolus",
    )
    return study, design


def test_population_likelihood_recovers_balanced_closed_form_and_independent_units():
    study, design = synthetic_iv()
    result = fit_population_pk(study, design)
    assert result.n_subjects == 5 and len(result.points) == 20
    assert result.status == "estimated"
    for key, truth in TRUTH["population_iv"].items():
        assert getattr(result, key) == pytest.approx(truth, rel=2e-5)
    assert result.volume_semantic == "V" and result.clearance_semantic == "CL"
    assert np.isfinite(result.log_likelihood)
    with pytest.raises(AnalysisError):
        fit_population_pk(study, design.model_copy(update={"compound_id": "wrong"}))


def test_public_oral_fit_matches_dense_gaussian_likelihood_and_preserves_censoring():
    study = PharmacologyStudy.from_mapping(ROOT / "examples/data/flucloxacillin_fasting/ingest_mapping.yaml")
    fit = fit_population_pk(study, PopulationDesign.model_validate(read("flucloxacillin_population.json")))
    assert fit.n_subjects == 12 and len(fit.points) == 121
    assert fit.volume_semantic == "V/F" and fit.clearance_semantic == "CL/F"
    assert sorted(fit.excluded_observations.values()).count("BLQ") == 11
    assert len(fit.excluded_observations) == 23 and fit.status == "warning"
    assert fit.log_likelihood == pytest.approx(-61.27718730928381, abs=2e-7)
    assert fit.volume_l == pytest.approx(31.55235067053119, rel=1e-5)
    assert fit.clearance_l_h == pytest.approx(14.289647686829316, rel=1e-5)
    assert fit.ka_per_h == pytest.approx(2.5692766677424745, rel=1e-5)
