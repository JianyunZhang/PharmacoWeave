"""Benchmarks for the independent-cohort destructive-sampling NCA."""

import json
from datetime import timedelta
from pathlib import Path

import pytest
from examples.destructive_sampling_case import build_study
from pydantic import ValidationError

from pharmacoweave.cli import main
from pharmacoweave.core.bundle_verify import verify_bundle
from pharmacoweave.core.entities import AnalyteForm, ObservationStatus, Quantity, Route
from pharmacoweave.errors import AnalysisError, IngestError
from pharmacoweave.ingestion.tabular import write_study_directory
from pharmacoweave.pk_nca import (
    DestructiveNcaConfig,
    DestructiveNcaResult,
    load_destructive_nca_config,
    load_nca_config,
    run_destructive_nca,
)

ROOT = Path(__file__).resolve().parents[2]
CONFIG = ROOT / "configs" / "nca_destructive_sampling.yaml"
REFERENCE = json.loads(Path(__file__).with_name("destructive_sampling_nca.json").read_text(encoding="utf-8"))


def test_independent_destructive_nca_reference() -> None:
    study = build_study()
    original = study.model_dump()
    result = run_destructive_nca(study, CONFIG)
    assert study.model_dump() == original
    assert result.evidence_grade == "estimated"
    assert result.analysis_config.nominal_times_h == REFERENCE["nominal_times_h"]
    assert [point.n_quantified for point in result.timepoints] == REFERENCE["n_quantified"]
    assert [point.mean_mg_l for point in result.timepoints] == pytest.approx(REFERENCE["means_mg_l"])
    assert [point.trapezoid_weight_h for point in result.timepoints] == REFERENCE["trapezoid_weights_h"]
    assert result.auc_mg_h_l == pytest.approx(REFERENCE["auc_mg_h_l"], rel=1e-12)
    assert result.standard_error_mg_h_l == pytest.approx(REFERENCE["standard_error_mg_h_l"], rel=1e-12)
    assert result.degrees_of_freedom == pytest.approx(REFERENCE["degrees_of_freedom"], rel=1e-12)
    omitted = result.timepoints[-1].observations[-1]
    assert omitted.observation_id == "OBS-08"
    assert omitted.status == ObservationStatus.BLQ and omitted.concentration_mg_l is None
    assert omitted.exclusion_reason == "BLQ"
    assert result.timepoints[0].observations[0].actual_time_h == pytest.approx(0.95)


@pytest.mark.parametrize(("indices", "auc", "reason"), [
    ([1], 23.5, "requires at least two quantified subjects"),
    ([0, 1], None, "no quantified subjects"),
    ([2, 3, 4], None, "no quantified subjects"),
    ([5, 6], None, "no quantified subjects"),
])
def test_destructive_nca_withholds_incomplete_estimates(
    indices: list[int], auc: float | None, reason: str,
) -> None:
    study = build_study()
    for index in indices:
        study.observations[index] = study.observations[index].model_copy(update={
            "status": ObservationStatus.BLQ, "numeric_value": None, "raw_value": "0.10",
        })
    result = run_destructive_nca(study, CONFIG)
    assert result.auc_mg_h_l == auc
    assert result.standard_error_mg_h_l is None and result.degrees_of_freedom is None
    assert any(reason in warning for warning in result.warnings)


def test_destructive_nca_does_not_skip_an_unobserved_scheduled_time() -> None:
    config = load_destructive_nca_config(CONFIG)
    config = DestructiveNcaConfig.model_validate(config.model_dump() | {"nominal_times_h": [1, 2, 3, 6]})
    result = run_destructive_nca(build_study(), config)
    assert result.auc_mg_h_l is None
    assert result.timepoints[1].observations == []


def test_destructive_nca_rejects_repeated_individual_and_technical_repeats() -> None:
    study = build_study()
    study.observations.append(study.observations[0].model_copy(update={"observation_id": "REPEAT-OBS"}))
    with pytest.raises(AnalysisError, match="one concentration observation per subject"):
        run_destructive_nca(study, CONFIG)

    study = build_study()
    study.biosamples[2] = study.biosamples[2].model_copy(update={
        "subject_id": study.subjects[0].subject_id, "dose_event_id": study.dose_events[0].dose_event_id,
    })
    with pytest.raises(AnalysisError, match="one concentration observation per subject"):
        run_destructive_nca(study, CONFIG)


def test_destructive_nca_rejects_multiple_doses_and_mixed_routes() -> None:
    study = build_study()
    dose = study.dose_events[0]
    study.dose_events.append(dose.model_copy(update={
        "dose_event_id": "EXTRA-DOSE", "absolute_time": dose.absolute_time - timedelta(hours=12),
    }))
    with pytest.raises(AnalysisError, match="one dose event"):
        run_destructive_nca(study, CONFIG)

    study = build_study()
    study.dose_events[0] = study.dose_events[0].model_copy(update={"route": Route.IV_BOLUS})
    with pytest.raises(AnalysisError, match="same route"):
        run_destructive_nca(study, CONFIG)


def test_destructive_nca_rejects_off_schedule_or_mixed_concentration_forms() -> None:
    study = build_study()
    sample = study.biosamples[0]
    study.biosamples[0] = sample.model_copy(update={
        "time_since_dose": 120,
        "collection_time_absolute": study.dose_events[0].absolute_time + timedelta(hours=2),
    })
    with pytest.raises(AnalysisError, match="outside the nominal schedule"):
        run_destructive_nca(study, CONFIG)

    study = build_study()
    study.observations[0] = study.observations[0].model_copy(update={"analyte_form": AnalyteForm.FREE})
    with pytest.raises(AnalysisError, match="same analyte form"):
        run_destructive_nca(study, CONFIG)


def test_destructive_config_stays_separate_from_rich_serial() -> None:
    with pytest.raises(IngestError):
        load_nca_config(CONFIG)


@pytest.mark.parametrize(("updates", "message"), [
    ({"nominal_times_h": [1, 1, 3]}, "strictly increasing"),
    ({"time_tolerance_h": 1}, "must not overlap"),
    ({"matrix": "urine"}, "require urine-nca"),
])
def test_destructive_config_rejects_ambiguous_schedule_or_matrix(updates: dict, message: str) -> None:
    payload = load_destructive_nca_config(CONFIG).model_dump() | updates
    with pytest.raises(ValidationError, match=message):
        DestructiveNcaConfig.model_validate(payload)


def test_destructive_nca_converts_units_and_accepts_one_weight_normalized_dose() -> None:
    study = build_study()
    for index, subject in enumerate(study.subjects):
        weight = (index + 1) / 10
        study.subjects[index] = subject.model_copy(update={"body_weight": Quantity(value=weight, unit="kg")})
        study.dose_events[index] = study.dose_events[index].model_copy(update={
            "dose_value": 1000 * weight, "dose_unit": "ug",
            "body_weight_normalized_value": 1.0, "body_weight_normalized_unit": "mg/kg",
        })
    study.observations[0] = study.observations[0].model_copy(update={"numeric_value": 3000, "unit": "ng/mL"})
    result = run_destructive_nca(study, CONFIG)
    assert result.auc_mg_h_l == REFERENCE["auc_mg_h_l"]

    study = build_study()
    study.dose_events[0] = study.dose_events[0].model_copy(update={"dose_value": 2.0})
    with pytest.raises(AnalysisError, match="unequal doses"):
        run_destructive_nca(study, CONFIG)


def test_destructive_nca_audits_missing_samples_and_exclusions() -> None:
    study = build_study()
    study.observations[0] = study.observations[0].model_copy(update={"exclusion_reason": "Processing deviation"})
    study.observations.pop(2)
    study.observations.pop(6)
    study.biosamples.pop(7)
    result = run_destructive_nca(study, CONFIG)
    assert [point.n_quantified for point in result.timepoints] == [1, 2, 2]
    assert result.timepoints[0].observations[0].exclusion_reason == "Processing deviation"
    missing_row = result.timepoints[1].observations[0]
    assert missing_row.observation_id is None and missing_row.status == ObservationStatus.MISSING
    assert result.subjects_without_sample == ["SUBJ-08"]
    assert result.auc_mg_h_l == 28
    assert result.standard_error_mg_h_l is None


def test_destructive_nca_keeps_zero_se_and_withholds_undefined_df() -> None:
    study = build_study()
    for index, obs in enumerate(study.observations):
        if obs.status is ObservationStatus.QUANTIFIED:
            study.observations[index] = obs.model_copy(update={"numeric_value": 2.0})
    result = run_destructive_nca(study, CONFIG)
    assert result.auc_mg_h_l == 10
    assert result.standard_error_mg_h_l == 0
    assert result.degrees_of_freedom is None


def test_destructive_nca_cli_writes_a_verified_bundle(
    tmp_path: Path, capsys: pytest.CaptureFixture[str],
) -> None:
    study_dir = tmp_path / "study"
    bundle_dir = tmp_path / "bundle"
    study = build_study()
    write_study_directory(study, study_dir, file_format="parquet")
    assert main(["destructive-nca", str(study_dir), "--config", str(CONFIG), "--bundle", str(bundle_dir)]) == 0
    verification = verify_bundle(bundle_dir)
    assert verification.is_valid and verification.warnings == []
    manifest = json.loads((bundle_dir / "manifest.json").read_text(encoding="utf-8"))
    assert manifest["analysis_executed"]
    assert "nca_parameters" not in manifest["data"]
    result_path = bundle_dir / manifest["data"]["destructive_nca"]
    expected = run_destructive_nca(study, CONFIG)
    assert DestructiveNcaResult.model_validate_json(result_path.read_bytes()) == expected
    assert DestructiveNcaResult.model_validate_json(capsys.readouterr().out) == expected
    html = (bundle_dir / "reports" / "validation_report.html").read_text(encoding="utf-8")
    assert "Destructive-sampling NCA" in html and "24.5" in html
