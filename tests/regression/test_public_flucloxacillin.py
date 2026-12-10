"""Public single-dose PK benchmark with a separately calculated Decimal reference."""

import hashlib
import json
from collections import Counter
from pathlib import Path

import pytest

from pharmacoweave.cli import main
from pharmacoweave.core.bundle_verify import verify_bundle
from pharmacoweave.core.modeling import ParameterSemantic, auc_inf_is_reportable
from pharmacoweave.core.study import PharmacologyStudy
from pharmacoweave.pk_nca import load_nca_config, run_nca

ROOT = Path(__file__).resolve().parents[2]
DATA = ROOT / "examples/data/flucloxacillin_fasting"
CONFIG = ROOT / "configs/nca_single_dose_oral.yaml"
WIDE_SHA256 = "86c1b565e62f4be12cbc7a7961693b49db631db17ef43d3d3d55d02088c368dc"


def test_public_oral_nca_matches_independent_reference() -> None:
    study = PharmacologyStudy.from_mapping(DATA / "ingest_mapping.yaml")
    config = load_nca_config(CONFIG)
    expected = json.loads((DATA / "nca_reference.json").read_text(encoding="utf-8"))
    assert len(study.subjects) == len(study.dose_events) == 12
    assert len(study.biosamples) == len(study.observations) == 144
    assert Counter(obs.status.value for obs in study.observations) == {"quantified": 121, "BLQ": 11, "missing": 12}
    assert {item.code for item in study.check().issues} == {"clinical_research_use"}
    assert study.biosamples[3].time_since_dose == 1.53333
    assert study.observations[22].raw_value == "0.19"
    assert study.observations[22].numeric_value is None
    results = {record.subject_id: record for record in run_nca(study, config)}
    assert results.keys() == expected.keys()

    for subject, values in expected.items():
        record = results[subject]
        assert record.clearance_semantic == ParameterSemantic.CL_OVER_F
        assert record.volume_semantic == ParameterSemantic.VZ_OVER_F
        for key, target in values.items():
            if key == "auc_inf_reportable":
                assert auc_inf_is_reportable(
                    record, max_extrapolated_fraction=config.auc_inf_max_extrapolated_fraction,
                ) is target
            elif isinstance(target, float):
                assert getattr(record, key) == pytest.approx(target, rel=1e-10, abs=1e-12), (subject, key)
            else:
                assert getattr(record, key) == target, (subject, key)

    # This stricter threshold exercises withholding on the same observed data.
    stricter = config.model_copy(update={"lambda_z_min_adjusted_r2": 1.0})
    withheld = run_nca(study, stricter)
    assert len(withheld) == 12
    assert all(
        not record.terminal_phase_qualified and record.half_life is None and not auc_inf_is_reportable(record)
        for record in withheld
    )


@pytest.mark.parametrize("file_format", ["csv", "tsv", "parquet"])
def test_public_wide_cli_round_trip_preserves_raw_provenance(tmp_path: Path, file_format: str) -> None:
    canonical = tmp_path / "canonical"
    bundle = tmp_path / "result"
    mapping = DATA / "ingest_mapping.yaml"
    assert main(["ingest", "--mapping", str(mapping), "--output-dir", str(canonical), "--format", file_format]) == 0
    direct = PharmacologyStudy.from_mapping(mapping)
    reloaded = PharmacologyStudy.from_files(canonical)
    assert reloaded.biosamples == direct.biosamples
    assert reloaded.observations == direct.observations
    assert run_nca(reloaded, CONFIG) == run_nca(direct, CONFIG)

    assert main(["nca", str(canonical), "--config", str(CONFIG), "--bundle", str(bundle)]) == 0
    verification = verify_bundle(bundle)
    assert verification.is_valid
    assert verification.warnings == []
    sources = json.loads((bundle / "provenance/source_files.json").read_text(encoding="utf-8"))["files"]
    raw = DATA / "plasma_fasting_wide.csv"
    # Normalize line endings for Git checkouts on both Windows and Linux.
    assert hashlib.sha256(raw.read_text(encoding="utf-8").encode("utf-8")).hexdigest() == WIDE_SHA256
    assert {
        "relative_path": raw.name,
        "role": "raw_wide_concentrations",
        "sha256": hashlib.sha256(raw.read_bytes()).hexdigest(),
    } in sources
