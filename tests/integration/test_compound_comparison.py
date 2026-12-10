import json
from pathlib import Path

import pytest
from examples.endpoint_assessment_case import build_endpoint_study
from examples.iv_bolus_case import build_study

from pharmacoweave.cli import main
from pharmacoweave.core.bundle_verify import verify_bundle
from pharmacoweave.errors import IngestError
from pharmacoweave.ingestion.tabular import write_study_directory
from pharmacoweave.integrations.compound_comparison import compare_compounds

ROOT = Path(__file__).resolve().parents[2]


def test_plate_cli_and_multi_study_html_preserve_sources_and_conditions(tmp_path, capsys):
    folder = ROOT / "examples/data/plate_response"
    study = build_endpoint_study()
    write_study_directory(study, tmp_path / "study")
    plate = tmp_path / "plate"
    assert (
        main(
            [
                "fit-plate",
                "--protocol",
                str(folder / "protocol.json"),
                "--layout",
                str(folder / "layout.csv"),
                "--readings",
                str(folder / "readings.csv"),
                "--study",
                str(tmp_path / "study"),
                "--bundle",
                str(plate),
            ]
        )
        == 0
    )
    plate_json = json.loads(capsys.readouterr().out)
    assert plate_json["n_estimated"] == 2 and verify_bundle(plate).is_valid
    svg = (plate / "figures/plate_curves.svg").read_text(encoding="utf-8")
    assert "run-A" in svg and "run-B" in svg and "relative IC50" in svg
    pk = build_study()
    compound = pk.compounds[0].model_copy(
        update={"batch_id": "A", "salt_form": "free base", "theraweave_candidate_id": "SYNTHETIC_DRUG"}
    )
    pk = pk.model_copy(update={"compounds": [compound]})
    pk_bundle = tmp_path / "pk"
    pk.export_bundle(pk_bundle, run_id="study-pk", nca_parameters=pk.run_nca(ROOT / "configs/nca_single_dose_iv.yaml"))
    view = tmp_path / "view.html"
    assert (
        main(["compare-compounds", str(plate), str(pk_bundle), "--compound", "SYNTHETIC_DRUG", "--html", str(view)])
        == 0
    )
    report = json.loads(capsys.readouterr().out)
    assert len(report["studies"]) == 2
    a, b = report["studies"]
    assert a["domains"]["activity"][0]["value"] == pytest.approx(3)
    assert a["observed_coverage"]["effect"] == dict(
        n_observations=3, n_subjects=2, n_quantified_subjects=1, by_status={"quantified": 2, "missing": 1}
    )
    assert a["observed_coverage"]["toxicity"]["n_observations"] == 0
    auc = next(r for r in b["domains"]["exposure"] if r["label"].endswith("auc_last"))
    assert auc["value"] > 0 and auc["trace"]["profile_records"][0]["observation"]["observation_id"]
    assert len({r["sample"]["subject_id"] for r in auc["trace"]["profile_records"]}) == 1
    assert any("free base" in n and "unknown" in n for n in report["comparability_notes"])
    assert (plate / "analysis/plate_response.json").as_uri() in view.read_text(encoding="utf-8")
    with pytest.raises(IngestError, match="matched"):
        compare_compounds([plate], ["unknown"])
    with pytest.raises(IngestError, match="Duplicate"):
        compare_compounds([plate, plate])
    (plate / "analysis/plate_response.json").write_text("{}")
    with pytest.raises(IngestError, match="Checksum mismatch"):
        compare_compounds([plate])


def test_identical_local_ids_are_scoped_to_study_without_an_explicit_mapping(tmp_path):
    mapped, unmapped = build_endpoint_study(), build_study()
    a, b = tmp_path / "a", tmp_path / "b"
    mapped.export_bundle(a, run_id="a")
    unmapped.export_bundle(b, run_id="b")
    with pytest.raises(IngestError, match="Ambiguous compound"):
        compare_compounds([a, b], ["PW-0001"])
    assert len(compare_compounds([a, b], ["SYNTHETIC_DRUG"]).studies) == 1
    scope = unmapped.metadata.study_id + "/PW-0001"
    assert compare_compounds([a, b], [scope]).studies[0].study_id == unmapped.metadata.study_id
