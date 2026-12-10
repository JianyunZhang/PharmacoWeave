import hashlib
import json
from pathlib import Path

import pytest

from pharmacoweave.cli import main
from pharmacoweave.core.bundle_verify import verify_bundle
from pharmacoweave.core.entities import Compound
from pharmacoweave.core.study import PharmacologyStudy
from pharmacoweave.errors import AnalysisError, IngestError
from pharmacoweave.integrations.compound_comparison import compare_compounds
from pharmacoweave.integrations.structural_outputs import STRUCTURAL_DESIGN, import_structural_output

DATA = Path(__file__).resolve().parents[2] / "examples/data/structural_exports"


def design(name):
    return STRUCTURAL_DESIGN.validate_json((DATA / name).read_bytes())


def test_official_fep_edges_and_mean_aligned_ligands(tmp_path, capsys):
    edges, nodes = DATA / "fep-cdk2-edges.csv", DATA / "fep-cdk2-nodes.csv"
    assert main(["import-structure", str(edges), "--design", str(DATA / "fep.json"), "--ligands", str(nodes)]) == 0
    data = json.loads(capsys.readouterr().out)
    assert len(data["edges"]) == 25 and len(data["ligands"]) == 16
    assert data["unmapped_export_ids"] == []
    assert (data["edges"][0]["from_ligand"], data["edges"][0]["to_ligand"]) == ("17", "1h1q")
    assert data["errors_by_method"]["bennett_ddg"]["rmse_kcal_mol"] == pytest.approx(1.1748103567055581)
    assert data["errors_by_method"]["mean_aligned_ligand_dg"]["rmse_kcal_mol"] == pytest.approx(0.8980325845093605)
    spec = design("fep.json")
    report = import_structural_output(edges, spec, ligand_csv=nodes)
    sparse = import_structural_output(
        edges, spec.model_copy(update={"identities": {"17": "CDK2.17"}}), ligand_csv=nodes
    )
    assert "mean_aligned_ligand_dg" not in sparse.errors_by_method and len(sparse.unmapped_export_ids) == 15
    base = PharmacologyStudy.from_files(DATA.parents[1] / "data/iv_bolus_single_dose")
    with pytest.raises(AnalysisError, match="registered identities"):
        base.export_bundle(tmp_path / "wrong", run_id="q", accepted_record=report)
    meta = base.metadata.model_copy(update={"study_id": spec.study_id})
    study = PharmacologyStudy(
        metadata=meta, compounds=[Compound(compound_id=v, name=k) for k, v in spec.identities.items()]
    )
    study.export_bundle(tmp_path / "result", run_id="r", accepted_record=report)
    assert verify_bundle(tmp_path / "result").is_valid
    view = compare_compounds([tmp_path / "result"], ["CDK2.17"]).studies[0]
    assert any(r["label"].startswith("FEP+ CCC") for r in view.domains["structure"])
    assert view.observed_coverage["effect"]["n_observations"] == 0
    missing = tmp_path / "ligands.csv"
    missing.write_text("\n".join(nodes.read_text().splitlines()[:-1]) + "\n")
    with pytest.raises(IngestError, match="identities"):
        import_structural_output(edges, spec, ligand_csv=missing)


def test_glide_retains_pose_coordinates_individual_scores_and_record_hash(tmp_path):
    f = tmp_path / "poses.sdf"
    rec = (
        "LigA\n  Example\n\n  1  0  0  0  0  0  0  0  0  0999 V2000\n"
        "    0.0000    0.0000    0.0000 C   0  0  0  0  0  0  0  0  0  0  0  0\nM  END\n"
        ">  <r_i_docking_score>\n-4.5\n\n>  <r_i_glide_gscore>\n-4.1\n\n$$$$\n"
    )
    f.write_bytes((rec + rec.replace("-4.5", "-3.0")).encode())
    spec = design("glide.json").model_copy(update={"expected_sha256": None, "source_ref": "synthetic pose fixture"})
    result = import_structural_output(f, spec)
    with pytest.raises(IngestError, match="SHA-256"):
        import_structural_output(f, design("glide.json"))
    assert [p.docking_score for p in result.poses] == [-4.5, -3]
    assert result.poses[0].record_sha256 == hashlib.sha256(rec.encode()).hexdigest()
    assert "M  END" in result.poses[0].molblock and result.unmapped_export_ids == ["LigA"]
    f.write_bytes(rec.replace("$$$$", "").encode())
    with pytest.raises(IngestError, match="terminated"):
        import_structural_output(f, spec)


def test_desmond_has_separate_alignment_series_and_optional_explicit_clock(tmp_path):
    raw = tmp_path / "rmsd.dat"
    text = "# frame# Prot_CA Lig_wrt_Protein Lig_wrt_Ligand\n0 0 0 0\n3 1.3 4.5 0.8\n"
    raw.write_text(text)
    spec = design("desmond.json").model_copy(update={"expected_sha256": None, "source_ref": "synthetic RMSD fixture"})
    result = import_structural_output(raw, spec)
    assert result.frames[-1].time_ps == 3000
    assert list(result.frames[-1].rmsd_angstrom.values()) == pytest.approx([1.3, 4.5, 0.8])
    bare = spec.model_copy(update={"frame_zero_ps": None, "frame_interval_ps": None, "clock_source": None})
    assert import_structural_output(raw, bare).frames[-1].time_ps is None
    raw.write_text(text + "3 1 1 1\n")
    with pytest.raises(IngestError, match="strictly"):
        import_structural_output(raw, spec)
