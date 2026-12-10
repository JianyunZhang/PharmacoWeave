import asyncio
import hashlib
import json
import shutil
import sys

import pytest
from examples.endpoint_assessment_case import build_endpoint_study

from pharmacoweave.cli import main
from pharmacoweave.core.bundle_verify import verify_bundle
from pharmacoweave.core.entities import Compound, DataClass, ObservationType
from pharmacoweave.errors import AnalysisError, IngestError
from pharmacoweave.ingestion.tabular import write_study_directory
from pharmacoweave.integrations.endpoint_assessment import assess_endpoints

# Raw manifest bytes emitted by the upstream review-compounds CLI.
REVIEW_SHA = "96cd89dd3f6c590d8e83c06e16c4862e134aee18481360e4984c929956e4513c"


@pytest.fixture
def archive(repo_root):
    return repo_root / "examples/cross_project_demo/thera_review/archive"


def test_review_and_local_readouts_keep_their_own_sources(archive, tmp_path, capsys):
    study_dir = tmp_path / "study"
    bundle = tmp_path / "bundle"
    write_study_directory(build_endpoint_study(), study_dir)
    args = [
        "assess-endpoints",
        str(study_dir),
        "--compound",
        "PW-0001",
        "--thera-review",
        str(archive),
        "--expect-sha256",
        REVIEW_SHA,
        "--bundle",
        str(bundle),
    ]
    assert main(args) == 0
    result = json.loads(capsys.readouterr().out)
    local_result = bundle / "analysis/endpoint_assessment.json"
    assert json.loads(local_result.read_bytes()) == result
    assert verify_bundle(bundle).is_valid
    manifest = json.loads((bundle / "manifest.json").read_bytes())
    assert manifest["source_bundles"][0]["uri"] == f"urn:sha256:{REVIEW_SHA}"
    assert manifest["data"]["endpoint_assessment"] == "analysis/endpoint_assessment.json"
    assert "analysis/endpoint_assessment.json" in (bundle / "reports/validation_report.html").read_text("utf-8")
    assert result["coverage"] == [
        {
            "kind": "effect",
            "n_rows": 3,
            "n_subjects": 2,
            "n_quantified_subjects": 1,
            "by_status": {"missing": 1, "quantified": 2},
        },
        {"kind": "toxicity", "n_rows": 0, "n_subjects": 0, "n_quantified_subjects": 0, "by_status": {}},
    ]
    assert [r["observation"]["numeric_value"] for r in result["readouts"]] == [0.0, 24.0, None]
    assert result["readouts"][2]["observation"]["exclusion_reason"] == "Sample unavailable"
    assert result["readouts"][0]["sample"]["timebase_id"] == "STUDY-CLOCK"
    assert result["readouts"][0]["assay_qc_status"] == "accepted"
    assert result["efficacy_conclusion"] == "not_assessed"
    assert result["compound_review"]["manifest_sha256"] == REVIEW_SHA
    source_rows = json.loads((archive / "compounds.json").read_bytes())
    assert result["compound_review"]["records"] == [
        row for row in source_rows if row["compound_id"] == "SYNTHETIC_DRUG"
    ]
    assert (
        result["compound_review"]["records"][0]["relation"],
        result["compound_review"]["records"][1]["property_basis"],
    ) == ("<=", "predicted")
    assert json.loads((bundle / "evidence/pharmacology_evidence.json").read_bytes())["records"] == []
    # A retry cannot overwrite the previous run.
    assert main(args) == 2
    assert json.loads(capsys.readouterr().err)["error"] == "IngestError"
    assert verify_bundle(bundle).is_valid


def test_endpoints_are_selected_by_actual_dose_and_cannot_be_relabelled(tmp_path):
    study = build_endpoint_study()
    second = Compound(compound_id="SECOND", name=study.compounds[0].name)
    dose = study.dose_events[1].model_copy(update={"compound_id": second.compound_id})
    study = study.model_copy(
        update={"compounds": [*study.compounds, second], "dose_events": [study.dose_events[0], dose]}
    )
    first = assess_endpoints(study, "PW-0001")
    assert first.coverage[0].n_rows == 2
    assert first.coverage[0].n_subjects == 1
    assert first.compound_review is None
    other = assess_endpoints(study, "SECOND")
    assert other.coverage[0].by_status == {"missing": 1}
    assert other.readouts[0].sample.dose_event_id == dose.dose_event_id
    return_study = study.model_copy(
        update={"observations": [obs for obs in study.observations if obs.observation_type != ObservationType.EFFECT]}
    )
    assert assess_endpoints(return_study, "PW-0001").coverage[0].n_rows == 0
    with pytest.raises(AnalysisError, match="match the bundle study"):
        return_study.export_bundle(tmp_path / "mismatched", run_id="different-inputs", endpoint_assessment=first)


@pytest.mark.parametrize("broken", ["digest", "member", "format_version", "missing_entry", "duplicate_entry"])
def test_rejects_incompatible_or_damaged_review(archive, tmp_path, broken):
    review = tmp_path / "review"
    shutil.copytree(archive, review)
    path = review / "manifest.json"
    manifest = json.loads(path.read_bytes())
    if broken == "member":
        (review / "limits.json").write_bytes(b"{}")
    if broken == "format_version":
        manifest["format_version"] = "2"
    if broken == "missing_entry":
        manifest["files"].pop()
    if broken == "duplicate_entry":
        manifest["files"][0] = manifest["files"][1]
    path.write_text(json.dumps(manifest), encoding="utf-8")
    expected = "0" * 64 if broken == "digest" else hashlib.sha256(path.read_bytes()).hexdigest()
    with pytest.raises(IngestError):
        assess_endpoints(build_endpoint_study(), "PW-0001", review_archive=review, expected_manifest_sha256=expected)


def test_requires_a_real_cross_reference_and_preserves_data_class(archive):
    study = build_endpoint_study()
    for candidate in (None, "PW-0001"):
        compound = study.compounds[0].model_copy(update={"theraweave_candidate_id": candidate})
        unmapped = study.model_copy(update={"compounds": [compound]})
        with pytest.raises(IngestError, match="theraweave_candidate_id"):
            assess_endpoints(unmapped, "PW-0001", review_archive=archive, expected_manifest_sha256=REVIEW_SHA)
    research = study.model_copy(update={"metadata": study.metadata.model_copy(update={"data_class": DataClass.OTHER})})
    with pytest.raises(IngestError, match="ynthetic"):
        assess_endpoints(research, "PW-0001", review_archive=archive, expected_manifest_sha256=REVIEW_SHA)


def test_cli_audit_screens_incoming_estimates_before_comparison(repo_root, tmp_path):
    demo = repo_root / "examples/cross_project_demo/theraweave_quantitative_priors.json"
    exchange = json.loads(demo.read_bytes())
    exchange["records"][0]["evidence_type"] = "estimated"
    supplied = tmp_path / "foreign-estimates.json"
    supplied.write_text(json.dumps(exchange), encoding="utf-8")
    assert (
        main(
            [
                "audit-predictions",
                str(repo_root / "examples/data/iv_bolus_single_dose"),
                "--priors",
                str(demo),
                "--estimates",
                str(supplied),
            ]
        )
        == 2
    )


def test_mcp_pins_one_snapshot_and_pages_the_same_records(archive, tmp_path):
    mcp = pytest.importorskip("mcp")
    from mcp.client.stdio import stdio_client

    result = assess_endpoints(
        build_endpoint_study(), "PW-0001", review_archive=archive, expected_manifest_sha256=REVIEW_SHA
    )
    snapshot = tmp_path / "assessment.json"
    payload = result.model_dump_json().encode()
    snapshot.write_bytes(payload)
    sha = hashlib.sha256(payload).hexdigest()
    assert main(["mcp", "--assessment", str(snapshot), "--expect-sha256", "0" * 64]) == 2

    async def inspect():
        server = mcp.StdioServerParameters(
            command=sys.executable,
            args=[
                "-m",
                "pharmacoweave",
                "mcp",
                "--assessment",
                str(snapshot),
                "--expect-sha256",
                sha,
            ],
        )
        async with stdio_client(server) as (reader, writer), mcp.ClientSession(reader, writer) as session:
            await session.initialize()
            tools = (await session.list_tools()).tools
            assert {tool.name for tool in tools} == {"describe_assessment", "query_records"}
            assert all(tool.annotations.readOnlyHint for tool in tools)
            summary = (await session.call_tool("describe_assessment", {})).structuredContent
            assert summary["assessment_sha256"] == sha
            assert summary["coverage"] == result.model_dump(mode="json")["coverage"]
            page = (
                await session.call_tool("query_records", {"view": "effect", "offset": 1, "limit": 1})
            ).structuredContent
            assert page["records"] == [result.readouts[1].model_dump(mode="json")]
            assert page["next_offset"] == 2
            review = (await session.call_tool("query_records", {"view": "compound_review"})).structuredContent
            assert review["total"] == 2 and review["next_offset"] is None
            assert review["records"][0]["relation"] == "<="
            invalid = await session.call_tool("query_records", {"view": "effect", "limit": 0})
            assert invalid.isError

    asyncio.run(asyncio.wait_for(inspect(), timeout=30))
