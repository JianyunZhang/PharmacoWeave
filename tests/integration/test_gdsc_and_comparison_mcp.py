import asyncio
import csv
import hashlib
import sys

import pytest
from examples.iv_bolus_case import build_study

from pharmacoweave.cli import main
from pharmacoweave.errors import IngestError
from pharmacoweave.ingestion.gdsc import GdscDesign, fit_gdsc


def test_native_gdsc_controls_experiment_nesting_and_raw_digest(tmp_path):
    source = tmp_path / "wells.csv"
    spec = GdscDesign(
        study_id="S",
        compound_id="C",
        drug_id=7,
        project="P",
        cell_line="CELL",
        drugset_id=1,
        seeding_density=50,
        duration_days=3,
        assay="Glo",
        experiment_by_barcode={"p1": "day1", "p2": "day1"},
        grouping_source="one source preparation",
        positive_tag="PC-1",
        negative_tag="NC-1",
    )
    header = ("RESEARCH_PROJECT,CELL_LINE_NAME,DRUGSET_ID,SEEDING_DENSITY,DURATION,ASSAY,"
              "BARCODE,POSITION,TAG,DRUG_ID,CONC,INTENSITY")
    with source.open("w", newline="") as f:
        w = csv.writer(f)
        w.writerow(header.split(","))
        for barcode in spec.experiment_by_barcode:
            for i, (tag, drug, conc, signal) in enumerate(
                [
                    ("NC-1", "", "", 99),
                    ("NC-1", "", "", 101),
                    ("PC-1", 11, 2, 1),
                    ("PC-1", 11, 2, 2),
                    ("L1-D1-S", 7, 0.5, 25),
                    ("L2-D1-S", 8, 1, 39),
                    ("B", "", "", 0),
                ]
            ):
                w.writerow(["P", "CELL", 1, 50, 3, "Glo", barcode, i + 1, tag, drug, conc, signal])
    res = fit_gdsc(source, spec)
    assert len(res.response.assay.wells) == 10 and res.response.n_experiments == 1 and res.response.n_estimated == 0
    assert res.response.assay.sources[0].sha256 == hashlib.sha256(source.read_bytes()).hexdigest()
    assert res.response.assay.protocol.readout_time_h == 72 and res.geometric_sd_fold is None
    with pytest.raises(IngestError, match="conditions"):
        fit_gdsc(source, spec.model_copy(update={"cell_line": "wrong"}))
    with source.open("a") as f:
        f.write("P,CELL,1,50,3,Glo,p1,5,DMSO,,,25\n")
    with pytest.raises(IngestError, match="multiple"):
        fit_gdsc(source, spec)


def test_comparison_snapshot_mcp_cannot_escape_the_selected_study(tmp_path, capsys):
    mcp = pytest.importorskip("mcp")
    from mcp.client.stdio import stdio_client

    st = build_study()
    bundle = tmp_path / "bundle"
    st.export_bundle(bundle, run_id="run")
    snapshot = tmp_path / "comparison.json"
    assert main(["compare-compounds", str(bundle), "--output", str(snapshot)]) == 0
    capsys.readouterr()
    sha = hashlib.sha256(snapshot.read_bytes()).hexdigest()
    assert main(["mcp", "--comparison", str(snapshot), "--expect-sha256", "0" * 64]) == 2

    async def check():
        params = mcp.StdioServerParameters(
            command=sys.executable,
            args=["-m", "pharmacoweave", "mcp", "--comparison", str(snapshot), "--expect-sha256", sha],
        )
        log = (tmp_path / "mcp-stderr.log").open("w", encoding="utf-8")
        async with stdio_client(params, errlog=log) as (reader, writer), mcp.ClientSession(reader, writer) as session:
            await session.initialize()
            tools = (await session.list_tools()).tools
            assert {t.name for t in tools} == {"list_compounds", "query_compound"} and all(
                t.annotations.readOnlyHint for t in tools
            )
            overview = (await session.call_tool("list_compounds", {"limit": 1})).structuredContent
            assert overview["comparison_sha256"] == sha and overview["total"] == 1
            scope = dict(
                study_id=st.metadata.study_id, run_id="run", compound_id=st.compounds[0].compound_id, domain="exposure"
            )
            data = (await session.call_tool("query_compound", scope | {"limit": 1})).structuredContent
            assert data["total"] > 0 and data["comparison_sha256"] == sha
            assert (await session.call_tool("query_compound", scope | {"run_id": "unknown"})).isError
        log.close()

    asyncio.run(check())
