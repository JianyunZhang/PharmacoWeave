import asyncio
import hashlib
import sys

import pytest
from examples.iv_bolus_case import build_study

from pharmacoweave.cli import main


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
