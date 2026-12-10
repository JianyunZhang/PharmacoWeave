"""Optional stdio queries on one explicitly selected endpoint assessment."""

from __future__ import annotations

import hashlib
from pathlib import Path
from typing import Annotated, Literal, TypeVar

from pydantic import BaseModel, Field, ValidationError

from pharmacoweave.errors import IngestError
from pharmacoweave.integrations.endpoint_assessment import EndpointAssessment

Offset = Annotated[int, Field(ge=0)]
PageSize = Annotated[int, Field(ge=1, le=100)]
Snapshot = TypeVar("Snapshot", bound=BaseModel)


def _load(path: Path, expected_sha256: str, model: type[Snapshot], label: str) -> tuple[Snapshot, str]:
    try:
        payload = path.read_bytes()
        digest = hashlib.sha256(payload).hexdigest()
        if digest != expected_sha256.lower():
            raise IngestError(f"{label} SHA-256 differs from the selected digest.")
        return model.model_validate_json(payload), digest
    except (OSError, ValidationError) as exc:
        raise IngestError(f"Could not open the selected {label.lower()}: {exc}") from exc


def _server():
    try:
        from mcp.server.fastmcp import FastMCP
        from mcp.types import ToolAnnotations
    except ImportError as exc:
        raise IngestError("The stdio server requires the optional pharmacoweave[mcp] installation.") from exc

    server = FastMCP("PharmacoWeave", instructions="Read the selected research snapshot. Cite record IDs and SHA-256.")
    readonly = ToolAnnotations(readOnlyHint=True, destructiveHint=False, idempotentHint=True, openWorldHint=False)
    return server, readonly


def serve_assessment(path: Path, expected_sha256: str) -> None:
    """Pin the selected snapshot at startup. Tool calls take no filesystem paths."""
    assessment, digest = _load(path, expected_sha256, EndpointAssessment, "Endpoint assessment")
    server, readonly = _server()

    @server.tool(annotations=readonly)
    def describe_assessment() -> dict[str, object]:
        """Read study identity, compound, endpoint coverage and external review provenance."""
        result = assessment.model_dump(mode="json", exclude={"doses", "readouts", "study_sources", "compound_review"})
        review = assessment.compound_review
        result["compound_review"] = review.model_dump(mode="json", exclude={"records"}) if review else None
        result["assessment_sha256"] = digest
        return result

    @server.tool(annotations=readonly)
    def query_records(
        view: Literal["effect", "toxicity", "doses", "compound_review"],
        offset: Offset = 0,
        limit: PageSize = 25,
    ) -> dict[str, object]:
        """Read a page of observed endpoints, actual doses or externally reported compound records."""
        from pharmacoweave.core.entities import Record

        rows: list[Record]
        if view == "compound_review":
            rows = list(assessment.compound_review.records) if assessment.compound_review else []
        elif view == "doses":
            rows = list(assessment.doses)
        else:
            rows = [row for row in assessment.readouts if row.observation.observation_type == view]
        end = offset + limit
        return {
            "assessment_sha256": digest,
            "view": view,
            "total": len(rows),
            "next_offset": end if end < len(rows) else None,
            "records": [row.model_dump(mode="json") for row in rows[offset:end]],
        }

    server.run(transport="stdio")


def serve_comparison(path: Path, expected_sha256: str) -> None:
    """Query only the compound/study/run entries in this frozen comparison."""
    from pharmacoweave.integrations.compound_comparison import CompoundComparison

    snapshot, digest = _load(path, expected_sha256, CompoundComparison, "Compound comparison")
    server, readonly = _server()

    @server.tool(annotations=readonly)
    def list_compounds(offset: Offset = 0, limit: PageSize = 25) -> dict[str, object]:
        """Return available scoped identities, observation coverage and bundle digests."""
        rows = snapshot.studies[offset : offset + limit]
        return {
            "comparison_sha256": digest,
            "total": len(snapshot.studies),
            "next_offset": offset + limit if offset + limit < len(snapshot.studies) else None,
            "records": [
                s.model_dump(
                    mode="json",
                    include={
                        "study_id",
                        "run_id",
                        "compound",
                        "species",
                        "data_class",
                        "observed_coverage",
                        "manifest_sha256",
                        "conditions",
                    },
                )
                for s in rows
            ],
        }

    @server.tool(annotations=readonly)
    def query_compound(
        study_id: str,
        run_id: str,
        compound_id: str,
        domain: Literal["activity", "exposure", "effect", "toxicity", "ADME", "structure", "models"],
        offset: Offset = 0,
        limit: PageSize = 25,
    ) -> dict[str, object]:
        """Read evidence from one listed study/run/local compound and one scientific domain."""
        study = next(
            (
                s
                for s in snapshot.studies
                if (s.study_id, s.run_id, s.compound.compound_id) == (study_id, run_id, compound_id)
            ),
            None,
        )
        if study is None:
            raise ValueError("Study/run/compound is outside the selected comparison.")
        records = study.domains.get(domain, [])
        return {
            "comparison_sha256": digest,
            "manifest_sha256": study.manifest_sha256,
            "total": len(records),
            "next_offset": offset + limit if offset + limit < len(records) else None,
            "records": records[offset : offset + limit],
        }

    server.run(transport="stdio")
