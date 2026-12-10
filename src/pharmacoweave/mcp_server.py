"""Optional stdio queries on one explicitly selected endpoint assessment."""

from __future__ import annotations

import hashlib
from pathlib import Path
from typing import Annotated, Literal

from pydantic import Field, ValidationError

from pharmacoweave.errors import IngestError
from pharmacoweave.integrations.endpoint_assessment import EndpointAssessment

Offset = Annotated[int, Field(ge=0)]
PageSize = Annotated[int, Field(ge=1, le=100)]


def serve_assessment(path: Path, expected_sha256: str) -> None:
    """Pin the selected snapshot at startup. Tool calls take no filesystem paths."""

    try:
        payload = path.read_bytes()
        digest = hashlib.sha256(payload).hexdigest()
        if digest != expected_sha256.lower():
            raise IngestError("Endpoint assessment SHA-256 differs from the selected digest.")
        assessment = EndpointAssessment.model_validate_json(payload)
    except (OSError, ValidationError) as exc:
        raise IngestError(f"Could not open the selected endpoint assessment: {exc}") from exc

    try:
        from mcp.server.fastmcp import FastMCP
        from mcp.types import ToolAnnotations
    except ImportError as exc:
        raise IngestError("The stdio server requires the optional pharmacoweave[mcp] installation.") from exc

    server = FastMCP("PharmacoWeave", instructions="Read the selected research snapshot. Cite record IDs and SHA-256.")
    readonly = ToolAnnotations(readOnlyHint=True, destructiveHint=False, idempotentHint=True, openWorldHint=False)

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
