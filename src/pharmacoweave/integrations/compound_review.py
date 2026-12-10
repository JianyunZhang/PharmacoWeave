"""Read the completed 0.1 archive written by TheraWeave review-compounds."""

from __future__ import annotations

import hashlib
from pathlib import Path
from typing import Annotated, Literal

from pydantic import BaseModel, Field, StrictBool, StrictInt, TypeAdapter, ValidationError, model_validator

from pharmacoweave.core.entities import Compound, DataClass, FiniteFloat, Record
from pharmacoweave.errors import IngestError

Sha256 = Annotated[str, Field(pattern=r"^[0-9a-f]{64}$")]
Text = Annotated[str, Field(min_length=1)]
_MEMBERS = {"context.json", "compounds.json", "limits.json"}


class _Member(Record):
    path: Literal["context.json", "compounds.json", "limits.json"]
    size: Annotated[StrictInt, Field(ge=0)]
    sha256: Sha256


class _Identity(BaseModel):
    parent_run_id: Text
    synthetic: StrictBool


class _Manifest(BaseModel):
    format: Literal["theraweave.compound-review"]
    format_version: Literal["0.1"]
    status: Literal["complete"]
    run_id: Text
    software_version: Text
    software_fingerprint: Sha256
    identity: _Identity
    files: list[_Member]


class CompoundReviewRecord(Record):
    """The producer's classified row, including qualifiers on every reported value."""

    record_id: Text
    compound_id: Text
    hypothesis_id: Text
    entity_id: Text
    namespace: Text
    taxon_id: StrictInt
    assay_taxon_id: StrictInt
    context_id: Text | None
    link_type: Literal["direct_target", "pathway_only", "property_only"]
    direction: Literal["inhibit", "activate", "restore", "unknown"]
    approval_status: Literal["approved", "investigational", "none", "not_recorded"]
    assay_type: Literal["binding", "functional", "phenotypic", "cytotoxicity", "unknown"]
    activity_type: Literal["Ki", "Kd", "IC50", "EC50"] | None
    relation: Literal["=", "<", ">", "<=", ">="] | None
    value: FiniteFloat | None
    unit: Text | None
    property_kind: Text | None
    property_basis: Literal["measured", "predicted"] | None
    indication: Text | None
    citations: list[Text] = Field(min_length=1)
    statement: Text
    reviewed: StrictBool
    reviewer: Text | None
    disposition: Text
    reasons: list[Text]
    repurposing_candidate: StrictBool
    therapeutic_recommendation: Literal[False]
    potency_rank: None
    admet_conclusion: Literal[False]
    approval_is_sufficient: Literal[False]

    @model_validator(mode="after")
    def qualified_value(self) -> CompoundReviewRecord:
        if self.reviewed and not self.reviewer:
            raise ValueError("A reviewed compound record requires a reviewer.")
        if self.link_type == "property_only":
            if (
                self.activity_type is not None
                or self.relation is not None
                or None in (self.property_kind, self.property_basis, self.value, self.unit)
            ):
                raise ValueError("A property record requires its basis, value and unit.")
        else:
            if self.property_kind is not None or self.property_basis is not None:
                raise ValueError("Only a property record can declare property fields.")
            activity = (self.activity_type, self.relation, self.value, self.unit)
            if any(item is not None for item in activity) and None in activity:
                raise ValueError("Activity type, relation, value and unit must travel together.")
        return self


class CompoundReviewContext(Record):
    """Content-addressed external context for a single study compound."""

    source_format: Literal["theraweave.compound-review"] = "theraweave.compound-review"
    format_version: Literal["0.1"] = "0.1"
    source_run_id: Text
    parent_run_id: Text
    software_version: Text
    software_fingerprint: Sha256
    synthetic_compound_records: StrictBool
    manifest_sha256: Sha256
    compounds_sha256: Sha256
    records: list[CompoundReviewRecord] = Field(min_length=1)


def _read_member(root: Path, name: str) -> bytes:
    path = (root / name).resolve()
    if path.parent != root or not path.is_file():
        raise IngestError(f"Expected a regular archive member inside the review directory: {name}.")
    return path.read_bytes()


def read_compound_review(
    directory: str | Path,
    compound: Compound,
    data_class: DataClass,
    *,
    expected_manifest_sha256: str,
) -> CompoundReviewContext:
    """Verify the producer's bytes and select records by the study's explicit cross-reference."""

    candidate_id = compound.theraweave_candidate_id
    if not candidate_id:
        raise IngestError(f"Study compound {compound.compound_id} needs an explicit theraweave_candidate_id.")
    root = Path(directory).resolve()
    try:
        manifest_bytes = _read_member(root, "manifest.json")
        digest = hashlib.sha256(manifest_bytes).hexdigest()
        if digest != expected_manifest_sha256.lower():
            raise IngestError("TheraWeave manifest SHA-256 differs from the expected digest.")
        manifest = _Manifest.model_validate_json(manifest_bytes)
        if len(manifest.files) != len(_MEMBERS) or {item.path for item in manifest.files} != _MEMBERS:
            raise IngestError("Expected one checksummed compounds.json, context.json and limits.json.")
        if manifest.identity.synthetic and data_class != DataClass.SYNTHETIC:
            raise IngestError("Synthetic compound records require a synthetic study.")
        rows: list[CompoundReviewRecord] = []
        compounds_digest = ""
        for item in manifest.files:
            content = _read_member(root, item.path)
            if len(content) != item.size or hashlib.sha256(content).hexdigest() != item.sha256:
                raise IngestError(f"TheraWeave size or SHA-256 mismatch for {item.path}.")
            if item.path == "compounds.json":
                compounds_digest = item.sha256
                rows = TypeAdapter(list[CompoundReviewRecord]).validate_json(content, strict=True)
    except (OSError, ValidationError) as exc:
        raise IngestError(f"Could not read the TheraWeave compound-review 0.1 archive: {exc}") from exc
    if len({row.record_id for row in rows}) != len(rows):
        raise IngestError("TheraWeave record_id must be unique within the compound review.")
    selected = [row for row in rows if row.compound_id == candidate_id]
    if not selected:
        raise IngestError(f"No compound-review records match theraweave_candidate_id {candidate_id!r}.")
    return CompoundReviewContext(
        source_run_id=manifest.run_id,
        parent_run_id=manifest.identity.parent_run_id,
        software_version=manifest.software_version,
        software_fingerprint=manifest.software_fingerprint,
        synthetic_compound_records=manifest.identity.synthetic,
        manifest_sha256=digest,
        compounds_sha256=compounds_digest,
        records=selected,
    )
