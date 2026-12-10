"""Describe recorded endpoints for a test article and optionally trace its compound review."""

from __future__ import annotations

from collections import Counter
from pathlib import Path
from typing import Literal

from pydantic import model_validator

from pharmacoweave.core.entities import (
    Biosample,
    Compound,
    DataClass,
    DoseEvent,
    EndpointSample,
    Identifier,
    Observation,
    ObservationStatus,
    ObservationType,
    QcStatus,
    Record,
)
from pharmacoweave.core.evidence import SourceFile
from pharmacoweave.core.study import PharmacologyStudy
from pharmacoweave.errors import IngestError, ValidationFailed
from pharmacoweave.integrations.compound_review import CompoundReviewContext, read_compound_review
from pharmacoweave.version import __version__


class EndpointReadout(Record):
    observation: Observation
    sample: Biosample | EndpointSample
    group_id: str | None
    assay_method: str | None
    assay_qc_status: QcStatus | None


class EndpointCoverage(Record):
    kind: Literal["effect", "toxicity"]
    n_rows: int
    n_subjects: int
    n_quantified_subjects: int
    by_status: dict[ObservationStatus, int]


def _coverage(readouts: list[EndpointReadout]) -> list[EndpointCoverage]:
    results = []
    kinds: tuple[Literal["effect"], Literal["toxicity"]] = ("effect", "toxicity")
    for kind in kinds:
        rows = [row for row in readouts if row.observation.observation_type == kind]
        quantified = {row.sample.subject_id for row in rows if row.observation.status == ObservationStatus.QUANTIFIED}
        results.append(
            EndpointCoverage(
                kind=kind,
                n_rows=len(rows),
                n_subjects=len({row.sample.subject_id for row in rows}),
                n_quantified_subjects=len(quantified),
                by_status=dict(Counter(row.observation.status for row in rows)),
            )
        )
    return results


class EndpointAssessment(Record):
    """A compound's study readouts and externally reported context with independent sources."""

    schema_name: Literal["pharmacoweave-endpoint-assessment"] = "pharmacoweave-endpoint-assessment"
    schema_version: Literal["1"] = "1"
    software_version: str
    study_id: Identifier
    design_version: str
    data_class: DataClass
    species: str
    ncbi_taxon_id: int | None
    compound: Compound
    doses: list[DoseEvent]
    coverage: list[EndpointCoverage]
    readouts: list[EndpointReadout]
    study_sources: list[SourceFile]
    compound_review: CompoundReviewContext | None = None
    efficacy_conclusion: Literal["not_assessed"] = "not_assessed"
    research_use_only: Literal[True] = True

    @model_validator(mode="after")
    def records_match_scope(self) -> EndpointAssessment:
        doses = {dose.dose_event_id: dose for dose in self.doses}
        if len(doses) != len(self.doses) or any(dose.compound_id != self.compound.compound_id for dose in self.doses):
            raise ValueError("Assessment dose IDs must be unique and belong to the selected compound.")
        if len({row.observation.observation_id for row in self.readouts}) != len(self.readouts):
            raise ValueError("Assessment observation IDs must be unique.")
        for row in self.readouts:
            sample = row.sample
            if isinstance(sample, Biosample):
                dose = doses.get(sample.dose_event_id)
                linked = dose is not None and dose.subject_id == sample.subject_id
            else:
                linked = sample.intervention == "treatment" and sample.compound_id == self.compound.compound_id
            if (
                row.observation.observation_type not in (ObservationType.EFFECT, ObservationType.TOXICITY)
                or row.observation.sample_id != row.sample.sample_id
                or not linked
            ):
                raise ValueError("Each endpoint must trace to its sample, subject and actual dose.")
        if self.coverage != _coverage(self.readouts):
            raise ValueError("Endpoint coverage must agree with the readouts.")
        if self.compound_review:
            if any(row.compound_id != self.compound.theraweave_candidate_id for row in self.compound_review.records):
                raise ValueError("Compound review does not match the study's theraweave_candidate_id.")
            if self.compound_review.synthetic_compound_records and self.data_class != DataClass.SYNTHETIC:
                raise ValueError("Synthetic compound records require a synthetic study.")
        return self


def assess_endpoints(
    study: PharmacologyStudy,
    compound_id: str,
    *,
    review_archive: str | Path | None = None,
    expected_manifest_sha256: str | None = None,
) -> EndpointAssessment:
    """Trace effect and toxicity observations through samples to actual doses of one compound."""

    if (review_archive is None) != (expected_manifest_sha256 is None):
        raise IngestError("A TheraWeave review archive and its expected manifest SHA-256 must be supplied together.")
    report = study.check()
    if not report.ok:
        raise ValidationFailed(report)
    compound = next((item for item in study.compounds if item.compound_id == compound_id), None)
    if compound is None:
        raise IngestError(f"Unknown study compound {compound_id!r}.")
    review = None
    if review_archive is not None and expected_manifest_sha256 is not None:
        review = read_compound_review(
            review_archive, compound, study.metadata.data_class, expected_manifest_sha256=expected_manifest_sha256
        )

    doses = [dose for dose in study.dose_events if dose.compound_id == compound_id]
    dose_ids = {dose.dose_event_id for dose in doses}
    samples: dict[str, Biosample | EndpointSample] = {
        sample.sample_id: sample for sample in study.biosamples if sample.dose_event_id in dose_ids
    }
    samples.update({s.sample_id: s for s in study.endpoint_samples if s.compound_id == compound_id})
    groups = {subject.subject_id: subject.group_id for subject in study.subjects}
    assays = {assay.assay_id: assay for assay in study.assays}
    readouts = []
    for observation in study.observations:
        sample = samples.get(observation.sample_id)
        if sample is None or observation.observation_type not in (ObservationType.EFFECT, ObservationType.TOXICITY):
            continue
        assay = assays.get(observation.assay_id or "")
        readouts.append(
            EndpointReadout(
                observation=observation,
                sample=sample,
                group_id=groups[sample.subject_id],
                assay_method=assay.method if assay else None,
                assay_qc_status=assay.qc_status if assay else None,
            )
        )
    return EndpointAssessment(
        software_version=__version__,
        study_id=study.metadata.study_id,
        design_version=study.metadata.design_version,
        data_class=study.metadata.data_class,
        species=study.metadata.species,
        ncbi_taxon_id=study.metadata.ncbi_taxon_id,
        compound=compound,
        doses=doses,
        coverage=_coverage(readouts),
        readouts=readouts,
        compound_review=review,
        study_sources=list(study.source_files),
    )
