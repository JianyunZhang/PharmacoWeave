"""Predeclared endpoint families for independent subjects, matched parallel arms or cage randomization."""

from __future__ import annotations

import math
from collections import defaultdict
from statistics import mean, variance
from typing import Literal

from pydantic import Field, model_validator
from scipy.stats import t

from pharmacoweave.core.entities import FiniteFloat, Identifier, Record
from pharmacoweave.core.evidence import SourceFile
from pharmacoweave.core.study import PharmacologyStudy
from pharmacoweave.errors import AnalysisError
from pharmacoweave.pd_models.controlled_endpoint import EndpointDefinition, SubjectEndpoint, subject_endpoints


class EndpointFamilyDesign(Record):
    design: Literal["independent_subjects", "matched_pairs", "cage_randomized"]
    endpoints: dict[Identifier, EndpointDefinition] = Field(min_length=1)
    subject_to_unit: dict[Identifier, Identifier] = Field(default_factory=dict)
    assignment_source: str = Field(min_length=1)

    @model_validator(mode="after")
    def coherent_contrasts(self) -> EndpointFamilyDesign:
        scopes = {
            (d.study_id, d.design_version, d.compound_id, d.control_kind, d.control_group, d.treatment_group)
            for d in self.endpoints.values()
        }
        if len(scopes) != 1:
            raise ValueError("All prespecified endpoints must compare the same registered arms and compound.")
        if len({v.model_dump_json() for v in self.endpoints.values()}) != len(self.endpoints):
            raise ValueError("A prespecified endpoint definition appears twice in the family.")
        if (self.design == "independent_subjects") == bool(self.subject_to_unit):
            raise ValueError(
                "Matched pairs and cages require explicit subject assignments; independent subjects use their IDs."
            )
        return self


class RandomizationUnit(Record):
    unit_id: Identifier
    subjects: list[Identifier]
    treatment_value: FiniteFloat | None
    control_value: FiniteFloat | None
    exclusion_reason: str | None


class FamilyContrast(Record):
    endpoint: str
    unit: str
    subjects: list[SubjectEndpoint]
    units: list[RandomizationUnit]
    n_treatment_units: int
    n_control_units: int
    difference: FiniteFloat | None
    standard_error: FiniteFloat | None
    degrees_of_freedom: FiniteFloat | None
    simultaneous_ci95: tuple[FiniteFloat, FiniteFloat] | None
    p_bonferroni: FiniteFloat | None
    interval_reason: str | None


class EndpointFamilyReport(Record):
    schema_name: Literal["pharmacoweave-endpoint-family"] = "pharmacoweave-endpoint-family"
    schema_version: Literal["1"] = "1"
    design: EndpointFamilyDesign
    contrasts: dict[str, FamilyContrast]
    family_size: int
    multiplicity: Literal["two_sided_bonferroni_fwer_0.05"] = "two_sided_bonferroni_fwer_0.05"
    sources: list[SourceFile]
    evidence_grade: Literal["estimated"] = "estimated"


def _units(spec: EndpointFamilyDesign, endpoint: EndpointDefinition, subjects: list[SubjectEndpoint]):
    roster = {s.subject_id for s in subjects}
    if spec.design != "independent_subjects" and set(spec.subject_to_unit) != roster:
        raise AnalysisError("Unit assignments must cover exactly the enrolled subjects, including missing readouts.")
    grouped: dict[str, list[SubjectEndpoint]] = defaultdict(list)
    for subject in subjects:
        grouped[spec.subject_to_unit.get(subject.subject_id, subject.subject_id)].append(subject)
    units = []
    for key, members in sorted(grouped.items()):
        a = [s for s in members if s.group_id == endpoint.treatment_group]
        b = [s for s in members if s.group_id == endpoint.control_group]
        if spec.design == "matched_pairs" and (len(a), len(b)) != (1, 1):
            raise AnalysisError(f"Pair {key} needs exactly one assigned subject in each arm.")
        if spec.design == "cage_randomized" and a and b:
            raise AnalysisError(f"Cage {key} crosses assigned arms.")
        reason = "incomplete_randomization_unit" if any(s.analysis_value is None for s in members) else None
        units.append(
            RandomizationUnit(
                unit_id=key,
                subjects=[s.subject_id for s in members],
                treatment_value=mean(s.analysis_value for s in a if s.analysis_value is not None)
                if a and not reason
                else None,
                control_value=mean(s.analysis_value for s in b if s.analysis_value is not None)
                if b and not reason
                else None,
                exclusion_reason=reason,
            )
        )
    return units


def compare_endpoint_family(study: PharmacologyStudy, spec: EndpointFamilyDesign) -> EndpointFamilyReport:
    size = len(spec.endpoints)
    contrasts = {}
    for key, endpoint in spec.endpoints.items():
        analyte, _, subjects = subject_endpoints(study, endpoint)
        units = _units(spec, endpoint, subjects)
        a = [u.treatment_value for u in units if u.treatment_value is not None]
        b = [u.control_value for u in units if u.control_value is not None]
        delta = mean(a) - mean(b) if a and b else None
        se, df, interval, adjusted = None, None, None, None
        reason: str | None = "insufficient_independent_units"
        if min(len(a), len(b)) >= 2:
            if spec.design == "matched_pairs":
                paired = [x - y for x, y in zip(a, b, strict=True)]
                delta = mean(paired)
                se = math.sqrt(variance(paired) / len(paired))
                df = len(paired) - 1 if se else None
            else:
                va, vb = variance(a) / len(a), variance(b) / len(b)
                se = math.sqrt(va + vb)
                df = (va + vb) ** 2 / (va**2 / (len(a) - 1) + vb**2 / (len(b) - 1)) if se else None
            reason = "zero_variance" if not se else None
        if df is not None and se and delta is not None:
            margin = float(t.isf(0.025 / size, df)) * se
            interval = (delta - margin, delta + margin)
            adjusted = min(1.0, size * 2 * float(t.sf(abs(delta / se), df)))
        contrasts[key] = FamilyContrast(
            endpoint=analyte.name,
            unit=endpoint.unit,
            subjects=subjects,
            units=units,
            n_treatment_units=len(a),
            n_control_units=len(b),
            difference=delta,
            standard_error=se,
            degrees_of_freedom=df,
            simultaneous_ci95=interval,
            p_bonferroni=adjusted,
            interval_reason=reason,
        )
    return EndpointFamilyReport(design=spec, contrasts=contrasts, family_size=size, sources=list(study.source_files))
