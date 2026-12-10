"""Predeclared two-arm continuous endpoint, one independent subject per analysis value."""

from __future__ import annotations

import math
from collections import defaultdict
from statistics import mean, variance
from typing import Literal

from pydantic import Field, model_validator
from scipy.stats import t

from pharmacoweave.core.entities import (
    Analyte,
    Assay,
    Biosample,
    FiniteFloat,
    Identifier,
    Observation,
    ObservationStatus,
    ObservationType,
    QcStatus,
    Record,
)
from pharmacoweave.core.evidence import SourceFile
from pharmacoweave.core.study import PharmacologyStudy
from pharmacoweave.core.units import DIMENSIONLESS, convert, parse_unit
from pharmacoweave.errors import AnalysisError, ValidationFailed


class Window(Record):
    start_h: FiniteFloat
    end_h: FiniteFloat

    @model_validator(mode="after")
    def ordered(self) -> Window:
        if self.start_h > self.end_h:
            raise ValueError("Window endpoints must be ordered.")
        return self

    def contains(self, hours: float) -> bool:
        return self.start_h <= hours <= self.end_h


class EndpointDefinition(Record):
    study_id: Identifier
    design_version: str = Field(min_length=1)
    protocol_ref: str = Field(min_length=1)
    treatment_group: Identifier
    control_group: Identifier
    control_kind: Literal["vehicle", "untreated"]
    compound_id: Identifier
    assay_id: Identifier
    unit: str
    direction: Literal["lower_is_better", "higher_is_better"]
    timebase_id: Identifier
    timing_basis: Literal["actual", "nominal"]
    time_origin: Literal["protocol_reference", "index_intervention"] = "protocol_reference"
    endpoint_window: Window
    baseline: Literal["post_only", "change_from_baseline"]
    baseline_window: Window | None = None
    excluded_subjects: dict[Identifier, str] = Field(default_factory=dict)
    exclude_qc_flags: list[str] = Field(default_factory=list)

    @model_validator(mode="after")
    def design_rules(self) -> EndpointDefinition:
        parse_unit(self.unit)
        if self.treatment_group == self.control_group:
            raise ValueError("Treatment and control groups must differ.")
        if (self.baseline == "change_from_baseline") != (self.baseline_window is not None):
            raise ValueError("Change from baseline requires a separate prespecified baseline window.")
        if self.baseline_window and self.baseline_window.end_h >= self.endpoint_window.start_h:
            raise ValueError("The baseline window must precede the endpoint window.")
        if any(not reason.strip() for reason in self.excluded_subjects.values()):
            raise ValueError("Every prespecified subject exclusion needs a reason.")
        return self


class EndpointDesign(EndpointDefinition):
    experimental_unit: Literal["subject"]


class EndpointRowDecision(Record):
    observation_id: Identifier
    sample_id: Identifier
    time_h: FiniteFloat
    period: Literal["baseline", "endpoint"] | None
    status: ObservationStatus
    recorded_value: FiniteFloat | None
    recorded_unit: str | None
    replicate_id: str | None
    source_ref: str
    value_in_design_unit: FiniteFloat | None
    reason: str | None


class SubjectEndpoint(Record):
    subject_id: Identifier
    group_id: str
    rows: list[EndpointRowDecision]
    baseline_value: FiniteFloat | None
    endpoint_value: FiniteFloat | None
    analysis_value: FiniteFloat | None
    exclusion_reasons: list[str]


class ArmSummary(Record):
    group_id: str
    n_assigned: int
    n_quantified: int
    n_included: int
    mean: FiniteFloat | None


class EndpointComparison(Record):
    schema_name: Literal["pharmacoweave-endpoint-comparison"] = "pharmacoweave-endpoint-comparison"
    schema_version: Literal["1"] = "1"
    design: EndpointDesign
    endpoint: str
    matrix: str
    assay_method: str
    subjects: list[SubjectEndpoint]
    treatment: ArmSummary
    control: ArmSummary
    difference: FiniteFloat | None
    ci95: tuple[FiniteFloat, FiniteFloat] | None
    degrees_of_freedom: FiniteFloat | None
    interval_reason: str | None
    sources: list[SourceFile]
    method: Literal["treatment_minus_control_welch"] = "treatment_minus_control_welch"
    evidence_grade: Literal["estimated"] = "estimated"


def _period_value(rows: list[EndpointRowDecision], period: str) -> tuple[float | None, str | None]:
    selected = [row for row in rows if row.period == period]
    if not selected:
        return None, f"no_{period}_observation_in_window"
    if len({row.sample_id for row in selected}) > 1:
        return None, f"multiple_{period}_specimens_in_window"
    values = [row.value_in_design_unit for row in selected if row.value_in_design_unit is not None]
    return (mean(values), None) if values else (None, f"no_eligible_{period}_value")


def _summarize(group_id: str, subjects: list[SubjectEndpoint]) -> tuple[ArmSummary, list[float]]:
    assigned = [s for s in subjects if s.group_id == group_id]
    included = [s.analysis_value for s in assigned if s.analysis_value is not None]
    quantitative = sum(
        any(r.period == "endpoint" and r.status == ObservationStatus.QUANTIFIED for r in s.rows) for s in assigned
    )
    return ArmSummary(
        group_id=group_id,
        n_assigned=len(assigned),
        n_quantified=quantitative,
        n_included=len(included),
        mean=mean(included) if included else None,
    ), included


def subject_endpoints(
    study: PharmacologyStudy, design: EndpointDefinition,
) -> tuple[Analyte, Assay, list[SubjectEndpoint]]:
    """Resolve prespecified windows and laboratory replicates to a single value per enrolled subject."""
    check = study.check()
    if not check.ok:
        raise ValidationFailed(check)
    if (design.study_id, design.design_version) != (study.metadata.study_id, study.metadata.design_version):
        raise AnalysisError("Endpoint design and study identity/version differ.")
    if design.compound_id not in {c.compound_id for c in study.compounds}:
        raise AnalysisError(f"Unknown compound {design.compound_id}.")
    if design.timebase_id not in {c.timebase_id for c in study.metadata.timebases}:
        raise AnalysisError(f"Unknown timebase {design.timebase_id}.")
    assay = next((a for a in study.assays if a.assay_id == design.assay_id), None)
    if assay is None:
        raise AnalysisError(f"Unknown primary endpoint assay {design.assay_id}.")
    analyte = next(a for a in study.analytes if a.analyte_id == assay.analyte_id)
    groups = {
        s.subject_id: s.group_id for s in study.subjects if s.group_id in (design.treatment_group, design.control_group)
    }
    if set(groups.values()) != {design.treatment_group, design.control_group}:
        raise AnalysisError("Both prespecified arms must have registered subjects.")
    if any(s.species != study.metadata.species for s in study.subjects if s.subject_id in groups):
        raise AnalysisError("Both prespecified arms must use the study species.")
    if design.excluded_subjects.keys() - groups.keys():
        raise AnalysisError("Exclusion names a subject outside the two prespecified arms.")
    for dose in study.dose_events:
        if dose.subject_id in groups:
            if groups[dose.subject_id] != design.treatment_group or dose.compound_id != design.compound_id:
                raise AnalysisError(f"Actual dose {dose.dose_event_id} conflicts with parallel arm assignment.")
    doses = {d.dose_event_id: d for d in study.dose_events}
    observations: dict[str, list[Observation]] = defaultdict(list)
    for obs in study.observations:
        if obs.observation_type == ObservationType.EFFECT and obs.assay_id == design.assay_id:
            observations[obs.sample_id].append(obs)
    decisions: dict[str, list[EndpointRowDecision]] = defaultdict(list)
    dose_anchors: dict[str, set[str]] = defaultdict(set)
    for sample in study.samples_by_id().values():
        if sample.subject_id not in groups:
            continue
        compound: str | None
        if isinstance(sample, Biosample):
            hours = convert(sample.time_since_dose, sample.time_since_dose_unit, "h")
            basis = "actual"
            origin = "index_intervention"
            compound = doses[sample.dose_event_id].compound_id
            kind = "treatment"
        else:
            hours = convert(sample.elapsed_time, sample.elapsed_time_unit, "h")
            basis, compound, kind = sample.timing_basis, sample.compound_id, sample.intervention
            origin = sample.time_origin
        expected = "treatment" if groups[sample.subject_id] == design.treatment_group else design.control_kind
        clock_matches = (sample.timebase_id, basis, origin) == (
            design.timebase_id,
            design.timing_basis,
            design.time_origin,
        )
        period: Literal["baseline", "endpoint"] | None = None
        if clock_matches and design.endpoint_window.contains(hours):
            period = "endpoint"
        elif clock_matches and design.baseline_window and design.baseline_window.contains(hours):
            period = "baseline"
        predose = kind == "untreated" and clock_matches and hours < design.endpoint_window.start_h
        if not predose and (kind != expected or (kind == "treatment" and compound != design.compound_id)):
            raise AnalysisError(f"Sample {sample.sample_id} intervention conflicts with the registered arm.")
        rows = observations[sample.sample_id]
        if isinstance(sample, Biosample) and period is not None and rows:
            dose_anchors[sample.subject_id].add(sample.dose_event_id)
        replicates = {o.replicate_id for o in rows}
        ambiguous = len(rows) > 1 and (None in replicates or "" in replicates or len(replicates) != len(rows))
        for obs in rows:
            reason = None
            if period is None:
                reason = "outside_window" if clock_matches else "different_clock_or_timing_basis"
            elif ambiguous:
                reason = "ambiguous_technical_replicates"
            elif obs.status != ObservationStatus.QUANTIFIED:
                reason = obs.exclusion_reason or obs.status.value
            elif obs.exclusion_reason or assay.qc_status == QcStatus.REJECTED:
                reason = obs.exclusion_reason or "assay_rejected"
            elif set(obs.qc_flags).intersection(design.exclude_qc_flags):
                reason = "excluded_qc_flag"
            value = None
            if reason is None:
                assert obs.numeric_value is not None and obs.unit is not None
                if obs.unit != design.unit and parse_unit(design.unit).dimensions == DIMENSIONLESS:
                    raise AnalysisError("A dimensionless or tissue-normalized endpoint requires matching unit labels.")
                value = convert(obs.numeric_value, obs.unit, design.unit)
            decisions[sample.subject_id].append(
                EndpointRowDecision(
                    observation_id=obs.observation_id,
                    sample_id=sample.sample_id,
                    time_h=hours,
                    period=period,
                    status=obs.status,
                    recorded_value=obs.numeric_value,
                    recorded_unit=obs.unit,
                    replicate_id=obs.replicate_id,
                    source_ref=sample.dose_event_id if isinstance(sample, Biosample) else sample.source_ref,
                    value_in_design_unit=value,
                    reason=reason,
                )
            )

    subjects = []
    for subject_id, group_id in groups.items():
        rows_for_subject = decisions[subject_id]
        post, reason = _period_value(rows_for_subject, "endpoint")
        reasons = [reason] if reason else []
        baseline = None
        if design.baseline_window:
            baseline, reason = _period_value(rows_for_subject, "baseline")
            if reason:
                reasons.append(reason)
        if len(dose_anchors[subject_id]) > 1:
            reasons.append("multiple_reference_doses")
        if subject_id in design.excluded_subjects:
            reasons.append(design.excluded_subjects[subject_id])
        value = post - (baseline or 0.0) if post is not None and not reasons else None
        subjects.append(
            SubjectEndpoint(
                subject_id=subject_id,
                group_id=str(group_id),
                rows=rows_for_subject,
                baseline_value=baseline,
                endpoint_value=post,
                analysis_value=value,
                exclusion_reasons=reasons,
            )
        )
    return analyte, assay, subjects


def compare_endpoint(study: PharmacologyStudy, design: EndpointDesign) -> EndpointComparison:
    """Estimate a signed mean difference with a two-sided Welch interval for independent subjects."""
    analyte, assay, subjects = subject_endpoints(study, design)
    treatment, a = _summarize(design.treatment_group, subjects)
    control, b = _summarize(design.control_group, subjects)
    difference = mean(a) - mean(b) if a and b else None
    df = None
    interval = None
    interval_reason: str | None = "fewer_than_two_included_subjects_per_arm"
    if difference is not None and min(len(a), len(b)) >= 2:
        va, vb = variance(a) / len(a), variance(b) / len(b)
        if va + vb > 0:
            df = (va + vb) ** 2 / (va**2 / (len(a) - 1) + vb**2 / (len(b) - 1))
            margin = float(t.ppf(0.975, df)) * math.sqrt(va + vb)
            interval, interval_reason = (difference - margin, difference + margin), None
        else:
            interval_reason = "zero_within_arm_variance"
    return EndpointComparison(
        design=design,
        endpoint=analyte.name,
        matrix=assay.matrix,
        assay_method=assay.method,
        subjects=subjects,
        treatment=treatment,
        control=control,
        difference=difference,
        ci95=interval,
        degrees_of_freedom=df,
        interval_reason=interval_reason,
        sources=list(study.source_files),
    )
