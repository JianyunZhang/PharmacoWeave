"""Finite-window linear AUC for independent destructive sampling cohorts."""

from collections import defaultdict
from dataclasses import dataclass
from itertools import pairwise
from math import fsum, hypot, isclose, isfinite, sqrt
from pathlib import Path
from statistics import fmean, variance
from typing import Annotated, Literal

import yaml
from pydantic import Field, ValidationError, model_validator

from pharmacoweave.core.entities import (
    AnalyteForm,
    Biosample,
    Compound,
    DoseEvent,
    FiniteFloat,
    Identifier,
    Observation,
    ObservationStatus,
    ObservationType,
    PositiveFloat,
    Record,
    Route,
)
from pharmacoweave.core.profiles import _concentration_to_mg_l
from pharmacoweave.core.study import PharmacologyStudy
from pharmacoweave.core.units import convert
from pharmacoweave.errors import AnalysisError, IngestError, UnitError, ValidationFailed

_Nonnegative = Annotated[FiniteFloat, Field(ge=0)]
_LIMITATIONS = (
    "AUC integrates means of independent subjects at the declared nominal times. Actual times are retained.",
    "Only quantified, unexcluded observations contribute. Selective censoring can bias the cohort means and AUC.",
    "The estimate covers the declared window only. There is no endpoint imputation or terminal extrapolation.",
    "Standard errors assume independent experimental units and time groups. Research use only.",
)


class DestructiveNcaConfig(Record):
    """Select one cohort and declare the nominal integration window in hours."""

    analysis: Literal["destructive_sampling"]
    schema_version: Literal["0.1.0"] = "0.1.0"
    research_use_only: Literal[True] = True
    group_id: str = Field(min_length=1)
    analyte_id: Identifier
    matrix: str = Field(min_length=1)
    nominal_times_h: list[_Nonnegative] = Field(min_length=2)
    time_tolerance_h: _Nonnegative
    context_of_use: str = Field(min_length=1)

    @model_validator(mode="after")
    def check_schedule(self) -> "DestructiveNcaConfig":
        if not all(text.strip() for text in (self.group_id, self.matrix, self.context_of_use)):
            raise ValueError("Cohort, matrix and context_of_use must be nonblank.")
        if self.matrix == "urine":
            raise ValueError("Urine collections require urine-nca.")
        for earlier, later in pairwise(self.nominal_times_h):
            if earlier >= later:
                raise ValueError("Nominal times must be strictly increasing.")
            if earlier + self.time_tolerance_h >= later - self.time_tolerance_h:
                raise ValueError("Nominal time windows must not overlap or touch.")
        return self


class DestructiveNcaObservation(Record):
    """One selected sample, including its disposition and actual time."""

    subject_id: Identifier
    dose_event_id: Identifier
    sample_id: Identifier
    observation_id: Identifier | None
    actual_time_h: _Nonnegative
    status: ObservationStatus
    concentration_mg_l: PositiveFloat | None
    exclusion_reason: str | None


class DestructiveNcaTimepoint(Record):
    """Nominal time group with its trapezoid weight and effective sample size."""

    nominal_time_h: _Nonnegative
    trapezoid_weight_h: PositiveFloat
    n_quantified: int = Field(ge=0)
    mean_mg_l: PositiveFloat | None
    sample_variance_mg2_l2: _Nonnegative | None
    observations: list[DestructiveNcaObservation]


class DestructiveNcaResult(Record):
    """Estimated cohort AUC and dependence on the declared analysis window."""

    schema_version: Literal["0.1.0"] = "0.1.0"
    research_use_only: Literal[True] = True
    evidence_grade: Literal["estimated"] = "estimated"
    auc_method: Literal["linear_trapezoid_bailer"] = "linear_trapezoid_bailer"
    study_id: Identifier
    analysis_config: DestructiveNcaConfig
    route: Route
    analyte_form: AnalyteForm | None
    window_start_h: _Nonnegative
    window_end_h: PositiveFloat
    timepoints: list[DestructiveNcaTimepoint]
    subjects_without_sample: list[Identifier]
    auc_mg_h_l: PositiveFloat | None
    standard_error_mg_h_l: _Nonnegative | None
    degrees_of_freedom: PositiveFloat | None
    warnings: list[str]
    limitations: list[str] = Field(min_length=1)


def load_destructive_nca_config(path: str | Path) -> DestructiveNcaConfig:
    """Validate a YAML destructive-sampling analysis configuration."""
    selected = Path(path)
    try:
        return DestructiveNcaConfig.model_validate(yaml.safe_load(selected.read_text(encoding="utf-8")))
    except (OSError, UnicodeError, yaml.YAMLError, ValidationError) as exc:
        raise IngestError(f"{selected} is not a valid destructive NCA config: {exc}") from exc


def run_destructive_nca(
    study: PharmacologyStudy, config: str | Path | DestructiveNcaConfig,
) -> DestructiveNcaResult:
    """Estimate the AUC of a single-dose cohort mean curve over its nominal window."""
    selected = config if isinstance(config, DestructiveNcaConfig) else load_destructive_nca_config(config)
    report = study.check()
    if not report.ok:
        raise ValidationFailed(report)
    cohort = {subject.subject_id for subject in study.subjects if subject.group_id == selected.group_id}
    if not cohort:
        raise AnalysisError(f"No subjects in cohort {selected.group_id!r}.")
    analyte = next((item for item in study.analytes if item.analyte_id == selected.analyte_id), None)
    if analyte is None or analyte.matrix != selected.matrix or analyte.compound_id is None:
        raise AnalysisError("Select an existing analyte linked to a dosed compound in the requested matrix.")
    compound = next(item for item in study.compounds if item.compound_id == analyte.compound_id)
    route = _check_doses(study, cohort, compound)
    grouped, subjects_without_sample, form = _collect_samples(study, selected, cohort, compound)
    warnings: list[str] = []
    if subjects_without_sample:
        warnings.append(f"{len(subjects_without_sample)} cohort subjects have no sample for the selected matrix.")
    try:
        points = _summarize_timepoints(selected.nominal_times_h, grouped)
        estimate = _integrate(points, warnings)
    except (OverflowError, ValueError) as exc:
        raise AnalysisError(f"Destructive NCA arithmetic failed: {exc}") from exc
    return DestructiveNcaResult(
        study_id=study.metadata.study_id, analysis_config=selected, route=route, analyte_form=form,
        window_start_h=selected.nominal_times_h[0], window_end_h=selected.nominal_times_h[-1],
        timepoints=points, subjects_without_sample=subjects_without_sample, auc_mg_h_l=estimate.auc,
        standard_error_mg_h_l=estimate.se, degrees_of_freedom=estimate.df,
        warnings=warnings, limitations=list(_LIMITATIONS),
    )


def _check_doses(study: PharmacologyStudy, cohort: set[str], compound: Compound) -> Route:
    doses: dict[str, list[DoseEvent]] = defaultdict(list)
    for dose in study.dose_events:
        if dose.subject_id in cohort:
            doses[dose.subject_id].append(dose)
    if any(len(doses[subject]) != 1 for subject in cohort):
        raise AnalysisError("Destructive NCA requires exactly one dose event per cohort subject.")
    events = [doses[subject][0] for subject in sorted(cohort)]
    first = events[0]
    if first.route is Route.OTHER or any(
        dose.compound_id != compound.compound_id or dose.route != first.route or dose.formulation != first.formulation
        for dose in events
    ):
        raise AnalysisError("All cohort doses must use the same route, formulation and analyte-linked compound.")
    if first.route is Route.IV_INFUSION:
        durations = [convert(dose.infusion_duration or 0, dose.infusion_duration_unit or "h", "h") for dose in events]
        if any(not isclose(value, durations[0], rel_tol=1e-6) for value in durations):
            raise AnalysisError("All cohort infusion durations must agree.")
    normalized = first.body_weight_normalized_value is not None
    if any((dose.body_weight_normalized_value is not None) != normalized for dose in events):
        raise AnalysisError("The cohort must use one dose basis: all absolute or all body-weight-normalized.")
    dose_values = [_dose_on_basis(dose, first, compound, normalized=normalized) for dose in events]
    if not all(isfinite(value) and value > 0 for value in dose_values):
        raise AnalysisError("Cohort dose conversion must yield finite positive amounts.")
    if not isclose(min(dose_values), max(dose_values), rel_tol=1e-6):
        raise AnalysisError("The cohort has unequal doses on the selected dose basis.")
    return first.route


def _dose_on_basis(dose: DoseEvent, first: DoseEvent, compound: Compound, *, normalized: bool) -> float:
    try:
        if normalized:
            assert dose.body_weight_normalized_value is not None
            assert dose.body_weight_normalized_unit is not None and first.body_weight_normalized_unit is not None
            return compound.convert_quantity(
                dose.body_weight_normalized_value, dose.body_weight_normalized_unit, first.body_weight_normalized_unit,
            )
        return compound.convert_quantity(dose.dose_value, dose.dose_unit, first.dose_unit)
    except UnitError as exc:
        raise AnalysisError(f"Cohort dose {dose.dose_event_id} is incompatible with its dose basis: {exc}") from exc


def _collect_samples(
    study: PharmacologyStudy, config: DestructiveNcaConfig, cohort: set[str], compound: Compound,
) -> tuple[dict[float, list[DestructiveNcaObservation]], list[str], AnalyteForm | None]:
    grouped: dict[float, list[DestructiveNcaObservation]] = {time: [] for time in config.nominal_times_h}
    samples: dict[str, Biosample] = {}
    for sample in study.biosamples:
        if sample.subject_id in cohort and sample.matrix == config.matrix:
            if sample.subject_id in samples:
                raise AnalysisError(
                    f"Destructive NCA accepts one concentration observation per subject in the selected matrix. "
                    f"Subject {sample.subject_id} has multiple biosamples."
                )
            samples[sample.subject_id] = sample
    sample_ids = {sample.sample_id for sample in samples.values()}
    observations: dict[str, Observation] = {}
    forms: set[AnalyteForm] = set()
    for obs in study.observations:
        if (obs.sample_id in sample_ids and obs.analyte_id == config.analyte_id
                and obs.observation_type is ObservationType.CONCENTRATION):
            if obs.sample_id in observations:
                raise AnalysisError(
                    "Destructive NCA accepts one concentration observation per subject in the selected matrix. "
                    f"Sample {obs.sample_id} has multiple observations. Resolve technical repeats before NCA."
                )
            observations[obs.sample_id] = obs
            forms.add(obs.analyte_form)
    if len(forms) > 1:
        raise AnalysisError("Destructive NCA requires the same analyte form across the selected cohort.")

    for sample in sorted(samples.values(), key=lambda item: item.subject_id):
        actual = convert(sample.time_since_dose, sample.time_since_dose_unit, "h")
        if sample.is_predose or not isfinite(actual) or actual < 0:
            raise AnalysisError(f"Sample {sample.sample_id} must have a finite nonnegative post-dose time.")
        nominal = next(
            (time for time in grouped if time - config.time_tolerance_h <= actual <= time + config.time_tolerance_h),
            None,
        )
        if nominal is None:
            raise AnalysisError(f"Sample {sample.sample_id} at {actual:g} h is outside the nominal schedule.")
        row = _observation_row(sample, observations.get(sample.sample_id), actual, compound)
        grouped[nominal].append(row)
    return grouped, sorted(cohort - samples.keys()), next(iter(forms), None)


def _observation_row(
    sample: Biosample, obs: Observation | None, actual_h: float, compound: Compound,
) -> DestructiveNcaObservation:
    concentration = None
    if obs is None:
        reason = "No concentration observation for this sample and analyte."
    elif obs.status is not ObservationStatus.QUANTIFIED:
        reason = obs.status.value
        if obs.exclusion_reason:
            reason += f": {obs.exclusion_reason}"
    elif obs.exclusion_reason:
        reason = obs.exclusion_reason
    else:
        assert obs.numeric_value is not None and obs.unit is not None
        concentration = _concentration_to_mg_l(obs.observation_id, obs.numeric_value, obs.unit, compound)
        if not isfinite(concentration) or concentration <= 0:
            raise AnalysisError(f"Observation {obs.observation_id} did not convert to a finite positive concentration.")
        reason = None
    return DestructiveNcaObservation(
        subject_id=sample.subject_id, sample_id=sample.sample_id, dose_event_id=sample.dose_event_id,
        observation_id=None if obs is None else obs.observation_id, actual_time_h=actual_h,
        status=ObservationStatus.MISSING if obs is None else obs.status,
        concentration_mg_l=concentration, exclusion_reason=reason,
    )


def _summarize_timepoints(
    times: list[float], grouped: dict[float, list[DestructiveNcaObservation]],
) -> list[DestructiveNcaTimepoint]:
    half_intervals = [(later - earlier) / 2 for earlier, later in pairwise(times)]
    weights = [left + right for left, right in zip([0.0, *half_intervals], [*half_intervals, 0.0], strict=True)]
    points = []
    for time, weight in zip(times, weights, strict=True):
        rows = grouped[time]
        values = [row.concentration_mg_l for row in rows if row.concentration_mg_l is not None]
        points.append(DestructiveNcaTimepoint(
            nominal_time_h=time, trapezoid_weight_h=weight, observations=rows, n_quantified=len(values),
            mean_mg_l=fmean(values) if values else None,
            sample_variance_mg2_l2=variance(values) if len(values) >= 2 else None,
        ))
    return points


@dataclass(frozen=True)
class _WindowEstimate:
    auc: float | None = None
    se: float | None = None
    df: float | None = None


def _integrate(points: list[DestructiveNcaTimepoint], warnings: list[str]) -> _WindowEstimate:
    empty = [f"{point.nominal_time_h:g}" for point in points if point.mean_mg_l is None]
    if empty:
        warnings.append(f"AUC withheld: no quantified subjects at nominal times {', '.join(empty)} h.")
        return _WindowEstimate()
    auc = fsum(point.trapezoid_weight_h * point.mean_mg_l for point in points if point.mean_mg_l is not None)
    if not isfinite(auc) or auc <= 0:
        raise ValueError("The finite-window AUC is outside the positive floating-point range.")
    insufficient = [f"{point.nominal_time_h:g}" for point in points if point.sample_variance_mg2_l2 is None]
    if insufficient:
        warnings.append(
            "Standard error requires at least two quantified subjects per time. "
            f"Insufficient data at {', '.join(insufficient)} h."
        )
        return _WindowEstimate(auc=auc)
    components = [
        point.trapezoid_weight_h * sqrt(point.sample_variance_mg2_l2 / point.n_quantified)
        for point in points
        if point.sample_variance_mg2_l2 is not None
    ]
    se = hypot(*components)
    if not isfinite(se):
        raise ValueError("The standard error is outside the floating-point range.")
    if se == 0:
        warnings.append("Degrees of freedom are undefined when all cohort variance contributions are zero.")
        return _WindowEstimate(auc=auc, se=se)
    # Normalized variance terms avoid squaring the total variance.
    inverse_df = fsum(
        (component / se) ** 4 / (point.n_quantified - 1)
        for component, point in zip(components, points, strict=True)
    )
    return _WindowEstimate(auc=auc, se=se, df=1 / inverse_df)
