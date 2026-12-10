"""Exact marginal ML for single-dose one-compartment PK with one subject random intercept on log concentration."""

from __future__ import annotations

import math
from collections import Counter
from typing import Literal

import numpy as np
from pydantic import Field
from scipy.optimize import minimize

from pharmacoweave.core.entities import (
    AssayQuantitation,
    FiniteFloat,
    Identifier,
    ObservationStatus,
    ObservationType,
    QcStatus,
    Record,
    Route,
)
from pharmacoweave.core.evidence import SourceFile
from pharmacoweave.core.profiles import single_dose_profiles
from pharmacoweave.core.study import PharmacologyStudy
from pharmacoweave.errors import AnalysisError, ValidationFailed


class PopulationDesign(Record):
    study_id: Identifier
    compound_id: Identifier
    assay_id: Identifier
    analyte_form: Literal["parent", "total"]
    route: Literal["iv_bolus", "oral"]
    group_id: str | None = None
    exclude_qc_flags: list[str] = Field(default_factory=list)


class PopulationPoint(Record):
    subject_id: Identifier
    observation_id: Identifier
    dose_event_id: Identifier
    dose_mg: FiniteFloat
    time_h: FiniteFloat
    observed_mg_l: FiniteFloat
    typical_mg_l: FiniteFloat | None = None
    conditional_mg_l: FiniteFloat | None = None


class PopulationFit(Record):
    schema_name: Literal["pharmacoweave-one-compartment-mixed-pk"] = "pharmacoweave-one-compartment-mixed-pk"
    schema_version: Literal["1"] = "1"
    design: PopulationDesign
    sources: list[SourceFile]
    n_subjects: int
    excluded_subjects: dict[str, str]
    excluded_observations: dict[str, str]
    points: list[PopulationPoint]
    status: Literal["estimated", "warning", "not_estimable"]
    diagnostics: list[str]
    volume_semantic: Literal["V", "V/F"]
    clearance_semantic: Literal["CL", "CL/F"]
    kel_per_h: FiniteFloat | None = None
    ka_per_h: FiniteFloat | None = None
    volume_l: FiniteFloat | None = None
    clearance_l_h: FiniteFloat | None = None
    between_log_sd: FiniteFloat | None = None
    residual_log_sd: FiniteFloat | None = None
    log_likelihood: FiniteFloat | None = None
    subject_log_offsets: dict[str, FiniteFloat] = Field(default_factory=dict)
    evidence_grade: Literal["estimated"] = "estimated"


def _collect(study: PharmacologyStudy, design: PopulationDesign):
    check = study.check()
    if not check.ok:
        raise ValidationFailed(check)
    if design.study_id != study.metadata.study_id:
        raise AnalysisError("Population design names a different study.")
    assay = next((a for a in study.assays if a.assay_id == design.assay_id), None)
    if assay is None or assay.quantitation != AssayQuantitation.CONCENTRATION or assay.qc_status == QcStatus.REJECTED:
        raise AnalysisError("A registered, non-rejected concentration assay is required.")
    analyte = next(a for a in study.analytes if a.analyte_id == assay.analyte_id)
    if (
        analyte.compound_id != design.compound_id
        or analyte.analyte_role != "parent"
        or assay.matrix not in {"plasma", "serum", "whole_blood", "blood"}
    ):
        raise AnalysisError("Select a parent-drug assay for the specified compound in a blood matrix.")
    roster = {s.subject_id for s in study.subjects if design.group_id is None or design.group_id == s.group_id}
    if not roster:
        raise AnalysisError("No registered subjects match the selected population design.")
    doses = [d for d in study.dose_events if d.subject_id in roster and d.compound_id == design.compound_id]
    selected = {d.subject_id for d in doses}
    if any(s.species != study.metadata.species for s in study.subjects if s.subject_id in selected):
        raise AnalysisError("All selected subjects must belong to the registered study species.")
    if any(d.route.value != design.route for d in doses) or len({d.formulation for d in doses}) > 1:
        raise AnalysisError("A population fit requires one route and formulation.")
    counts = Counter(d.subject_id for d in study.dose_events if d.subject_id in selected)
    if any(n != 1 for n in counts.values()):
        raise AnalysisError("A population profile requires a single administered dose.")
    samples = {s.sample_id: s for s in study.biosamples if s.subject_id in selected}
    excluded = {}
    observations = []
    for obs in study.observations:
        sample = samples.get(obs.sample_id)
        if sample is None or obs.assay_id != assay.assay_id or obs.observation_type != ObservationType.CONCENTRATION:
            continue
        reason = None
        if sample.is_predose:
            reason = "predose"
        elif obs.analyte_form.value != design.analyte_form:
            reason = "different_analyte_form"
        elif obs.status != ObservationStatus.QUANTIFIED or obs.exclusion_reason:
            reason = obs.status.value if obs.status != ObservationStatus.QUANTIFIED else obs.exclusion_reason
        elif set(obs.qc_flags).intersection(design.exclude_qc_flags):
            reason = "excluded_qc_flag"
        elif design.route == "oral" and sample.time_since_dose == 0:
            reason = "oral_time_zero"
        if reason:
            excluded[obs.observation_id] = reason
        else:
            observations.append(obs)
    profiles = single_dose_profiles(
        study.model_copy(update={"dose_events": doses, "observations": observations}),
        allowed_routes=[Route(design.route)],
    )
    points = []
    excluded_subjects = {
        sid: "no_target_dose" if sid not in selected else "no_eligible_readings" for sid in sorted(roster)
    }
    for profile in profiles:
        if len(profile.points) < (3 if design.route == "oral" else 2):
            excluded_subjects[profile.subject_id] = "insufficient_within_subject_timepoints"
            excluded.update({p.observation_id: "insufficient_within_subject_timepoints" for p in profile.points})
            continue
        del excluded_subjects[profile.subject_id]
        for p in profile.points:
            points.append(
                PopulationPoint(
                    subject_id=profile.subject_id,
                    observation_id=p.observation_id,
                    dose_event_id=profile.dose_event_id,
                    dose_mg=profile.dose_mg,
                    time_h=p.time_h,
                    observed_mg_l=p.concentration_mg_l,
                )
            )
    return points, excluded, excluded_subjects


def fit_population_pk(study: PharmacologyStudy, design: PopulationDesign) -> PopulationFit:
    """Shared elimination, and first-order absorption for oral data. Random log-volume varies by subject."""
    points, excluded, omitted = _collect(study, design)
    subjects, group = np.unique([p.subject_id for p in points], return_inverse=True)
    oral = design.route == "oral"
    metadata = dict(
        design=design,
        sources=list(study.source_files),
        n_subjects=len(subjects),
        excluded_subjects=omitted,
        excluded_observations=excluded,
        volume_semantic="V/F" if oral else "V",
        clearance_semantic="CL/F" if oral else "CL",
    )

    def failed(reason: str) -> PopulationFit:
        return PopulationFit(**metadata, points=points, status="not_estimable", diagnostics=[reason])

    if len(subjects) < 3:
        return failed("fewer_than_three_eligible_serial_profiles")
    t = np.array([p.time_h for p in points])
    x = np.array([math.log(p.observed_mg_l) - math.log(p.dose_mg) for p in points])
    n = np.bincount(group)
    positive_times = t[t > 0]
    if len(np.unique(t)) < (4 if oral else 2) or not len(positive_times):
        return failed("insufficient_distinct_timepoints")
    min_rate, max_rate = math.log(1e-5 / max(t)), math.log(100 / min(positive_times))
    rate_bounds = [(min_rate, max_rate)] * (2 if oral else 1)
    bounds = [*rate_bounds, (0, 20)]

    def shape(parameters):
        kel = math.exp(parameters[0])
        if not oral:
            return -kel * t
        gap = math.exp(parameters[1])
        return -kel * t + math.log1p(kel / gap) + np.log(-np.expm1(-gap * t))

    def profile(parameters):
        # Covariance block = sigma²(I + r 11'). Profile out fixed intercept and residual variance.
        ratio = math.expm1(parameters[-1])
        y = x - shape(parameters)
        means = np.bincount(group, weights=y) / n
        weights = n / (1 + n * ratio)
        intercept = np.average(means, weights=weights)
        within = y - means[group]
        var = (within @ within + weights @ (means - intercept) ** 2) / len(x)
        nll = (len(x) * (1 + math.log(2 * math.pi) + math.log(max(var, 1e-30))) + np.log1p(n * ratio).sum()) / 2
        return nll, var, intercept, means

    starts = [0.5, 2.0, 10.0] if oral else [1.0]
    fits = []
    for factor in starts:
        initial = [math.log(1 / np.median(positive_times))]
        if oral:
            initial.append(math.log(factor / np.median(positive_times)))
        fits.append(
            minimize(
                lambda p: profile(p)[0],
                [*initial, 1.0],
                method="L-BFGS-B",
                bounds=bounds,
                options={"ftol": 1e-13, "gtol": 1e-8, "maxiter": 1000},
            )
        )
    valid = [fit for fit in fits if fit.success and math.isfinite(fit.fun)]
    if not valid:
        return failed("marginal_likelihood_optimization_failed")
    fit = min(valid, key=lambda f: f.fun)
    p = fit.x
    nll, var, intercept, means = profile(p)
    kel = math.exp(p[0])
    ka = kel + math.exp(p[1]) if oral else None
    if (
        any(min(v - lo, hi - v) < 1e-4 for v, (lo, hi) in zip(p[:-1], rate_bounds, strict=True))
        or p[-1] > 19.999
        or var < 1e-16
    ):
        return failed("rates_or_variance_unresolved_at_numerical_boundary")
    if ka is not None:
        tmax = math.log(ka / kel) / (ka - kel)
        if ka / kel < 1.001 or not (min(t) < tmax < max(t)):
            return failed("absorption_and_elimination_not_separately_resolved")
    ratio = math.expm1(p[-1])
    offsets = n * ratio / (1 + n * ratio) * (means - intercept)
    typical = intercept + shape(p)
    fitted = [
        point.model_copy(
            update={
                "typical_mg_l": math.exp(typical[i]) * point.dose_mg,
                "conditional_mg_l": math.exp(typical[i] + offsets[group[i]]) * point.dose_mg,
            }
        )
        for i, point in enumerate(points)
    ]
    notes = []
    if p[-1] < 1e-7:
        notes.append("between_subject_variance_at_zero")
    if any(v in {"BLQ", "above_ULOQ"} for v in excluded.values()):
        notes.append("quantified_only_likelihood_with_censored_readings_excluded")
    volume = math.exp(-intercept)
    return PopulationFit(
        **metadata,
        points=fitted,
        status="warning" if notes else "estimated",
        diagnostics=notes,
        kel_per_h=kel,
        ka_per_h=ka,
        volume_l=volume,
        clearance_l_h=kel * volume,
        between_log_sd=math.sqrt(var * ratio),
        residual_log_sd=math.sqrt(var),
        log_likelihood=-nll,
        subject_log_offsets=dict(zip(subjects.tolist(), offsets, strict=True)),
    )
