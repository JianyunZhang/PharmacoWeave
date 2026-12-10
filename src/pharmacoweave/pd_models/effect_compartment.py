"""Effect-compartment simulation and link-model fitting driven by 1-compartment IV bolus PK.

    dCe/dt = ke0 * (C - Ce)
    C(t) = (Dose / V) * exp(-(CL / V) * t)
    E(t) = E0 + Emax * Ce(t)^hill / (EC50^hill + Ce(t)^hill)

``simulate_effect_compartment`` evaluates caller-supplied parameters and refuses
estimation requests. ``fit_effect_compartment`` estimates ke0, Emax, and EC50
with fixed baseline E0, fixed Hill, and declared IV bolus PK, withholding
estimates whenever hysteresis or curvature identifiability checks fail.
"""

from __future__ import annotations

import math
from collections.abc import Sequence
from typing import TYPE_CHECKING, Annotated, Literal

from pydantic import Field, model_validator

from pharmacoweave.core.entities import (
    FiniteFloat,
    Identifier,
    ObservationStatus,
    PositiveFloat,
    Record,
)
from pharmacoweave.core.evidence import RESEARCH_USE_LIMITATION
from pharmacoweave.core.modeling import (
    DiagnosticRecord,
    DiagnosticStatus,
    Metric,
    ModelFit,
    ParameterSemantic,
)
from pharmacoweave.core.numerics import (
    invert_symmetric,
    normalized_curvature_ratio,
    solve_linear_system,
    student_t_two_sided_quantile,
)
from pharmacoweave.core.study import PharmacologyStudy
from pharmacoweave.core.units import (
    AMOUNT,
    CLEARANCE,
    CONC_AMOUNT,
    CONC_MASS,
    DRUG_MASS,
    TIME,
    VOLUME,
    convert,
    convert_with_molecular_weight,
    parse_unit,
)
from pharmacoweave.errors import AnalysisError, UnitError
from pharmacoweave.pd_models.emax import EffectParameter
from pharmacoweave.pd_models.records import EffectDirection, EffectObservation, EffectTimeScale
from pharmacoweave.pd_models.specs import EFFECT_COMPARTMENT_LINK
from pharmacoweave.pk_models.analytical import iv_bolus_concentration
from pharmacoweave.version import __version__

if TYPE_CHECKING:
    from pharmacoweave.pk_models.fit_iv import IvBolusFit

_Nonnegative = Annotated[FiniteFloat, Field(ge=0)]
_METHOD_EFFECT_LINK = "effect_compartment_nls_v1"
_CI_LEVEL = 0.95
_MIN_POS_POINTS = 5
_MIN_DISTINCT_POS_TIMES = 4
_MIN_CURVATURE_RATIO = 1e-6

_FIT_LIMITATIONS = (
    RESEARCH_USE_LIMITATION,
    "Plasma concentration uses the declared single-dose one-compartment IV bolus parameters (Dose, CL, V).",
    "Baseline E0 and Hill coefficient stay fixed; ke0, Emax, and EC50 are estimated jointly.",
    "Predicted plasma and effect-site concentrations carry predicted grade and are not observed measurements.",
    "BLQ and censored effects were omitted and were not replaced with zero.",
    "Standard errors and 95% confidence intervals use the local Gauss-Newton log-scale approximation.",
)


class EffectCompartmentPoint(Record):
    """Plasma and effect-site concentrations at one time. Both are predicted."""

    time_h: float
    plasma_concentration_mg_l: float
    effect_site_concentration_mg_l: float


class EffectCompartmentSimulation(Record):
    """A predicted effect-compartment curve for one IV bolus."""

    context_of_use: str = Field(min_length=1)
    evidence_grade: Literal["predicted"] = "predicted"
    dose_mg: float
    volume_l: float
    clearance_l_h: float
    ke0_per_h: float
    curve: list[EffectCompartmentPoint]
    limitations: list[str]
    constitutes_dosing_recommendation: Literal[False] = False
    schema_version: Literal["0.1.0"] = "0.1.0"


class EffectCompartmentInputObservation(Record):
    """One time-stamped effect observation linked to an IV bolus PK driver."""

    effect_id: Identifier
    time: _Nonnegative
    time_unit: str = Field(min_length=1)
    effect: FiniteFloat | None = None
    effect_unit: str = Field(min_length=1)
    status: ObservationStatus = ObservationStatus.QUANTIFIED
    exclusion_reason: str | None = None

    @model_validator(mode="after")
    def check_units_and_status(self) -> EffectCompartmentInputObservation:
        if parse_unit(self.time_unit).dimensions != TIME:
            raise ValueError("EffectCompartmentInputObservation time_unit must be a time unit.")
        parse_unit(self.effect_unit)
        if self.status is ObservationStatus.QUANTIFIED and self.effect is None:
            raise ValueError("A quantified effect observation requires a numeric effect value.")
        if self.status is not ObservationStatus.QUANTIFIED and self.effect is not None:
            raise ValueError("BLQ, above_ULOQ, missing, and invalid observations cannot store numeric effect.")
        return self


class EffectCompartmentFitRequest(Record):
    """Input contract for fitting ke0, Emax, and EC50 on a 1-compartment IV bolus curve."""

    fit_id: Identifier = "effect-compartment-fit"
    context_of_use: str = Field(min_length=1)
    dose: PositiveFloat
    dose_unit: str = Field(min_length=1)
    clearance: PositiveFloat
    clearance_unit: str = Field(min_length=1)
    volume: PositiveFloat
    volume_unit: str = Field(min_length=1)
    e0: FiniteFloat
    e0_unit: str = Field(min_length=1)
    hill: PositiveFloat = 1.0
    direction: EffectDirection = EffectDirection.UNSPECIFIED
    concentration_unit: str = "mg/L"
    molecular_weight: PositiveFloat | None = None
    molecular_weight_unit: str | None = None
    observations: list[EffectCompartmentInputObservation] = Field(min_length=1)

    @model_validator(mode="after")
    def check_units(self) -> EffectCompartmentFitRequest:
        if not self.context_of_use.strip():
            raise ValueError("context_of_use must be nonblank.")
        if parse_unit(self.dose_unit).dimensions not in {DRUG_MASS, AMOUNT}:
            raise ValueError("dose_unit must have drug mass or drug amount dimensions.")
        if parse_unit(self.clearance_unit).dimensions != CLEARANCE:
            raise ValueError("clearance_unit must have clearance dimensions.")
        if parse_unit(self.volume_unit).dimensions != VOLUME:
            raise ValueError("volume_unit must have volume dimensions.")
        parse_unit(self.e0_unit)
        if parse_unit(self.concentration_unit).dimensions not in {CONC_MASS, CONC_AMOUNT}:
            raise ValueError("concentration_unit must have concentration dimensions.")
        if (self.molecular_weight is None) != (self.molecular_weight_unit is None):
            raise ValueError("molecular_weight and molecular_weight_unit must be supplied together.")
        return self


class EffectCompartmentFittedPoint(Record):
    """Observed effect alongside predicted plasma and effect-site concentrations."""

    effect_id: Identifier
    time_h: float
    observed_effect: float
    effect_unit: str
    predicted_plasma_conc: float
    predicted_effect_site_conc: float
    concentration_unit: str
    predicted_effect: float
    residual: float
    evidence_grade: Literal["predicted"] = "predicted"


class EffectCompartmentOmittedObservation(Record):
    """One observation excluded from the effect-compartment nonlinear fit."""

    effect_id: Identifier
    time_h: float | None = None
    reason: str


class EffectCompartmentFitReport(Record):
    """Serialized output contract for an effect-compartment estimation run."""

    schema_name: Literal["pharmacoweave-effect-compartment-fit"] = "pharmacoweave-effect-compartment-fit"
    schema_version: Literal["0.1.0"] = "0.1.0"
    context_of_use: str
    fit: ModelFit
    diagnostic: DiagnosticRecord
    estimates: list[EffectParameter] = Field(default_factory=list)
    points: list[EffectCompartmentFittedPoint] = Field(default_factory=list)
    omitted: list[EffectCompartmentOmittedObservation] = Field(default_factory=list)
    dose_mg: float
    clearance_l_h: float
    volume_l: float
    kel_per_h: float
    e0: float
    e0_unit: str
    hill: float
    observed_peak_time_h: float | None = None
    predicted_ce_peak_time_h: float | None = None
    hysteresis_detected: bool = False
    reason: str = ""
    constitutes_dosing_recommendation: Literal[False] = False
    limitations: list[str]


def simulate_effect_compartment(
    *,
    dose_mg: float,
    volume_l: float,
    clearance_l_h: float,
    ke0_per_h: float,
    times_h: list[float],
    context_of_use: str,
    estimate_parameters: bool = False,
) -> EffectCompartmentSimulation:
    """Evaluate the effect-compartment closed form. Estimation requests are rejected."""

    if estimate_parameters:
        raise AnalysisError("Effect-compartment parameters are inputs. This function does not estimate them.")
    if not math.isfinite(dose_mg) or dose_mg <= 0:
        raise AnalysisError("Dose must be positive.")
    if not math.isfinite(volume_l) or volume_l <= 0 or not math.isfinite(clearance_l_h) or clearance_l_h <= 0:
        raise AnalysisError("Volume and clearance must be positive.")
    if not math.isfinite(ke0_per_h) or ke0_per_h <= 0:
        raise AnalysisError("ke0 must be positive.")
    if len(times_h) < 1 or any(not math.isfinite(time) or time < 0 for time in times_h):
        raise AnalysisError("Effect-compartment times must be finite and zero or positive.")
    if any(later <= earlier for earlier, later in zip(times_h, times_h[1:], strict=False)):
        raise AnalysisError("Effect-compartment times must strictly increase.")
    kel = clearance_l_h / volume_l
    dose_over_volume = dose_mg / volume_l
    curve = [
        EffectCompartmentPoint(
            time_h=time,
            plasma_concentration_mg_l=iv_bolus_concentration(
                dose=dose_mg,
                dose_unit="mg",
                volume=volume_l,
                volume_unit="L",
                clearance=clearance_l_h,
                clearance_unit="L/h",
                time=time,
                time_unit="h",
                concentration_unit="mg/L",
            ),
            effect_site_concentration_mg_l=_effect_site(dose_over_volume, kel, ke0_per_h, time),
        )
        for time in times_h
    ]
    return EffectCompartmentSimulation(
        context_of_use=context_of_use,
        dose_mg=dose_mg,
        volume_l=volume_l,
        clearance_l_h=clearance_l_h,
        ke0_per_h=ke0_per_h,
        curve=curve,
        limitations=[
            "Plasma concentration is the accepted one-compartment IV bolus closed form.",
            "Effect-site concentration solves dCe/dt = ke0*(C-Ce) in closed form.",
            "ke0 equal to kel uses Ce(t) = (Dose/V)*kel*t*exp(-kel*t).",
            "The evidence grade is predicted. Effect-site concentration is not an observed concentration.",
            "Parameters were supplied by the caller and were not estimated.",
            "The curve is not a dosing recommendation.",
        ],
    )


def fit_effect_compartment_from_request(request: EffectCompartmentFitRequest) -> EffectCompartmentFitReport:
    """Fit ke0, Emax, and EC50 from a validated ``EffectCompartmentFitRequest``."""

    return fit_effect_compartment(
        request.observations,
        dose=request.dose,
        dose_unit=request.dose_unit,
        clearance=request.clearance,
        clearance_unit=request.clearance_unit,
        volume=request.volume,
        volume_unit=request.volume_unit,
        e0=request.e0,
        e0_unit=request.e0_unit,
        hill=request.hill,
        direction=request.direction,
        fit_id=request.fit_id,
        context_of_use=request.context_of_use,
        concentration_unit=request.concentration_unit,
        molecular_weight=request.molecular_weight,
        molecular_weight_unit=request.molecular_weight_unit,
    )


def fit_effect_compartment(
    observations: Sequence[EffectCompartmentInputObservation | EffectObservation],
    *,
    dose: float,
    dose_unit: str,
    clearance: float,
    clearance_unit: str,
    volume: float,
    volume_unit: str,
    e0: float,
    e0_unit: str,
    hill: float = 1.0,
    direction: EffectDirection = EffectDirection.UNSPECIFIED,
    fit_id: str = "effect-compartment-fit",
    context_of_use: str = "Research-use effect-compartment link parameter estimation.",
    concentration_unit: str = "mg/L",
    molecular_weight: float | None = None,
    molecular_weight_unit: str | None = None,
) -> EffectCompartmentFitReport:
    """Estimate ke0, Emax, and EC50 with fixed E0, Hill, and 1-compartment IV bolus PK."""

    if not context_of_use.strip():
        raise AnalysisError("context_of_use must be nonblank.")
    if not math.isfinite(e0) or not math.isfinite(hill) or hill <= 0:
        raise AnalysisError("Baseline e0 must be finite and hill must be positive.")
    parse_unit(e0_unit)
    if (molecular_weight is None) != (molecular_weight_unit is None):
        raise AnalysisError("molecular_weight and molecular_weight_unit must be supplied together.")
    if parse_unit(concentration_unit).dimensions not in {CONC_MASS, CONC_AMOUNT}:
        raise AnalysisError("concentration_unit must have concentration dimensions.")

    try:
        dose_mg = convert_with_molecular_weight(
            dose, dose_unit, "mg", molecular_weight=molecular_weight, molecular_weight_unit=molecular_weight_unit
        )
        clearance_l_h = convert(clearance, clearance_unit, "L/h")
        volume_l = convert(volume, volume_unit, "L")
        # Ensure output concentration unit can actually be converted given molecular weight.
        convert_with_molecular_weight(
            1.0,
            "mg/L",
            concentration_unit,
            molecular_weight=molecular_weight,
            molecular_weight_unit=molecular_weight_unit,
        )
    except (UnitError, ValueError) as exc:
        raise AnalysisError(str(exc)) from exc

    if dose_mg <= 0 or clearance_l_h <= 0 or volume_l <= 0:
        raise AnalysisError("Dose, clearance, and volume must be positive.")
    kel = clearance_l_h / volume_l
    c0 = dose_mg / volume_l

    pos_rows: list[tuple[str, float, float]] = []
    omitted: list[EffectCompartmentOmittedObservation] = []
    seen_ids: set[str] = set()
    inferred_dirs: list[EffectDirection] = []
    endpoint_contexts = set()

    for item in observations:
        eff_id = item.effect_id
        if eff_id in seen_ids:
            raise AnalysisError(f"Duplicate effect_id {eff_id!r} in effect-compartment observations.")
        seen_ids.add(eff_id)
        if isinstance(item, EffectObservation):
            time_raw = item.time_since_exposure
            time_unit = item.time_since_exposure_unit
            time_h = None if time_raw is None or time_unit is None else convert(time_raw, time_unit, "h")
            if item.status is not ObservationStatus.QUANTIFIED or item.numeric_value is None or item.unit is None:
                omitted.append(
                    EffectCompartmentOmittedObservation(
                        effect_id=eff_id,
                        time_h=time_h,
                        reason=f"status is {item.status.value}; censored observation was not replaced with zero.",
                    )
                )
                continue
            if item.exclusion_reason:
                omitted.append(EffectCompartmentOmittedObservation(
                    effect_id=eff_id, time_h=time_h, reason=item.exclusion_reason,
                ))
                continue
            if item.time_scale is not EffectTimeScale.DIRECT:
                omitted.append(
                    EffectCompartmentOmittedObservation(
                        effect_id=eff_id,
                        time_h=time_h,
                        reason=f"time_scale is {item.time_scale.value}; time-point link model requires direct timing.",
                    )
                )
                continue
            if time_h is None or not math.isfinite(time_h) or time_h < 0.0:
                raise AnalysisError(f"Observation {eff_id} has invalid time_since_exposure.")
            if time_h == 0.0:
                omitted.append(
                    EffectCompartmentOmittedObservation(
                        effect_id=eff_id,
                        time_h=0.0,
                        reason="t = 0 has Ce(0) = 0 and carries zero degrees of freedom for ke0 or EC50.",
                    )
                )
                continue
            val = convert(item.numeric_value, item.unit, e0_unit)
            endpoint_contexts.add(item.endpoint_identity)
            if item.direction is not EffectDirection.UNSPECIFIED:
                inferred_dirs.append(item.direction)
            pos_rows.append((eff_id, time_h, val))
        else:
            time_h = convert(item.time, item.time_unit, "h")
            if item.status is not ObservationStatus.QUANTIFIED or item.effect is None:
                reason = f"status is {item.status.value}; censored observation was not replaced with zero."
                if item.exclusion_reason:
                    reason = f"{reason} ({item.exclusion_reason})"
                omitted.append(EffectCompartmentOmittedObservation(effect_id=eff_id, time_h=time_h, reason=reason))
                continue
            if item.exclusion_reason:
                omitted.append(
                    EffectCompartmentOmittedObservation(
                        effect_id=eff_id, time_h=time_h, reason=item.exclusion_reason
                    )
                )
                continue
            if time_h == 0.0:
                omitted.append(
                    EffectCompartmentOmittedObservation(
                        effect_id=eff_id,
                        time_h=0.0,
                        reason="t = 0 has Ce(0) = 0 and carries zero degrees of freedom for ke0 or EC50.",
                    )
                )
                continue
            try:
                val = convert(item.effect, item.effect_unit, e0_unit)
            except UnitError as exc:
                raise AnalysisError(str(exc)) from exc
            pos_rows.append((eff_id, time_h, val))

    if len(endpoint_contexts) > 1:
        raise AnalysisError("An effect-compartment fit requires one endpoint, matrix and assay method.")
    resolved_direction = direction
    if resolved_direction is EffectDirection.UNSPECIFIED and inferred_dirs:
        if any(d is not inferred_dirs[0] for d in inferred_dirs):
            raise AnalysisError("Effect observations declare conflicting directions.")
        resolved_direction = inferred_dirs[0]

    pos_rows.sort(key=lambda r: (r[1], r[0]))
    distinct_times = sorted({r[1] for r in pos_rows})

    if len(pos_rows) < _MIN_POS_POINTS or len(distinct_times) < _MIN_DISTINCT_POS_TIMES:
        return _failed_report(
            fit_id=fit_id,
            context_of_use=context_of_use,
            dose_mg=dose_mg,
            clearance_l_h=clearance_l_h,
            volume_l=volume_l,
            kel=kel,
            e0=e0,
            e0_unit=e0_unit,
            hill=hill,
            omitted=omitted,
            observed_peak_time_h=None,
            hysteresis_detected=False,
            reason=(
                f"Effect-compartment estimation requires at least {_MIN_POS_POINTS} quantified post-dose (t > 0) "
                f"observations across at least {_MIN_DISTINCT_POS_TIMES} distinct timepoints."
            ),
        )

    times = [r[1] for r in pos_rows]
    effects = [r[2] for r in pos_rows]
    deltas = [eff - e0 for eff in effects]
    scale = max(1.0, abs(e0), max(abs(eff) for eff in effects))
    abs_deltas = [abs(d) for d in deltas]
    max_abs_delta = max(abs_deltas)
    if max_abs_delta <= 1e-8 * scale:
        return _failed_report(
            fit_id=fit_id,
            context_of_use=context_of_use,
            dose_mg=dose_mg,
            clearance_l_h=clearance_l_h,
            volume_l=volume_l,
            kel=kel,
            e0=e0,
            e0_unit=e0_unit,
            hill=hill,
            omitted=omitted,
            observed_peak_time_h=None,
            hysteresis_detected=False,
            reason="Effect response is flat relative to baseline E0; ke0 and EC50 are not identifiable.",
        )

    obs_peak_idx = max(range(len(pos_rows)), key=lambda i: (abs_deltas[i], -times[i]))
    obs_peak_time = times[obs_peak_idx]
    earliest_time = times[0]
    earliest_mag = max(abs_deltas[i] for i, t in enumerate(times) if t == earliest_time)

    n_before_obs_peak = sum(1 for t in times if t < obs_peak_time - 1e-12)
    n_after_obs_peak = sum(1 for t in times if t > obs_peak_time + 1e-12)
    has_hysteresis = (
        n_before_obs_peak >= 1
        and n_after_obs_peak >= 2
        and abs_deltas[obs_peak_idx] > earliest_mag * (1.0 + 1e-9)
    )
    if not has_hysteresis:
        return _failed_report(
            fit_id=fit_id,
            context_of_use=context_of_use,
            dose_mg=dose_mg,
            clearance_l_h=clearance_l_h,
            volume_l=volume_l,
            kel=kel,
            e0=e0,
            e0_unit=e0_unit,
            hill=hill,
            omitted=omitted,
            observed_peak_time_h=obs_peak_time,
            hysteresis_detected=False,
            reason=(
                "No identifiable PK-PD hysteresis: effect estimation requires at least one post-dose rising point "
                "strictly before the effect peak and at least two post-peak washout points."
            ),
        )

    dominant_delta = deltas[obs_peak_idx]
    if resolved_direction is EffectDirection.INCREASE and dominant_delta <= 0:
        return _failed_report(
            fit_id=fit_id,
            context_of_use=context_of_use,
            dose_mg=dose_mg,
            clearance_l_h=clearance_l_h,
            volume_l=volume_l,
            kel=kel,
            e0=e0,
            e0_unit=e0_unit,
            hill=hill,
            omitted=omitted,
            observed_peak_time_h=obs_peak_time,
            hysteresis_detected=True,
            reason="Declared effect direction is increase, but peak observed response is not above E0.",
        )
    if resolved_direction is EffectDirection.DECREASE and dominant_delta >= 0:
        return _failed_report(
            fit_id=fit_id,
            context_of_use=context_of_use,
            dose_mg=dose_mg,
            clearance_l_h=clearance_l_h,
            volume_l=volume_l,
            kel=kel,
            e0=e0,
            e0_unit=e0_unit,
            hill=hill,
            omitted=omitted,
            observed_peak_time_h=obs_peak_time,
            hysteresis_detected=True,
            reason="Declared effect direction is decrease, but peak observed response is not below E0.",
        )

    solved = _solve_effect_compartment_lm(
        c0=c0,
        kel=kel,
        times=times,
        deltas=deltas,
        hill=hill,
        obs_peak_time=obs_peak_time,
    )
    if solved is None:
        return _failed_report(
            fit_id=fit_id,
            context_of_use=context_of_use,
            dose_mg=dose_mg,
            clearance_l_h=clearance_l_h,
            volume_l=volume_l,
            kel=kel,
            e0=e0,
            e0_unit=e0_unit,
            hill=hill,
            omitted=omitted,
            observed_peak_time_h=obs_peak_time,
            hysteresis_detected=True,
            reason="Nonlinear least squares did not converge or parameters were non-identifiable.",
        )

    emax, ec50_mg_l, ke0, sse, iterations, hessian, curvature = solved
    t_min_pos, t_max_pos = times[0], times[-1]
    ce_peak_time = _ce_peak_time(kel=kel, ke0=ke0)

    if ke0 * t_min_pos > 15.0:
        return _failed_report(
            fit_id=fit_id,
            context_of_use=context_of_use,
            dose_mg=dose_mg,
            clearance_l_h=clearance_l_h,
            volume_l=volume_l,
            kel=kel,
            e0=e0,
            e0_unit=e0_unit,
            hill=hill,
            omitted=omitted,
            observed_peak_time_h=obs_peak_time,
            hysteresis_detected=True,
            reason="Estimated ke0 implies instantaneous equilibration before the earliest post-dose sample.",
        )
    if ke0 * t_max_pos < 0.05 or ce_peak_time <= t_min_pos or ce_peak_time >= t_max_pos:
        return _failed_report(
            fit_id=fit_id,
            context_of_use=context_of_use,
            dose_mg=dose_mg,
            clearance_l_h=clearance_l_h,
            volume_l=volume_l,
            kel=kel,
            e0=e0,
            e0_unit=e0_unit,
            hill=hill,
            omitted=omitted,
            observed_peak_time_h=obs_peak_time,
            hysteresis_detected=True,
            reason=(
                "Predicted effect-site peak lies outside the sampled post-dose time window; ke0 is not identifiable."
            ),
        )

    pred_before = sum(1 for t in times if t < ce_peak_time - 1e-12)
    pred_after = sum(1 for t in times if t > ce_peak_time + 1e-12)
    if pred_before < 1 or pred_after < 2:
        return _failed_report(
            fit_id=fit_id,
            context_of_use=context_of_use,
            dose_mg=dose_mg,
            clearance_l_h=clearance_l_h,
            volume_l=volume_l,
            kel=kel,
            e0=e0,
            e0_unit=e0_unit,
            hill=hill,
            omitted=omitted,
            observed_peak_time_h=obs_peak_time,
            hysteresis_detected=True,
            reason="Observations do not adequately bracket both sides of the predicted effect-site peak.",
        )

    ce_vals = [_effect_site(c0, kel, ke0, t) for t in times]
    if ec50_mg_l > 1.25 * max(ce_vals) or ec50_mg_l < 0.05 * min(ce_vals):
        return _failed_report(
            fit_id=fit_id,
            context_of_use=context_of_use,
            dose_mg=dose_mg,
            clearance_l_h=clearance_l_h,
            volume_l=volume_l,
            kel=kel,
            e0=e0,
            e0_unit=e0_unit,
            hill=hill,
            omitted=omitted,
            observed_peak_time_h=obs_peak_time,
            hysteresis_detected=True,
            reason="Estimated EC50 lies outside the identifiable range of predicted effect-site concentrations.",
        )
    if curvature < _MIN_CURVATURE_RATIO:
        return _failed_report(
            fit_id=fit_id,
            context_of_use=context_of_use,
            dose_mg=dose_mg,
            clearance_l_h=clearance_l_h,
            volume_l=volume_l,
            kel=kel,
            e0=e0,
            e0_unit=e0_unit,
            hill=hill,
            omitted=omitted,
            observed_peak_time_h=obs_peak_time,
            hysteresis_detected=True,
            reason="The effect-compartment Jacobian information matrix is ill-conditioned.",
        )
    if resolved_direction is EffectDirection.INCREASE and emax <= 0:
        return _failed_report(
            fit_id=fit_id,
            context_of_use=context_of_use,
            dose_mg=dose_mg,
            clearance_l_h=clearance_l_h,
            volume_l=volume_l,
            kel=kel,
            e0=e0,
            e0_unit=e0_unit,
            hill=hill,
            omitted=omitted,
            observed_peak_time_h=obs_peak_time,
            hysteresis_detected=True,
            reason="Declared direction is increase, but estimated Emax is not positive.",
        )
    if resolved_direction is EffectDirection.DECREASE and emax >= 0:
        return _failed_report(
            fit_id=fit_id,
            context_of_use=context_of_use,
            dose_mg=dose_mg,
            clearance_l_h=clearance_l_h,
            volume_l=volume_l,
            kel=kel,
            e0=e0,
            e0_unit=e0_unit,
            hill=hill,
            omitted=omitted,
            observed_peak_time_h=obs_peak_time,
            hysteresis_detected=True,
            reason="Declared direction is decrease, but estimated Emax is not negative.",
        )

    warnings: list[str] = []
    df = len(pos_rows) - 3
    inv = invert_symmetric(hessian)
    empty_unc: dict[str, float | None] = {
        "standard_error": None,
        "ci_lower": None,
        "ci_upper": None,
        "ci_level": None,
    }
    emax_unc = dict(empty_unc)
    ec50_unc_mg_l = dict(empty_unc)
    ke0_unc = dict(empty_unc)

    if df < 1:
        warnings.append("Zero residual degrees of freedom; standard errors and confidence intervals were omitted.")
    elif inv is None:
        warnings.append("Information matrix was singular; standard errors and confidence intervals were omitted.")
    else:
        sigma2 = max(0.0, sse) / float(df)
        if math.isfinite(sigma2):
            t_crit = student_t_two_sided_quantile(df, _CI_LEVEL)
            se_emax = math.sqrt(sigma2 * inv[0][0])
            emax_unc = {
                "standard_error": se_emax,
                "ci_lower": emax - t_crit * se_emax,
                "ci_upper": emax + t_crit * se_emax,
                "ci_level": _CI_LEVEL,
            }
            se_eta = math.sqrt(sigma2 * inv[1][1])
            half_eta = min(t_crit * se_eta, 50.0)
            ec50_unc_mg_l = {
                "standard_error": ec50_mg_l * se_eta,
                "ci_lower": ec50_mg_l * math.exp(-half_eta),
                "ci_upper": ec50_mg_l * math.exp(half_eta),
                "ci_level": _CI_LEVEL,
            }
            se_kappa = math.sqrt(sigma2 * inv[2][2])
            half_kappa = min(t_crit * se_kappa, 50.0)
            ke0_unc = {
                "standard_error": ke0 * se_kappa,
                "ci_lower": ke0 * math.exp(-half_kappa),
                "ci_upper": ke0 * math.exp(half_kappa),
                "ci_level": _CI_LEVEL,
            }
        else:
            warnings.append("Residual variance was not finite; confidence intervals were omitted.")

    conc_scale = convert_with_molecular_weight(
        1.0,
        "mg/L",
        concentration_unit,
        molecular_weight=molecular_weight,
        molecular_weight_unit=molecular_weight_unit,
    )
    ec50_out = ec50_mg_l * conc_scale
    ec50_se = ec50_unc_mg_l["standard_error"]
    ec50_lo = ec50_unc_mg_l["ci_lower"]
    ec50_hi = ec50_unc_mg_l["ci_upper"]
    ec50_unc_out = {
        "standard_error": None if ec50_se is None else ec50_se * conc_scale,
        "ci_lower": None if ec50_lo is None else ec50_lo * conc_scale,
        "ci_upper": None if ec50_hi is None else ec50_hi * conc_scale,
        "ci_level": ec50_unc_mg_l["ci_level"],
    }

    points: list[EffectCompartmentFittedPoint] = []
    max_abs_res = 0.0
    for (eff_id, t_h, obs_eff), ce_mg_l in zip(pos_rows, ce_vals, strict=True):
        cp_mg_l = c0 * math.exp(-kel * t_h)
        pred_eff = e0 + emax * _hill_response(ce_mg_l, ec50_mg_l, hill)
        residual = obs_eff - pred_eff
        max_abs_res = max(max_abs_res, abs(residual))
        points.append(
            EffectCompartmentFittedPoint(
                effect_id=eff_id,
                time_h=t_h,
                observed_effect=obs_eff,
                effect_unit=e0_unit,
                predicted_plasma_conc=cp_mg_l * conc_scale,
                predicted_effect_site_conc=ce_mg_l * conc_scale,
                concentration_unit=concentration_unit,
                predicted_effect=pred_eff,
                residual=residual,
            )
        )

    status = DiagnosticStatus.PASS if max_abs_res <= 1e-4 * scale else DiagnosticStatus.WARNING
    if status is DiagnosticStatus.WARNING:
        warnings.append("An effect residual exceeds the noise-free tolerance.")

    estimates = [
        EffectParameter(fit_id=fit_id, name="E0", value=e0, unit=e0_unit, fixed=True, estimation_method="fixed"),
        EffectParameter(
            fit_id=fit_id,
            name="ke0",
            value=ke0,
            unit="1/h",
            fixed=False,
            estimation_method=_METHOD_EFFECT_LINK,
            **ke0_unc,
        ),
        EffectParameter(
            fit_id=fit_id,
            name="Emax",
            value=emax,
            unit=e0_unit,
            fixed=False,
            estimation_method=_METHOD_EFFECT_LINK,
            **emax_unc,
        ),
        EffectParameter(
            fit_id=fit_id,
            name="EC50",
            value=ec50_out,
            unit=concentration_unit,
            fixed=False,
            estimation_method=_METHOD_EFFECT_LINK,
            **ec50_unc_out,
        ),
        EffectParameter(fit_id=fit_id, name="hill", value=hill, unit="1", fixed=True, estimation_method="fixed"),
    ]
    limitations = list(_FIT_LIMITATIONS)
    diagnostic = DiagnosticRecord(
        fit_id=fit_id,
        status=status,
        limitations=limitations,
        warnings=warnings,
        metrics=[
            Metric(name="n_points", value=float(len(pos_rows))),
            Metric(name="n_iterations", value=float(iterations)),
            Metric(name="sse", value=sse),
            Metric(name="curvature_ratio", value=curvature),
            Metric(name="max_abs_residual", value=max_abs_res, unit=e0_unit),
            Metric(name="ke0", value=ke0, unit="1/h"),
            Metric(name="Emax", value=emax, unit=e0_unit),
            Metric(name="EC50", value=ec50_out, unit=concentration_unit),
        ],
    )
    fit = ModelFit(
        fit_id=fit_id,
        model_id=EFFECT_COMPARTMENT_LINK.model_id,
        dataset_id=fit_id,
        estimation_method=_METHOD_EFFECT_LINK,
        software_version=__version__,
        context_of_use=EFFECT_COMPARTMENT_LINK.context_of_use,
        diagnostic_status=status,
        converged=True,
        limitations=limitations,
    )
    return EffectCompartmentFitReport(
        context_of_use=context_of_use.strip(),
        fit=fit,
        diagnostic=diagnostic,
        estimates=estimates,
        points=points,
        omitted=omitted,
        dose_mg=dose_mg,
        clearance_l_h=clearance_l_h,
        volume_l=volume_l,
        kel_per_h=kel,
        e0=e0,
        e0_unit=e0_unit,
        hill=hill,
        observed_peak_time_h=obs_peak_time,
        predicted_ce_peak_time_h=ce_peak_time,
        hysteresis_detected=True,
        reason="",
        limitations=limitations,
    )


def fit_study_effect_compartment(
    study: PharmacologyStudy,
    pk_fit: IvBolusFit,
    *,
    e0: float,
    e0_unit: str,
    endpoint_name: str | None = None,
    hill: float = 1.0,
    direction: EffectDirection = EffectDirection.UNSPECIFIED,
    fit_id: str | None = None,
    context_of_use: str = "Research-use study effect-compartment fit using estimated IV bolus PK.",
    concentration_unit: str = "mg/L",
) -> EffectCompartmentFitReport:
    """Bridge effect observations from ``study`` and fit ke0 with ``pk_fit``'s CL and V."""

    if pk_fit.fit.model_id != "one_compartment_iv_bolus" or pk_fit.diagnostic.status is DiagnosticStatus.FAIL:
        raise AnalysisError("Effect-compartment study fitting requires a converged one_compartment_iv_bolus PK fit.")
    cl_est = next((est for est in pk_fit.estimates if est.semantic == ParameterSemantic.CL), None)
    v_est = next((est for est in pk_fit.estimates if est.semantic == ParameterSemantic.V), None)
    if cl_est is None or v_est is None:
        raise AnalysisError("PK fit is missing CL or V estimates.")

    dose_id: str | None = None
    dataset_parts = pk_fit.fit.dataset_id.split(":", 2)
    if len(dataset_parts) == 3 and dataset_parts[2]:
        dose_id = dataset_parts[2]
    if dose_id is None and pk_fit.observation_ids:
        sample_id = next(
            (obs.sample_id for obs in study.observations if obs.observation_id == pk_fit.observation_ids[0]),
            None,
        )
        if sample_id is not None:
            dose_id = next(
                (sample.dose_event_id for sample in study.biosamples if sample.sample_id == sample_id),
                None,
            )
    if dose_id is None:
        raise AnalysisError("PK fit is missing linked dose_event_id provenance.")
    dose_event = next((d for d in study.dose_events if d.dose_event_id == dose_id), None)
    if dose_event is None:
        raise AnalysisError(f"Dose event {dose_id!r} not found in study.")
    compound = next((c for c in study.compounds if c.compound_id == dose_event.compound_id), None)
    mw = None if compound is None else compound.molecular_weight
    mw_unit = None if compound is None else compound.molecular_weight_unit

    bridged = study.bridge_effects()
    matched = [
        eff
        for eff in bridged
        if eff.exposure_ref == dose_id and (endpoint_name is None or eff.endpoint_name == endpoint_name)
    ]
    if not matched:
        raise AnalysisError(f"No bridged effect observations reference dose_event_id {dose_id!r}.")
    return fit_effect_compartment(
        matched,
        dose=dose_event.dose_value,
        dose_unit=dose_event.dose_unit,
        clearance=cl_est.value,
        clearance_unit=cl_est.unit,
        volume=v_est.value,
        volume_unit=v_est.unit,
        e0=e0,
        e0_unit=e0_unit,
        hill=hill,
        direction=direction,
        fit_id=fit_id or f"effect-comp-{pk_fit.subject_id or pk_fit.fit.fit_id}",
        context_of_use=context_of_use,
        concentration_unit=concentration_unit,
        molecular_weight=mw,
        molecular_weight_unit=mw_unit,
    )


def _failed_report(
    *,
    fit_id: str,
    context_of_use: str,
    dose_mg: float,
    clearance_l_h: float,
    volume_l: float,
    kel: float,
    e0: float,
    e0_unit: str,
    hill: float,
    omitted: list[EffectCompartmentOmittedObservation],
    observed_peak_time_h: float | None,
    hysteresis_detected: bool,
    reason: str,
) -> EffectCompartmentFitReport:
    limitations = list(_FIT_LIMITATIONS)
    return EffectCompartmentFitReport(
        context_of_use=context_of_use.strip(),
        fit=ModelFit(
            fit_id=fit_id,
            model_id=EFFECT_COMPARTMENT_LINK.model_id,
            dataset_id=fit_id,
            estimation_method=_METHOD_EFFECT_LINK,
            software_version=__version__,
            context_of_use=EFFECT_COMPARTMENT_LINK.context_of_use,
            diagnostic_status=DiagnosticStatus.FAIL,
            converged=False,
            limitations=limitations,
        ),
        diagnostic=DiagnosticRecord(
            fit_id=fit_id,
            status=DiagnosticStatus.FAIL,
            limitations=limitations,
            warnings=[reason],
            metrics=[],
        ),
        estimates=[],
        points=[],
        omitted=omitted,
        dose_mg=dose_mg,
        clearance_l_h=clearance_l_h,
        volume_l=volume_l,
        kel_per_h=kel,
        e0=e0,
        e0_unit=e0_unit,
        hill=hill,
        observed_peak_time_h=observed_peak_time_h,
        predicted_ce_peak_time_h=None,
        hysteresis_detected=hysteresis_detected,
        reason=reason,
        limitations=limitations,
    )


def _effect_site(dose_over_volume: float, kel: float, ke0: float, time_h: float) -> float:
    if time_h == 0.0:
        return 0.0
    delta = (ke0 - kel) * time_h
    if abs(delta) <= 1e-6:
        factor = 1.0 - delta / 2.0 + (delta * delta) / 6.0 - (delta * delta * delta) / 24.0
        return dose_over_volume * ke0 * time_h * math.exp(-kel * time_h) * factor
    if ke0 > kel:
        return dose_over_volume * (ke0 / (ke0 - kel)) * math.exp(-kel * time_h) * (-math.expm1(-delta))
    return dose_over_volume * (ke0 / (kel - ke0)) * math.exp(-ke0 * time_h) * (-math.expm1(delta))


def _ce_peak_time(*, kel: float, ke0: float) -> float:
    if abs(ke0 - kel) <= 1e-7 * max(ke0, kel):
        return 1.0 / kel
    return math.log(ke0 / kel) / (ke0 - kel)


def _hill_response(ce: float, ec50: float, hill: float) -> float:
    if ce <= 0.0:
        return 0.0
    z = hill * (math.log(ce) - math.log(ec50))
    if z >= 0.0:
        return 1.0 / (1.0 + math.exp(-z))
    ez = math.exp(z)
    return ez / (1.0 + ez)


def _ke0_for_peak_time(*, kel: float, peak_time: float) -> float:
    if abs(peak_time - 1.0 / kel) <= 1e-6 / kel:
        return kel
    lo = math.log(kel * 1e-3)
    hi = math.log(kel * 200.0)
    # _ce_peak_time is strictly decreasing in ke0.
    for _ in range(40):
        mid = 0.5 * (lo + hi)
        if _ce_peak_time(kel=kel, ke0=math.exp(mid)) > peak_time:
            lo = mid
        else:
            hi = mid
    return math.exp(0.5 * (lo + hi))


def _solve_effect_compartment_lm(
    *,
    c0: float,
    kel: float,
    times: list[float],
    deltas: list[float],
    hill: float,
    obs_peak_time: float,
) -> tuple[float, float, float, float, int, list[list[float]], float] | None:
    ke0_peak_guess = _ke0_for_peak_time(kel=kel, peak_time=obs_peak_time)
    ke0_seeds = sorted(
        {
            ke0_peak_guess,
            *(kel * factor for factor in (0.04, 0.12, 0.3, 0.6, 0.99, 1.35, 2.5, 6.0, 15.0)),
        }
    )

    def sse_at(emax_val: float, eta_val: float, kappa_val: float) -> float:
        ke0_val = math.exp(kappa_val)
        ec50_val = math.exp(eta_val)
        total = 0.0
        for t_h, delta in zip(times, deltas, strict=True):
            ce = _effect_site(c0, kel, ke0_val, t_h)
            pred = emax_val * _hill_response(ce, ec50_val, hill)
            diff = delta - pred
            total += diff * diff
        return total

    candidates: list[tuple[float, float, float, float]] = []
    for ke0_0 in ke0_seeds:
        ce_series = [_effect_site(c0, kel, ke0_0, t_h) for t_h in times if t_h > 0.0]
        min_ce = min(ce_series)
        max_ce = max(ce_series)
        if max_ce <= 0.0 or min_ce <= 0.0:
            continue
        kappa0 = math.log(ke0_0)
        lo_eta = math.log(min_ce) - 0.5
        hi_eta = math.log(max_ce) + 0.5
        for step in range(5):
            eta0 = lo_eta + (step / 4.0) * (hi_eta - lo_eta)
            ec50_0 = math.exp(eta0)
            gs = [_hill_response(_effect_site(c0, kel, ke0_0, t_h), ec50_0, hill) for t_h in times]
            denom = sum(g * g for g in gs)
            if denom <= 1e-18:
                continue
            emax0 = sum(d * g for d, g in zip(deltas, gs, strict=True)) / denom
            if abs(emax0) <= 1e-15 or not math.isfinite(emax0):
                continue
            cost = sse_at(emax0, eta0, kappa0)
            if math.isfinite(cost):
                candidates.append((cost, emax0, eta0, kappa0))

    if not candidates:
        return None
    candidates.sort(key=lambda item: item[0])

    # Refine the top distinct starting basins with damped LM.
    best_solution: tuple[float, float, float, float, int, list[list[float]], float] | None = None
    best_sse = math.inf
    selected_starts: list[tuple[float, float, float, float]] = []
    for item in candidates:
        if all(abs(item[3] - s[3]) > 0.25 or abs(item[2] - s[2]) > 0.5 for s in selected_starts):
            selected_starts.append(item)
            if len(selected_starts) >= 3:
                break

    for start in selected_starts:
        res = _run_lm_from_start(
            c0=c0, kel=kel, times=times, deltas=deltas, hill=hill, start=start, sse_at=sse_at
        )
        if res is not None and res[3] < best_sse:
            best_sse = res[3]
            best_solution = res
    return best_solution


def _run_lm_from_start(
    *,
    c0: float,
    kel: float,
    times: list[float],
    deltas: list[float],
    hill: float,
    start: tuple[float, float, float, float],
    sse_at,
) -> tuple[float, float, float, float, int, list[list[float]], float] | None:
    current, emax, eta, kappa = start
    eps = 1e-6

    def normal_equations(emax_val: float, eta_val: float, kappa_val: float) -> tuple[list[list[float]], list[float]]:
        ke0_val = math.exp(kappa_val)
        ke0_plus = math.exp(kappa_val + eps)
        ke0_minus = math.exp(kappa_val - eps)
        ec50_val = math.exp(eta_val)
        h_mat = [[0.0, 0.0, 0.0], [0.0, 0.0, 0.0], [0.0, 0.0, 0.0]]
        grad = [0.0, 0.0, 0.0]
        for t_h, delta in zip(times, deltas, strict=True):
            ce = _effect_site(c0, kel, ke0_val, t_h)
            if ce <= 0.0:
                continue
            ce_p = _effect_site(c0, kel, ke0_plus, t_h)
            ce_m = _effect_site(c0, kel, ke0_minus, t_h)
            dlog_ce_dkappa = (ce_p - ce_m) / (2.0 * eps * ce)
            g = _hill_response(ce, ec50_val, hill)
            dg = g * (1.0 - g)
            residual = delta - emax_val * g
            c0_j = g
            c1_j = -emax_val * hill * dg
            c2_j = emax_val * hill * dg * dlog_ce_dkappa
            cols = (c0_j, c1_j, c2_j)
            for i in range(3):
                grad[i] += cols[i] * residual
                for j in range(i, 3):
                    h_mat[i][j] += cols[i] * cols[j]
        for i in range(3):
            for j in range(i):
                h_mat[i][j] = h_mat[j][i]
        return h_mat, grad

    lam = 1e-3
    converged = False
    iterations = 0
    for _step in range(100):
        iterations += 1
        hessian, grad = normal_equations(emax, eta, kappa)
        scaled_grad = max(abs(grad[i]) / max(1.0, math.sqrt(max(0.0, hessian[i][i]))) for i in range(3))
        if scaled_grad <= 1e-10 * (1.0 + math.sqrt(current)):
            converged = True
            break
        accepted = False
        for _attempt in range(25):
            damped = [row[:] for row in hessian]
            for i in range(3):
                scale_i = hessian[i][i] if hessian[i][i] > 1e-12 else 1.0
                damped[i][i] += lam * scale_i
            step = solve_linear_system(damped, grad)
            if step is None:
                lam = min(lam * 8.0, 1e12)
                continue
            step_norm = max(abs(step[0]) / max(1.0, abs(emax)), abs(step[1]), abs(step[2]))
            if step_norm <= 1e-10:
                converged = True
                accepted = True
                break
            trial_emax = emax + step[0]
            trial_eta = eta + step[1]
            trial_kappa = kappa + step[2]
            if not math.isfinite(trial_emax) or abs(trial_eta) > 30.0 or abs(trial_kappa) > 20.0:
                lam = min(lam * 8.0, 1e12)
                continue
            trial = sse_at(trial_emax, trial_eta, trial_kappa)
            if not math.isfinite(trial):
                lam = min(lam * 8.0, 1e12)
                continue
            if trial <= current * (1.0 + 1e-14) + 1e-24:
                emax, eta, kappa, current = trial_emax, trial_eta, trial_kappa, trial
                lam = max(lam / 3.0, 1e-14)
                accepted = True
                break
            lam = min(lam * 8.0, 1e12)
        if converged or not accepted:
            break

    if not converged or abs(emax) <= 1e-15 or not math.isfinite(emax):
        return None
    ec50 = math.exp(eta)
    ke0 = math.exp(kappa)
    if not (math.isfinite(ec50) and ec50 > 0 and math.isfinite(ke0) and ke0 > 0 and math.isfinite(current)):
        return None
    final_hessian, _ = normal_equations(emax, eta, kappa)
    curvature = normalized_curvature_ratio(final_hessian)
    return emax, ec50, ke0, current, iterations, final_hessian, curvature
