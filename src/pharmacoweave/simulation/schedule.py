"""Exploratory linear superposition for explicit irregular dosing schedules.

Supports finite sequences of unequal doses, unequal inter-dose intervals, and
dose-specific infusion durations across the validated analytical PK models.
Outputs remain predicted and do not constitute clinical dosing recommendations.
"""

from __future__ import annotations

import math
from typing import Annotated, Literal, cast

from pydantic import Field, model_validator

from pharmacoweave.core.entities import FiniteFloat, Identifier, PositiveFloat, Record, Route
from pharmacoweave.core.study import PharmacologyStudy
from pharmacoweave.core.units import (
    AMOUNT,
    DRUG_MASS,
    TIME,
    convert,
    convert_with_molecular_weight,
    parse_unit,
)
from pharmacoweave.errors import AnalysisError
from pharmacoweave.pk_models.analytical import (
    three_compartment_macro_constants,
    two_compartment_macro_constants,
)
from pharmacoweave.simulation.exposure import (
    INTERVAL_MEANING,
    MODEL_EXTRAVASCULAR,
    MODEL_IV_BOLUS,
    MODEL_IV_INFUSION,
    MODEL_THREE_COMPARTMENT,
    MODEL_TWO_COMPARTMENT,
    AnalyticalModel,
    DeclaredParameter,
    SimulatedConcentration,
    _auc_inf_mg_h_l,
    _auc_last_mg_h_l,
    _canonicalize_pk,
    _check_common_request_fields,
    _concentration_mg_l,
    _declared_pk_parameters,
    _perturb,
    _required,
    _State,
    _terminal_half_life,
    _three_percentiles,
    _threshold_mg_l,
    _time_grid,
    _to_auc,
    _to_concentration,
)

SCHEDULE_LIMITATION = (
    "Exploratory linear superposition of an explicit finite dosing schedule. "
    "The curve was not estimated from observations and does not evaluate steady state. "
    "It is not a dosing recommendation and not a clinical exposure target."
)


class ScheduledDose(Record):
    """One explicit dose administration on the simulation clock."""

    dose_event_id: Identifier | None = None
    time_h: Annotated[FiniteFloat, Field(ge=0)]
    dose: PositiveFloat
    dose_unit: str = Field(min_length=1)
    infusion_duration: PositiveFloat | None = None
    infusion_duration_unit: str | None = None

    @model_validator(mode="after")
    def check_units(self) -> ScheduledDose:
        if parse_unit(self.dose_unit).dimensions not in {DRUG_MASS, AMOUNT}:
            raise ValueError("ScheduledDose dose_unit must have drug mass or drug amount dimensions.")
        if (self.infusion_duration is None) != (self.infusion_duration_unit is None):
            raise ValueError("infusion_duration and infusion_duration_unit must be supplied together.")
        if self.infusion_duration_unit is not None and parse_unit(self.infusion_duration_unit).dimensions != TIME:
            raise ValueError("infusion_duration_unit must be a time unit.")
        return self


class ScheduleExposureRequest(Record):
    """Input contract for unequal-dose or unequal-interval analytical superposition."""

    schema_name: Literal["pharmacoweave-schedule-exposure-request"] = "pharmacoweave-schedule-exposure-request"
    schema_version: Literal["0.1.0"] = "0.1.0"
    simulation_id: Identifier
    context_of_use: str = Field(min_length=16)
    model_id: AnalyticalModel
    schedule: list[ScheduledDose] = Field(min_length=1, max_length=500)
    steady_state: bool = False
    clearance: PositiveFloat | None = None
    clearance_unit: str | None = None
    volume: PositiveFloat | None = None
    volume_unit: str | None = None
    ka: PositiveFloat | None = None
    ka_unit: str | None = None
    apparent_clearance: PositiveFloat | None = None
    apparent_clearance_unit: str | None = None
    apparent_volume: PositiveFloat | None = None
    apparent_volume_unit: str | None = None
    central_volume: PositiveFloat | None = None
    central_volume_unit: str | None = None
    intercompartmental_clearance: PositiveFloat | None = None
    intercompartmental_clearance_unit: str | None = None
    peripheral_volume: PositiveFloat | None = None
    peripheral_volume_unit: str | None = None
    q3: PositiveFloat | None = None
    q3_unit: str | None = None
    peripheral_volume_3: PositiveFloat | None = None
    peripheral_volume_3_unit: str | None = None
    times_h: list[FiniteFloat] | None = None
    time_start_h: FiniteFloat = 0.0
    time_end_h: PositiveFloat | None = None
    n_times: int = Field(default=0, ge=0, le=500)
    concentration_unit: str = "mg/L"
    auc_unit: str = "mg*h/L"
    threshold_concentration: PositiveFloat | None = None
    threshold_unit: str | None = None
    parameter_cvs: dict[str, FiniteFloat] = Field(default_factory=dict)
    parameter_correlation: dict[str, FiniteFloat] = Field(default_factory=dict)
    n_draws: int = Field(default=0, ge=0, le=5000)
    seed: int | None = None
    molecular_weight: PositiveFloat | None = None
    molecular_weight_unit: str | None = None

    @model_validator(mode="after")
    def lock_schedule_scope(self) -> ScheduleExposureRequest:
        if self.steady_state:
            raise ValueError("An explicit irregular dosing schedule cannot declare steady_state.")
        _check_common_request_fields(self, include_infusion_duration=False)
        for index in range(len(self.schedule) - 1):
            if self.schedule[index].time_h > self.schedule[index + 1].time_h:
                raise ValueError("schedule dose times must be in non-decreasing chronological order.")
        if self.model_id == MODEL_IV_INFUSION:
            if any(item.infusion_duration is None or item.infusion_duration_unit is None for item in self.schedule):
                raise ValueError(
                    "one_compartment_iv_infusion schedules require infusion_duration and "
                    "infusion_duration_unit on every dose."
                )
        elif any(item.infusion_duration is not None for item in self.schedule):
            raise ValueError(f"{self.model_id} does not accept infusion_duration on scheduled doses.")

        last_dose_end = max(
            item.time_h
            + (
                convert(item.infusion_duration, item.infusion_duration_unit, "h")
                if item.infusion_duration is not None and item.infusion_duration_unit is not None
                else 0.0
            )
            for item in self.schedule
        )
        grid_end = self.times_h[-1] if self.times_h is not None else self.time_end_h
        assert grid_end is not None
        if grid_end < last_dose_end - 1e-12:
            raise ValueError(
                "The simulation time grid must extend at least through the end of the last scheduled dose."
            )
        return self


class ScheduleExposureResult(Record):
    """Predicted exposure summary for an explicit finite schedule."""

    schema_name: Literal["pharmacoweave-schedule-exposure"] = "pharmacoweave-schedule-exposure"
    schema_version: Literal["0.1.0"] = "0.1.0"
    simulation_id: Identifier
    model_id: AnalyticalModel
    context_of_use: str
    evidence_type: Literal["predicted"] = "predicted"
    constitutes_dosing_recommendation: Literal[False] = False
    regimen: Literal["explicit_schedule"] = "explicit_schedule"
    n_doses: int
    total_dose_mg: float
    dose_times_h: list[float]
    doses_mg: list[float]
    source_dose_event_ids: list[str]
    concentration_unit: str
    auc_unit: str
    parameters: list[DeclaredParameter]
    curve: list[SimulatedConcentration]
    cmax: float
    cmax_p05: float | None = None
    cmax_p50: float | None = None
    cmax_p95: float | None = None
    tmax_h: float
    auc_inf: float
    auc_inf_p05: float | None = None
    auc_inf_p50: float | None = None
    auc_inf_p95: float | None = None
    auc_last: float
    c_end: float
    half_life_h: float
    terminal_rate_name: Literal["kel", "ka", "ka_equals_kel", "beta", "gamma"]
    time_above_threshold_h: float | None = None
    threshold_concentration: float | None = None
    threshold_unit: str | None = None
    n_draws: int = 0
    seed: int | None = None
    interval_meaning: str = INTERVAL_MEANING
    assumptions: list[str]
    limitations: list[str]


class _NormalizedDose:
    """Canonical mg and hours representation for one scheduled dose."""

    def __init__(self, *, time_h: float, dose_mg: float, infusion_h: float | None) -> None:
        self.time_h = time_h
        self.dose_mg = dose_mg
        self.infusion_h = infusion_h


def schedule_from_study_subject(
    study: PharmacologyStudy,
    subject_id: str,
    *,
    compound_id: str | None = None,
) -> tuple[list[ScheduledDose], AnalyticalModel]:
    """Extract chronological scheduled doses for ``subject_id`` from ``study``."""

    report = study.check()
    if not report.ok:
        raise AnalysisError("Study validation must pass before extracting a dosing schedule.")
    if not any(subject.subject_id == subject_id for subject in study.subjects):
        raise AnalysisError(f"Unknown subject_id {subject_id!r}.")
    events = [dose for dose in study.dose_events if dose.subject_id == subject_id]
    if compound_id is not None:
        events = [dose for dose in events if dose.compound_id == compound_id]
    if not events:
        raise AnalysisError(f"No dose events found for subject {subject_id!r}.")
    events.sort(key=lambda item: item.absolute_time)

    compounds = {item.compound_id for item in events}
    routes = {item.route for item in events}
    if len(compounds) > 1:
        raise AnalysisError("Extracting one schedule requires a single compound_id across the subject's dose events.")
    if len(routes) > 1:
        raise AnalysisError("Extracting one schedule requires a single dosing route across the subject's dose events.")
    route = next(iter(routes))
    route_map: dict[Route, AnalyticalModel] = {
        Route.IV_BOLUS: cast(AnalyticalModel, MODEL_IV_BOLUS),
        Route.IV_INFUSION: cast(AnalyticalModel, MODEL_IV_INFUSION),
        Route.ORAL: cast(AnalyticalModel, MODEL_EXTRAVASCULAR),
        Route.SUBCUTANEOUS: cast(AnalyticalModel, MODEL_EXTRAVASCULAR),
        Route.INTRAMUSCULAR: cast(AnalyticalModel, MODEL_EXTRAVASCULAR),
    }
    model_id = route_map.get(route)
    if model_id is None:
        raise AnalysisError(f"Analytical schedule extraction does not support route {route.value}.")

    t0 = events[0].absolute_time
    schedule: list[ScheduledDose] = []
    for item in events:
        offset_h = (item.absolute_time - t0).total_seconds() / 3600.0
        schedule.append(
            ScheduledDose(
                dose_event_id=item.dose_event_id,
                time_h=offset_h,
                dose=item.dose_value,
                dose_unit=item.dose_unit,
                infusion_duration=item.infusion_duration,
                infusion_duration_unit=item.infusion_duration_unit,
            )
        )
    return schedule, model_id


def simulate_explicit_dosing_schedule(request: ScheduleExposureRequest) -> ScheduleExposureResult:
    """Simulate an exploratory concentration curve over an arbitrary finite dose sequence."""

    events = _normalize_schedule(request)
    total_dose_mg = math.fsum(item.dose_mg for item in events)
    first_infusion_h = events[0].infusion_h
    base_state = _canonicalize_pk(request, dose_mg=total_dose_mg, infusion_h=first_infusion_h)
    times = _time_grid(request)
    horizon = times[-1]

    point_curve = [_superposition_concentration(base_state, events, t) for t in times]
    cmax, tmax_h = _schedule_cmax_tmax(base_state, events, horizon)
    auc_inf = _auc_inf_mg_h_l(base_state)
    half_life_h, terminal_name = _terminal_half_life(base_state)
    threshold_mg_l = _threshold_mg_l(request)
    time_above = (
        None
        if threshold_mg_l is None
        else _schedule_time_above(base_state, events, threshold_mg_l, half_life_h, cmax)
    )

    bands = None
    cmax_band = None
    auc_band = None
    if request.n_draws > 0:
        draws = [
            _perturb(base_state, request.parameter_cvs, request.seed, idx, request.parameter_correlation)
            for idx in range(request.n_draws)
        ]
        bands = [
            _three_percentiles([_superposition_concentration(draw, events, t) for draw in draws])
            for t in times
        ]
        cmax_band = _three_percentiles([_schedule_cmax_tmax(draw, events, horizon)[0] for draw in draws])
        auc_band = _three_percentiles([_auc_inf_mg_h_l(draw) for draw in draws])

    conc_unit = request.concentration_unit
    auc_unit = request.auc_unit
    mw = request.molecular_weight
    mw_unit = request.molecular_weight_unit

    curve: list[SimulatedConcentration] = []
    for index, time_h in enumerate(times):
        low = mid = high = None
        if bands is not None:
            low, mid, high = (_to_concentration(val, conc_unit, mw, mw_unit) for val in bands[index])
        curve.append(
            SimulatedConcentration(
                time_h=time_h,
                concentration=_to_concentration(point_curve[index], conc_unit, mw, mw_unit),
                p05=low,
                p50=mid,
                p95=high,
            )
        )

    cmax_out = _to_concentration(cmax, conc_unit, mw, mw_unit)
    c_end_out = _to_concentration(point_curve[-1], conc_unit, mw, mw_unit)
    auc_inf_out = _to_auc(auc_inf, auc_unit, mw, mw_unit)
    auc_last_out = _to_auc(_auc_last_mg_h_l(times, point_curve), auc_unit, mw, mw_unit)

    cmax_p05 = cmax_p50 = cmax_p95 = None
    auc_p05 = auc_p50 = auc_p95 = None
    if cmax_band is not None:
        cmax_p05, cmax_p50, cmax_p95 = (_to_concentration(v, conc_unit, mw, mw_unit) for v in cmax_band)
    if auc_band is not None:
        auc_p05, auc_p50, auc_p95 = (_to_auc(v, auc_unit, mw, mw_unit) for v in auc_band)

    params = _declared_pk_parameters(request)
    if request.schedule:
        params.append(DeclaredParameter(name="total_dose_mg", value=total_dose_mg, unit="mg", role="dose"))

    return ScheduleExposureResult(
        simulation_id=request.simulation_id,
        model_id=request.model_id,
        context_of_use=request.context_of_use.strip(),
        n_doses=len(events),
        total_dose_mg=total_dose_mg,
        dose_times_h=[item.time_h for item in events],
        doses_mg=[item.dose_mg for item in events],
        source_dose_event_ids=[
            item.dose_event_id if item.dose_event_id is not None else f"DOSE-{idx + 1}"
            for idx, item in enumerate(request.schedule)
        ],
        concentration_unit=conc_unit,
        auc_unit=auc_unit,
        parameters=params,
        curve=curve,
        cmax=cmax_out,
        cmax_p05=cmax_p05,
        cmax_p50=cmax_p50,
        cmax_p95=cmax_p95,
        tmax_h=tmax_h,
        auc_inf=auc_inf_out,
        auc_inf_p05=auc_p05,
        auc_inf_p50=auc_p50,
        auc_inf_p95=auc_p95,
        auc_last=auc_last_out,
        c_end=c_end_out,
        half_life_h=half_life_h,
        terminal_rate_name=terminal_name,
        time_above_threshold_h=time_above,
        threshold_concentration=request.threshold_concentration,
        threshold_unit=request.threshold_unit,
        n_draws=request.n_draws,
        seed=request.seed,
        assumptions=_schedule_assumptions(request, base_state, events),
        limitations=[SCHEDULE_LIMITATION, INTERVAL_MEANING],
    )


def _normalize_schedule(request: ScheduleExposureRequest) -> list[_NormalizedDose]:
    normalized: list[_NormalizedDose] = []
    for item in request.schedule:
        dose_mg = convert_with_molecular_weight(
            item.dose,
            item.dose_unit,
            "mg",
            molecular_weight=request.molecular_weight,
            molecular_weight_unit=request.molecular_weight_unit,
        )
        inf_h = None
        if item.infusion_duration is not None and item.infusion_duration_unit is not None:
            inf_h = convert(item.infusion_duration, item.infusion_duration_unit, "h")
        normalized.append(_NormalizedDose(time_h=float(item.time_h), dose_mg=dose_mg, infusion_h=inf_h))
    return normalized


def _unit_response_fn(base_state: _State):
    if base_state.model_id == MODEL_TWO_COMPARTMENT:
        a1, alpha, b1, beta = two_compartment_macro_constants(
            dose_mg=1.0,
            cl_l_h=_required(base_state.cl_l_h, "CL"),
            v1_l=_required(base_state.v_l, "V1"),
            q_l_h=_required(base_state.q_l_h, "Q"),
            v2_l=_required(base_state.v2_l, "V2"),
        )
        return lambda dt, inf_h: a1 * math.exp(-alpha * dt) + b1 * math.exp(-beta * dt)

    if base_state.model_id == MODEL_THREE_COMPARTMENT:
        a1, alpha, b1, beta, g1, gamma = three_compartment_macro_constants(
            dose_mg=1.0,
            cl_l_h=_required(base_state.cl_l_h, "CL"),
            v1_l=_required(base_state.v_l, "V1"),
            q2_l_h=_required(base_state.q_l_h, "Q2"),
            v2_l=_required(base_state.v2_l, "V2"),
            q3_l_h=_required(base_state.q3_l_h, "Q3"),
            v3_l=_required(base_state.v3_l, "V3"),
        )
        return lambda dt, inf_h: a1 * math.exp(-alpha * dt) + b1 * math.exp(-beta * dt) + g1 * math.exp(-gamma * dt)

    def _single(dt: float, inf_h: float | None, *, unit_dose_mg: float = 1.0) -> float:
        work = base_state.copy()
        work.dose_mg = unit_dose_mg
        if inf_h is not None:
            work.infusion_h = inf_h
        return _concentration_mg_l(work, dt)

    return _single


def _superposition_concentration(
    base_state: _State,
    events: list[_NormalizedDose],
    time_h: float,
    *,
    strict_before_bolus: bool = False,
) -> float:
    unit_fn = _unit_response_fn(base_state)
    total = 0.0
    for item in events:
        if strict_before_bolus and item.infusion_h is None and item.time_h >= time_h:
            continue
        if item.time_h > time_h:
            break
        dt = time_h - item.time_h
        if strict_before_bolus and dt == 0.0:
            continue
        total += item.dose_mg * unit_fn(dt, item.infusion_h)
    return total


def _breakpoints(events: list[_NormalizedDose], horizon: float) -> list[float]:
    raw = {0.0, horizon}
    for item in events:
        if item.time_h <= horizon:
            raw.add(item.time_h)
        if item.infusion_h is not None:
            end = item.time_h + item.infusion_h
            if end <= horizon + 1e-12:
                raw.add(min(end, horizon))
    return sorted(raw)


def _schedule_cmax_tmax(
    base_state: _State,
    events: list[_NormalizedDose],
    horizon: float,
) -> tuple[float, float]:
    if base_state.model_id in {MODEL_IV_BOLUS, MODEL_TWO_COMPARTMENT, MODEL_THREE_COMPARTMENT}:
        candidates = sorted({item.time_h for item in events if item.time_h <= horizon})
        if not candidates:
            return 0.0, 0.0
        best_t = candidates[0]
        best_c = _superposition_concentration(base_state, events, best_t)
        for cand in candidates[1:]:
            val = _superposition_concentration(base_state, events, cand)
            if val > best_c:
                best_c = val
                best_t = cand
        return best_c, best_t

    if base_state.model_id == MODEL_IV_INFUSION:
        # On constant-input subintervals between breakpoints, C(t) approaches R_total/CL
        # monotonically, so maxima occur only at {t_k} U {t_k + T_k}.
        pts = _breakpoints(events, horizon)
        best_t = pts[0]
        best_c = _superposition_concentration(base_state, events, best_t)
        for cand in pts[1:]:
            val = _superposition_concentration(base_state, events, cand)
            if val > best_c:
                best_c = val
                best_t = cand
        return best_c, best_t

    # Extravascular: piecewise smooth curves per dose interval.
    pts = _breakpoints(events, horizon)
    best_t = pts[0]
    best_c = _superposition_concentration(base_state, events, best_t)
    phi = 0.5 * (math.sqrt(5.0) - 1.0)
    for left, right in zip(pts[:-1], pts[1:], strict=True):
        if right <= left:
            continue
        steps = 250
        samples = [left + (right - left) * i / steps for i in range(steps + 1)]
        vals = [_superposition_concentration(base_state, events, t) for t in samples]
        peak_i = max(range(len(samples)), key=lambda i: (vals[i], -samples[i]))
        a = samples[max(0, peak_i - 1)]
        b = samples[min(steps, peak_i + 1)]
        c1 = b - phi * (b - a)
        c2 = a + phi * (b - a)
        f1 = _superposition_concentration(base_state, events, c1)
        f2 = _superposition_concentration(base_state, events, c2)
        for _ in range(50):
            if f1 > f2:
                b = c2
                c2, f2 = c1, f1
                c1 = b - phi * (b - a)
                f1 = _superposition_concentration(base_state, events, c1)
            else:
                a = c1
                c1, f1 = c2, f2
                c2 = a + phi * (b - a)
                f2 = _superposition_concentration(base_state, events, c2)
        t_cand = 0.5 * (a + b)
        c_cand = _superposition_concentration(base_state, events, t_cand)
        if c_cand > best_c:
            best_c = c_cand
            best_t = t_cand
    return best_c, best_t


def _schedule_time_above(
    base_state: _State,
    events: list[_NormalizedDose],
    threshold_mg_l: float,
    half_life_h: float,
    cmax: float,
) -> float:
    if threshold_mg_l >= cmax:
        return 0.0
    last_end = max(item.time_h + (item.infusion_h or 0.0) for item in events)
    tau_decay = half_life_h / math.log(2.0)
    tail = last_end + tau_decay * math.log(max(cmax / threshold_mg_l, 1.0)) + 1.0
    for _ in range(30):
        if _superposition_concentration(base_state, events, tail) <= threshold_mg_l:
            break
        tail = last_end + 2.0 * (tail - last_end)
    else:
        raise AnalysisError("The simulated concentration did not decay below the declared threshold.")

    breaks = _breakpoints(events, tail)
    total = 0.0
    n_sub = 400
    for left, right in zip(breaks[:-1], breaks[1:], strict=True):
        if right <= left:
            continue
        prev_t = left
        prev_c = _superposition_concentration(base_state, events, left)
        for step in range(1, n_sub + 1):
            curr_t = left + (right - left) * step / n_sub
            if step == n_sub:
                curr_c = _superposition_concentration(base_state, events, right, strict_before_bolus=True)
            else:
                curr_c = _superposition_concentration(base_state, events, curr_t)
            if prev_c >= threshold_mg_l and curr_c >= threshold_mg_l:
                total += curr_t - prev_t
            elif prev_c >= threshold_mg_l and curr_c < threshold_mg_l:
                t_cross = _bisect_crossing(
                    base_state, events, prev_t, curr_t, threshold_mg_l, falling=True, is_end=step == n_sub
                )
                total += t_cross - prev_t
            elif prev_c < threshold_mg_l and curr_c >= threshold_mg_l:
                t_cross = _bisect_crossing(
                    base_state, events, prev_t, curr_t, threshold_mg_l, falling=False, is_end=step == n_sub
                )
                total += curr_t - t_cross
            prev_t = curr_t
            prev_c = curr_c
    return total


def _bisect_crossing(
    base_state: _State,
    events: list[_NormalizedDose],
    left: float,
    right: float,
    threshold: float,
    *,
    falling: bool,
    is_end: bool,
) -> float:
    lo, hi = left, right
    for _ in range(70):
        mid = 0.5 * (lo + hi)
        val = _superposition_concentration(base_state, events, mid)
        above = val >= threshold
        if (above and falling) or (not above and not falling):
            lo = mid
        else:
            hi = mid
    if is_end and abs(hi - right) <= 1e-12:
        return right
    return 0.5 * (lo + hi)


def _schedule_assumptions(
    request: ScheduleExposureRequest,
    base_state: _State,
    events: list[_NormalizedDose],
) -> list[str]:
    notes = [
        f"Linear superposition of {len(events)} explicit scheduled doses (possibly unequal amounts or intervals).",
        "The curve uses caller-declared PK parameters and was not estimated from study observations.",
        "Steady state is not evaluated for an explicit irregular dosing schedule.",
        "Bioavailability, protein binding, and interindividual covariance were not inferred.",
    ]
    if request.model_id == MODEL_EXTRAVASCULAR:
        notes.append("Bioavailability is unknown, so clearance and volume remain CL/F and V/F.")
    if request.model_id == MODEL_IV_INFUSION:
        notes.append("Each scheduled dose uses its declared zero-order infusion duration.")
    if request.model_id in {MODEL_TWO_COMPARTMENT, MODEL_THREE_COMPARTMENT}:
        notes.append("The reported concentration is the central compartment. Peripheral concentration is omitted.")
    if base_state.cl_l_h or base_state.clf_l_h:
        notes.append("AUC_inf equals total scheduled dose divided by clearance (or CL/F).")
    if request.n_draws == 0:
        notes.append("No parameter uncertainty was propagated.")
    else:
        varied = ", ".join(f"{name} CV={cv:g}" for name, cv in sorted(request.parameter_cvs.items()))
        notes.append(
            f"{request.n_draws} lognormal draws (seed {request.seed}) perturbed {varied}. "
            + (
                "Correlation is on the log-parameter scale and is not a population posterior. "
                if request.parameter_correlation
                else "Draws are independent, so this is not a covariance matrix. "
            )
            + "Parameters without a CV stayed fixed."
        )
    return notes
