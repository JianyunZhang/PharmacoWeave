"""Five-pool Friberg myelosuppression model with transit delay and endogenous feedback."""

import math
from typing import Literal

import numpy as np
from pydantic import Field, model_validator
from scipy.integrate import solve_ivp

from pharmacoweave.core.entities import FiniteFloat, PositiveFloat, Record
from pharmacoweave.errors import AnalysisError
from pharmacoweave.simulation.scenario import MechanisticScenario


class ExposureInterval(Record):
    start_h: FiniteFloat = Field(ge=0)
    end_h: PositiveFloat
    concentration_mg_l: FiniteFloat = Field(ge=0)


class MarrowScenario(MechanisticScenario):
    baseline_1e9_l: PositiveFloat
    mean_transit_time_h: PositiveFloat
    feedback_exponent: FiniteFloat = Field(ge=0)
    emax: FiniteFloat = Field(ge=0, le=1)
    ec50_mg_l: PositiveFloat
    exposures: list[ExposureInterval] = Field(min_length=1)

    @model_validator(mode="after")
    def full_exposure(self):
        start = 0.0
        for interval in self.exposures:
            if interval.start_h != start or interval.end_h <= start:
                raise ValueError("Exposure intervals must be contiguous from zero with positive durations.")
            start = interval.end_h
        if self.times_h[-1] > start:
            raise ValueError("Requested times extend beyond the supplied concentration history.")
        return self


class MarrowPoint(Record):
    time_h: FiniteFloat
    proliferating: PositiveFloat
    transit: tuple[PositiveFloat, PositiveFloat, PositiveFloat]
    circulating: PositiveFloat


class MarrowResult(Record):
    schema_name: Literal["pharmacoweave-feedback-myelopoiesis"] = "pharmacoweave-feedback-myelopoiesis"
    schema_version: Literal["1"] = "1"
    request: MarrowScenario
    curve: list[MarrowPoint]
    evidence_grade: Literal["predicted"] = "predicted"
    constitutes_dosing_recommendation: Literal[False] = False


def simulate_myelosuppression(request: MarrowScenario) -> MarrowResult:
    """Solve on log relative counts with equilibrium initial conditions and explicit step exposures."""
    k = 4.0 / request.mean_transit_time_h
    state = np.zeros(5)
    times = np.asarray(request.times_h)
    states = []
    if times[0] == 0:
        states.append(state.copy())
    for interval in request.exposures:
        end = min(interval.end_h, times[-1])
        if end <= interval.start_h:
            break
        concentration = interval.concentration_mg_l
        inhibition = request.emax * concentration / (request.ec50_mg_l + concentration)
        requested = times[(times > interval.start_h) & (times <= end)]
        grid = np.unique(np.append(requested, end))

        def ode(_, y, drug_effect=inhibition):
            production = (1 - drug_effect) * math.exp(-request.feedback_exponent * y[-1])
            return k * np.r_[production - 1, np.expm1(y[:-1] - y[1:])]

        try:
            with np.errstate(over="raise", invalid="raise"):
                sol = solve_ivp(
                    ode, (interval.start_h, end), state, t_eval=grid, method="DOP853", rtol=1e-10, atol=1e-12
                )
        except (ArithmeticError, ValueError) as exc:
            raise AnalysisError("Marrow feedback dynamics exceeded numerical range.") from exc
        if not sol.success or not np.isfinite(sol.y).all():
            raise AnalysisError(f"Marrow integration failed: {sol.message}")
        states.extend(sol.y[:, : len(requested)].T)
        state = sol.y[:, -1]
    curve = []
    for time, log_state in zip(times, states, strict=True):
        values = np.exp(log_state) * request.baseline_1e9_l
        if not np.isfinite(values).all() or min(values) <= 0:
            raise AnalysisError("Marrow states are outside the positive representable range.")
        curve.append(
            MarrowPoint(time_h=time, proliferating=values[0], transit=tuple(values[1:4]), circulating=values[4])
        )
    return MarrowResult(request=request, curve=curve)
