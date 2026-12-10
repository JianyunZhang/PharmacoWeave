"""Plate-control normalization and relative IC50/EC50 from independent assay runs."""

from __future__ import annotations

import math
from collections import defaultdict
from pathlib import Path
from statistics import mean, median, stdev
from typing import Literal

import numpy as np
from pydantic import Field, model_validator
from scipy.optimize import least_squares
from scipy.special import expit

from pharmacoweave.core.entities import FiniteFloat, Identifier, PositiveFloat, Record
from pharmacoweave.core.evidence import SourceFile
from pharmacoweave.core.units import CONC_AMOUNT, CONC_MASS, parse_unit
from pharmacoweave.errors import IngestError
from pharmacoweave.ingestion.export_csv import read_csv_source


class PlateProtocol(Record):
    study_id: Identifier
    compound_id: Identifier
    method: str = Field(min_length=1)
    system: str = Field(min_length=1)
    readout_time_h: PositiveFloat | None = None
    readout_unit: str = Field(min_length=1)
    concentration_unit: str
    potency: Literal["IC50", "EC50"]
    positive_signal: Literal["higher", "lower"]
    min_z_prime: FiniteFloat = Field(default=0.5, le=1)

    @model_validator(mode="after")
    def concentration_axis(self) -> PlateProtocol:
        if parse_unit(self.concentration_unit).dimensions not in {CONC_MASS, CONC_AMOUNT}:
            raise ValueError("Plate concentrations require mass/volume or amount/volume units.")
        return self


class PlateWell(Record):
    experiment_id: Identifier
    plate_id: Identifier
    well: Identifier
    role: Literal["positive", "negative", "sample"]
    concentration: PositiveFloat | None
    signal: FiniteFloat | None

    @model_validator(mode="after")
    def axis(self) -> PlateWell:
        if (self.role == "sample") != (self.concentration is not None):
            raise ValueError("Sample wells require a positive concentration; controls have no test concentration.")
        return self


class PlateAssay(Record):
    protocol: PlateProtocol
    wells: list[PlateWell] = Field(min_length=1)
    sources: list[SourceFile] = Field(default_factory=list)

    @model_validator(mode="after")
    def unique_wells(self) -> PlateAssay:
        keys = [(w.experiment_id, w.plate_id, w.well) for w in self.wells]
        if len(set(keys)) != len(keys):
            raise ValueError("Duplicate well address within experiment and plate.")
        if {w.experiment_id for w in self.wells} != {w.experiment_id for w in self.wells if w.role == "sample"}:
            raise ValueError("Each independent experiment needs at least one test well on its plate map.")
        return self


def read_plate_assay(protocol: PlateProtocol, layout: Path, readings: Path) -> PlateAssay:
    """Match raw signals by experiment, plate and well. Missing readings remain on the plate map."""
    keys = ("experiment_id", "plate_id", "well")
    design, design_source = read_csv_source(layout, {*keys, "role", "concentration"}, "raw_plate_map")
    raw, raw_source = read_csv_source(readings, {*keys, "signal"}, "raw_plate_readings")
    signals = {}
    for row in raw:
        key = tuple(row[k] for k in keys)
        if key in signals:
            raise IngestError(f"Duplicate raw signal for well {key}.")
        signals[key] = row["signal"].strip() or None
    wells = []
    for row in design:
        key = tuple(row[k] for k in keys)
        wells.append(
            PlateWell.model_validate(
                {k: row[k] for k in keys}
                | {
                    "role": row["role"],
                    "concentration": row["concentration"].strip() or None,
                    "signal": signals.pop(key, None),
                }
            )
        )
    if signals:
        raise IngestError(f"Raw readings have no plate map entry: {next(iter(signals))}.")
    return PlateAssay(protocol=protocol, wells=wells, sources=[design_source, raw_source])


class PlateQC(Record):
    experiment_id: str
    plate_id: str
    negative_mean: FiniteFloat | None
    positive_mean: FiniteFloat | None
    z_prime: FiniteFloat | None
    reason: str | None
    normalized_percent: dict[str, FiniteFloat]


class ConcentrationPoint(Record):
    concentration: PositiveFloat
    median_percent: FiniteFloat
    n_wells: int
    fitted_percent: FiniteFloat | None = None


class RunPotency(Record):
    experiment_id: str
    points: list[ConcentrationPoint]
    potency: PositiveFloat | None = None
    bottom: FiniteFloat | None = None
    top: FiniteFloat | None = None
    hill: PositiveFloat | None = None
    rmse_percent: FiniteFloat | None = None
    reason: str | None = None


class PlateResponse(Record):
    schema_name: Literal["pharmacoweave-plate-response"] = "pharmacoweave-plate-response"
    schema_version: Literal["1"] = "1"
    assay: PlateAssay
    plates: list[PlateQC]
    runs: list[RunPotency]
    n_experiments: int
    n_estimated: int
    geometric_mean_potency: PositiveFloat | None
    evidence_grade: Literal["estimated"] = "estimated"


def _plate_qc(protocol: PlateProtocol, wells: list[PlateWell]) -> PlateQC:
    positive = [w.signal for w in wells if w.role == "positive" and w.signal is not None]
    negative = [w.signal for w in wells if w.role == "negative" and w.signal is not None]
    pos = mean(positive) if positive else None
    neg = mean(negative) if negative else None
    reason = None
    z = None
    normalized = {}
    if pos is None or neg is None or min(len(positive), len(negative)) < 2:
        reason = "insufficient_control_wells"
    elif pos == neg or ((pos > neg) != (protocol.positive_signal == "higher")):
        reason = "control_separation_or_polarity"
    else:
        z = 1 - 3 * (stdev(positive) + stdev(negative)) / abs(pos - neg)
        if z < protocol.min_z_prime:
            reason = "z_prime_below_threshold"
        else:
            normalized = {w.well: 100 * (w.signal - neg) / (pos - neg) for w in wells if w.signal is not None}
    return PlateQC(
        experiment_id=wells[0].experiment_id,
        plate_id=wells[0].plate_id,
        positive_mean=pos,
        negative_mean=neg,
        z_prime=z,
        reason=reason,
        normalized_percent=normalized,
    )


def _fit_run(experiment: str, values: dict[float, list[float]]) -> RunPotency:
    points = [
        ConcentrationPoint(concentration=c, median_percent=median(v), n_wells=len(v)) for c, v in sorted(values.items())
    ]

    def failed(reason: str) -> RunPotency:
        return RunPotency(experiment_id=experiment, points=points, reason=reason)

    if len(points) < 5:
        return failed("fewer_than_five_distinct_concentrations")
    x = np.log([p.concentration for p in points])
    if len(np.unique(x)) < 5:
        return failed("concentration_axis_has_insufficient_precision")
    y = np.array([p.median_percent for p in points])
    span = float(np.ptp(y))
    if span == 0 or y[-1] <= y[0]:
        return failed("flat_or_reversed_response")

    # bottom + amplitude * logistic(hill * (log concentration - log midpoint)).
    def curve(parameters):
        bottom, amplitude, midpoint, hill = parameters
        return bottom + amplitude * expit(hill * (x - midpoint))

    initial = [float(y.min()), span, float(np.median(x)), 1.0]
    fit = least_squares(
        lambda p: curve(p) - y,
        initial,
        x_scale="jac",
        max_nfev=2000,
        bounds=([-np.inf, 0, x[0], 0.05], [np.inf, np.inf, x[-1], 10]),
    )
    if not fit.success or np.any(fit.active_mask) or np.linalg.matrix_rank(fit.jac) < 4:
        return failed("unresolved_four_parameter_fit")
    bottom, amplitude, midpoint, hill = map(float, fit.x)
    fractions = expit(hill * (x - midpoint))
    predicted = curve(fit.x)
    rmse = float(np.sqrt(np.mean((predicted - y) ** 2)))
    # Explicit support criteria for a free-asymptote relative midpoint.
    if fractions[0] > 0.1 or fractions[-1] < 0.9 or sum(x < midpoint) < 2 or sum(x > midpoint) < 2:
        return failed("concentration_range_does_not_resolve_both_plateaus")
    if rmse > 0.15 * amplitude:
        return failed("residuals_large_relative_to_response_span")
    return RunPotency(
        experiment_id=experiment,
        potency=math.exp(midpoint),
        bottom=bottom,
        top=bottom + amplitude,
        hill=hill,
        rmse_percent=rmse,
        points=[p.model_copy(update={"fitted_percent": float(v)}) for p, v in zip(points, predicted, strict=True)],
    )


def fit_plate_response(assay: PlateAssay) -> PlateResponse:
    plates: dict[tuple[str, str], list[PlateWell]] = defaultdict(list)
    for well in assay.wells:
        plates[(well.experiment_id, well.plate_id)].append(well)
    values: dict[str, dict[float, list[float]]] = {}
    checks = []
    for (experiment, _), wells in sorted(plates.items()):
        qc = _plate_qc(assay.protocol, wells)
        checks.append(qc)
        doses = values.setdefault(experiment, {})
        for well in wells:
            if well.concentration is not None and well.well in qc.normalized_percent:
                doses.setdefault(well.concentration, []).append(qc.normalized_percent[well.well])
    runs = [_fit_run(experiment, doses) for experiment, doses in values.items()]
    logs = [math.log(r.potency) for r in runs if r.potency is not None]
    return PlateResponse(
        assay=assay,
        plates=checks,
        runs=runs,
        n_experiments=len(runs),
        n_estimated=len(logs),
        geometric_mean_potency=math.exp(mean(logs)) if logs else None,
    )
