"""Dynamic blood-flow-limited distribution with pulmonary circulation and optional portal return."""

from typing import Literal

import numpy as np
from pydantic import Field
from scipy.linalg import expm

from pharmacoweave.core.entities import FiniteFloat, PositiveFloat, Record
from pharmacoweave.core.units import convert
from pharmacoweave.errors import AnalysisError
from pharmacoweave.pbpk.physiology_table import PhysiologyTable, validate_physiology_table
from pharmacoweave.simulation.scenario import MechanisticScenario


class PerfusionScenario(MechanisticScenario):
    table: PhysiologyTable
    venous_volume_l: PositiveFloat
    arterial_volume_l: PositiveFloat
    lung_volume_l: PositiveFloat
    lung_partition: PositiveFloat
    dose_mg: PositiveFloat
    liver: str
    portal_tissues: list[str]
    hepatic_capacity_l_h: FiniteFloat = Field(ge=0)


class PerfusionPoint(Record):
    time_h: FiniteFloat
    amounts_mg: dict[str, FiniteFloat]
    concentrations_mg_l: dict[str, FiniteFloat]
    eliminated_mg: FiniteFloat


class DynamicPerfusionResult(Record):
    schema_name: Literal["pharmacoweave-dynamic-perfusion"] = "pharmacoweave-dynamic-perfusion"
    schema_version: Literal["1"] = "1"
    request: PerfusionScenario
    curve: list[PerfusionPoint]
    max_mass_balance_error_mg: FiniteFloat
    evidence_grade: Literal["predicted"] = "predicted"
    constitutes_dosing_recommendation: Literal[False] = False


def simulate_perfusion(request: PerfusionScenario) -> DynamicPerfusionResult:
    """IV bolus into venous blood. All partitions refer to total tissue over whole blood."""
    table = request.table
    validate_physiology_table(table)
    tissues = [t.tissue_name for t in table.tissues]
    canonical_names = {name.strip().casefold() for name in tissues}
    if (
        "" in canonical_names
        or len(canonical_names) != len(tissues)
        or {"arterial", "venous", "lung", "eliminated"}.intersection(canonical_names)
    ):
        raise AnalysisError("Systemic tissues must be distinct from circulation and elimination compartments.")
    if any(t.partition_unit not in {"1", "ratio", "fold", "fraction", "%", "pct", "percent"} for t in table.tissues):
        raise AnalysisError("Tissue:blood partition coefficients must use an explicit dimensionless ratio scale.")
    portal = set(request.portal_tissues)
    if request.liver not in tissues or request.liver in portal or portal.difference(tissues):
        raise AnalysisError("Liver and each non-hepatic portal donor must identify a registered systemic tissue.")
    if len(portal) != len(request.portal_tissues):
        raise AnalysisError("Portal tissue identifiers must be unique.")
    names = ["venous", "arterial", "lung", *tissues]
    volume = [
        request.venous_volume_l,
        request.arterial_volume_l,
        request.lung_volume_l,
        *(convert(t.volume, t.volume_unit, "L") for t in table.tissues),
    ]
    partitions = [
        1.0,
        1.0,
        request.lung_partition,
        *(convert(t.partition_coefficient, t.partition_unit, "1") for t in table.tissues),
    ]
    flow = {t.tissue_name: convert(t.blood_flow, t.blood_flow_unit, "L/h") for t in table.tissues}
    cardiac = convert(table.cardiac_output, table.cardiac_output_unit, "L/h")
    index = {name: i for i, name in enumerate([*names, "eliminated"])}
    matrix = np.zeros((len(index), len(index)))

    def transfer(origin: str, target: str, litres_per_hour: float) -> None:
        j = index[origin]
        rate = litres_per_hour / (volume[j] * partitions[j])
        matrix[j, j] -= rate
        matrix[index[target], j] += rate

    transfer("venous", "lung", cardiac)
    transfer("lung", "arterial", cardiac)
    for name in tissues:
        transfer("arterial", name, flow[name])
        outflow = flow[name] + (sum(flow[t] for t in portal) if name == request.liver else 0)
        transfer(name, request.liver if name in portal else "venous", outflow)
    transfer(request.liver, "eliminated", request.hepatic_capacity_l_h)
    curve = []
    errors = []
    for time in request.times_h:
        amounts = expm(matrix * time)[:, index["venous"]] * request.dose_mg
        tolerance = request.dose_mg * 1e-8
        error = abs(float(amounts.sum()) - request.dose_mg)
        if not np.isfinite(amounts).all() or error > tolerance or amounts.min() < -tolerance:
            raise AnalysisError("Dynamic perfusion failed its mass-balance or nonnegativity check.")
        errors.append(error)
        amounts = np.maximum(amounts, 0)
        curve.append(
            PerfusionPoint(
                time_h=time,
                amounts_mg=dict(zip(names, amounts[:-1], strict=True)),
                concentrations_mg_l=dict(zip(names, amounts[:-1] / volume, strict=True)),
                eliminated_mg=float(amounts[-1]),
            )
        )
    return DynamicPerfusionResult(request=request, curve=curve, max_mass_balance_error_mg=max(errors))
