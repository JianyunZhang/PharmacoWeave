"""Explicit physiology, tissue steady state and dynamic perfusion-limited scenarios."""

from pharmacoweave.core.roadmap import status
from pharmacoweave.errors import PlannedCapabilityError
from pharmacoweave.pbpk.perfusion import DynamicPerfusionResult, PerfusionScenario, simulate_perfusion
from pharmacoweave.pbpk.physiology_table import (
    PhysiologyTable,
    PhysiologyTableCheck,
    validate_physiology_table,
)
from pharmacoweave.pbpk.steady_state import SteadyStatePbpk, steady_state_one_tissue

STATUS = status("pbpk")

__all__ = [
    "DynamicPerfusionResult",
    "PerfusionScenario",
    "PhysiologyTable",
    "PhysiologyTableCheck",
    "STATUS",
    "SteadyStatePbpk",
    "run_in_process",
    "steady_state_one_tissue",
    "simulate_perfusion",
    "validate_physiology_table",
]


def run_in_process(request: object = None, *args: object, **kwargs: object) -> DynamicPerfusionResult:
    """Evaluate a typed perfusion scenario."""
    if isinstance(request, PerfusionScenario) and not args and not kwargs:
        return simulate_perfusion(request)
    raise PlannedCapabilityError(
        module="pbpk",
        phase="P4",
        detail=(
            "Supply a PerfusionScenario for the blood-flow-limited model. Other PBPK engines require separate adapters."
        ),
    )
