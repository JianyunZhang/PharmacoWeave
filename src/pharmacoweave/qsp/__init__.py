"""Turnover responses and a five-pool feedback model driven by a supplied exposure history."""

from pharmacoweave.core.roadmap import status
from pharmacoweave.errors import PlannedCapabilityError
from pharmacoweave.qsp.concentration_turnover import (
    ConcentrationTurnoverSimulation,
    simulate_concentration_driven_turnover,
)
from pharmacoweave.qsp.inhibited_turnover import (
    InhibitedTurnoverSimulation,
    simulate_constant_inhibition_turnover,
)
from pharmacoweave.qsp.myelosuppression import MarrowResult, MarrowScenario, simulate_myelosuppression
from pharmacoweave.qsp.turnover import TurnoverSimulation, simulate_linear_turnover

STATUS = status("qsp")

__all__ = [
    "MarrowResult",
    "MarrowScenario",
    "simulate_myelosuppression",
    "STATUS",
    "ConcentrationTurnoverSimulation",
    "InhibitedTurnoverSimulation",
    "TurnoverSimulation",
    "run_in_process",
    "simulate_concentration_driven_turnover",
    "simulate_constant_inhibition_turnover",
    "simulate_linear_turnover",
]


def run_in_process(request: object = None, *args: object, **kwargs: object) -> MarrowResult:
    """Evaluate the registered transit/feedback scenario."""
    if isinstance(request, MarrowScenario) and not args and not kwargs:
        return simulate_myelosuppression(request)
    raise PlannedCapabilityError(
        module="qsp",
        phase="P4",
        detail=(
            "Supply a MarrowScenario for the five-pool transit/feedback model. Other network topologies require "
            "their own validated equations and inputs."
        ),
    )
