"""Exploratory single-dose, repeated-dose, steady-state, and explicit-schedule exposure simulation.

Importing this module does not run an analysis and does not start an external engine.
"""

from pharmacoweave.core.roadmap import status
from pharmacoweave.simulation.exposure import (
    dosing_recommendation,
    human_starting_dose_from_simulation,
    refuse_unscoped_design,
    simulate_exposure,
)
from pharmacoweave.simulation.schedule import (
    ScheduledDose,
    ScheduleExposureRequest,
    ScheduleExposureResult,
    schedule_from_study_subject,
    simulate_explicit_dosing_schedule,
)

STATUS = status("simulation")

__all__ = [
    "STATUS",
    "ScheduleExposureRequest",
    "ScheduleExposureResult",
    "ScheduledDose",
    "dosing_recommendation",
    "human_starting_dose_from_simulation",
    "refuse_unscoped_design",
    "schedule_from_study_subject",
    "simulate_explicit_dosing_schedule",
    "simulate_exposure",
]
