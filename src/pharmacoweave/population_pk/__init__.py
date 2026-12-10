"""Population summaries of finished individual estimates, and a reader for caller-supplied tables.

A typed PopulationDesign fits a shared-rate random-intercept PK model to subject observations.
``summarize_log_parameters`` does not refit data and does not weight by the standard error.
``summarize_weighted_log_parameters`` weights the log estimates by that standard error.
``load_population_result_table`` starts no subprocess.
"""

from pharmacoweave.core.roadmap import status
from pharmacoweave.core.study import PharmacologyStudy
from pharmacoweave.errors import PlannedCapabilityError
from pharmacoweave.population_pk.mixed import PopulationDesign, PopulationFit, fit_population_pk
from pharmacoweave.population_pk.results import (
    PopulationResultRow,
    PopulationResultTable,
    load_population_result_table,
)
from pharmacoweave.population_pk.two_stage import (
    IndividualParameterEstimate,
    LogParameterSummary,
    summarize_log_parameters,
    summarize_weighted_log_parameters,
)

STATUS = status("population_pk")

__all__ = [
    "PopulationDesign",
    "PopulationFit",
    "fit_population_pk",
    "IndividualParameterEstimate",
    "LogParameterSummary",
    "PopulationResultRow",
    "PopulationResultTable",
    "STATUS",
    "load_population_result_table",
    "run_in_process",
    "summarize_log_parameters",
    "summarize_weighted_log_parameters",
]


def run_in_process(study: object = None, design: object = None, *args: object, **kwargs: object) -> PopulationFit:
    """Fit the supported one-compartment mixed model to a registered study."""
    if isinstance(study, PharmacologyStudy) and isinstance(design, PopulationDesign) and not args and not kwargs:
        return fit_population_pk(study, design)

    raise PlannedCapabilityError(
        module="population_pk",
        phase="P4",
        detail=(
            "Supply a registered study and PopulationDesign for exact marginal likelihood. "
            "summarize_log_parameters and summarize_weighted_log_parameters summarize existing individual "
            "estimates and are not posteriors. "
            "describe_engine('nlmixr2') records the license; supported_backends() does not include it."
        ),
    )
