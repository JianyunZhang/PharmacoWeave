"""Draw the scored concentrations or the explicitly requested time points in a mechanistic result bundle."""

from pharmacoweave.population_pk.mixed import PopulationFit
from pharmacoweave.reporting.figures import PredictedPoint, goodness_of_fit_svg


def record_figure(record: object) -> str | None:
    if isinstance(record, PopulationFit):
        fitted = [
            PredictedPoint(p.subject_id, p.time_h, p.observed_mg_l, p.conditional_mg_l)
            for p in record.points
            if p.conditional_mg_l is not None
        ]
        return (
            goodness_of_fit_svg(fitted, title="Observed vs subject-conditional fitted concentrations")
            if fitted
            else None
        )
    return None
