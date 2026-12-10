"""Draw the scored concentrations or the explicitly requested time points in a mechanistic result bundle."""

from math import ceil
from xml.sax.saxutils import escape

from pharmacoweave.pbpk.perfusion import DynamicPerfusionResult
from pharmacoweave.population_pk.mixed import PopulationFit
from pharmacoweave.qsp.myelosuppression import MarrowResult
from pharmacoweave.reporting.figures import PredictedPoint, _frame, goodness_of_fit_svg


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
    series: dict[str, list[float]]
    if isinstance(record, DynamicPerfusionResult):
        times = record.request.times_h
        series = {
            name: [point.concentrations_mg_l[name] for point in record.curve]
            for name in record.curve[0].concentrations_mg_l
        }
        title, unit = "Predicted perfusion-limited distribution", "Concentration (mg/L)"
    elif isinstance(record, MarrowResult):
        times = record.request.times_h
        series = {
            "Proliferating": [p.proliferating for p in record.curve],
            **{f"Transit {i + 1}": [p.transit[i] for p in record.curve] for i in range(3)},
            "Circulating": [p.circulating for p in record.curve],
        }
        title, unit = "Predicted transit and feedback response", "Cell pool (10⁹/L)"
    else:
        return None
    width, height = 680, 330
    xmax = max(times[-1], 1e-9)
    ymax = max(max(values) for values in series.values()) * 1.05 or 1
    frame = _frame(
        width,
        height,
        x_max=xmax,
        y_min=0,
        y_max=ymax,
        x_label="Time (h)",
        y_label=unit,
        title=title,
        desc="Lines join the supplied output times. Values are model predictions.",
    )
    palette = ("#096e78", "#c46320", "#3e5089", "#904777", "#49834d", "#876c24", "#535d5f")
    legend = []
    for i, (name, values) in enumerate(series.items()):
        color = palette[i % len(palette)]
        pts = [(frame.x_of(x), frame.y_of(y)) for x, y in zip(times, values, strict=True)]
        coordinates = " ".join(f"{x:.2f},{y:.2f}" for x, y in pts)
        frame.parts.append(f'<polyline fill="none" stroke="{color}" stroke-width="1.8" points="{coordinates}"/>')
        for (x, y), time, v in zip(pts, times, values, strict=True):
            frame.parts.append(
                f'<circle r="2.7" cx="{x:.2f}" cy="{y:.2f}" fill="{color}">'
                f"<title>{escape(name)} · {time:g} h · {v:.5g}</title></circle>"
            )
        legend.append(
            f'<text x="{32 + (i % 3) * 212}" y="{height + 13 + 18 * (i // 3)}" fill="{color}" '
            f'font-family="sans-serif" font-size="12">{escape(name)}</text>'
        )
    for i in range(5):
        x, y = xmax * i / 4, ymax * i / 4
        frame.parts.append(
            f'<text x="{frame.x_of(x):.2f}" y="{height - 33}" text-anchor="middle" font-size="10">{x:.3g}</text>'
        )
        frame.parts.append(
            f'<text x="{frame.left - 4}" y="{frame.y_of(y):.2f}" text-anchor="end" font-size="10">{y:.3g}</text>'
        )
    outer_h = height + 18 * ceil(len(series) / 3) + 8
    return "\n".join(
        [
            f'<svg xmlns="http://www.w3.org/2000/svg" viewBox="0 0 {width} {outer_h}">',
            *frame.parts,
            "</svg>",
            *legend,
            "</svg>",
        ]
    )
