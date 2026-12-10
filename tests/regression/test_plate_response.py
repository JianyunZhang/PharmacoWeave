from pathlib import Path

import pytest

from pharmacoweave.errors import IngestError
from pharmacoweave.pd_models.plate_response import PlateProtocol, fit_plate_response, read_plate_assay

DATA = Path(__file__).resolve().parents[2] / "examples/data/plate_response"


@pytest.fixture
def assay():
    protocol = PlateProtocol.model_validate_json((DATA / "protocol.json").read_bytes())
    return read_plate_assay(protocol, DATA / "layout.csv", DATA / "readings.csv")


def test_relative_midpoints_match_independent_generating_curves(assay):
    result = fit_plate_response(assay)
    assert (result.n_experiments, result.n_estimated) == (2, 2)
    assert [r.potency for r in result.runs] == pytest.approx([3.0, 12.0], rel=1e-8)
    assert result.geometric_mean_potency == pytest.approx(6.0)
    for run in result.runs:
        assert run.bottom == pytest.approx(5) and run.top == pytest.approx(95)
        assert len(run.points) == 9 and all(p.n_wells == 2 for p in run.points)
        assert all(p.fitted_percent == pytest.approx(p.median_percent, abs=1e-7) for p in run.points)
    repeated = [w.model_copy(update={"plate_id": "P2"}) for w in assay.wells if w.experiment_id == "run-A"]
    extended = fit_plate_response(assay.model_copy(update={"wells": assay.wells + repeated}))
    assert extended.n_experiments == 2 and extended.geometric_mean_potency == pytest.approx(6)
    assert all(p.n_wells == 4 for p in extended.runs[0].points)


def test_failed_controls_and_an_unresolved_range_keep_raw_wells(assay):
    wells = []
    for w in assay.wells:
        if w.experiment_id == "run-A" and w.role == "positive":
            w = w.model_copy(update={"signal": 1000.0})
        if w.experiment_id == "run-B" and w.concentration is not None and w.concentration > 0.3:
            w = w.model_copy(update={"signal": None})
        wells.append(w)
    result = fit_plate_response(assay.model_copy(update={"wells": wells}))
    assert result.n_estimated == 0 and result.geometric_mean_potency is None
    assert result.plates[0].reason == "control_separation_or_polarity"
    assert result.runs[1].reason == "fewer_than_five_distinct_concentrations"
    assert len(result.assay.wells) == len(assay.wells)
    # Six distinct levels entirely below the midpoint of a partial curve.
    limited = [
        w for w in assay.wells if w.experiment_id == "run-B" and (w.concentration is None or w.concentration <= 10)
    ]
    short = fit_plate_response(assay.model_copy(update={"wells": limited}))
    assert short.n_experiments == 1 and short.n_estimated == 0 and short.runs[0].reason


def test_layout_join_rejects_unmapped_or_duplicate_readings_and_duplicate_layout(assay, tmp_path):
    raw = tmp_path / "raw.csv"
    text = (DATA / "readings.csv").read_text()
    for row, error in [("run-A,P1,A1,999", "Duplicate"), ("run-X,P1,A1,999", "no plate map")]:
        raw.write_text(text.rstrip() + "\n" + row + "\n")
        with pytest.raises(IngestError, match=error):
            read_plate_assay(assay.protocol, DATA / "layout.csv", raw)
    layout = tmp_path / "layout.csv"
    layout.write_text((DATA / "layout.csv").read_text().rstrip() + "\nrun-A,P1,A1,negative,\n")
    with pytest.raises(ValueError, match="Duplicate well"):
        read_plate_assay(assay.protocol, layout, DATA / "readings.csv")
