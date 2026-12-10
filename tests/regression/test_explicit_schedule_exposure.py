"""Regression and contract checks for explicit irregular dosing schedules."""

from __future__ import annotations

import json
import math
from datetime import timedelta
from pathlib import Path

import pytest
from examples.iv_bolus_case import DOSE_TIME, EXAMPLE_DIR, build_study
from pydantic import ValidationError

from pharmacoweave.accepted_records import evaluate_accepted_record
from pharmacoweave.cli import main
from pharmacoweave.core.bundle_verify import verify_bundle
from pharmacoweave.core.entities import DoseEvent, Route
from pharmacoweave.errors import AnalysisError
from pharmacoweave.ingestion.tabular import write_study_directory
from pharmacoweave.simulation import (
    ScheduledDose,
    ScheduleExposureRequest,
    ScheduleExposureResult,
    schedule_from_study_subject,
    simulate_explicit_dosing_schedule,
)
from pharmacoweave.simulation.exposure import ExposureSimulationRequest, simulate_exposure

_REF_PATH = Path(__file__).with_name("explicit_schedule_exposure.json")


def _load_refs() -> dict[str, dict]:
    return json.loads(_REF_PATH.read_text(encoding="utf-8"))


def test_frozen_irregular_iv_bolus_schedule_and_time_above_threshold() -> None:
    ref = _load_refs()["iv_bolus_irregular"]
    request = ScheduleExposureRequest(
        simulation_id="SCHED-IV-IRREG",
        context_of_use="Exploratory research-use irregular IV bolus superposition.",
        model_id="one_compartment_iv_bolus",
        clearance=ref["clearance_l_h"],
        clearance_unit="L/h",
        volume=ref["volume_l"],
        volume_unit="L",
        schedule=[ScheduledDose.model_validate(item) for item in ref["schedule"]],
        times_h=ref["times_h"],
        threshold_concentration=ref["threshold_mg_l"],
        threshold_unit="mg/L",
    )
    result = simulate_explicit_dosing_schedule(request)

    assert result.schema_version == "0.1.0"
    assert result.regimen == "explicit_schedule"
    assert result.evidence_type == "predicted"
    assert result.constitutes_dosing_recommendation is False
    assert result.n_doses == len(ref["schedule"])
    assert result.total_dose_mg == pytest.approx(0.7, rel=1e-12, abs=1e-12)

    observed = [pt.concentration for pt in result.curve]
    assert observed == pytest.approx(ref["expected_concentrations_mg_l"], rel=1e-12, abs=1e-12)
    assert result.cmax == pytest.approx(ref["cmax_mg_l"], rel=1e-12, abs=1e-12)
    assert result.tmax_h == pytest.approx(ref["tmax_h"], rel=1e-12, abs=1e-12)
    assert result.auc_inf == pytest.approx(ref["auc_inf_mg_h_l"], rel=1e-12, abs=1e-12)
    assert result.time_above_threshold_h == pytest.approx(ref["time_above_threshold_h"], rel=1e-9, abs=1e-9)


def test_frozen_irregular_iv_infusion_and_extravascular_schedules() -> None:
    refs = _load_refs()

    inf_ref = refs["iv_infusion_irregular"]
    inf_res = simulate_explicit_dosing_schedule(
        ScheduleExposureRequest(
            simulation_id="SCHED-INF-IRREG",
            context_of_use="Exploratory research-use irregular IV infusion superposition.",
            model_id="one_compartment_iv_infusion",
            clearance=inf_ref["clearance_l_h"],
            clearance_unit="L/h",
            volume=inf_ref["volume_l"],
            volume_unit="L",
            schedule=[ScheduledDose.model_validate(item) for item in inf_ref["schedule"]],
            times_h=inf_ref["times_h"],
        )
    )
    assert [pt.concentration for pt in inf_res.curve] == pytest.approx(
        inf_ref["expected_concentrations_mg_l"], rel=1e-12, abs=1e-12
    )
    assert inf_res.cmax == pytest.approx(inf_ref["cmax_mg_l"], rel=1e-12, abs=1e-12)
    assert inf_res.tmax_h == pytest.approx(inf_ref["tmax_h"], rel=1e-12, abs=1e-12)
    assert inf_res.auc_inf == pytest.approx(inf_ref["auc_inf_mg_h_l"], rel=1e-12, abs=1e-12)

    ev_ref = refs["extravascular_irregular"]
    ev_res = simulate_explicit_dosing_schedule(
        ScheduleExposureRequest(
            simulation_id="SCHED-EV-IRREG",
            context_of_use="Exploratory research-use irregular extravascular superposition.",
            model_id="one_compartment_extravascular",
            ka=ev_ref["ka_per_h"],
            ka_unit="1/h",
            apparent_clearance=ev_ref["apparent_clearance_l_h"],
            apparent_clearance_unit="L/h",
            apparent_volume=ev_ref["apparent_volume_l"],
            apparent_volume_unit="L",
            schedule=[ScheduledDose.model_validate(item) for item in ev_ref["schedule"]],
            times_h=ev_ref["times_h"],
        )
    )
    param_names = {p.name: p.role for p in ev_res.parameters}
    assert {"ka", "CL_over_F", "V_over_F"} <= set(param_names)
    assert "clearance" not in param_names
    assert [pt.concentration for pt in ev_res.curve] == pytest.approx(
        ev_ref["expected_concentrations_mg_l"], rel=1e-12, abs=1e-12
    )
    assert ev_res.auc_inf == pytest.approx(ev_ref["auc_inf_mg_h_l"], rel=1e-12, abs=1e-12)


def test_single_dose_equivalence_and_multicompartment_linear_superposition() -> None:
    single_times = [0.0, 0.25, 0.5, 1.0, 2.0, 4.0, 8.0]
    models: list[dict[str, object]] = [
        {
            "model_id": "one_compartment_iv_bolus",
            "clearance": 1.2,
            "clearance_unit": "L/h",
            "volume": 6.0,
            "volume_unit": "L",
            "sched_extra": {},
            "single_extra": {},
        },
        {
            "model_id": "one_compartment_iv_infusion",
            "clearance": 1.2,
            "clearance_unit": "L/h",
            "volume": 6.0,
            "volume_unit": "L",
            "sched_extra": {"infusion_duration": 0.5, "infusion_duration_unit": "h"},
            "single_extra": {"infusion_duration": 0.5, "infusion_duration_unit": "h"},
        },
        {
            "model_id": "one_compartment_extravascular",
            "ka": 1.4,
            "ka_unit": "1/h",
            "apparent_clearance": 2.0,
            "apparent_clearance_unit": "L/h",
            "apparent_volume": 10.0,
            "apparent_volume_unit": "L",
            "sched_extra": {},
            "single_extra": {},
        },
        {
            "model_id": "two_compartment_iv_bolus",
            "clearance": 1.5,
            "clearance_unit": "L/h",
            "central_volume": 5.0,
            "central_volume_unit": "L",
            "intercompartmental_clearance": 0.8,
            "intercompartmental_clearance_unit": "L/h",
            "peripheral_volume": 8.0,
            "peripheral_volume_unit": "L",
            "sched_extra": {},
            "single_extra": {},
        },
        {
            "model_id": "three_compartment_iv_bolus",
            "clearance": 1.5,
            "clearance_unit": "L/h",
            "central_volume": 4.0,
            "central_volume_unit": "L",
            "intercompartmental_clearance": 1.0,
            "intercompartmental_clearance_unit": "L/h",
            "peripheral_volume": 5.0,
            "peripheral_volume_unit": "L",
            "q3": 0.4,
            "q3_unit": "L/h",
            "peripheral_volume_3": 12.0,
            "peripheral_volume_3_unit": "L",
            "sched_extra": {},
            "single_extra": {},
        },
    ]

    for spec in models:
        common = {k: v for k, v in spec.items() if k not in {"sched_extra", "single_extra"}}
        single_req = ExposureSimulationRequest.model_validate(
            {
                "simulation_id": "SINGLE-EQ",
                "context_of_use": "Exploratory single-dose check for schedule equivalence.",
                "dose": 25.0,
                "dose_unit": "mg",
                "times_h": single_times,
                **common,
                **spec["single_extra"],  # type: ignore[dict-item]
            }
        )
        sched_req = ScheduleExposureRequest.model_validate(
            {
                "simulation_id": "SCHED-EQ",
                "context_of_use": "Exploratory single-dose check for schedule equivalence.",
                "schedule": [{"time_h": 0.0, "dose": 25.0, "dose_unit": "mg", **spec["sched_extra"]}],  # type: ignore[arg-type]
                "times_h": single_times,
                **common,
            }
        )
        single_res = simulate_exposure(single_req)
        sched_res = simulate_explicit_dosing_schedule(sched_req)
        assert [pt.concentration for pt in sched_res.curve] == pytest.approx(
            [pt.concentration for pt in single_res.curve], rel=1e-12, abs=1e-12
        )
        assert sched_res.cmax == pytest.approx(single_res.cmax, rel=1e-12, abs=1e-12)
        assert sched_res.auc_inf == pytest.approx(single_res.auc_inf, rel=1e-12, abs=1e-12)
        assert sched_res.half_life_h == pytest.approx(single_res.half_life_h, rel=1e-12, abs=1e-12)

    three_c_sched = simulate_explicit_dosing_schedule(
        ScheduleExposureRequest(
            simulation_id="SCHED-3C",
            context_of_use="Exploratory multi-dose 3c linear superposition check.",
            model_id="three_compartment_iv_bolus",
            clearance=1.5,
            clearance_unit="L/h",
            central_volume=4.0,
            central_volume_unit="L",
            intercompartmental_clearance=1.0,
            intercompartmental_clearance_unit="L/h",
            peripheral_volume=5.0,
            peripheral_volume_unit="L",
            q3=0.4,
            q3_unit="L/h",
            peripheral_volume_3=12.0,
            peripheral_volume_3_unit="L",
            schedule=[
                ScheduledDose(time_h=0.0, dose=12.0, dose_unit="mg"),
                ScheduledDose(time_h=3.0, dose=18.0, dose_unit="mg"),
                ScheduledDose(time_h=7.5, dose=30.0, dose_unit="mg"),
            ],
            times_h=[0.0, 3.0, 7.5, 12.0, 24.0],
        )
    )
    assert three_c_sched.auc_inf == pytest.approx(60.0 / 1.5, rel=1e-12, abs=1e-12)


def test_correlated_lognormal_bands_and_validation_rejections() -> None:
    req = ScheduleExposureRequest(
        simulation_id="SCHED-CORR",
        context_of_use="Exploratory schedule simulation with correlated parameter uncertainty.",
        model_id="one_compartment_iv_bolus",
        clearance=1.0,
        clearance_unit="L/h",
        volume=10.0,
        volume_unit="L",
        schedule=[
            ScheduledDose(time_h=0.0, dose=50.0, dose_unit="mg"),
            ScheduledDose(time_h=3.0, dose=25.0, dose_unit="mg"),
            ScheduledDose(time_h=10.0, dose=75.0, dose_unit="mg"),
        ],
        time_end_h=24.0,
        n_times=25,
        parameter_cvs={"clearance": 0.25, "volume": 0.2},
        parameter_correlation={"clearance|volume": 0.6},
        n_draws=200,
        seed=42,
    )
    res_a = simulate_explicit_dosing_schedule(req)
    res_b = simulate_explicit_dosing_schedule(req)
    assert res_a.model_dump() == res_b.model_dump()
    assert res_a.cmax_p05 is not None and res_a.cmax_p50 is not None and res_a.cmax_p95 is not None
    assert res_a.cmax_p05 <= res_a.cmax_p50 <= res_a.cmax_p95
    assert res_a.auc_inf_p05 is not None and res_a.auc_inf_p50 is not None and res_a.auc_inf_p95 is not None
    assert res_a.auc_inf_p05 <= res_a.auc_inf_p50 <= res_a.auc_inf_p95
    for pt in res_a.curve:
        assert pt.p05 is not None and pt.p50 is not None and pt.p95 is not None
        assert math.isfinite(pt.p05) and pt.p05 <= pt.p50 <= pt.p95

    with pytest.raises(ValidationError):
        ScheduleExposureRequest(
            simulation_id="BAD-SS",
            context_of_use="Rejected steady state on irregular schedule.",
            model_id="one_compartment_iv_bolus",
            clearance=1.0,
            clearance_unit="L/h",
            volume=10.0,
            volume_unit="L",
            schedule=[ScheduledDose(time_h=0.0, dose=10.0, dose_unit="mg")],
            steady_state=True,
            time_end_h=10.0,
        )

    with pytest.raises(ValidationError):
        ScheduleExposureRequest(
            simulation_id="BAD-ORDER",
            context_of_use="Rejected unsorted schedule times.",
            model_id="one_compartment_iv_bolus",
            clearance=1.0,
            clearance_unit="L/h",
            volume=10.0,
            volume_unit="L",
            schedule=[
                ScheduledDose(time_h=4.0, dose=10.0, dose_unit="mg"),
                ScheduledDose(time_h=2.0, dose=10.0, dose_unit="mg"),
            ],
            time_end_h=10.0,
        )

    with pytest.raises(ValidationError):
        ScheduleExposureRequest(
            simulation_id="BAD-SHORT",
            context_of_use="Rejected short time grid before last dose ends.",
            model_id="one_compartment_iv_infusion",
            clearance=1.0,
            clearance_unit="L/h",
            volume=10.0,
            volume_unit="L",
            schedule=[
                ScheduledDose(time_h=0.0, dose=10.0, dose_unit="mg", infusion_duration=1.0, infusion_duration_unit="h"),
                ScheduledDose(time_h=8.0, dose=10.0, dose_unit="mg", infusion_duration=2.0, infusion_duration_unit="h"),
            ],
            time_end_h=9.0,
        )


def test_study_extraction_accepted_record_and_cli_bundle_verify(tmp_path: Path) -> None:
    study = build_study()
    extra_doses = [
        DoseEvent(
            dose_event_id="DOSE-SUBJ-01-2",
            subject_id="SUBJ-01",
            compound_id="PW-0001",
            absolute_time=DOSE_TIME + timedelta(hours=3),
            dose_value=0.5,
            dose_unit="mg",
            route=Route.IV_BOLUS,
            formulation="saline solution",
        ),
        DoseEvent(
            dose_event_id="DOSE-SUBJ-01-3",
            subject_id="SUBJ-01",
            compound_id="PW-0001",
            absolute_time=DOSE_TIME + timedelta(hours=8),
            dose_value=0.75,
            dose_unit="mg",
            route=Route.IV_BOLUS,
            formulation="saline solution",
        ),
    ]
    multi_study = study.model_copy(update={"dose_events": [*study.dose_events, *extra_doses]})
    extracted_schedule, model_id = schedule_from_study_subject(multi_study, "SUBJ-01")
    assert model_id == "one_compartment_iv_bolus"
    assert [item.time_h for item in extracted_schedule] == [0.0, 3.0, 8.0]
    assert [item.dose for item in extracted_schedule] == [0.25, 0.5, 0.75]

    with pytest.raises(AnalysisError):
        schedule_from_study_subject(multi_study, "UNKNOWN-SUBJ")

    mixed_route_study = multi_study.model_copy(
        update={
            "dose_events": [
                *multi_study.dose_events,
                DoseEvent(
                    dose_event_id="DOSE-SUBJ-02-ORAL",
                    subject_id="SUBJ-02",
                    compound_id="PW-0001",
                    absolute_time=DOSE_TIME + timedelta(hours=4),
                    dose_value=1.0,
                    dose_unit="mg",
                    route=Route.ORAL,
                    formulation="suspension",
                ),
            ]
        }
    )
    with pytest.raises(AnalysisError):
        schedule_from_study_subject(mixed_route_study, "SUBJ-02")

    req_payload = {
        "simulation_id": "CLI-SCHED-01",
        "context_of_use": "Exploratory CLI schedule simulation bundle verification.",
        "model_id": model_id,
        "clearance": 0.05,
        "clearance_unit": "L/h",
        "volume": 0.25,
        "volume_unit": "L",
        "schedule": [item.model_dump(mode="json") for item in extracted_schedule],
        "time_end_h": 24.0,
        "n_times": 25,
    }
    accepted = evaluate_accepted_record({"kind": "explicit_schedule_exposure", **req_payload})
    assert isinstance(accepted, ScheduleExposureResult)
    assert accepted.auc_inf == pytest.approx(1.5 / 0.05, rel=1e-12, abs=1e-12)

    req_path = tmp_path / "schedule_request.json"
    req_path.write_text(json.dumps(req_payload, indent=2), encoding="utf-8")
    out_path = tmp_path / "schedule_result.json"
    study_dir = tmp_path / "study"
    write_study_directory(study, study_dir)
    bundle_dir = tmp_path / "bundle"
    assert (
        main(
            [
                "simulate",
                str(req_path),
                "--output",
                str(out_path),
                "--study",
                str(EXAMPLE_DIR),
                "--bundle",
                str(bundle_dir),
                "--run-id",
                "sched-cli-01",
            ]
        )
        == 0
    )
    assert out_path.is_file()
    assert (bundle_dir / "analysis" / "schedule_exposure.json").is_file()
    html = (bundle_dir / "reports" / "validation_report.html").read_text(encoding="utf-8")
    assert "CLI-SCHED-01" in html
    verification = verify_bundle(bundle_dir)
    assert verification.is_valid is True
