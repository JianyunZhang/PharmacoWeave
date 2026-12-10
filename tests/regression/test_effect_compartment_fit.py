"""Regression and identifiability checks for effect-compartment ke0 fitting."""

from __future__ import annotations

import json
import xml.etree.ElementTree as ET
from datetime import timedelta
from pathlib import Path

import pytest
from examples.iv_bolus_case import DOSE_TIME, build_study

from pharmacoweave.accepted_records import evaluate_accepted_record
from pharmacoweave.cli import main
from pharmacoweave.core.bundle_verify import verify_bundle
from pharmacoweave.core.entities import (
    Assay,
    AssayQuantitation,
    Biosample,
    Observation,
    ObservationStatus,
    ObservationType,
    QcStatus,
)
from pharmacoweave.core.modeling import DiagnosticStatus
from pharmacoweave.errors import AnalysisError
from pharmacoweave.ingestion.tabular import write_study_directory
from pharmacoweave.integrations import evidence_from_effect_compartment, exchange_from_records
from pharmacoweave.pd_models import (
    EffectCompartmentFitReport,
    EffectCompartmentInputObservation,
    EffectDirection,
    fit_effect_compartment,
    fit_study_effect_compartment,
    simulate_effect_compartment,
)
from pharmacoweave.pk_models.fit_iv import fit_iv_bolus
from pharmacoweave.pkpd import fit_effect_lag, fit_indirect_response, fit_linked_effect_compartment

_REF_PATH = Path(__file__).with_name("effect_compartment_fit.json")


def _load_refs() -> dict[str, dict]:
    return json.loads(_REF_PATH.read_text(encoding="utf-8"))


def _by_name(report: EffectCompartmentFitReport) -> dict[str, object]:
    return {est.name: est for est in report.estimates}


def test_frozen_distinct_hysteresis_and_equal_ke0_kel_limit() -> None:
    refs = _load_refs()
    for case_name in ("distinct_hysteresis", "equal_ke0_kel_limit"):
        case = refs[case_name]
        observations = [
            EffectCompartmentInputObservation(
                effect_id=row["effect_id"],
                time=row["time_h"],
                time_unit="h",
                effect=row["effect_percent"],
                effect_unit="percent",
            )
            for row in case["observations"]
        ]
        report = fit_effect_compartment(
            observations,
            dose=case["dose_mg"],
            dose_unit="mg",
            clearance=case["clearance_l_h"],
            clearance_unit="L/h",
            volume=case["volume_l"],
            volume_unit="L",
            e0=case["e0_percent"],
            e0_unit="percent",
            fit_id=f"FIT-{case_name}",
        )
        assert report.diagnostic.status is DiagnosticStatus.PASS
        assert report.fit.converged is True
        assert report.hysteresis_detected is True
        assert report.constitutes_dosing_recommendation is False
        assert report.predicted_ce_peak_time_h == pytest.approx(case["true_ce_peak_time_h"], rel=1e-6, abs=1e-6)

        ests = {est.name: est for est in report.estimates}
        assert ests["E0"].fixed is True
        assert ests["hill"].fixed is True
        assert ests["ke0"].fixed is False
        assert ests["ke0"].value == pytest.approx(case["true_ke0_per_h"], rel=1e-6, abs=1e-6)
        assert ests["Emax"].value == pytest.approx(case["true_emax_percent"], rel=1e-6, abs=1e-6)
        assert ests["EC50"].value == pytest.approx(case["true_ec50_mg_l"], rel=1e-6, abs=1e-6)
        for name in ("ke0", "Emax", "EC50"):
            est = ests[name]
            assert est.ci_lower is not None and est.ci_upper is not None
            assert est.ci_lower <= est.value <= est.ci_upper

    with pytest.raises(AnalysisError):
        fit_effect_lag()
    with pytest.raises(AnalysisError):
        fit_indirect_response()
    with pytest.raises(AnalysisError):
        simulate_effect_compartment(
            dose_mg=10.0,
            volume_l=10.0,
            clearance_l_h=1.0,
            ke0_per_h=0.5,
            times_h=[0.5, 1.0, 2.0],
            context_of_use="Refuse parameter estimation in simulator.",
            estimate_parameters=True,
        )


def test_noisy_hysteresis_recovery_and_confidence_intervals() -> None:
    case = _load_refs()["noisy_hysteresis"]
    observations = [
        EffectCompartmentInputObservation(
            effect_id=row["effect_id"],
            time=row["time_h"],
            time_unit="h",
            effect=row["effect_percent"],
            effect_unit="percent",
        )
        for row in case["observations"]
    ]
    report = fit_effect_compartment(
        observations,
        dose=case["dose_mg"],
        dose_unit="mg",
        clearance=case["clearance_l_h"],
        clearance_unit="L/h",
        volume=case["volume_l"],
        volume_unit="L",
        e0=case["e0_percent"],
        e0_unit="percent",
        fit_id="FIT-NOISY",
    )
    assert report.diagnostic.status in {DiagnosticStatus.PASS, DiagnosticStatus.WARNING}
    assert report.fit.converged is True
    ests = {est.name: est for est in report.estimates}
    assert ests["ke0"].value == pytest.approx(case["true_ke0_per_h"], rel=0.08)
    assert ests["Emax"].value == pytest.approx(case["true_emax_percent"], rel=0.05)
    assert ests["EC50"].value == pytest.approx(case["true_ec50_mg_l"], rel=0.12)
    for name, truth_key in (
        ("ke0", "true_ke0_per_h"),
        ("Emax", "true_emax_percent"),
        ("EC50", "true_ec50_mg_l"),
    ):
        est = ests[name]
        assert est.ci_lower is not None and est.ci_upper is not None
        assert est.ci_lower <= case[truth_key] <= est.ci_upper


def test_identifiability_guards_withhold_estimates_and_audit_blq() -> None:
    # Monotonic direct-effect IV bolus response (no rising limb after first sample).
    direct_obs = [
        EffectCompartmentInputObservation(
            effect_id=f"DIR-{idx}",
            time=t,
            time_unit="h",
            effect=5.0 + 80.0 * (1.0 * (2.718281828459045 ** (-0.1 * t))) / (0.25 + (2.718281828459045 ** (-0.1 * t))),
            effect_unit="percent",
        )
        for idx, t in enumerate([0.25, 0.5, 1.0, 2.0, 4.0, 8.0, 12.0], start=1)
    ]
    direct_fail = fit_effect_compartment(
        direct_obs,
        dose=10.0,
        dose_unit="mg",
        clearance=1.0,
        clearance_unit="L/h",
        volume=10.0,
        volume_unit="L",
        e0=5.0,
        e0_unit="percent",
        fit_id="FAIL-NO-HYST",
    )
    assert direct_fail.diagnostic.status is DiagnosticStatus.FAIL
    assert direct_fail.fit.converged is False
    assert direct_fail.hysteresis_detected is False
    assert direct_fail.estimates == []
    assert "hysteresis" in direct_fail.reason.lower()

    # Rising limb with only one point after peak (inadequate washout).
    case = _load_refs()["distinct_hysteresis"]
    truncated = [
        EffectCompartmentInputObservation(
            effect_id=row["effect_id"],
            time=row["time_h"],
            time_unit="h",
            effect=row["effect_percent"],
            effect_unit="percent",
        )
        for row in case["observations"][:7]
    ]
    washout_fail = fit_effect_compartment(
        truncated,
        dose=case["dose_mg"],
        dose_unit="mg",
        clearance=case["clearance_l_h"],
        clearance_unit="L/h",
        volume=case["volume_l"],
        volume_unit="L",
        e0=case["e0_percent"],
        e0_unit="percent",
        fit_id="FAIL-WASHOUT",
    )
    assert washout_fail.diagnostic.status is DiagnosticStatus.FAIL
    assert washout_fail.estimates == []

    # Flat response and wrong declared direction also fail safely.
    flat_obs = [
        EffectCompartmentInputObservation(
            effect_id=f"F-{i}",
            time=float(i + 1),
            time_unit="h",
            effect=5.0,
            effect_unit="percent",
        )
        for i in range(6)
    ]
    flat_fail = fit_effect_compartment(
        flat_obs,
        dose=10.0,
        dose_unit="mg",
        clearance=1.0,
        clearance_unit="L/h",
        volume=10.0,
        volume_unit="L",
        e0=5.0,
        e0_unit="percent",
    )
    assert flat_fail.diagnostic.status is DiagnosticStatus.FAIL
    assert flat_fail.estimates == []

    wrong_dir = fit_effect_compartment(
        [
            EffectCompartmentInputObservation(
                effect_id=row["effect_id"],
                time=row["time_h"],
                time_unit="h",
                effect=row["effect_percent"],
                effect_unit="percent",
            )
            for row in case["observations"]
        ],
        dose=case["dose_mg"],
        dose_unit="mg",
        clearance=case["clearance_l_h"],
        clearance_unit="L/h",
        volume=case["volume_l"],
        volume_unit="L",
        e0=case["e0_percent"],
        e0_unit="percent",
        direction=EffectDirection.DECREASE,
    )
    assert wrong_dir.diagnostic.status is DiagnosticStatus.FAIL
    assert wrong_dir.estimates == []

    # Failed evidence emission stays non-identifiable with numeric_value=None.
    failed_evidence = evidence_from_effect_compartment(direct_fail, run_id="fail-ev")
    exchange = exchange_from_records(failed_evidence)
    assert len(exchange.records) == 1
    assert exchange.records[0].claim_type == "effect_compartment_not_identifiable"
    assert exchange.records[0].numeric_value is None

    # BLQ effect observation is omitted with explicit audit record.
    with_blq = [
        *[
            EffectCompartmentInputObservation(
                effect_id=row["effect_id"],
                time=row["time_h"],
                time_unit="h",
                effect=row["effect_percent"],
                effect_unit="percent",
            )
            for row in case["observations"]
        ],
        EffectCompartmentInputObservation(
            effect_id="EFF-BLQ",
            time=36.0,
            time_unit="h",
            effect=None,
            effect_unit="percent",
            status=ObservationStatus.BLQ,
            exclusion_reason="below LLOQ",
        ),
    ]
    blq_report = fit_effect_compartment(
        with_blq,
        dose=case["dose_mg"],
        dose_unit="mg",
        clearance=case["clearance_l_h"],
        clearance_unit="L/h",
        volume=case["volume_l"],
        volume_unit="L",
        e0=case["e0_percent"],
        e0_unit="percent",
    )
    assert blq_report.diagnostic.status is DiagnosticStatus.PASS
    assert len(blq_report.omitted) == 1
    assert blq_report.omitted[0].effect_id == "EFF-BLQ"


def test_study_bridge_pkpd_link_cli_bundle_svg_and_evidence(tmp_path: Path) -> None:
    # Base study has SUBJ-01 with CL = 0.05 L/h, V = 0.25 L (kel = 0.2 1/h), dose = 0.25 mg.
    base = build_study()
    ke0_true, emax_true, ec50_true, e0 = 0.8, 70.0, 0.2, 5.0
    kel = 0.2
    c0 = 1.0  # 0.25 mg / 0.25 L
    eff_assay = Assay(
        assay_id="ASSAY-EFF-01",
        method="synthetic_pd_readout",
        analyte_id="PW-0001-PARENT",
        matrix="plasma",
        quantitation=AssayQuantitation.OTHER,
        calibration_id="CAL-EFF",
        qc_status=QcStatus.ACCEPTED,
    )
    eff_samples: list[Biosample] = []
    eff_obs: list[Observation] = []
    for idx, t_h in enumerate([0.25, 0.5, 1.0, 2.0, 3.0, 5.0, 8.0, 12.0], start=1):
        sid = f"SUBJ-01-EFF-{idx}"
        eff_samples.append(
            Biosample(
                sample_id=sid,
                subject_id="SUBJ-01",
                collection_time_absolute=DOSE_TIME + timedelta(hours=t_h),
                time_since_dose=t_h,
                time_since_dose_unit="h",
                dose_event_id="DOSE-SUBJ-01",
                matrix="plasma",
                timebase_id="STUDY-CLOCK",
                is_predose=False,
            )
        )
        ce = (
            c0
            * (ke0_true / (ke0_true - kel))
            * ((2.718281828459045 ** (-kel * t_h)) - (2.718281828459045 ** (-ke0_true * t_h)))
        )
        eff = e0 + emax_true * ce / (ec50_true + ce)
        eff_obs.append(
            Observation(
                observation_id=f"OBS-EFF-{idx}",
                sample_id=sid,
                analyte_id=None,
                observation_type=ObservationType.EFFECT,
                assay_id=eff_assay.assay_id,
                assay_batch_id="BATCH-EFF",
                status=ObservationStatus.QUANTIFIED,
                numeric_value=eff,
                unit="percent",
            )
        )

    pkpd_study = base.model_copy(
        update={
            "assays": [*base.assays, eff_assay],
            "biosamples": [*base.biosamples, *eff_samples],
            "observations": [*base.observations, *eff_obs],
        }
    )
    assert pkpd_study.check().ok is True
    pk_fit = next(item for item in fit_iv_bolus(pkpd_study) if item.subject_id == "SUBJ-01")
    report = fit_study_effect_compartment(
        pkpd_study,
        pk_fit,
        e0=e0,
        e0_unit="percent",
        endpoint_name="ASSAY-EFF-01",
    )
    assert report.diagnostic.status is DiagnosticStatus.PASS
    ests = {est.name: est.value for est in report.estimates}
    assert ests["ke0"] == pytest.approx(ke0_true, rel=1e-5)
    assert ests["Emax"] == pytest.approx(emax_true, rel=1e-5)
    assert ests["EC50"] == pytest.approx(ec50_true, rel=1e-5)

    # Delegate via pharmacoweave.pkpd.fit_linked_effect_compartment matches directly.
    bridged = pkpd_study.bridge_effects()
    linked_report = fit_linked_effect_compartment(
        bridged,
        dose=0.25,
        dose_unit="mg",
        clearance=0.05,
        clearance_unit="L/h",
        volume=0.25,
        volume_unit="L",
        e0=e0,
        e0_unit="percent",
    )
    assert {e.name: e.value for e in linked_report.estimates}["ke0"] == pytest.approx(ke0_true, rel=1e-5)

    other = next(eff for eff in bridged if eff.status.value == "quantified" and eff.time_since_exposure > 0)
    other = other.model_copy(update={"effect_id": "OTHER-ENDPOINT", "endpoint_name": "different response"})
    pk_args = dict(dose=0.25, dose_unit="mg", clearance=0.05, clearance_unit="L/h",
                   volume=0.25, volume_unit="L", e0=e0, e0_unit="percent")
    with pytest.raises(AnalysisError, match="one endpoint"):
        fit_linked_effect_compartment([*bridged, other], **pk_args)
    excluded = other.model_copy(update={"exclusion_reason": "assay excluded"})
    selected = fit_linked_effect_compartment([*bridged, excluded], **pk_args)
    assert any(row.effect_id == "OTHER-ENDPOINT" and row.reason == "assay excluded" for row in selected.omitted)

    # Evidence screening checks.
    ev = evidence_from_effect_compartment(report, run_id="eff-study-run")
    screened = exchange_from_records(ev)
    estimated_claims = {r.claim_type for r in screened.records if r.evidence_type.value == "estimated"}
    predicted_claims = {r.claim_type for r in screened.records if r.evidence_type.value == "predicted"}
    assert estimated_claims == {"ke0", "Emax", "EC50"}
    assert predicted_claims == {"predicted_effect_site_concentration", "effect_compartment_prediction"}

    # accepted-record and CLI + bundle + SVG + HTML + verify_bundle.
    case = _load_refs()["distinct_hysteresis"]
    req_payload = {
        "fit_id": "CLI-EFF-01",
        "context_of_use": "Research-use effect-compartment CLI regression bundle.",
        "dose": case["dose_mg"],
        "dose_unit": "mg",
        "clearance": case["clearance_l_h"],
        "clearance_unit": "L/h",
        "volume": case["volume_l"],
        "volume_unit": "L",
        "e0": case["e0_percent"],
        "e0_unit": "percent",
        "observations": [
            {
                "effect_id": row["effect_id"],
                "time": row["time_h"],
                "time_unit": "h",
                "effect": row["effect_percent"],
                "effect_unit": "percent",
            }
            for row in case["observations"]
        ],
    }
    accepted = evaluate_accepted_record({"kind": "effect_compartment_fit", **req_payload})
    assert isinstance(accepted, EffectCompartmentFitReport)
    assert accepted.diagnostic.status is DiagnosticStatus.PASS

    study_dir = tmp_path / "study"
    write_study_directory(pkpd_study, study_dir)
    req_path = tmp_path / "effect_fit_request.json"
    req_path.write_text(json.dumps(req_payload, indent=2), encoding="utf-8")
    out_path = tmp_path / "effect_fit_report.json"
    ev_path = tmp_path / "effect_evidence.json"
    bundle_dir = tmp_path / "effect_bundle"

    assert (
        main(
            [
                "effect-fit",
                str(req_path),
                "--output",
                str(out_path),
                "--evidence-out",
                str(ev_path),
                "--study",
                str(study_dir),
                "--bundle",
                str(bundle_dir),
                "--run-id",
                "eff-cli-01",
            ]
        )
        == 0
    )
    assert out_path.is_file() and ev_path.is_file()
    assert (bundle_dir / "analysis" / "effect_compartment_fit.json").is_file()
    svg_path = bundle_dir / "figures" / "effect_compartment_fit.svg"
    assert svg_path.is_file()
    svg_root = ET.fromstring(svg_path.read_text(encoding="utf-8"))
    assert svg_root.tag.endswith("svg")
    html = (bundle_dir / "reports" / "validation_report.html").read_text(encoding="utf-8")
    assert "CLI-EFF-01" in html
    assert "Effect-Compartment Link Estimation" in html
    verification = verify_bundle(bundle_dir)
    assert verification.is_valid is True


def test_decreasing_hill_and_molar_unit_conversion() -> None:
    dose_mg, cl_l_h, v_l, e0 = 5.0, 0.5, 5.0, 100.0
    kel, c0 = cl_l_h / v_l, dose_mg / v_l
    true_ke0, true_emax, ec50_mg_l, hill = 0.4, -60.0, 0.25, 2.0
    mw = 500.0  # 0.25 mg/L == 0.5 uM

    observations: list[EffectCompartmentInputObservation] = []
    e = 2.718281828459045
    for idx, t_h in enumerate([0.25, 0.5, 1.0, 2.0, 3.0, 4.0, 6.0, 8.0, 12.0, 24.0], start=1):
        ce = c0 * (true_ke0 / (true_ke0 - kel)) * (e ** (-kel * t_h) - e ** (-true_ke0 * t_h))
        eff = e0 + true_emax * (ce**hill) / (ec50_mg_l**hill + ce**hill)
        observations.append(
            EffectCompartmentInputObservation(
                effect_id=f"DEC-{idx}",
                time=t_h,
                time_unit="h",
                effect=eff,
                effect_unit="percent",
            )
        )

    report = fit_effect_compartment(
        observations,
        dose=dose_mg,
        dose_unit="mg",
        clearance=cl_l_h,
        clearance_unit="L/h",
        volume=v_l,
        volume_unit="L",
        e0=e0,
        e0_unit="percent",
        hill=hill,
        direction=EffectDirection.DECREASE,
        concentration_unit="uM",
        molecular_weight=mw,
        molecular_weight_unit="g/mol",
        fit_id="FIT-DEC-MOLAR",
    )
    assert report.diagnostic.status is DiagnosticStatus.PASS
    ests = {est.name: est for est in report.estimates}
    assert ests["ke0"].value == pytest.approx(true_ke0, rel=1e-6)
    assert ests["Emax"].value == pytest.approx(true_emax, rel=1e-6)
    assert ests["EC50"].unit == "uM"
    assert ests["EC50"].value == pytest.approx(0.5, rel=1e-6)
