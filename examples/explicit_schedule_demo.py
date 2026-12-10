"""Research-use demo: exploratory irregular dosing schedule linear superposition."""

from pharmacoweave.simulation import ScheduledDose, ScheduleExposureRequest, simulate_explicit_dosing_schedule


def run_demo() -> None:
    request = ScheduleExposureRequest(
        simulation_id="DEMO-IRREG-INFUSION",
        context_of_use="Exploratory research-use uneven loading and maintenance infusion schedule.",
        model_id="one_compartment_iv_infusion",
        clearance=0.5,
        clearance_unit="L/h",
        volume=5.0,
        volume_unit="L",
        schedule=[
            ScheduledDose(
                dose_event_id="LOAD-1",
                time_h=0.0,
                dose=100.0,
                dose_unit="mg",
                infusion_duration=0.5,
                infusion_duration_unit="h",
            ),
            ScheduledDose(
                dose_event_id="MAINT-1",
                time_h=4.0,
                dose=50.0,
                dose_unit="mg",
                infusion_duration=1.0,
                infusion_duration_unit="h",
            ),
            ScheduledDose(
                dose_event_id="MAINT-2",
                time_h=10.0,
                dose=75.0,
                dose_unit="mg",
                infusion_duration=1.0,
                infusion_duration_unit="h",
            ),
        ],
        time_end_h=24.0,
        n_times=49,
        threshold_concentration=10.0,
        threshold_unit="mg/L",
    )
    result = simulate_explicit_dosing_schedule(request)
    print(
        f"{result.simulation_id}: n_doses={result.n_doses}, total_dose={result.total_dose_mg:g} mg, "
        f"Cmax={result.cmax:.4f} {result.concentration_unit} at Tmax={result.tmax_h:g} h, "
        f"AUC_inf={result.auc_inf:.4f} {result.auc_unit}, "
        f"T>10={result.time_above_threshold_h:.4f} h (dosing_recommendation={result.constitutes_dosing_recommendation})"
    )


if __name__ == "__main__":
    run_demo()
