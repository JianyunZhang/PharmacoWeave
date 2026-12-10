"""Research-use demo: joint estimation of ke0, Emax, and EC50 from PK-PD hysteresis."""

import math

from pharmacoweave.pd_models import EffectCompartmentInputObservation, fit_effect_compartment


def run_demo() -> None:
    dose_mg, cl_l_h, v_l, e0 = 10.0, 1.0, 10.0, 5.0
    kel, c0 = cl_l_h / v_l, dose_mg / v_l
    true_ke0, true_emax, true_ec50 = 0.5, 80.0, 0.25

    observations: list[EffectCompartmentInputObservation] = []
    for idx, t_h in enumerate([0.25, 0.5, 1.0, 2.0, 3.0, 4.0, 6.0, 8.0, 12.0, 24.0], start=1):
        ce = c0 * (true_ke0 / (true_ke0 - kel)) * (math.exp(-kel * t_h) - math.exp(-true_ke0 * t_h))
        eff = e0 + true_emax * ce / (true_ec50 + ce)
        observations.append(
            EffectCompartmentInputObservation(
                effect_id=f"DEMO-EFF-{idx:02d}",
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
        fit_id="DEMO-KE0-FIT",
    )
    ests = {est.name: est for est in report.estimates}
    print(
        f"{report.fit.fit_id}: status={report.diagnostic.status.value}, "
        f"ke0={ests['ke0'].value:.6f} 1/h, Emax={ests['Emax'].value:.4f} %, "
        f"EC50={ests['EC50'].value:.6f} mg/L, Ce_peak={report.predicted_ce_peak_time_h:.4f} h"
    )


if __name__ == "__main__":
    run_demo()
