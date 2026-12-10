"""Independent fixed-case numerical references. No PharmacoWeave imports."""

import json
import math
import sys
from pathlib import Path

import numpy as np
from scipy.integrate import solve_ivp


def perfusion():
    # Individual derivatives on amounts, cardiac output = 6 L/h. Gut drains into liver.
    def rates(_, a):
        cv, ca, lung, liver, gut, rest = a[:6] / np.array([0.4, 0.2, 0.45, 2.0, 0.6, 3.2])
        return [
            3 * liver + 3 * rest - 6 * cv,
            6 * (lung - ca),
            6 * (cv - lung),
            ca + 2 * gut - 3.8 * liver,
            2 * (ca - gut),
            3 * (ca - rest),
            0.8 * liver,
        ]

    sol = solve_ivp(
        rates, (0, 8), [10, 0, 0, 0, 0, 0, 0], t_eval=[0, 0.05, 0.5, 2, 8], method="DOP853", rtol=2e-12, atol=1e-14
    )
    assert sol.success
    return sol.y.T.tolist()


def myelosuppression():
    # Integrate counts directly with fixed-step RK4, including a hard interval boundary at 24 h.
    def rates(y, inhibition):
        p, t1, t2, t3, circ = y
        return np.array([p * ((1 - inhibition) * (5 / circ) ** 0.2 - 1), p - t1, t1 - t2, t2 - t3, t3 - circ]) / 12

    y = np.full(5, 5.0)
    result = [y.tolist()]
    for step in range(144 * 32):
        inhibition = 0.8 * 4 / 6 if step < 24 * 32 else 0
        h = 1 / 32
        a = rates(y, inhibition)
        b = rates(y + h * a / 2, inhibition)
        c = rates(y + h * b / 2, inhibition)
        d = rates(y + h * c, inhibition)
        y += h * (a + 2 * b + 2 * c + d) / 6
        if (step + 1) / 32 in (12, 24, 36, 48, 72, 96, 120, 144):
            result.append(y.tolist())
    return result


if __name__ == "__main__":
    # Balanced IV log concentrations have slope -0.2, inverse intercept volume 2,
    # subject offsets {-0.5,-0.25,0,0.25,0.5}, within-profile errors {0.1,-0.1,-0.1,0.1}.
    # Marginal ML divides the between sum by 5 and the within sum by 5*(4-1).
    sigma2 = 0.04 / 3
    result = {
        "perfusion_amounts_mg": perfusion(),
        "myelosuppression_counts_1e9_l": myelosuppression(),
        "population_iv": {
            "kel_per_h": 0.2,
            "volume_l": 2,
            "clearance_l_h": 0.4,
            "residual_log_sd": math.sqrt(sigma2),
            "between_log_sd": math.sqrt(0.125 - sigma2 / 4),
        },
    }
    with Path(sys.argv[1]).open("x", encoding="utf-8") as f:
        json.dump(result, f, indent=2)
        f.write("\n")
