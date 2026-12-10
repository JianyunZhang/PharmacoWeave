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


if __name__ == "__main__":
    # Balanced IV log concentrations have slope -0.2, inverse intercept volume 2,
    # subject offsets {-0.5,-0.25,0,0.25,0.5}, within-profile errors {0.1,-0.1,-0.1,0.1}.
    # Marginal ML divides the between sum by 5 and the within sum by 5*(4-1).
    sigma2 = 0.04 / 3
    result = {
        "perfusion_amounts_mg": perfusion(),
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
