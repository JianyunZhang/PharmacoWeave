"""Independent fixed-case numerical references. No PharmacoWeave imports."""

import json
import math
import sys
from pathlib import Path

if __name__ == "__main__":
    # Balanced IV log concentrations have slope -0.2, inverse intercept volume 2,
    # subject offsets {-0.5,-0.25,0,0.25,0.5}, within-profile errors {0.1,-0.1,-0.1,0.1}.
    # Marginal ML divides the between sum by 5 and the within sum by 5*(4-1).
    sigma2 = 0.04 / 3
    result = {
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
