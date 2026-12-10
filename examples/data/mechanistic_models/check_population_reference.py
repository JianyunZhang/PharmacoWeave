"""Independent PK reference using statsmodels MixedLM and dense Gaussian likelihood on the frozen oral table."""

import csv
import json
from pathlib import Path

import numpy as np
from scipy.linalg import solve_triangular
from scipy.optimize import minimize
from statsmodels.regression.mixed_linear_model import MixedLM


def iv_reference():
    group = np.repeat(np.arange(5), 4)
    times = np.tile([1, 2, 3, 4], 5)
    y = -np.log(2) - 0.2 * times + np.repeat([-0.5, -0.25, 0, 0.25, 0.5], 4) + np.tile([0.1, -0.1, -0.1, 0.1], 5)
    fit = MixedLM(y, np.column_stack([np.ones_like(times), times]), group).fit(reml=False, method="bfgs")
    assert fit.converged
    return dict(
        volume_l=np.exp(-fit.fe_params[0]),
        kel_per_h=-fit.fe_params[1],
        between_log_sd=np.sqrt(fit.cov_re[0, 0]),
        residual_log_sd=np.sqrt(fit.scale),
    )


def oral_reference(csv_path: Path):
    observations = []
    with csv_path.open(newline="", encoding="utf-8") as handle:
        for row in csv.DictReader(handle):
            points = [(float(row[f"Time_{n:02}_h"]), float(row[f"Total_{n:02}_mg_L"])) for n in range(1, 13)]
            good = np.array([(t, c) for t, c in points if t > 0 and 0.2 <= c <= 100])
            observations.append((good[:, 0], np.log(good[:, 1])))

    def nll(logparams):
        volume, ke, gap, omega, sigma = np.exp(logparams)
        ka = ke + gap
        value = 0.0
        for times, observed in observations:
            predicted = 1000 / volume * ka / gap * (np.exp(-ke * times) - np.exp(-ka * times))
            if (predicted <= 0).any():
                return 1e30
            covariance = np.full((len(times), len(times)), omega**2) + sigma**2 * np.eye(len(times))
            factor = np.linalg.cholesky(covariance)
            z = solve_triangular(factor, observed - np.log(predicted), lower=True)
            value += 0.5 * (len(times) * np.log(2 * np.pi) + 2 * np.log(factor.diagonal()).sum() + z @ z)
        return value

    fit = minimize(
        nll,
        np.log([40, 0.3, 1.2, 0.3, 0.4]),
        method="Nelder-Mead",
        options={"maxiter": 3000, "xatol": 1e-8, "fatol": 1e-9},
    )
    assert fit.success
    volume, ke, gap, omega, sigma = np.exp(fit.x)
    return dict(
        n_subjects=len(observations),
        n=sum(len(times) for times, _ in observations),
        volume_l=volume,
        clearance_l_h=volume * ke,
        kel_per_h=ke,
        ka_per_h=ke + gap,
        between_log_sd=omega,
        residual_log_sd=sigma,
        log_likelihood=-fit.fun,
    )


if __name__ == "__main__":
    source = Path(__file__).resolve().parents[1] / "flucloxacillin_fasting/plasma_fasting_wide.csv"
    print(json.dumps({"iv_statsmodels": iv_reference(), "oral_dense_ml": oral_reference(source)}, indent=2))
