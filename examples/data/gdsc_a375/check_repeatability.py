"""Compare eligible reported IC50 values against independent raw-well reduction and a separate 4PL optimizer."""

import argparse
import json
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.optimize import curve_fit


def compare(csv_path: Path, report_path: Path):
    result = json.loads(report_path.read_bytes())
    design = result["design"]
    raw = pd.read_csv(csv_path, dtype={"BARCODE": str})
    curves, passed = {}, set()
    for bc, date in design["experiment_by_barcode"].items():
        rows = raw[raw.BARCODE == bc]
        pos = rows.loc[rows.TAG == design["positive_tag"], "INTENSITY"]
        neg = rows.loc[rows.TAG == design["negative_tag"], "INTENSITY"]
        gap = pos.mean() - neg.mean()
        if (
            min(len(pos), len(neg)) < 2
            or gap >= 0
            or 1 - 3 * (pos.std() + neg.std()) / abs(gap) < design.get("min_z_prime", 0.5)
        ):
            continue
        passed.add(bc)
        sample = rows[rows.TAG.str.fullmatch(r"L[0-9]+-D[0-9]+-S") & (rows.DRUG_ID == design["drug_id"])]
        curves.setdefault(date, []).append(sample.assign(pct=100 * (sample.INTENSITY - neg.mean()) / gap))
    assert passed == {q["plate_id"] for q in result["response"]["plates"] if q["reason"] is None}
    errors = []
    for run in result["response"]["runs"]:
        if run["potency"] is None:
            continue
        grouped = pd.concat(curves[run["experiment_id"]]).groupby("CONC").pct.median()
        x, y = grouped.index.to_numpy(), grouped.to_numpy()
        assert np.allclose([p["median_percent"] for p in run["points"]], y, rtol=1e-12, atol=1e-10)

        def response(c, low, high, log10_ic50, slope):
            return low + (high - low) / (1 + (10**log10_ic50 / c) ** slope)

        estimates, _ = curve_fit(
            response, x, y, p0=(y.min(), y.max(), np.log10(np.median(x)), 1), maxfev=5000, method="lm"
        )
        reference = 10 ** estimates[2]
        errors.append(abs(run["potency"] / reference - 1))
    assert all(v < 1e-4 for v in errors)
    return {
        "plate_qc_pass": len(passed),
        "estimates_checked": len(errors),
        "max_relative_difference": max(errors, default=None),
    }


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("csv", type=Path)
    parser.add_argument("report", type=Path)
    args = parser.parse_args()
    print(json.dumps(compare(args.csv, args.report), indent=2))
