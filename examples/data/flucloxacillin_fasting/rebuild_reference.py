"""Rebuild the wide fixture and independent NCA reference from PLOS S1 Dataset.

Only regeneration needs openpyxl. This script does not import PharmacoWeave.
"""

import argparse
import csv
import hashlib
import json
from decimal import Decimal, localcontext
from pathlib import Path

WORKBOOK_SHA256 = "eb6032e1cac90ff86c3cc345d839c9f78391858060741f6fd3020134dd8f6649"
LLOQ = Decimal("0.20")
MIN_ADJUSTED_R2 = Decimal("0.90")
MAX_EXTRAPOLATED_FRACTION = Decimal("0.20")
Profile = list[tuple[Decimal, Decimal]]


def read_fasting_total(workbook: Path) -> dict[str, Profile]:
    from openpyxl import load_workbook

    if hashlib.sha256(workbook.read_bytes()).hexdigest() != WORKBOOK_SHA256:
        raise ValueError("Source workbook SHA-256 differs from the published copy used by this benchmark.")
    profiles: dict[str, Profile] = {}
    book = load_workbook(workbook, read_only=True, data_only=True)
    try:
        profile: Profile = []
        for label, _, time_h, _, concentration in book["Plasma"].iter_rows(
            min_row=5, max_col=5, values_only=True,
        ):
            if label is not None:
                subject = str(label).replace("Subj ", "SUBJ-")
                profile = profiles.setdefault(subject, [])
            if time_h is None and concentration is None:
                continue
            profile.append((Decimal(str(time_h)), Decimal(str(concentration))))
    finally:
        book.close()
    if len(profiles) != 12 or any(len(profile) != 12 for profile in profiles.values()):
        raise ValueError("Expected 12 fasting profiles with 12 published records each.")
    return profiles


def _terminal_window(points: Profile) -> tuple[Decimal, int, Decimal]:
    candidates = []
    for start in range(len(points) - 2):
        window = points[start:]
        times, concentrations = zip(*window, strict=True)
        logs = [concentration.ln() for concentration in concentrations]
        n = len(window)
        ss_time = sum(time ** 2 for time in times) - sum(times) ** 2 / n
        ss_log = sum(log ** 2 for log in logs) - sum(logs) ** 2 / n
        cross = sum(time * log for time, log in zip(times, logs, strict=True)) - sum(times) * sum(logs) / n
        if ss_time > 0 and ss_log > 0 and cross < 0:
            r2 = cross ** 2 / (ss_time * ss_log)
            adjusted = 1 - (1 - r2) * (n - 1) / (n - 2)
            candidates.append((adjusted, n, -cross / ss_time))
    return max(candidates)


def reference_nca(profile: Profile) -> dict[str, float | int | bool | None]:
    observed = [(time, concentration) for time, concentration in profile if time > 0 and concentration >= LLOQ]
    peak_time, peak = max(observed, key=lambda point: (point[1], -point[0]))
    curve = [(Decimal(0), Decimal(0)), *observed]
    area = Decimal(0)
    for (left, c_left), (right, c_right) in zip(curve, curve[1:], strict=False):
        height = (c_left + c_right) / 2
        if 0 < c_right < c_left:
            height = (c_left - c_right) / (c_left.ln() - c_right.ln())
        area += (right - left) * height
    adjusted, n, rate = _terminal_window([(t, c) for t, c in observed if t > peak_time])
    qualified = adjusted >= MIN_ADJUSTED_R2
    extra = observed[-1][1] / rate
    infinity = area + extra
    return {
        "cmax": float(peak),
        "tmax": float(peak_time),
        "auc_last": float(area),
        "terminal_phase_n_points": n,
        "terminal_phase_adjusted_r2": float(adjusted),
        "terminal_phase_qualified": qualified,
        "lambda_z": float(rate) if qualified else None,
        "half_life": float(Decimal(2).ln() / rate) if qualified else None,
        "auc_inf": float(infinity) if qualified else None,
        "auc_inf_extrap_fraction": float(extra / infinity) if qualified else None,
        "clearance": float(1000 / infinity) if qualified else None,
        "auc_inf_reportable": qualified and extra / infinity <= MAX_EXTRAPOLATED_FRACTION,
    }


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("workbook", type=Path)
    parser.add_argument("output", type=Path)
    args = parser.parse_args()
    profiles = read_fasting_total(args.workbook)
    with localcontext() as context:
        context.prec = 50
        reference = {subject: reference_nca(profile) for subject, profile in profiles.items()}

    args.output.mkdir(parents=True, exist_ok=True)
    with (args.output / "plasma_fasting_wide.csv").open("x", encoding="utf-8", newline="") as handle:
        writer = csv.writer(handle, lineterminator="\n")
        columns = [column for i in range(1, 13) for column in (f"Time_{i:02d}_h", f"Total_{i:02d}_mg_L")]
        writer.writerow(["Participant", "Dose_ID", *columns])
        for subject, profile in profiles.items():
            writer.writerow([subject, f"DOSE-{subject}", *(value for point in profile for value in point)])
    with (args.output / "nca_reference.json").open("x", encoding="utf-8", newline="\n") as handle:
        handle.write(json.dumps(reference, indent=2) + "\n")


if __name__ == "__main__":
    main()
