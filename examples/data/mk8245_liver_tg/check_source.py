"""Rebuild the frozen CSV in memory and independently check the published values and Welch interval."""

import argparse
import csv
import hashlib
import io
import json
import zipfile
from pathlib import Path
from statistics import mean
from xml.etree import ElementTree

from scipy.stats import ttest_ind

ARCHIVE_SHA256 = "cfba45196232d80995575c8fc7fdb7992c1af2ad56f72c05cb1eb9b8cc5a4886"
FIELDS = ["subject_id", "arm", "kind", "article", "administration", "sample_id", "observation_id", "cell", "tg_mg_g"]


def source_csv(archive: Path) -> str:
    if hashlib.sha256(archive.read_bytes()).hexdigest() != ARCHIVE_SHA256:
        raise ValueError("Expected Wu et al. Figure 8 source data v2.")
    with zipfile.ZipFile(archive) as z:
        root = ElementTree.fromstring(z.read("Figure 8-source data 1/Figure 8-Source 3.pzfx"))
    table = next(t for t in root.findall("{*}Table") if t.findtext("{*}Title") == "Figure 8I")
    out = io.StringIO()
    writer = csv.writer(out, lineterminator="\n")
    writer.writerow(FIELDS)
    for col in table.findall("{*}YColumn"):
        arm = (col.findtext("{*}Title") or "").strip().upper()
        if arm not in ("AAV", "MK"):
            continue
        treatment = arm == "MK"
        for i, data in enumerate(col.findall("{*}Subcolumn/{*}d"), start=1):
            animal = f"{arm}-{i}"
            cell = f"Figure 8I!{'C' if treatment else 'B'}{i + 2}"
            writer.writerow(
                [
                    animal,
                    arm,
                    "treatment" if treatment else "vehicle",
                    "MK-8245" if treatment else "",
                    f"Wu et al. Figure 8I {arm} oral {'MK-8245' if treatment else 'vehicle'} arm",
                    f"liver-{animal}",
                    f"TG-{animal}",
                    cell,
                    data.text,
                ]
            )
    return out.getvalue()


def independent_statistics(content: str) -> dict:
    rows = list(csv.DictReader(io.StringIO(content)))
    a, b = ([float(r["tg_mg_g"]) for r in rows if r["arm"] == arm] for arm in ("MK", "AAV"))
    welch = ttest_ind(a, b, equal_var=False)
    interval = welch.confidence_interval()
    return dict(
        n=[len(a), len(b)],
        means=[mean(a), mean(b)],
        difference=mean(a) - mean(b),
        df=float(welch.df),
        ci95=[float(interval.low), float(interval.high)],
    )


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("source_zip", type=Path)
    args = parser.parse_args()
    content = source_csv(args.source_zip)
    if content != Path(__file__).with_name("figure8i.csv").read_text(encoding="utf-8"):
        raise ValueError("Frozen CSV differs from Figure 8I in the source archive.")
    print(json.dumps(independent_statistics(content), indent=2))
