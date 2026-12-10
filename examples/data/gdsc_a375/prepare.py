"""Extract the prespecified GDSC A375 raw well panel and dated run assignments from the published RData."""

import argparse
import hashlib
import json
from pathlib import Path

import numpy as np
import pandas as pd
import rdata

SOURCE_SHA256 = "40bc65d4fd9cd61bb8c0faf5fa60ee32a05fccce7eb441cc74e3ed37666ef10a"


def prepare(source: Path, output: Path):
    if hashlib.sha256(source.read_bytes()).hexdigest() != SOURCE_SHA256:
        raise ValueError("Expected CancerRxGene/gdscIC50 gdsc_example.rda at 34d842254a33bd04f318449969ff9976237c9295.")
    frame = rdata.read_rda(source)["gdsc_example"]
    mask = (
        (frame.RESEARCH_PROJECT == "GDSC_SA")
        & (frame.CELL_LINE_NAME == "A375")
        & (frame.DRUGSET_ID == 159)
        & (frame.ASSAY == "Glo")
        & (frame.SEEDING_DENSITY == 150)
        & (frame.DURATION == 4)
    )
    subset = frame.loc[mask].copy()
    subset["SOURCE_RDA_ROW"] = np.where(mask)[0] + 1
    output.mkdir(parents=True, exist_ok=False)
    subset.to_csv(output / "gdsc_a375_raw.csv", index=False, lineterminator="\n")
    meta = subset[["BARCODE", "DATE_CREATED"]].drop_duplicates()
    if meta.BARCODE.duplicated().any():
        raise ValueError("One plate must identify a single preparation date.")
    dates = pd.to_datetime(meta.DATE_CREATED, unit="s", utc=True).dt.strftime("%Y-%m-%d")
    mapping = dict(zip(meta.BARCODE.astype(str), dates, strict=True))
    compounds = sorted(subset.loc[subset.TAG.str.fullmatch(r"L[0-9]+-D[0-9]+-S"), "DRUG_ID"].unique())
    for compound in compounds:
        design = dict(
            study_id="GDSC-A375-159",
            compound_id=f"GDSC-{int(compound)}",
            drug_id=int(compound),
            project="GDSC_SA",
            cell_line="A375",
            drugset_id=159,
            seeding_density=150,
            duration_days=4,
            assay="Glo",
            experiment_by_barcode=mapping,
            positive_tag="PC-1",
            negative_tag="NC-1",
            upstream_reference=dict(
                relative_path="gdsc_example.rda", sha256=SOURCE_SHA256, role="published_gdsc_rdata"
            ),
            grouping_source="GDSC DATE_CREATED UTC date; same-date plates are technical replicates. "
            "Cell culture lot and biological independence were not reported.",
        )
        (output / f"design-{int(compound)}.json").write_text(json.dumps(design, indent=2) + "\n", encoding="utf-8")
    return len(subset), list(map(int, compounds))


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("rda", type=Path)
    parser.add_argument("output", type=Path)
    args = parser.parse_args()
    print(prepare(args.rda, args.output))
