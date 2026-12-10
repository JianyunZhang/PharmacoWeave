"""GDSC single-agent raw well tables. A declared culture/run grouping can span several plate barcodes."""

import math
import re
from pathlib import Path
from statistics import stdev
from typing import Literal

from pydantic import Field

from pharmacoweave.core.entities import FiniteFloat, Identifier, PositiveFloat, Record
from pharmacoweave.core.evidence import SourceFile
from pharmacoweave.errors import IngestError
from pharmacoweave.ingestion.export_csv import read_csv_source
from pharmacoweave.pd_models.plate_response import (
    PlateAssay,
    PlateProtocol,
    PlateResponse,
    PlateWell,
    fit_plate_response,
)


class GdscDesign(Record):
    study_id: Identifier
    compound_id: Identifier
    drug_id: int = Field(gt=0)
    project: str = Field(min_length=1)
    cell_line: str = Field(min_length=1)
    drugset_id: int = Field(gt=0)
    seeding_density: PositiveFloat
    duration_days: PositiveFloat
    assay: Literal["Glo"]
    experiment_by_barcode: dict[str, Identifier] = Field(min_length=1)
    grouping_source: str = Field(min_length=1)
    upstream_reference: SourceFile | None = None
    positive_tag: Literal["PC-1", "B"]
    negative_tag: Literal["NC-0", "NC-1"]
    min_z_prime: FiniteFloat = Field(default=0.5, le=1)


class GdscSummary(Record):
    schema_name: Literal["pharmacoweave-gdsc-repeatability"] = "pharmacoweave-gdsc-repeatability"
    schema_version: Literal["1"] = "1"
    design: GdscDesign
    geometric_sd_fold: FiniteFloat | None
    max_min_fold: FiniteFloat | None


class GdscResult(GdscSummary):
    response: PlateResponse

    def summary(self) -> GdscSummary:
        return GdscSummary.model_validate(self.model_dump(exclude={"response"}))


def repeatability(response: PlateResponse) -> tuple[float | None, float | None]:
    logs = [math.log(r.potency) for r in response.runs if r.potency is not None]
    if len(logs) < 2:
        return None, None
    return math.exp(stdev(logs)), math.exp(max(logs) - min(logs))


def fit_gdsc(path: Path, design: GdscDesign) -> GdscResult:
    columns = {
        "RESEARCH_PROJECT",
        "CELL_LINE_NAME",
        "DRUGSET_ID",
        "SEEDING_DENSITY",
        "DURATION",
        "ASSAY",
        "BARCODE",
        "POSITION",
        "TAG",
        "DRUG_ID",
        "CONC",
        "INTENSITY",
    }
    rows, source = read_csv_source(
        path, columns, "raw_gdsc", select=lambda r: r["BARCODE"] in design.experiment_by_barcode
    )
    matched_barcodes = set()
    positions = set()
    wells = []
    drug_on_plate = set()
    for row in rows:
        barcode = row["BARCODE"]
        key = barcode, row["POSITION"]
        matched_barcodes.add(barcode)
        if key in positions:
            raise IngestError(
                f"GDSC position {key} has multiple treatment tags or readings; single-agent input required."
            )
        positions.add(key)
        try:
            if (
                row["RESEARCH_PROJECT"],
                row["CELL_LINE_NAME"],
                row["ASSAY"],
                float(row["DURATION"]),
                float(row["DRUGSET_ID"]),
                float(row["SEEDING_DENSITY"]),
            ) != (
                design.project,
                design.cell_line,
                design.assay,
                design.duration_days,
                design.drugset_id,
                design.seeding_density,
            ):
                raise IngestError(f"GDSC plate {barcode} differs from the declared experimental conditions.")
            tag = row["TAG"]
            role: Literal["positive", "negative", "sample"]
            concentration = None
            if tag == design.positive_tag:
                role = "positive"
            elif tag == design.negative_tag:
                role = "negative"
            elif re.fullmatch(r"L[0-9]+-D[0-9]+-S", tag) and row["DRUG_ID"].strip() not in {"", "NA"}:
                if float(row["DRUG_ID"]) != design.drug_id:
                    continue
                role, concentration = "sample", float(row["CONC"])
                drug_on_plate.add(barcode)
            else:
                continue
            raw = row["INTENSITY"].strip()
            wells.append(
                PlateWell(
                    experiment_id=design.experiment_by_barcode[barcode],
                    plate_id=barcode,
                    well=row["POSITION"],
                    role=role,
                    concentration=concentration,
                    signal=None if raw in {"", "NA"} else float(raw),
                )
            )
        except ValueError as exc:
            raise IngestError(f"Invalid GDSC value at barcode and position {key}: {exc}") from exc
    if matched_barcodes != design.experiment_by_barcode.keys() or drug_on_plate != matched_barcodes:
        raise IngestError("Every selected barcode must exist and contain wells for the selected single agent.")
    protocol = PlateProtocol(
        study_id=design.study_id,
        compound_id=design.compound_id,
        method=design.assay,
        system=design.cell_line,
        readout_unit="source intensity",
        readout_time_h=24 * design.duration_days,
        concentration_unit="uM",
        potency="IC50",
        positive_signal="lower",
        min_z_prime=design.min_z_prime,
    )
    response = fit_plate_response(PlateAssay(protocol=protocol, wells=wells, sources=[source]))
    spread, fold_range = repeatability(response)
    return GdscResult(
        design=design,
        response=response,
        geometric_sd_fold=spread,
        max_min_fold=fold_range,
    )
