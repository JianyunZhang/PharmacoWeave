"""Offline import of QikProp CSV properties and condition-matched Caco-2 Papp audit."""

from __future__ import annotations

import math
from collections import Counter, defaultdict
from pathlib import Path
from typing import Literal

from pydantic import Field, model_validator

from pharmacoweave.core.entities import FiniteFloat, Identifier, Record
from pharmacoweave.core.evidence import SourceFile
from pharmacoweave.diagnostics.prediction_audit import FoldMetrics, compute_fold_metrics
from pharmacoweave.dmpk.records import PERMEABILITY_TO_CM_S, AdmeAssayKind, InVitroAdmeRecord
from pharmacoweave.errors import IngestError
from pharmacoweave.ingestion.export_csv import read_csv_source


class TestMaterial(Record):
    compound_id: Identifier
    batch_id: Identifier | None = None
    identity_ref: str = Field(min_length=1)


class PermeabilityConditions(Record):
    """Declared experimental comparison conditions, referenced separately from QikProp model inputs."""
    apical_ph: FiniteFloat = Field(ge=0, le=14)
    basolateral_ph: FiniteFloat = Field(ge=0, le=14)
    temperature_c: FiniteFloat = Field(gt=-273.15)
    incubation_min: FiniteFloat = Field(gt=0)


class PermeabilityMeasurement(Record):
    record: InVitroAdmeRecord
    batch_id: Identifier | None
    protocol_ref: str | None = Field(default=None, min_length=1)
    direction: Literal["A_to_B", "B_to_A", "unknown"]
    transport: Literal["passive", "active_or_mixed", "unknown"]
    source_ref: str = Field(min_length=1)
    conditions: PermeabilityConditions | None = None


class PartitionMeasurement(Record):
    record_id: Identifier
    compound_id: Identifier
    batch_id: Identifier | None
    property_name: Literal["neutral_octanol_water_logP", "logD"]
    value_log10: FiniteFloat
    protocol_ref: str | None = Field(default=None, min_length=1)
    source_ref: str = Field(min_length=1)
    evidence_grade: Literal["observed"] = "observed"


class QikPropAuditDesign(Record):
    software_version: str | None = Field(default=None, min_length=1)
    prediction_source: str = Field(min_length=1)
    comparison_protocol_ref: str | None = Field(default=None, min_length=1)
    comparison_conditions: PermeabilityConditions | None = None
    identity_column: str = Field(default="molecule", min_length=1)
    structure_column: str | None = Field(default=None, min_length=1)
    permeability_column: Literal["QPPCaco", "QPPCaco (nm/sec)", "r_qp_QPPCaco"] = "QPPCaco"
    identities: dict[str, TestMaterial]
    measurements: list[PermeabilityMeasurement] = Field(default_factory=list)
    partition_measurements: list[PartitionMeasurement] = Field(default_factory=list)
    partition_protocol_ref: str | None = Field(default=None, min_length=1)

    @model_validator(mode="after")
    def unique_records(self) -> QikPropAuditDesign:
        ids = [m.record.record_id for m in self.measurements] + [r.record_id for r in self.partition_measurements]
        if len(ids) != len(set(ids)):
            raise ValueError("Measurement record IDs must be unique.")
        if any(not key.strip() for key in self.identities):
            raise ValueError("Export identity keys must be nonblank.")
        return self


class ImportedProperty(Record):
    csv_record: int
    export_id: str
    exported_structure: str | None
    material: TestMaterial | None
    property_name: Literal["QPPCaco", "QPlogPo/w"]
    definition: str
    raw_value: str
    value: FiniteFloat | None
    unit: Literal["nm/s", "log10"]
    evidence_grade: Literal["predicted"] = "predicted"


class PermeabilityComparison(Record):
    csv_record: int | None
    measurement_id: str | None
    reason: str | None
    predicted_cm_s: FiniteFloat | None = None
    observed_cm_s: FiniteFloat | None = None
    difference_cm_s: FiniteFloat | None = None
    fold_metrics: FoldMetrics | None = None


class PartitionComparison(Record):
    csv_record: int | None
    measurement_id: str
    difference_log10: FiniteFloat | None
    reason: str | None


class QikPropAudit(Record):
    schema_name: Literal["pharmacoweave-qikprop-audit"] = "pharmacoweave-qikprop-audit"
    schema_version: Literal["1"] = "1"
    software: Literal["Schrödinger QikProp"] = "Schrödinger QikProp"
    source: SourceFile
    design: QikPropAuditDesign
    properties: list[ImportedProperty]
    comparisons: list[PermeabilityComparison]
    partition_comparisons: list[PartitionComparison]


def _documented(value: str | None) -> bool:
    return bool(
        value and value.strip().casefold() not in {"", "unknown", "unspecified", "not_reported", "not_recorded"}
    )


def _compare_partition(properties: list[ImportedProperty], design: QikPropAuditDesign) -> list[PartitionComparison]:
    by_compound: dict[str, list[ImportedProperty]] = defaultdict(list)
    for item in properties:
        if item.property_name == "QPlogPo/w" and item.material:
            by_compound[item.material.compound_id].append(item)
    results = []
    for measurement in design.partition_measurements:
        candidates = by_compound[measurement.compound_id]
        matches = [p for p in candidates if p.material and p.material.batch_id == measurement.batch_id]
        prop = matches[0] if len(matches) == 1 else None
        reason = None
        if not candidates:
            reason = "no_logP_prediction_for_compound"
        elif not _documented(measurement.batch_id):
            reason = "unknown_material_batch"
        elif not matches:
            reason = "different_material_batch"
        elif prop is None:
            reason = "multiple_predictions_for_material"
        elif not _documented(design.software_version):
            reason = "unknown_prediction_version"
        elif prop.value is None:
            reason = "missing_predicted_logP"
        elif measurement.property_name != "neutral_octanol_water_logP":
            reason = "different_property_definition"
        elif (
            not _documented(design.partition_protocol_ref) or measurement.protocol_ref != design.partition_protocol_ref
        ):
            reason = "unknown_or_different_assay_protocol"
        delta = prop.value - measurement.value_log10 if prop and prop.value is not None and reason is None else None
        results.append(
            PartitionComparison(
                csv_record=prop.csv_record if prop else None,
                measurement_id=measurement.record_id,
                difference_log10=delta,
                reason=reason,
            )
        )
    return results


def _skip_reason(
    prop: ImportedProperty, measurement: PermeabilityMeasurement, design: QikPropAuditDesign
) -> str | None:
    assert prop.material is not None
    record = measurement.record
    if not _documented(design.software_version):
        return "unknown_prediction_version"
    if not _documented(prop.material.batch_id) or not _documented(measurement.batch_id):
        return "unknown_material_batch"
    if prop.material.batch_id != measurement.batch_id:
        return "different_material_batch"
    if record.assay_kind != AdmeAssayKind.PERMEABILITY:
        return "different_property_definition"
    if record.system.casefold() not in {"caco-2", "caco2"}:
        return "different_assay_system"
    if measurement.direction != "A_to_B" or measurement.transport != "passive":
        return "incompatible_transport_or_direction"
    if not _documented(design.comparison_protocol_ref) or measurement.protocol_ref != design.comparison_protocol_ref:
        return "unknown_or_different_assay_protocol"
    if measurement.conditions != design.comparison_conditions:
        if measurement.conditions is None or design.comparison_conditions is None:
            return "incomplete_assay_conditions"
        for field in PermeabilityConditions.model_fields:
            if getattr(measurement.conditions, field) != getattr(design.comparison_conditions, field):
                return f"different_{field}"
    if record.canonical_value() is None:
        return record.qc_reason or record.status.value
    return None


def audit_qikprop(csv_path: Path, design: QikPropAuditDesign) -> QikPropAudit:
    """Audit every supplied prediction and measurement, preserving unmapped or unqualified rows."""
    required = {design.identity_column, design.permeability_column}
    if design.structure_column:
        required.add(design.structure_column)
    rows, source = read_csv_source(csv_path, required, "raw_qikprop")
    if not rows:
        raise IngestError("QikProp export has no molecule rows.")
    measured: dict[str, list[PermeabilityMeasurement]] = defaultdict(list)
    for item in design.measurements:
        measured[item.record.compound_id].append(item)
    properties = []
    comparisons = []
    accounted: set[str] = set()
    material_counts = Counter(
        (material.compound_id, material.batch_id)
        for r in rows
        if (material := design.identities.get(r[design.identity_column]))
    )
    for index, row in enumerate(rows, start=1):
        export_id = row[design.identity_column]
        material = design.identities.get(export_id)
        columns = [design.permeability_column] + [c for c in ("QPlogPo/w", "r_qp_QPlogPo/w") if c in row]
        for column in columns:
            caco = column == design.permeability_column
            raw = row[column]
            try:
                number = float(raw)
            except ValueError:
                number = math.nan
            prop = ImportedProperty(
                csv_record=index,
                export_id=export_id,
                material=material,
                exported_structure=row[design.structure_column] if design.structure_column else None,
                property_name="QPPCaco" if caco else "QPlogPo/w",
                definition=(
                    "Predicted apparent passive Caco-2 permeability"
                    if caco
                    else "Predicted octanol/water log10 partition coefficient"
                ),
                raw_value=raw,
                unit="nm/s" if caco else "log10",
                value=number if math.isfinite(number) and (not caco or number > 0) else None,
            )
            properties.append(prop)
            if not caco:
                continue
            reason = None
            if material is None:
                reason = "unmapped_export_identity"
            elif material_counts[material.compound_id, material.batch_id] != 1:
                reason = "multiple_predictions_for_material"
            elif prop.value is None:
                reason = "permeability_missing_or_nonpositive"
            elif not measured[material.compound_id]:
                reason = "no_measurement_for_compound"
            if reason is not None or material is None or prop.value is None:
                comparisons.append(PermeabilityComparison(csv_record=index, measurement_id=None, reason=reason))
                continue
            predicted = prop.value * PERMEABILITY_TO_CM_S["nm/s"]
            for item in measured[material.compound_id]:
                rid = item.record.record_id
                accounted.add(rid)
                reason = _skip_reason(prop, item, design)
                canonical = item.record.canonical_value()
                if reason or canonical is None:
                    comparisons.append(PermeabilityComparison(csv_record=index, measurement_id=rid, reason=reason))
                else:
                    observed = canonical[0]
                    comparisons.append(
                        PermeabilityComparison(
                            csv_record=index,
                            measurement_id=rid,
                            reason=None,
                            predicted_cm_s=predicted,
                            observed_cm_s=observed,
                            difference_cm_s=predicted - observed,
                            fold_metrics=compute_fold_metrics(predicted, observed),
                        )
                    )
    comparisons.extend(
        PermeabilityComparison(
            csv_record=None, measurement_id=m.record.record_id, reason="no_eligible_prediction_for_compound"
        )
        for m in design.measurements
        if m.record.record_id not in accounted
    )
    return QikPropAudit(
        source=source,
        design=design,
        properties=properties,
        comparisons=comparisons,
        partition_comparisons=_compare_partition(properties, design),
    )
