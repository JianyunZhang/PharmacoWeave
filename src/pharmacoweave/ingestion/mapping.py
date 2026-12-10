"""Declarative ingest mapping for heterogeneous laboratory tabular files.

Allows labs to map arbitrary column headers, delimiter styles, and format
peculiarities to canonical PharmacoWeave study tables while preserving the
cryptographic SHA-256 digests of all raw input files in study provenance.
"""

from __future__ import annotations

import csv
import hashlib
from datetime import timedelta
from pathlib import Path
from typing import Annotated, Any, Literal, cast

import pyarrow.parquet as pq
import yaml
from pydantic import Field, FiniteFloat, model_validator

from pharmacoweave.core.entities import (
    Analyte,
    Assay,
    Biosample,
    Compound,
    DoseEvent,
    EndpointSample,
    Observation,
    ObservationStatus,
    ObservationType,
    Record,
    StudyMetadata,
    Subject,
)
from pharmacoweave.core.evidence import IdentityLink, SourceFile
from pharmacoweave.core.study import PharmacologyStudy
from pharmacoweave.core.units import TIME, convert, parse_unit
from pharmacoweave.errors import IngestError, ValidationFailed
from pharmacoweave.version import SCHEMA_VERSION

_MODELS: dict[str, type[Record]] = {
    "subjects": Subject,
    "compounds": Compound,
    "analytes": Analyte,
    "assays": Assay,
    "dosing_events": DoseEvent,
    "biosamples": Biosample,
    "endpoint_samples": EndpointSample,
    "observations": Observation,
    "identity_map": IdentityLink,
}

_NUMERIC_FLOAT_FIELDS = {
    "body_weight",
    "dose_value",
    "infusion_duration",
    "body_weight_normalized_value",
    "time_since_dose",
    "numeric_value",
    "loq_lower",
    "loq_upper",
    "molecular_weight",
}

_NUMERIC_INT_FIELDS = {
    "ncbi_taxon_id",
}

_BOOL_FIELDS = {
    "is_predose",
}


class TableMappingConfig(Record):
    """Declarative column and constant mapping for one study table."""

    source_file: str = Field(min_length=1)
    column_mapping: dict[str, str] = Field(default_factory=dict)
    constants: dict[str, Any] = Field(default_factory=dict)
    value_transforms: dict[str, dict[str, Any]] = Field(default_factory=dict)
    delimiter: str | None = None


_WideStatus = Literal["BLQ", "missing", "above_ULOQ"]
_DEFAULT_WIDE_STATUS_TOKENS: dict[str, _WideStatus] = {
    "BLQ": "BLQ",
    "<LLOQ": "BLQ",
    ">ULOQ": "above_ULOQ",
    "NA": "missing",
}


class WideConcentrationMapping(Record):
    """One concentration cell per timepoint, with fixed or per-row sampling times."""

    time_unit: str
    time_columns: dict[str, Annotated[FiniteFloat, Field(strict=True)] | str] = Field(min_length=1)
    status_tokens: dict[str, _WideStatus] = Field(default_factory=_DEFAULT_WIDE_STATUS_TOKENS.copy)

    @model_validator(mode="after")
    def check_columns(self) -> WideConcentrationMapping:
        if parse_unit(self.time_unit).dimensions != TIME:
            raise ValueError("Wide concentration time_unit must be a time unit.")
        time_sources = list(self.time_columns.values())
        if any(not column.strip() for column in self.time_columns) or any(
            isinstance(source, str) and not source.strip() for source in time_sources
        ):
            raise ValueError("Wide concentration and time column names must be nonblank.")
        if len(set(time_sources)) != len(time_sources):
            raise ValueError("Wide concentration columns must use distinct times or time columns.")
        if self.time_columns.keys() & {source for source in time_sources if isinstance(source, str)}:
            raise ValueError("A wide column cannot hold both a concentration and a sampling time.")
        if any(not token or token != token.strip() for token in self.status_tokens):
            raise ValueError("Wide status tokens must be nonblank and trimmed.")
        return self


_WIDE_GENERATED_FIELDS = {
    "biosamples": {
        "sample_id",
        "collection_time_absolute",
        "time_since_dose",
        "time_since_dose_unit",
        "is_predose",
    },
    "observations": {"sample_id", "observation_id", "observation_type", "numeric_value", "raw_value", "status"},
}


class IngestMappingConfig(Record):
    """Configuration mapping raw lab files to a canonical PharmacologyStudy."""

    schema_name: Literal["pharmacology-ingest-mapping"] = "pharmacology-ingest-mapping"
    schema_version: str = SCHEMA_VERSION
    study_metadata: StudyMetadata
    tables: dict[str, TableMappingConfig]
    research_use_only: Literal[True] = True
    wide_concentration: WideConcentrationMapping | None = None

    @model_validator(mode="after")
    def check_wide_tables(self) -> IngestMappingConfig:
        if self.wide_concentration is None:
            return self
        if not _WIDE_GENERATED_FIELDS.keys() <= self.tables.keys():
            raise ValueError("wide_concentration requires both biosamples and observations mappings.")
        samples, observations = self.tables["biosamples"], self.tables["observations"]
        if (samples.source_file, samples.delimiter) != (observations.source_file, observations.delimiter):
            raise ValueError("Wide biosamples and observations must use the same source_file and delimiter.")
        for name, generated_fields in _WIDE_GENERATED_FIELDS.items():
            table = self.tables[name]
            configured = set(table.column_mapping.values()) | table.constants.keys() | table.value_transforms.keys()
            conflicts = configured & generated_fields
            if conflicts:
                raise ValueError(f"Wide {name} generates these fields: {', '.join(sorted(conflicts))}.")
        return self


def _compute_sha256(path: Path) -> str:
    """Calculate the hex SHA-256 digest of a file."""
    hasher = hashlib.sha256()
    with path.open("rb") as f:
        while chunk := f.read(65536):
            hasher.update(chunk)
    return hasher.hexdigest()


def _read_raw_rows(
    path: Path,
    delimiter: str | None = None,
    *,
    required_columns: set[str] | None = None,
) -> tuple[list[str], list[dict[str, Any]]]:
    """Read raw tabular rows from a CSV, TSV, or Parquet file."""
    if not path.is_file():
        raise IngestError(f"Raw source file {path} does not exist.")

    suffix = path.suffix.lower()
    if suffix == ".parquet":
        table = pq.read_table(path)
        if required_columns is not None:
            _check_wide_header(path, table.column_names, required_columns)
        return table.column_names, table.to_pylist()

    # Plain text CSV / TSV
    delim = delimiter
    if delim is None:
        delim = "\t" if suffix == ".tsv" else ","

    with path.open("r", encoding="utf-8-sig", newline="") as f:
        reader = csv.DictReader(f, delimiter=delim)
        columns = list(reader.fieldnames or [])
        if required_columns is not None:
            _check_wide_header(path, columns, required_columns)
        rows = list(reader)
        if required_columns is not None:
            for row_number, row in enumerate(rows, 1):
                if None in row or any(value is None for value in row.values()):
                    raise IngestError(f"Wide data row {row_number} of {path.name} does not match its header width.")
        return columns, rows


def _check_wide_header(path: Path, columns: list[str], required: set[str]) -> None:
    if len(columns) != len(set(columns)):
        raise IngestError(f"Wide source {path.name} has duplicate column names.")
    missing = required.difference(columns)
    if missing:
        raise IngestError(f"Wide source {path.name} is missing columns: {', '.join(sorted(missing))}.")


def _cast_field(field_name: str, value: Any) -> Any:
    """Cast string values to appropriate target types if required."""
    if value is None:
        return None
    if isinstance(value, str):
        stripped = value.strip()
        if stripped == "" or stripped.lower() in {"na", "null", "none", "nan"}:
            return None
        if field_name in _NUMERIC_FLOAT_FIELDS:
            try:
                return float(stripped)
            except ValueError as exc:
                raise IngestError(f"Could not parse float for field {field_name!r}: {stripped!r}") from exc
        if field_name in _NUMERIC_INT_FIELDS:
            try:
                return int(stripped)
            except ValueError as exc:
                raise IngestError(f"Could not parse int for field {field_name!r}: {stripped!r}") from exc
        if field_name in _BOOL_FIELDS:
            lower = stripped.lower()
            if lower in {"true", "1", "yes", "t", "y"}:
                return True
            if lower in {"false", "0", "no", "f", "n"}:
                return False
            raise IngestError(f"Could not parse boolean for field {field_name!r}: {stripped!r}")
        if field_name == "qc_flags":
            return [f.strip() for f in stripped.split(";") if f.strip()]
        return stripped
    return value


def _map_row(raw_row: dict[str, Any], config: TableMappingConfig) -> dict[str, Any]:
    entity_data: dict[str, Any] = {}
    for raw_column, target_field in config.column_mapping.items():
        if raw_column in raw_row:
            value = raw_row[raw_column]
            value = config.value_transforms.get(target_field, {}).get(str(value), value)
            entity_data[target_field] = _cast_field(target_field, value)
    for target_field, value in config.constants.items():
        if entity_data.get(target_field) is None:
            entity_data[target_field] = _cast_field(target_field, value)
    return entity_data


def _wide_records(
    path: Path,
    wide: WideConcentrationMapping,
    samples_config: TableMappingConfig,
    observations_config: TableMappingConfig,
    doses: dict[str, DoseEvent],
) -> tuple[list[Record], list[Record]]:
    time_sources = {source for source in wide.time_columns.values() if isinstance(source, str)}
    required = wide.time_columns.keys() | time_sources
    required.update(samples_config.column_mapping, observations_config.column_mapping)
    columns, rows = _read_raw_rows(path, samples_config.delimiter, required_columns=required)
    column_numbers = {column: number for number, column in enumerate(columns, 1)}
    samples: list[Record] = []
    observations: list[Record] = []
    for row_number, raw_row in enumerate(rows, 1):
        try:
            sample_data = _map_row(raw_row, samples_config)
            observation_data = _map_row(raw_row, observations_config)
            dose_id = sample_data.get("dose_event_id")
            dose = doses.get(dose_id) if isinstance(dose_id, str) else None
            if dose is None or dose.subject_id != sample_data.get("subject_id"):
                raise ValueError("Wide row must reference a dose belonging to the mapped subject.")
        except (ValueError, IngestError) as exc:
            raise IngestError(f"Wide data row {row_number} of {path.name}: {exc}") from exc

        seen_times: set[float] = set()
        for column, source in wide.time_columns.items():
            raw_cell = raw_row[column]
            raw_value = None if raw_cell is None or raw_cell == "" else str(raw_cell)
            token = raw_value.strip() if raw_value is not None else ""
            try:
                raw_time = raw_row[source] if isinstance(source, str) else source
                time = _cast_field("time_since_dose", raw_time)
                if time is None:
                    if token:
                        raise ValueError("A result requires a sampling time.")
                    continue
                if isinstance(time, bool):
                    raise ValueError("A sampling time must be numeric.")
                time = float(time)
                if time in seen_times:
                    raise ValueError("Duplicate sampling time within the same wide row.")
                seen_times.add(time)
                absolute_time = dose.absolute_time + timedelta(seconds=convert(time, wide.time_unit, "s"))
                sample_id = f"wide-r{row_number}-c{column_numbers[column]}"
                status = ObservationStatus.MISSING
                if token:
                    status = ObservationStatus(wide.status_tokens.get(token, ObservationStatus.QUANTIFIED))
                value = float(token) if status is ObservationStatus.QUANTIFIED else None
                samples.append(Biosample(
                    **sample_data,
                    sample_id=sample_id,
                    collection_time_absolute=absolute_time,
                    time_since_dose=time,
                    time_since_dose_unit=wide.time_unit,
                    is_predose=time < 0,
                ))
                observations.append(Observation(
                    **observation_data,
                    sample_id=sample_id,
                    observation_id=f"{sample_id}-obs",
                    observation_type=ObservationType.CONCENTRATION,
                    raw_value=raw_value,
                    numeric_value=value,
                    status=status,
                ))
            except (ValueError, TypeError, OverflowError, IngestError) as exc:
                raise IngestError(f"Wide data row {row_number}, column {column!r} of {path.name}: {exc}") from exc
    return samples, observations


def load_ingest_mapping(mapping_path: str | Path) -> IngestMappingConfig:
    """Load and validate an ingest_mapping.yaml configuration."""
    path = Path(mapping_path)
    if not path.is_file():
        raise IngestError(f"Mapping configuration file {path} not found.")

    raw_yaml = yaml.safe_load(path.read_text(encoding="utf-8"))
    if not isinstance(raw_yaml, dict):
        raise IngestError(f"Invalid YAML structure in {path}: expected a dictionary.")

    try:
        return IngestMappingConfig.model_validate(raw_yaml)
    except Exception as exc:
        raise IngestError(f"Failed to validate ingest mapping schema in {path}: {exc}") from exc


def ingest_study_from_mapping(
    mapping: IngestMappingConfig | str | Path,
    *,
    base_dir: str | Path | None = None,
    mode: str = "research",
    validate_schema: bool = True,
) -> PharmacologyStudy:
    """Construct and validate a PharmacologyStudy from raw files using declarative mapping.

    The SHA-256 digest of every referenced raw laboratory file is recorded in
    study.source_files for reproducible provenance tracking.
    """
    if isinstance(mapping, (str, Path)):
        mapping_path = Path(mapping)
        config = load_ingest_mapping(mapping_path)
        actual_base_dir = Path(base_dir) if base_dir is not None else mapping_path.parent
    else:
        config = mapping
        if base_dir is None:
            raise IngestError("base_dir is required when passing an IngestMappingConfig object directly.")
        actual_base_dir = Path(base_dir)

    source_files: list[SourceFile] = []
    seen_files: dict[str, str] = {}  # rel_path -> sha256
    loaded_entities: dict[str, list[Record]] = {table_name: [] for table_name in _MODELS}
    wide_source = config.tables["biosamples"].source_file if config.wide_concentration is not None else None

    for table_name, table_config in config.tables.items():
        if table_name not in _MODELS:
            raise IngestError(
                f"Unknown study table {table_name!r}. Allowed tables: {sorted(_MODELS.keys())}"
            )
        model_cls = _MODELS[table_name]
        raw_file_path = actual_base_dir / table_config.source_file
        if not raw_file_path.is_file():
            raise IngestError(
                f"Source file {table_config.source_file!r} for table {table_name!r} "
                f"not found at {raw_file_path}."
            )

        # Track cryptographic hash
        rel_str = table_config.source_file
        if rel_str not in seen_files:
            file_hash = _compute_sha256(raw_file_path)
            seen_files[rel_str] = file_hash
            source_files.append(
                SourceFile(
                    relative_path=rel_str,
                    sha256=file_hash,
                    role="raw_wide_concentrations" if rel_str == wide_source else f"raw_{table_name}",
                )
            )

        if config.wide_concentration is not None and table_name in _WIDE_GENERATED_FIELDS:
            continue
        _, raw_rows = _read_raw_rows(raw_file_path, delimiter=table_config.delimiter)
        for row_idx, raw_row in enumerate(raw_rows):
            entity_data = _map_row(raw_row, table_config)

            # Entity-specific adaptations
            if table_name == "subjects":
                if "body_weight" in entity_data and isinstance(entity_data["body_weight"], (int, float)):
                    bw_unit = entity_data.pop("body_weight_unit", "kg")
                    entity_data["body_weight"] = {"value": entity_data.pop("body_weight"), "unit": bw_unit}
                elif "body_weight_value" in entity_data:
                    bw_val = entity_data.pop("body_weight_value")
                    bw_unit = entity_data.pop("body_weight_unit", "kg")
                    entity_data["body_weight"] = None if bw_val is None else {"value": bw_val, "unit": bw_unit}

            if table_name == "observations" and "observation_id" not in entity_data:
                sample_part = entity_data.get("sample_id", "obs")
                entity_data["observation_id"] = f"{sample_part}_row{row_idx + 1}"

            # Deduplicate dimension tables if multiple rows declare the same entity
            if table_name == "compounds":
                cid = entity_data.get("compound_id")
                if any(getattr(c, "compound_id", None) == cid for c in loaded_entities["compounds"]):
                    continue
            if table_name == "analytes":
                aid = entity_data.get("analyte_id")
                if any(getattr(a, "analyte_id", None) == aid for a in loaded_entities["analytes"]):
                    continue
            if table_name == "assays":
                asid = entity_data.get("assay_id")
                if any(getattr(a, "assay_id", None) == asid for a in loaded_entities["assays"]):
                    continue

            # 3. Instantiate model
            try:
                record = model_cls.model_validate(entity_data)
                loaded_entities[table_name].append(record)
            except Exception as exc:
                raise IngestError(
                    f"Row {row_idx + 1} of {table_config.source_file} failed validation for "
                    f"table {table_name} ({model_cls.__name__}): {exc}\nData: {entity_data}"
                ) from exc

    if config.wide_concentration is not None:
        samples_config = config.tables["biosamples"]
        doses = cast(list[DoseEvent], loaded_entities["dosing_events"])
        doses_by_id = {dose.dose_event_id: dose for dose in doses}
        if len(doses_by_id) != len(doses):
            raise IngestError("Wide concentration import requires unique dose_event_id values.")
        loaded_entities["biosamples"], loaded_entities["observations"] = _wide_records(
            actual_base_dir / samples_config.source_file,
            config.wide_concentration,
            samples_config,
            config.tables["observations"],
            doses_by_id,
        )

    study = PharmacologyStudy(
        metadata=config.study_metadata,
        subjects=loaded_entities["subjects"],  # type: ignore[arg-type]
        compounds=loaded_entities["compounds"],  # type: ignore[arg-type]
        analytes=loaded_entities["analytes"],  # type: ignore[arg-type]
        assays=loaded_entities["assays"],  # type: ignore[arg-type]
        dose_events=loaded_entities["dosing_events"],  # type: ignore[arg-type]
        biosamples=loaded_entities["biosamples"],  # type: ignore[arg-type]
        endpoint_samples=loaded_entities["endpoint_samples"],  # type: ignore[arg-type]
        observations=loaded_entities["observations"],  # type: ignore[arg-type]
        identity_links=loaded_entities["identity_map"],  # type: ignore[arg-type]
    )
    study.attach_source_files(source_files)

    if validate_schema:
        report = study.check(mode=mode)
        if not report.ok:
            raise ValidationFailed(report)

    return study
