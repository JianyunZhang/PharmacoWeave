"""Unit tests for declarative ingest mapping from raw laboratory files."""

import hashlib
from pathlib import Path

import pyarrow as pa
import pyarrow.parquet as pq
import pytest

from pharmacoweave.core.entities import ObservationStatus, Route
from pharmacoweave.core.study import PharmacologyStudy
from pharmacoweave.errors import IngestError
from pharmacoweave.ingestion.mapping import (
    IngestMappingConfig,
    ingest_study_from_mapping,
    load_ingest_mapping,
)
from pharmacoweave.ingestion.tabular import write_study_directory


def _setup_raw_data(tmp_path: Path) -> Path:
    raw_dir = tmp_path / "raw_lab"
    raw_dir.mkdir(parents=True)

    # 1. Raw subjects file
    (raw_dir / "lab_animals.csv").write_text(
        "AnimalTag,BodyWeightKg,SexCode\n"
        "RAT-01,0.25,F\n"
        "RAT-02,0.30,M\n",
        encoding="utf-8",
    )

    # 2. Raw dosing file
    (raw_dir / "lab_dosing.csv").write_text(
        "DoseTag,AnimalTag,DrugCode,RouteStr,AmountMg,TimeAdmin\n"
        "D-01,RAT-01,TEST-DRUG,iv_bolus,0.25,2024-01-15T09:00:00Z\n"
        "D-02,RAT-02,TEST-DRUG,iv_bolus,0.30,2024-01-15T09:00:00Z\n",
        encoding="utf-8",
    )

    # 3. Raw PK samples and concentrations file
    (raw_dir / "lab_pk_results.csv").write_text(
        "SampleTag,AnimalTag,DoseTag,TimeMin,ConcentrationUgMl,StatusFlag,CollectionTime\n"
        "S-01-01,RAT-01,D-01,5.0,0.95,QUANTIFIED,2024-01-15T09:05:00Z\n"
        "S-01-02,RAT-01,D-01,60.0,0.12,QUANTIFIED,2024-01-15T10:00:00Z\n"
        "S-01-03,RAT-01,D-01,1440.0,,<LLOQ,2024-01-16T09:00:00Z\n"
        "S-02-01,RAT-02,D-02,5.0,1.10,QUANTIFIED,2024-01-15T09:05:00Z\n",
        encoding="utf-8",
    )

    # 4. Ingest mapping YAML
    mapping_yaml = """
schema_name: "pharmacology-ingest-mapping"
schema_version: "0.1.0"
study_metadata:
  study_id: "STUDY-MAPPING-TEST"
  title: "Heterogeneous Raw Data Ingestion Test"
  study_type: "pk"
  data_class: "preclinical_animal"
  species: "Rattus norvegicus"
  design_version: "1.0"
  timebases:
    - timebase_id: "LAB-CLOCK"
      description: "Master NTP clock"

tables:
  subjects:
    source_file: "lab_animals.csv"
    column_mapping:
      AnimalTag: "subject_id"
      BodyWeightKg: "body_weight"
      SexCode: "sex"
    constants:
      species: "Rattus norvegicus"
      body_weight_unit: "kg"
      study_id: "STUDY-MAPPING-TEST"
    value_transforms:
      sex:
        "F": "female"
        "M": "male"

  compounds:
    source_file: "lab_dosing.csv"
    column_mapping:
      DrugCode: "compound_id"
    constants:
      name: "Test Compound"

  analytes:
    source_file: "lab_dosing.csv"
    column_mapping:
      DrugCode: "compound_id"
    constants:
      analyte_id: "ANALYTE-TEST"
      name: "Parent Test Analyte"
      analyte_role: "parent"
      matrix: "plasma"

  assays:
    source_file: "lab_dosing.csv"
    column_mapping: {}
    constants:
      assay_id: "ASSAY-TEST"
      method: "LC-MS/MS"
      analyte_id: "ANALYTE-TEST"
      matrix: "plasma"
      calibration_id: "CAL-01"
      lloq: 0.01
      uloq: 10.0
      limit_unit: "ug/mL"
      qc_status: "accepted"

  dosing_events:
    source_file: "lab_dosing.csv"
    column_mapping:
      DoseTag: "dose_event_id"
      AnimalTag: "subject_id"
      DrugCode: "compound_id"
      RouteStr: "route"
      AmountMg: "dose_value"
      TimeAdmin: "absolute_time"
    constants:
      dose_unit: "mg"

  biosamples:
    source_file: "lab_pk_results.csv"
    column_mapping:
      SampleTag: "sample_id"
      AnimalTag: "subject_id"
      DoseTag: "dose_event_id"
      TimeMin: "time_since_dose"
      CollectionTime: "collection_time_absolute"
    constants:
      time_since_dose_unit: "min"
      matrix: "plasma"
      timebase_id: "LAB-CLOCK"
      is_predose: false

  observations:
    source_file: "lab_pk_results.csv"
    column_mapping:
      SampleTag: "sample_id"
      ConcentrationUgMl: "numeric_value"
      StatusFlag: "status"
    constants:
      observation_type: "concentration"
      unit: "ug/mL"
      analyte_id: "ANALYTE-TEST"
      assay_id: "ASSAY-TEST"
    value_transforms:
      status:
        "QUANTIFIED": "quantified"
        "<LLOQ": "BLQ"
"""
    mapping_path = raw_dir / "ingest_mapping.yaml"
    mapping_path.write_text(mapping_yaml, encoding="utf-8")
    return mapping_path


def test_load_ingest_mapping(tmp_path: Path) -> None:
    mapping_path = _setup_raw_data(tmp_path)
    config = load_ingest_mapping(mapping_path)
    assert isinstance(config, IngestMappingConfig)
    assert config.study_metadata.study_id == "STUDY-MAPPING-TEST"
    assert "subjects" in config.tables
    assert config.tables["subjects"].source_file == "lab_animals.csv"


def test_ingest_study_from_mapping(tmp_path: Path) -> None:
    mapping_path = _setup_raw_data(tmp_path)
    study = ingest_study_from_mapping(mapping_path)

    # 1. Check entities
    assert len(study.subjects) == 2
    assert study.subjects[0].subject_id == "RAT-01"
    assert study.subjects[0].sex == "female"
    assert study.subjects[1].sex == "male"
    assert study.subjects[0].body_weight.value == 0.25
    assert study.subjects[0].body_weight.unit == "kg"

    assert len(study.dose_events) == 2
    assert study.dose_events[0].route == Route.IV_BOLUS
    assert study.dose_events[0].dose_value == 0.25

    assert len(study.biosamples) == 4
    assert len(study.observations) == 4

    # Check value transform for BLQ
    blq_obs = next(o for o in study.observations if o.status == ObservationStatus.BLQ)
    assert blq_obs.numeric_value is None

    # 2. Check source file hashes preserved
    assert len(study.source_files) == 3  # lab_animals.csv, lab_dosing.csv, lab_pk_results.csv
    for sf in study.source_files:
        disk_file = mapping_path.parent / sf.relative_path
        expected_sha = hashlib.sha256(disk_file.read_bytes()).hexdigest()
        assert sf.sha256 == expected_sha

    # 3. Check study check / validation
    report = study.check()
    assert report.ok, str(report)


def test_ingest_study_missing_file_raises(tmp_path: Path) -> None:
    mapping_path = _setup_raw_data(tmp_path)
    # Delete one file
    (mapping_path.parent / "lab_animals.csv").unlink()

    with pytest.raises(IngestError, match="not found"):
        ingest_study_from_mapping(mapping_path)


def _wide_config(tmp_path: Path, filename: str) -> tuple[IngestMappingConfig, Path]:
    mapping_path = _setup_raw_data(tmp_path)
    payload = load_ingest_mapping(mapping_path).model_dump(mode="json")
    payload["wide_concentration"] = {
        "time_unit": "min",
        "time_columns": {"Pre": -5, "Peak": 5, "Tail": "ActualTime", "Late": 1440},
    }
    payload["tables"]["biosamples"] = {
        "source_file": filename,
        "column_mapping": {"Subject": "subject_id", "Dose": "dose_event_id"},
        "constants": {"matrix": "plasma", "timebase_id": "LAB-CLOCK"},
    }
    payload["tables"]["observations"] = {
        "source_file": filename,
        "constants": {"unit": "ug/mL", "analyte_id": "ANALYTE-TEST", "assay_id": "ASSAY-TEST"},
    }
    return IngestMappingConfig.model_validate(payload), mapping_path.parent / filename


@pytest.mark.parametrize("extension", ["csv", "tsv", "parquet"])
def test_wide_ingest_keeps_sample_times_censoring_and_source(tmp_path: Path, extension: str) -> None:
    config, source = _wide_config(tmp_path, f"wide.{extension}")
    header = ["Subject", "Dose", "Pre", "Peak", "ActualTime", "Tail", "Late"]
    rows = [
        ["RAT-01", "D-01", " <LLOQ ", "0.950123456789", "59.75", "0.12", ""],
        ["RAT-02", "D-02", "NA", "1.10", "", "", ">ULOQ"],
    ]
    if extension == "parquet":
        table = pa.Table.from_pylist([dict(zip(header, row, strict=True)) for row in rows])
        pq.write_table(table, source)
    else:
        delimiter = "\t" if extension == "tsv" else ","
        source.write_text("\n".join(delimiter.join(row) for row in [header, *rows]) + "\n", encoding="utf-8")
    study = ingest_study_from_mapping(config, base_dir=source.parent, mode="strict")

    assert len(study.biosamples) == len(study.observations) == 7
    assert study.biosamples[0].is_predose
    assert study.biosamples[2].time_since_dose == 59.75
    assert study.biosamples[2].collection_time_absolute.isoformat() == "2024-01-15T09:59:45+00:00"
    assert study.biosamples[3].collection_time_absolute.isoformat() == "2024-01-16T09:00:00+00:00"
    assert [(obs.status, obs.numeric_value, obs.raw_value) for obs in study.observations] == [
        (ObservationStatus.BLQ, None, " <LLOQ "),
        (ObservationStatus.QUANTIFIED, 0.950123456789, "0.950123456789"),
        (ObservationStatus.QUANTIFIED, 0.12, "0.12"),
        (ObservationStatus.MISSING, None, None),
        (ObservationStatus.MISSING, None, "NA"),
        (ObservationStatus.QUANTIFIED, 1.1, "1.10"),
        (ObservationStatus.ABOVE_ULOQ, None, ">ULOQ"),
    ]
    assert [obs.sample_id for obs in study.observations] == [sample.sample_id for sample in study.biosamples]
    assert study.observations[-1].observation_id == "wide-r2-c7-obs"
    raw_source = next(file for file in study.source_files if file.role == "raw_wide_concentrations")
    assert raw_source.relative_path == source.name
    assert raw_source.sha256 == hashlib.sha256(source.read_bytes()).hexdigest()
    destination = tmp_path / "canonical"
    write_study_directory(study, destination, file_format=extension)
    reloaded = PharmacologyStudy.from_files(destination)
    assert reloaded.biosamples == study.biosamples
    assert reloaded.observations == study.observations
    assert raw_source in reloaded.source_files


@pytest.mark.parametrize(
    ("header", "row", "message"),
    [
        ("Subject,Dose,Pre,Peak,ActualTime,Tail", "", "missing columns: Late"),
        ("Subject,Dose,Pre,Peak,ActualTime,Tail,Late,Late", "", "duplicate column names"),
        ("Subject,Dose,Pre,Peak,ActualTime,Tail,Late", "RAT-01,D-01,BLQ,0.95,59.75,0.12", "header width"),
        ("Subject,Dose,Pre,Peak,ActualTime,Tail,Late", "RAT-01,D-01,BLQ,0.95,,0.12,", "requires a sampling time"),
        ("Subject,Dose,Pre,Peak,ActualTime,Tail,Late", "RAT-01,D-01,BLQ,0.95,5,0.12,", "Duplicate sampling time"),
        ("Subject,Dose,Pre,Peak,ActualTime,Tail,Late", "RAT-01,D-01,BLQ,0,59.75,0.12,", "must be positive"),
        ("Subject,Dose,Pre,Peak,ActualTime,Tail,Late", "RAT-01,D-02,BLQ,0.95,59.75,0.12,", "mapped subject"),
    ],
)
def test_wide_ingest_rejects_ambiguous_or_invalid_cells(
    tmp_path: Path, header: str, row: str, message: str,
) -> None:
    config, source = _wide_config(tmp_path, "wide.csv")
    source.write_text(f"{header}\n{row}\n", encoding="utf-8")
    with pytest.raises(IngestError, match=message):
        ingest_study_from_mapping(config, base_dir=source.parent)
