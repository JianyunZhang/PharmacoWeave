"""Create the canonical study for the synthetic destructive-sampling example."""

import argparse
from datetime import UTC, datetime, timedelta
from pathlib import Path

from pharmacoweave.core.entities import (
    Analyte,
    AnalyteForm,
    AnalyteRole,
    Assay,
    Biosample,
    Compound,
    DataClass,
    DoseEvent,
    Observation,
    ObservationStatus,
    ObservationType,
    Route,
    StudyMetadata,
    StudyType,
    Subject,
    Timebase,
)
from pharmacoweave.core.study import PharmacologyStudy
from pharmacoweave.ingestion.tabular import write_study_directory

# Each row denotes a different experimental unit. The actual times vary around the nominal schedule.
SAMPLES = (
    (0.95, 3.0),
    (1.05, 5.0),
    (2.95, 5.0),
    (3.00, 7.0),
    (3.05, 9.0),
    (5.95, 1.0),
    (6.05, 3.0),
    (6.00, None),
)


def build_study() -> PharmacologyStudy:
    """Build a synthetic single-dose tissue study with one sample per subject."""
    metadata = StudyMetadata(
        study_id="PW-SYNTH-DESTRUCTIVE",
        title="Synthetic destructive-sampling liver concentrations",
        study_type=StudyType.TK,
        data_class=DataClass.SYNTHETIC,
        species="Rattus norvegicus",
        design_version="1",
        timebases=[Timebase(timebase_id="STUDY-CLOCK", description="Synthetic UTC clock.")],
    )
    compound = Compound(compound_id="SYNTH-DRUG", name="Synthetic example compound")
    analyte = Analyte(
        analyte_id="SYNTH-PARENT",
        name="Total parent in liver homogenate",
        compound_id=compound.compound_id,
        analyte_role=AnalyteRole.PARENT,
        matrix="liver",
    )
    assay = Assay(
        assay_id="ASSAY-LIVER",
        method="Synthetic concentration measurements",
        analyte_id=analyte.analyte_id,
        matrix=analyte.matrix,
        lloq=0.25,
        limit_unit="mg/L",
    )
    dose_time = datetime(2024, 1, 15, 9, tzinfo=UTC)
    subjects: list[Subject] = []
    doses: list[DoseEvent] = []
    biosamples: list[Biosample] = []
    observations: list[Observation] = []
    for index, (actual_time, value) in enumerate(SAMPLES, 1):
        subject_id = f"SUBJ-{index:02d}"
        dose_id = f"DOSE-{index:02d}"
        sample_id = f"SAMPLE-{index:02d}"
        subjects.append(Subject(
            subject_id=subject_id, study_id=metadata.study_id, species=metadata.species, group_id="TK-SINGLE",
        ))
        doses.append(DoseEvent(
            dose_event_id=dose_id, subject_id=subject_id, compound_id=compound.compound_id,
            absolute_time=dose_time, dose_value=1, dose_unit="mg", route=Route.ORAL,
        ))
        biosamples.append(Biosample(
            sample_id=sample_id, subject_id=subject_id,
            collection_time_absolute=dose_time + timedelta(hours=actual_time),
            time_since_dose=actual_time * 60, time_since_dose_unit="min",
            dose_event_id=dose_id, matrix=analyte.matrix, timebase_id="STUDY-CLOCK",
        ))
        observations.append(Observation(
            observation_id=f"OBS-{index:02d}", sample_id=sample_id, analyte_id=analyte.analyte_id,
            assay_id=assay.assay_id, observation_type=ObservationType.CONCENTRATION,
            status=ObservationStatus.BLQ if value is None else ObservationStatus.QUANTIFIED,
            analyte_form=AnalyteForm.TOTAL, numeric_value=value, unit="mg/L",
            raw_value="<LLOQ" if value is None else str(value),
        ))
    return PharmacologyStudy(
        metadata=metadata, compounds=[compound], analytes=[analyte], assays=[assay],
        subjects=subjects, dose_events=doses, biosamples=biosamples, observations=observations,
    )


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("destination", type=Path)
    args = parser.parse_args()
    if args.destination.exists():
        parser.error("Select a new destination directory.")
    write_study_directory(build_study(), args.destination, file_format="parquet")
