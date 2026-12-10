"""Write a new synthetic study for the TheraWeave compound-review example."""

import argparse
from pathlib import Path

from examples.iv_bolus_case import build_study
from pharmacoweave.core.entities import (
    Analyte,
    AnalyteRole,
    Assay,
    AssayQuantitation,
    Observation,
    ObservationStatus,
    ObservationType,
    QcStatus,
    StudyType,
)
from pharmacoweave.core.study import PharmacologyStudy
from pharmacoweave.ingestion.tabular import write_study_directory


def build_endpoint_study() -> PharmacologyStudy:
    study = build_study()
    metadata = study.metadata.model_copy(
        update={
            "study_id": "PW-SYNTH-PD-001",
            "title": "Synthetic compound endpoint review",
            "study_type": StudyType.PKPD,
            "description": "Two simulated subjects with repeated sampling and one unmeasured PD endpoint.",
        }
    )
    compound = study.compounds[0].model_copy(update={"theraweave_candidate_id": "SYNTHETIC_DRUG"})
    biomarker = Analyte(
        analyte_id="MARKER-A", name="Synthetic marker activity", analyte_role=AnalyteRole.BIOMARKER, matrix="plasma"
    )
    assay = Assay(
        assay_id="ACTIVITY-A",
        method="Synthetic relative activity",
        analyte_id=biomarker.analyte_id,
        matrix="plasma",
        quantitation=AssayQuantitation.OTHER,
        qc_status=QcStatus.ACCEPTED,
    )
    readings = [("SUBJ-01-T0005", 0.0), ("SUBJ-01-T0015", 24.0), ("SUBJ-02-T0015", None)]
    effects = [
        Observation(
            observation_id=f"EFFECT-{sample}",
            sample_id=sample,
            observation_type=ObservationType.EFFECT,
            analyte_id=biomarker.analyte_id,
            assay_id=assay.assay_id,
            unit="percent",
            numeric_value=value,
            status=ObservationStatus.MISSING if value is None else ObservationStatus.QUANTIFIED,
            exclusion_reason="Sample unavailable" if value is None else None,
        )
        for sample, value in readings
    ]
    return study.model_copy(
        update={
            "metadata": metadata,
            "subjects": [s.model_copy(update={"study_id": metadata.study_id}) for s in study.subjects],
            "compounds": [compound],
            "analytes": [*study.analytes, biomarker],
            "assays": [*study.assays, assay],
            "observations": [*study.observations, *effects],
            "identity_links": [],
        }
    )


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("destination", type=Path)
    destination = parser.parse_args().destination
    destination.mkdir(parents=True, exist_ok=False)
    write_study_directory(build_endpoint_study(), destination)
