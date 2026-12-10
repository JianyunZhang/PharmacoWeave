"""Create a labelled synthetic two-endpoint study with explicit pair or cage allocation."""

import argparse
from pathlib import Path
from typing import Literal

from pharmacoweave.core.entities import (
    Analyte,
    AnalyteRole,
    Assay,
    AssayQuantitation,
    Compound,
    DataClass,
    EndpointSample,
    Observation,
    ObservationStatus,
    ObservationType,
    StudyMetadata,
    StudyType,
    Subject,
    Timebase,
)
from pharmacoweave.core.study import PharmacologyStudy
from pharmacoweave.ingestion.tabular import write_study_directory
from pharmacoweave.pd_models.controlled_endpoint import EndpointDefinition, Window
from pharmacoweave.pd_models.endpoint_family import EndpointFamilyDesign


def make_case(design: Literal["matched_pairs", "cage_randomized"]):
    sid, cid = f"SYNTH-{design}", "SYNTH-ARTICLE"
    meta = StudyMetadata(
        study_id=sid,
        title="Synthetic parallel-arm lipid endpoints",
        study_type=StudyType.PD,
        data_class=DataClass.SYNTHETIC,
        species="Mus musculus",
        design_version="1",
        timebases=[Timebase(timebase_id="study-start", description="Synthetic protocol origin")],
    )
    subjects = []
    samples = []
    observations = []
    assignments = {}
    endpoints = {}
    analytes = []
    assays = []
    for label, name in [("TG", "Hepatic triglyceride"), ("TC", "Hepatic total cholesterol")]:
        analytes.append(Analyte(analyte_id=label, name=name, analyte_role=AnalyteRole.BIOMARKER, matrix="liver"))
        assays.append(
            Assay(
                assay_id=label,
                method=f"Synthetic {label} assay",
                analyte_id=label,
                matrix="liver",
                quantitation=AssayQuantitation.OTHER,
            )
        )
        endpoints[label] = EndpointDefinition(
            study_id=sid,
            design_version="1",
            protocol_ref="Synthetic two-endpoint protocol",
            treatment_group="T",
            control_group="C",
            control_kind="vehicle",
            compound_id=cid,
            assay_id=label,
            unit="mg/g",
            direction="lower_is_better",
            timebase_id="study-start",
            timing_basis="nominal",
            endpoint_window=Window(start_h=24, end_h=24),
            baseline="post_only",
        )
    for arm in ("C", "T"):
        for i in range(8):
            subject = f"{arm}{i + 1}"
            sample = f"liver-{subject}"
            subjects.append(Subject(subject_id=subject, study_id=sid, species=meta.species, group_id=arm))
            assignments[subject] = f"pair{i + 1}" if design == "matched_pairs" else f"{arm}-cage{i // 2 + 1}"
            samples.append(
                EndpointSample(
                    sample_id=sample,
                    subject_id=subject,
                    matrix="liver",
                    timebase_id="study-start",
                    elapsed_time=24,
                    elapsed_time_unit="h",
                    timing_basis="nominal",
                    intervention="treatment" if arm == "T" else "vehicle",
                    compound_id=cid if arm == "T" else None,
                    administration_ref=f"Synthetic {arm} administration",
                    source_ref=f"synthetic specimen {sample}",
                )
            )
            for label in endpoints:
                baseline = (50 + i * 1.7) if label == "TG" else (8 + i * 0.4)
                effect = (6 + i % 3) if label == "TG" else (0.8 + 0.15 * (i % 4))
                value = None if (subject, label) == ("C8", "TC") else baseline - (effect if arm == "T" else 0)
                observations.append(
                    Observation(
                        observation_id=f"{subject}-{label}",
                        sample_id=sample,
                        observation_type=ObservationType.EFFECT,
                        analyte_id=label,
                        assay_id=label,
                        unit="mg/g",
                        status=ObservationStatus.QUANTIFIED if value is not None else ObservationStatus.MISSING,
                        numeric_value=value,
                    )
                )
    study = PharmacologyStudy(
        metadata=meta,
        subjects=subjects,
        compounds=[Compound(compound_id=cid, name="Synthetic article")],
        endpoint_samples=samples,
        observations=observations,
        analytes=analytes,
        assays=assays,
    )
    spec = EndpointFamilyDesign(
        design=design,
        endpoints=endpoints,
        subject_to_unit=assignments,
        assignment_source="Explicit synthetic allocation generated for this design.",
    )
    return study, spec


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("output", type=Path)
    parser.add_argument("--design", choices=["matched_pairs", "cage_randomized"], default="matched_pairs")
    args = parser.parse_args()
    study, spec = make_case(args.design)
    args.output.mkdir(parents=True, exist_ok=False)
    write_study_directory(study, args.output / "study")
    (args.output / "family.json").write_text(spec.model_dump_json(indent=2) + "\n", encoding="utf-8")
