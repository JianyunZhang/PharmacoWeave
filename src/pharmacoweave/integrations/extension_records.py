"""Bind extended analysis records to their registered materials and expose the relevant evidence per compound."""

from collections import defaultdict
from typing import Any

from pharmacoweave.core.study import PharmacologyStudy
from pharmacoweave.diagnostics.qikprop import QikPropAudit
from pharmacoweave.errors import AnalysisError
from pharmacoweave.ingestion.gdsc import GdscSummary, repeatability
from pharmacoweave.integrations.structural_outputs import DesmondDesign, StructuralReport
from pharmacoweave.pbpk.perfusion import DynamicPerfusionResult
from pharmacoweave.pd_models.endpoint_family import EndpointFamilyReport, compare_endpoint_family
from pharmacoweave.pd_models.plate_response import PlateResponse
from pharmacoweave.population_pk.mixed import PopulationFit, fit_population_pk
from pharmacoweave.qsp.myelosuppression import MarrowResult


def bind_extended_record(study: PharmacologyStudy, record: Any, plate: PlateResponse | None = None) -> None:
    """Check identity before creating an output directory. Legacy accepted-record kinds retain their own contract."""
    ids = {c.compound_id for c in study.compounds}
    if isinstance(record, (DynamicPerfusionResult, MarrowResult)):
        if record.request.study_id != study.metadata.study_id or record.request.compound_id not in ids:
            raise AnalysisError("The mechanistic scenario must name the bundle study and a registered compound.")
    elif isinstance(record, PopulationFit):
        if record != fit_population_pk(study, record.design):
            raise AnalysisError("Population fit differs from the source study and design.")
    elif isinstance(record, EndpointFamilyReport):
        if record != compare_endpoint_family(study, record.design):
            raise AnalysisError("Endpoint family report differs from the source study and assignments.")
    elif isinstance(record, StructuralReport):
        labels = {p.ligand for p in record.poses} | {n.ligand for n in record.ligands}
        labels.update(i for e in record.edges for i in (e.from_ligand, e.to_ligand))
        if isinstance(record.design, DesmondDesign):
            labels.add(record.design.ligand)
        mapped = {record.design.identities[k] for k in labels if k in record.design.identities}
        if record.design.study_id != study.metadata.study_id or not mapped or not mapped <= ids:
            raise AnalysisError("Structural results need explicit, registered identities in this bundle study.")
    elif isinstance(record, QikPropAudit):
        materials = {p.material.compound_id for p in record.properties if p.material is not None}
        observed = {m.record.compound_id for m in record.design.measurements}
        observed.update(m.compound_id for m in record.design.partition_measurements)
        if not materials or not (materials | observed) <= ids:
            raise AnalysisError("A QikProp bundle requires explicitly mapped study compounds for the audit.")
    elif isinstance(record, GdscSummary):
        if record.design.study_id != study.metadata.study_id or record.design.compound_id not in ids:
            raise AnalysisError("GDSC selection differs from the registered study and compound.")
        if (
            plate is None
            or plate.assay.protocol.compound_id != record.design.compound_id
            or {(w.plate_id, w.experiment_id) for w in plate.assay.wells}
            != set(record.design.experiment_by_barcode.items())
            or repeatability(plate) != (record.geometric_sd_fold, record.max_min_fold)
        ):
            raise AnalysisError("GDSC repeatability must match the plate responses and declared run assignments.")


def compound_rows(payload: Any) -> dict[str, list[tuple[str, dict[str, Any]]]]:
    rows: dict[str, list[tuple[str, dict[str, Any]]]] = defaultdict(list)
    if not isinstance(payload, dict):
        return rows
    name = payload.get("schema_name")

    def add(cid, domain, label, value, unit, status, trace):
        rows[cid].append(
            (
                domain,
                dict(label=label, value=value, unit=unit, status=status, trace=trace, source_role="accepted_record"),
            )
        )

    if name == "pharmacoweave-structural-outputs":
        report = StructuralReport.model_validate(payload)
        mapping = report.design.identities
        for e in report.edges:
            direction = f"{e.from_ligand} → {e.to_ligand}"
            for cid in {mapping[label] for label in (e.from_ligand, e.to_ligand) if label in mapping}:
                add(
                    cid,
                    "structure",
                    f"FEP+ CCC ΔΔG ({direction})",
                    e.cycle_corrected_ddg,
                    "kcal/mol",
                    "predicted",
                    e.model_dump(mode="json"),
                )
        for n in report.ligands:
            if n.ligand in mapping:
                add(
                    mapping[n.ligand],
                    "structure",
                    f"FEP+ mean-aligned ΔG ({n.ligand})",
                    n.mean_aligned_predicted_dg,
                    "kcal/mol",
                    "predicted",
                    n.model_dump(mode="json"),
                )
        for p in report.poses:
            if p.ligand in mapping:
                add(
                    mapping[p.ligand],
                    "structure",
                    f"Glide pose {p.sdf_record}",
                    p.docking_score,
                    "Glide score",
                    "predicted",
                    p.model_dump(mode="json", exclude={"molblock"}),
                )
        if isinstance(report.design, DesmondDesign) and report.design.ligand in mapping and report.frames:
            frame = report.frames[-1]
            for field, value in frame.rmsd_angstrom.items():
                add(
                    mapping[report.design.ligand],
                    "structure",
                    f"Desmond {field} at frame {frame.frame}",
                    value,
                    "Å",
                    "predicted",
                    dict(
                        first_frame=report.frames[0].frame,
                        n_frames=len(report.frames),
                        last_frame=frame.model_dump(mode="json"),
                    ),
                )
        for entries in rows.values():
            for _, entry in entries:
                entry["trace"]["target_ref"] = report.design.target_ref
                entry["trace"]["protocol_ref"] = report.design.protocol_ref
                entry["trace"]["source_ref"] = report.design.source_ref
                entry["trace"]["software_version"] = report.design.software_version
    elif name == "pharmacoweave-one-compartment-mixed-pk":
        fit = PopulationFit.model_validate(payload)
        trace = fit.model_dump(mode="json", exclude={"points", "sources"})
        for label, estimate, unit in [
            (fit.volume_semantic, fit.volume_l, "L"),
            (fit.clearance_semantic, fit.clearance_l_h, "L/h"),
        ]:
            add(fit.design.compound_id, "models", f"Population typical {label}", estimate, unit, fit.status, trace)
    elif name == "pharmacoweave-endpoint-family":
        family = EndpointFamilyReport.model_validate(payload)
        for key, c in family.contrasts.items():
            endpoint = family.design.endpoints[key]
            add(
                endpoint.compound_id,
                "effect",
                f"{key} treatment − control ({family.design.design})",
                c.difference,
                c.unit,
                c.interval_reason or "estimated",
                c.model_dump(mode="json"),
            )
    elif name == "pharmacoweave-dynamic-perfusion":
        perf = DynamicPerfusionResult.model_validate(payload)
        point = perf.curve[-1]
        for organ, value in point.concentrations_mg_l.items():
            add(
                perf.request.compound_id,
                "models",
                f"{organ} at {point.time_h:g} h",
                value,
                "mg/L",
                "predicted",
                dict(time_h=point.time_h, n_times=len(perf.curve), parameter_source=perf.request.source),
            )
    elif name == "pharmacoweave-feedback-myelopoiesis":
        marrow = MarrowResult.model_validate(payload)
        point_m = marrow.curve[-1]
        add(
            marrow.request.compound_id,
            "models",
            f"Circulating cells at {point_m.time_h:g} h",
            point_m.circulating,
            "10^9/L",
            "predicted",
            point_m.model_dump(mode="json"),
        )
    elif name == "pharmacoweave-gdsc-repeatability":
        summary = GdscSummary.model_validate(payload)
        add(
            summary.design.compound_id,
            "activity",
            "Between-run geometric SD",
            summary.geometric_sd_fold,
            "fold",
            "estimated" if summary.geometric_sd_fold is not None else "insufficient estimates",
            summary.model_dump(mode="json"),
        )
    elif name == "pharmacoweave-qikprop-audit":
        audit = QikPropAudit.model_validate(payload)
        for prop in audit.properties:
            if prop.material:
                add(
                    prop.material.compound_id,
                    "ADME",
                    prop.property_name,
                    prop.value,
                    prop.unit,
                    "predicted",
                    prop.model_dump(mode="json") | {"source_sha256": audit.source.sha256},
                )
    return rows
