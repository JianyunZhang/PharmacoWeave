"""Read-only, condition-aware comparison of explicitly identified compounds in local bundles."""

from __future__ import annotations

import hashlib
import io
import json
from collections import Counter, defaultdict
from datetime import datetime
from pathlib import Path
from typing import Any, Literal

import pyarrow.parquet as pq
from jinja2 import Environment, PackageLoader, select_autoescape

from pharmacoweave.core.entities import Compound, Record
from pharmacoweave.core.provenance import ResultBundleManifest
from pharmacoweave.core.units import convert
from pharmacoweave.errors import IngestError
from pharmacoweave.pd_models.controlled_endpoint import EndpointComparison
from pharmacoweave.pd_models.plate_response import PlateResponse

Row = dict[str, Any]


class CompoundStudyView(Record):
    study_id: str
    run_id: str
    data_class: str
    species: str
    compound: Compound
    manifest_sha256: str
    sources: dict[str, str]
    formulations: list[str]
    domains: dict[str, list[Row]]
    observed_coverage: dict[str, Row]
    conditions: dict[str, dict[str, list[str]]]


class CompoundComparison(Record):
    schema_name: Literal["pharmacoweave-compound-comparison"] = "pharmacoweave-compound-comparison"
    schema_version: Literal["1"] = "1"
    studies: list[CompoundStudyView]
    comparability_notes: list[str]


def _read_bundle(root: Path) -> tuple[ResultBundleManifest, str, dict[str, Path]]:
    from pharmacoweave.core.bundle_verify import verify_bundle

    root = root.resolve()
    raw = (root / "manifest.json").read_bytes()
    manifest = ResultBundleManifest.model_validate_json(raw)
    roles = {f.role: f.path for f in manifest.files}
    if roles != manifest.data or len(roles) != len(manifest.files) or len(set(roles.values())) != len(roles):
        raise IngestError("Bundle data must reference unique, checksummed file roles.")
    paths = {role: (root / path).resolve() for role, path in roles.items()}
    if any(not p.is_relative_to(root) for p in (*paths.values(), (root / manifest.provenance).resolve())):
        raise IngestError("A bundle member points outside the selected directory.")
    verification = verify_bundle(root)
    if not verification.is_valid:
        raise IngestError(f"Invalid bundle {root.name}: {'; '.join(verification.errors)}")
    return manifest, hashlib.sha256(raw).hexdigest(), paths


def _specimen_time(sample: Row) -> tuple[str, float]:
    if "elapsed_time" in sample:
        clock = f"{sample['timing_basis']}, {sample['timebase_id']}, {sample['time_origin']}"
        return clock, convert(sample["elapsed_time"], sample["elapsed_time_unit"], "h")
    return f"relative to dose, {sample['timebase_id']}", convert(
        sample["time_since_dose"], sample["time_since_dose_unit"], "h"
    )


def _add_context(conditions: dict[str, dict[str, set[str]]], domain: str, **fields: Any) -> None:
    for key, value in fields.items():
        conditions[domain][key].add(str(value) if value is not None else "unknown")


def _profile_trace(result: Row, dose: Row, rows: list[Row]) -> list[Row]:
    profile = [
        row
        for row in rows
        if row["sample"]["subject_id"] == result["subject_id"]
        and row["observation"]["analyte_id"] == result["analyte_id"]
    ]
    if result.get("regimen", "single_dose") == "single_dose":
        return [r for r in profile if r["dose"]["dose_event_id"] == dose["dose_event_id"]]
    anchor = datetime.fromisoformat(dose["absolute_time"])
    return [
        r
        for r in profile
        if 0
        <= (datetime.fromisoformat(r["sample"]["collection_time_absolute"]) - anchor).total_seconds() / 3600
        <= result["dosing_interval_h"]
    ]


def _study_views(root: Path, selected: set[str]) -> list[CompoundStudyView]:
    manifest, digest, paths = _read_bundle(root)
    required = {
        "study_metadata",
        "compounds",
        "biosamples",
        "dosing_events",
        "assays",
        "subjects",
        "concentration_observations",
        "pd_observations",
        "toxicology_observations",
    }
    if missing := required - paths.keys():
        raise IngestError(f"Study bundle lacks required roles: {sorted(missing)}.")
    hashes = {f.role: f.sha256 for f in manifest.files}

    def content(role: str) -> bytes:
        data = paths[role].read_bytes()
        if hashlib.sha256(data).hexdigest() != hashes[role]:
            raise IngestError(f"Bundle member changed during comparison: {role}.")
        return data

    meta = json.loads(content("study_metadata"))
    if meta["study_id"] != manifest.study_id:
        raise IngestError("Manifest and metadata study IDs differ.")

    def table(role: str) -> list[Row]:
        return pq.read_table(io.BytesIO(content(role))).to_pylist() if role in paths else []

    doses = {r["dose_event_id"]: r for r in table("dosing_events")}
    samples = {r["sample_id"]: r for r in [*table("biosamples"), *table("endpoint_samples")]}
    assays = {r["assay_id"]: r for r in table("assays")}
    observations: dict[str, list[Row]] = defaultdict(list)
    for role in ("concentration_observations", "pd_observations", "toxicology_observations"):
        for obs in table(role):
            sample = samples[obs["sample_id"]]
            dose = doses.get(sample.get("dose_event_id"))
            compound_id = dose["compound_id"] if dose else sample.get("compound_id")
            if compound_id:
                observations[compound_id].append(
                    dict(
                        observation=obs,
                        sample=sample,
                        dose=dose,
                        source_role=role,
                        assay_method=(assays.get(obs["assay_id"]) or {}).get("method"),
                    )
                )
    nca, tox, adme = table("nca_parameters"), table("tox_endpoints"), table("in_vitro_adme")
    plate = PlateResponse.model_validate_json(content("plate_response")) if "plate_response" in paths else None
    effect = (
        EndpointComparison.model_validate_json(content("endpoint_comparison"))
        if "endpoint_comparison" in paths
        else None
    )
    review = (
        json.loads(content("endpoint_assessment")).get("compound_review") if "endpoint_assessment" in paths else None
    )
    source_uris = {k: p.as_uri() for k, p in paths.items()}
    source_uris["manifest"] = (root.resolve() / "manifest.json").as_uri()
    from pharmacoweave.integrations.extension_records import compound_rows

    additional = compound_rows(json.loads(content("accepted_record"))) if "accepted_record" in paths else {}
    views = []
    for article in table("compounds"):
        compound = Compound.model_validate(article)
        cid = compound.compound_id
        aliases = {cid, f"{manifest.study_id}/{cid}", compound.theraweave_candidate_id}
        if selected and selected.isdisjoint(aliases):
            continue
        domains: dict[str, list[Row]] = {name: [] for name in ("activity", "exposure", "effect", "toxicity", "ADME")}
        conditions: dict[str, dict[str, set[str]]] = defaultdict(lambda: defaultdict(set))
        for domain, extra in additional.get(cid, []):
            domains.setdefault(domain, []).append(extra)
            if domain == "structure":
                _add_context(conditions,domain,target=extra["trace"]["target_ref"],protocol=extra["trace"]["protocol_ref"],
                             software_version=extra["trace"]["software_version"])
        sampling: dict[tuple[str, str], set[float]] = defaultdict(set)
        observed: dict[str, list[Row]] = defaultdict(list)
        raw_pk = []
        for item in observations[cid]:
            obs, sample = item["observation"], item["sample"]
            kind = obs["observation_type"]
            domain = "exposure" if kind == "concentration" else kind
            observed[domain].append(item)
            clock, hour = _specimen_time(sample)
            sampling[domain, clock].add(hour)
            _add_context(
                conditions,
                domain,
                matrix=sample["matrix"],
                method=item["assay_method"],
                analyte=obs["analyte_id"],
                analyte_form=obs.get("analyte_form", "unspecified"),
            )
            if kind == "concentration":
                raw_pk.append(item)
            else:
                domains[domain].append(
                    dict(
                        label=obs["observation_id"],
                        value=obs["numeric_value"],
                        unit=obs["unit"],
                        status=obs["status"],
                        source_role=item["source_role"],
                        trace=item,
                    )
                )
        for (domain, clock), times in sampling.items():
            bounds = f"{min(times):.6g} to {max(times):.6g}" if len(times) > 1 else f"{min(times):.6g}"
            _add_context(conditions, domain, sampling_window=f"{bounds} h ({clock}, {len(times)} distinct times)")
        for result in nca:
            dose = doses.get(result["dose_event_id"])
            if not dose or dose["compound_id"] != cid:
                continue
            # Interval NCA can use an end sample anchored to the next dose.
            trace = _profile_trace(result, dose, raw_pk)
            for parameter in ("auc_last", "auc_tau", "cmax", "tmax"):
                if result.get(parameter) is not None:
                    domains["exposure"].append(
                        dict(
                            label=f"{result['subject_id']} {parameter}",
                            value=result[parameter],
                            unit=result[parameter + "_unit"],
                            source_role="nca_parameters",
                            trace=dict(parameter_row=result, profile_records=trace),
                        )
                    )
        if raw_pk:
            domains["exposure"].append(
                dict(
                    label="Concentration records",
                    value=len(raw_pk),
                    unit="rows",
                    source_role="concentration_observations",
                    trace=raw_pk,
                )
            )
        if effect and effect.design.compound_id == cid:
            window = effect.design.endpoint_window
            timing = f"{effect.design.timing_basis}, {effect.design.timebase_id}"
            _add_context(
                conditions,
                "effect",
                matrix=effect.matrix,
                method=effect.assay_method,
                time=f"{window.start_h:g}–{window.end_h:g} h ({timing})",
            )
            domains["effect"].append(
                dict(
                    label=f"{effect.endpoint}, treatment − control",
                    value=effect.difference,
                    unit=effect.design.unit,
                    source_role="endpoint_comparison",
                    trace=effect.model_dump(mode="json"),
                )
            )
        if plate and plate.assay.protocol.compound_id == cid:
            protocol = plate.assay.protocol
            _add_context(
                conditions,
                "activity",
                method=protocol.method,
                system=protocol.system,
                property=protocol.potency,
                readout_time_h=protocol.readout_time_h,
            )
            for run in plate.runs:
                domains["activity"].append(
                    dict(
                        label=f"{run.experiment_id} relative {protocol.potency}",
                        value=run.potency,
                        unit=protocol.concentration_unit,
                        status=run.reason or "estimated",
                        source_role="plate_response",
                        trace=run.model_dump(mode="json"),
                    )
                )
            domains["activity"].append(
                dict(
                    label=f"Geometric mean relative {protocol.potency}",
                    value=plate.geometric_mean_potency,
                    unit=protocol.concentration_unit,
                    source_role="plate_response",
                    status=f"{plate.n_estimated}/{plate.n_experiments} experiments",
                    trace={
                        "runs": [r.experiment_id for r in plate.runs if r.potency is not None],
                        "well_sources": [s.model_dump(mode="json") for s in plate.assay.sources],
                    },
                )
            )
        if review:
            for row in review["records"]:
                if row["compound_id"] == compound.theraweave_candidate_id and row.get("activity_type"):
                    domains["activity"].append(
                        dict(
                            label=row["activity_type"],
                            value=row["value"],
                            unit=row["unit"],
                            relation=row["relation"],
                            source_role="endpoint_assessment",
                            trace=row,
                        )
                    )
                    _add_context(
                        conditions,
                        "activity",
                        method=row["assay_type"],
                        system=row["assay_taxon_id"],
                        property=row["activity_type"],
                    )
        for domain, entries, role, label, value in [
            ("toxicity", tox, "tox_endpoints", "finding", "numeric_value"),
            ("ADME", adme, "in_vitro_adme", "assay_kind", "value"),
        ]:
            for row in entries:
                if row["compound_id"] == cid:
                    domains[domain].append(
                        dict(label=row[label], value=row.get(value), unit=row.get("unit"), source_role=role, trace=row)
                    )
                    _add_context(
                        conditions, domain, method=row.get("kind", row.get("assay_kind")), system=row.get("system")
                    )
        formulations = {d["formulation"] for d in doses.values() if d["compound_id"] == cid and d["formulation"]}
        if compound.formulation_ref:
            formulations.add(compound.formulation_ref)
        coverage = {}
        for domain in ("exposure", "effect", "toxicity"):
            data = observed[domain]
            coverage[domain] = dict(
                n_observations=len(data),
                n_subjects=len({r["sample"]["subject_id"] for r in data}),
                n_quantified_subjects=len(
                    {r["sample"]["subject_id"] for r in data if r["observation"]["status"] == "quantified"}
                ),
                by_status=dict(Counter(r["observation"]["status"] for r in data)),
            )
        views.append(
            CompoundStudyView(
                study_id=manifest.study_id,
                run_id=manifest.run_id,
                species=meta["species"],
                data_class=meta["data_class"],
                compound=compound,
                manifest_sha256=digest,
                sources=source_uris,
                formulations=sorted(formulations),
                domains=domains,
                observed_coverage=coverage,
                conditions={d: {k: sorted(v) for k, v in fields.items()} for d, fields in conditions.items()},
            )
        )
    return views


def compare_compounds(bundles: list[Path], compounds: list[str] | None = None) -> CompoundComparison:
    selected = set(compounds or [])
    studies = [s for root in bundles for s in _study_views(root, selected)]
    if not studies:
        raise IngestError("No registered compound matched the requested selection.")
    matched = {
        v
        for s in studies
        for v in (s.compound.compound_id, s.compound.theraweave_candidate_id, f"{s.study_id}/{s.compound.compound_id}")
    }
    if missing := selected.difference(matched):
        raise IngestError(f"No registered compound matched {sorted(missing)}.")
    for query in selected:
        identities = {
            s.compound.theraweave_candidate_id or (s.study_id, s.compound.compound_id)
            for s in studies
            if query in (s.compound.compound_id, s.compound.theraweave_candidate_id)
        }
        if len(identities) > 1:
            raise IngestError(f"Ambiguous compound {query!r}. Use study_id/compound_id or an explicit candidate ID.")
    keys = [(s.study_id, s.run_id, s.compound.compound_id) for s in studies]
    if len(set(keys)) != len(keys):
        raise IngestError("Duplicate study/run/compound in comparison.")
    notes = []
    contexts: dict[tuple[str, str], set[tuple[str, ...]]] = defaultdict(set)
    for study in studies:
        material = study.compound
        for key, value in (
            ("species", study.species),
            ("salt", material.salt_form),
            ("batch", material.batch_id),
            ("formulation", ", ".join(study.formulations)),
            ("data_class", study.data_class),
        ):
            contexts[("material", key)].add((value or "unknown",))
        for domain, fields in study.conditions.items():
            for field, items in fields.items():
                contexts[(domain, field)].add(tuple(items))
    for (domain, field), groups in sorted(contexts.items()):
        if len(groups) > 1 or any("unknown" in g for g in groups):
            notes.append(f"{domain} / {field}: " + " | ".join(", ".join(g) for g in sorted(groups)))
    return CompoundComparison(studies=studies, comparability_notes=notes)


def render_compound_comparison(comparison: CompoundComparison) -> str:
    env = Environment(
        loader=PackageLoader("pharmacoweave.reporting", "templates"), autoescape=select_autoescape(default=True)
    )
    domains = ["activity", "exposure", "effect", "toxicity", "ADME"]
    domains.extend(d for d in ("structure", "models") if any(s.domains.get(d) for s in comparison.studies))
    return env.get_template("compound_comparison.html.j2").render(report=comparison, domains=domains)
