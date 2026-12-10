"""Bind extended analysis records to their registered materials and expose the relevant evidence per compound."""

from collections import defaultdict
from typing import Any

from pharmacoweave.core.study import PharmacologyStudy
from pharmacoweave.diagnostics.qikprop import QikPropAudit
from pharmacoweave.errors import AnalysisError
from pharmacoweave.pd_models.endpoint_family import EndpointFamilyReport, compare_endpoint_family


def bind_extended_record(study: PharmacologyStudy, record: Any) -> None:
    """Check identity before creating an output directory. Legacy accepted-record kinds retain their own contract."""
    ids = {c.compound_id for c in study.compounds}
    if isinstance(record, EndpointFamilyReport):
        if record != compare_endpoint_family(study, record.design):
            raise AnalysisError("Endpoint family report differs from the source study and assignments.")
    elif isinstance(record, QikPropAudit):
        materials = {p.material.compound_id for p in record.properties if p.material is not None}
        observed = {m.record.compound_id for m in record.design.measurements}
        observed.update(m.compound_id for m in record.design.partition_measurements)
        if not materials or not (materials | observed) <= ids:
            raise AnalysisError("A QikProp bundle requires explicitly mapped study compounds for the audit.")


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

    if name == "pharmacoweave-endpoint-family":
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
