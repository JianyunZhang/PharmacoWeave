"""Bind extended analysis records to their registered materials and expose the relevant evidence per compound."""

from typing import Any

from pharmacoweave.core.study import PharmacologyStudy
from pharmacoweave.diagnostics.qikprop import QikPropAudit
from pharmacoweave.errors import AnalysisError


def bind_extended_record(study: PharmacologyStudy, record: Any) -> None:
    """Check identity before creating an output directory. Legacy accepted-record kinds retain their own contract."""
    ids = {c.compound_id for c in study.compounds}
    if isinstance(record, QikPropAudit):
        materials = {p.material.compound_id for p in record.properties if p.material is not None}
        observed = {m.record.compound_id for m in record.design.measurements}
        observed.update(m.compound_id for m in record.design.partition_measurements)
        if not materials or not (materials | observed) <= ids:
            raise AnalysisError("A QikProp bundle requires explicitly mapped study compounds for the audit.")
