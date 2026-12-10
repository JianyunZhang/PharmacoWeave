from pathlib import Path

import pytest

from pharmacoweave.diagnostics.qikprop import PermeabilityConditions, QikPropAuditDesign, audit_qikprop
from pharmacoweave.errors import IngestError

DATA = Path(__file__).resolve().parents[2] / "examples/data/qikprop_audit"


def test_only_compatible_measurements_are_scored():
    design = QikPropAuditDesign.model_validate_json((DATA / "design.json").read_bytes())
    result = audit_qikprop(DATA / "predictions.csv", design)
    assert len(result.properties) == 6 and len(result.source.sha256) == 64
    matched, system, identity = result.comparisons
    assert matched.measurement_id == "Papp-A" and matched.csv_record == 1
    assert matched.difference_cm_s == pytest.approx(0.00005)
    assert matched.fold_metrics.ratio == pytest.approx(2)
    assert system.reason == "different_assay_system" and system.fold_metrics is None
    assert identity.reason == "unmapped_export_identity"
    assert result.partition_comparisons[0].difference_log10 == pytest.approx(0.5)
    logd = design.partition_measurements[0].model_copy(update={"property_name": "logD"})
    result = audit_qikprop(DATA / "predictions.csv", design.model_copy(update={"partition_measurements": [logd]}))
    assert result.partition_comparisons[0].reason == "different_property_definition"
    assert result.partition_comparisons[0].difference_log10 is None


@pytest.mark.parametrize(
    ("update", "reason"),
    [
        ({"direction": "B_to_A"}, "incompatible_transport_or_direction"),
        ({"transport": "unknown"}, "incompatible_transport_or_direction"),
        ({"protocol_ref": None}, "unknown_or_different_assay_protocol"),
        ({"batch_id": "other"}, "different_material_batch"),
        ({"batch_id": None}, "unknown_material_batch"),
        ({"batch_id": "unknown"}, "unknown_material_batch"),
    ],
)
def test_permeability_requires_batch_direction_transport_and_protocol(update, reason):
    spec = QikPropAuditDesign.model_validate_json((DATA / "design.json").read_bytes())
    m = spec.measurements[0].model_copy(update=update)
    report = audit_qikprop(DATA / "predictions.csv", spec.model_copy(update={"measurements": [m]}))
    assert report.comparisons[0].reason == reason and report.comparisons[0].fold_metrics is None


def test_duplicate_titles_missing_outputs_and_bad_headers(tmp_path):
    spec = QikPropAuditDesign.model_validate_json((DATA / "design.json").read_bytes())
    csv_path = tmp_path / "export.csv"
    csv_path.write_text("molecule,QPPCaco\nSYN-A,123\nSYN-A,456\nSYN-B,-999\n")
    report = audit_qikprop(csv_path, spec)
    assert [r.reason for r in report.comparisons[:3]] == [
        "multiple_predictions_for_material",
        "multiple_predictions_for_material",
        "permeability_missing_or_nonpositive",
    ]
    assert all(r.fold_metrics is None for r in report.comparisons)
    for text in ("molecule,QPPCaco,QPPCaco\n", "molecule,glide_score\n", "molecule,QPPCaco\nfoo,1,2\n"):
        csv_path.write_text(text)
        with pytest.raises(IngestError):
            audit_qikprop(csv_path, spec)


def test_documented_measurement_conditions_cannot_be_overridden_by_equal_protocol_ids():
    design = QikPropAuditDesign.model_validate_json((DATA / "design.json").read_bytes())
    expected = PermeabilityConditions(apical_ph=7.4, basolateral_ph=7.4, temperature_c=37, incubation_min=60)
    measurement = design.measurements[0].model_copy(
        update={"conditions": expected.model_copy(update={"apical_ph": 6.5})}
    )
    changed = design.model_copy(update={"comparison_conditions": expected, "measurements": [measurement]})
    assert audit_qikprop(DATA / "predictions.csv", changed).comparisons[0].reason == "different_apical_ph"
    missing = design.model_copy(update={"comparison_conditions": expected})
    assert audit_qikprop(DATA / "predictions.csv", missing).comparisons[0].reason == "incomplete_assay_conditions"
