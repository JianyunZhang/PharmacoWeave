"""Offline adapters for published FEP+ tables, Glide SD pose properties, and Desmond SID RMSD tables."""

from __future__ import annotations

import hashlib
import math
import re
from pathlib import Path
from statistics import mean
from typing import Annotated, Literal

from pydantic import Field, TypeAdapter, model_validator

from pharmacoweave.core.entities import FiniteFloat, Identifier, PositiveFloat, Record
from pharmacoweave.core.evidence import SourceFile
from pharmacoweave.errors import IngestError
from pharmacoweave.ingestion.export_csv import read_csv_source


class StructuralContext(Record):
    study_id: Identifier
    target_ref: str = Field(min_length=1)
    protocol_ref: str = Field(min_length=1)
    source_ref: str = Field(min_length=1)
    software_version: str | None = Field(min_length=1)
    identities: dict[str, Identifier]
    expected_sha256: str | None = Field(default=None, pattern=r"^[0-9a-f]{64}$")


class FepDesign(StructuralContext):
    format: Literal["fep_plus_21_4"]
    expected_ligand_sha256: str | None = Field(default=None, pattern=r"^[0-9a-f]{64}$")


class GlideDesign(StructuralContext):
    format: Literal["glide_pose_sdf"]


class DesmondDesign(StructuralContext):
    format: Literal["desmond_pl_rmsd"]
    ligand: str = Field(min_length=1)
    # Time is available only with both a documented frame-zero clock and frame stride.
    frame_zero_ps: FiniteFloat | None = None
    frame_interval_ps: PositiveFloat | None = None
    clock_source: str | None = Field(default=None, min_length=1)

    @model_validator(mode="after")
    def complete_clock(self):
        clock = [v is not None for v in (self.frame_zero_ps, self.frame_interval_ps, self.clock_source)]
        if any(clock) and not all(clock):
            raise ValueError("A Desmond frame clock needs an origin, stride and clock source together.")
        return self


StructuralDesign = Annotated[FepDesign | GlideDesign | DesmondDesign, Field(discriminator="format")]
STRUCTURAL_DESIGN = TypeAdapter(StructuralDesign)


class FepEdge(Record):
    csv_record: int
    from_ligand: str
    to_ligand: str
    experimental_ddg: FiniteFloat | None
    bennett_ddg: FiniteFloat | None
    bennett_se: FiniteFloat | None = Field(ge=0)
    cycle_corrected_ddg: FiniteFloat | None
    cycle_corrected_se: FiniteFloat | None = Field(ge=0)
    unit: Literal["kcal/mol"] = "kcal/mol"


class FepLigand(Record):
    csv_record: int
    ligand: str
    experimental_dg: FiniteFloat | None
    mean_aligned_predicted_dg: FiniteFloat | None
    predicted_se: FiniteFloat | None = Field(ge=0)
    unit: Literal["kcal/mol"] = "kcal/mol"


class GlidePose(Record):
    sdf_record: int
    ligand: str
    record_sha256: str
    molblock: str
    docking_score: FiniteFloat | None
    glide_gscore: FiniteFloat | None


class RmsdFrame(Record):
    source_line: int
    frame: int
    time_ps: FiniteFloat | None
    rmsd_angstrom: dict[str, FiniteFloat]


class ErrorSummary(Record):
    n: int
    mean_error_kcal_mol: FiniteFloat
    mae_kcal_mol: FiniteFloat
    rmse_kcal_mol: FiniteFloat


class StructuralReport(Record):
    schema_name: Literal["pharmacoweave-structural-outputs"] = "pharmacoweave-structural-outputs"
    schema_version: Literal["1"] = "1"
    design: StructuralDesign
    sources: list[SourceFile]
    edges: list[FepEdge] = Field(default_factory=list)
    ligands: list[FepLigand] = Field(default_factory=list)
    poses: list[GlidePose] = Field(default_factory=list)
    frames: list[RmsdFrame] = Field(default_factory=list)
    unmapped_export_ids: list[str]
    errors_by_method: dict[str, ErrorSummary] = Field(default_factory=dict)
    limitations: list[str]


def _number(value: str, field: str) -> float | None:
    if value.strip().upper() in {"", "NA", "N/A", "NAN", "--"}:
        return None
    try:
        parsed = float(value)
    except ValueError as exc:
        raise IngestError(f"Expected a numeric {field}, got {value!r}.") from exc
    if not math.isfinite(parsed):
        raise IngestError(f"Nonfinite {field}: {value!r}.")
    return parsed


def _summary(values: list[float]) -> ErrorSummary:
    return ErrorSummary(
        n=len(values),
        mean_error_kcal_mol=mean(values),
        mae_kcal_mol=mean(map(abs, values)),
        rmse_kcal_mol=math.sqrt(mean(v * v for v in values)),
    )


def _read_fep(path: Path, design: FepDesign, ligand_csv: Path | None) -> StructuralReport:
    exp, ben, bse, ccc, cse = (
        "Exp. ddG (kcal/mol)",
        "Bennett ddG (kcal/mol)",
        "Bennett std. error (kcal/mol)",
        "CCC ddG (kcal/mol)",
        "CCC std. error (kcal/mol)",
    )
    rows, source = read_csv_source(path, {"Lig 1", "Lig 2", exp, ben, bse, ccc, cse}, "raw_fep_edges")
    edges = []
    ids: set[str] = set()
    directed: set[tuple[str, str]] = set()
    for i, row in enumerate(rows, 1):
        a, b = row["Lig 1"].strip(), row["Lig 2"].strip()
        if not a or not b or a == b or (a, b) in directed:
            raise IngestError(f"Invalid or duplicate directed perturbation at CSV record {i}.")
        directed.add((a, b))
        ids.update((a, b))
        edges.append(
            FepEdge(
                csv_record=i,
                from_ligand=a,
                to_ligand=b,
                experimental_ddg=_number(row[exp], exp),
                bennett_ddg=_number(row[ben], ben),
                bennett_se=_number(row[bse], bse),
                cycle_corrected_ddg=_number(row[ccc], ccc),
                cycle_corrected_se=_number(row[cse], cse),
            )
        )
    if not edges:
        raise IngestError("FEP+ edge file contains no perturbations.")
    summaries = {}
    for method in ("bennett_ddg", "cycle_corrected_ddg"):
        errors = [
            getattr(e, method) - e.experimental_ddg
            for e in edges
            if e.experimental_ddg is not None and getattr(e, method) is not None
        ]
        if errors:
            summaries[method] = _summary(errors)
    sources, ligands = [source], []
    limitations = ["Edge direction is Lig 1 to Lig 2. Edges sharing ligands are dependent."]
    if ligand_csv is not None:
        exp, pred, se = "Exp. dG (kcal/mol)", "Pred. dG (kcal/mol)", "Pred. dG std. error (kcal/mol)"
        rows, source = read_csv_source(ligand_csv, {"Ligand name", exp, pred, se}, "raw_fep_ligands")
        sources.append(source)
        seen = set()
        for i, row in enumerate(rows, 1):
            name = row["Ligand name"].strip()
            if not name or name in seen:
                raise IngestError(f"Missing or duplicate FEP ligand name at record {i}.")
            seen.add(name)
            ligands.append(
                FepLigand(
                    csv_record=i,
                    ligand=name,
                    experimental_dg=_number(row[exp], exp),
                    mean_aligned_predicted_dg=_number(row[pred], pred),
                    predicted_se=_number(row[se], se),
                )
            )

        # Corrections can collapse explicitly mapped conformers into one ligand row.
        # Unmapped names remain local to this export and must match exactly.
        def identity(label: str) -> tuple[str, str]:
            return ("registered", design.identities[label]) if label in design.identities else ("export", label)

        if not seen or {identity(s) for s in seen} != {identity(s) for s in ids}:
            raise IngestError("Companion ligand table must describe the same ligand identities as the edges.")
        ids.update(seen)
        if design.expected_ligand_sha256 and source.sha256 != design.expected_ligand_sha256:
            raise IngestError("FEP companion ligand table differs from its expected SHA-256.")
        mapped = [design.identities.get(node.ligand) for node in ligands]
        errors = [
            node.mean_aligned_predicted_dg - node.experimental_dg
            for node in ligands
            if node.mean_aligned_predicted_dg is not None and node.experimental_dg is not None
        ]
        if None not in mapped and len(set(mapped)) == len(ligands) and errors:
            summaries["mean_aligned_ligand_dg"] = _summary(errors)
        else:
            limitations.append("Ligand summary withheld without unique mapped chemical identities and matched values.")
        limitations.append(
            "Published ligand predictions are offset to the experimental mean; the absolute offset is calibrated."
        )
    return StructuralReport(
        design=design,
        sources=sources,
        edges=edges,
        ligands=ligands,
        errors_by_method=summaries,
        limitations=limitations,
        unmapped_export_ids=sorted(ids - design.identities.keys()),
    )


def _source(path: Path, raw: bytes, role: str) -> SourceFile:
    return SourceFile(relative_path=path.name, sha256=hashlib.sha256(raw).hexdigest(), role=role)


def _glide_pose(block: bytes, i: int) -> GlidePose:
    lines = block.decode("utf-8-sig").splitlines()
    if len(lines) < 6 or not lines[0].strip() or not ("V2000" in lines[3] or "V3000" in lines[3]):
        raise IngestError(f"SDF record {i} needs a titled V2000/V3000 mol block.")
    end = next((j for j, line in enumerate(lines) if line.rstrip() == "M  END"), None)
    if end is None:
        raise IngestError(f"Unterminated mol block at SDF record {i}.")
    props = {}
    for j, line in enumerate(lines[end + 1 :], end + 1):
        match = re.match(r"^>\s*<(r_i_docking_score|r_i_glide_gscore)>", line)
        if match:
            field = match[1]
            if field in props or j + 1 >= len(lines):
                raise IngestError(f"Duplicate or incomplete {field} at SDF record {i}.")
            props[field] = _number(lines[j + 1], field)
    return GlidePose(
        sdf_record=i,
        ligand=lines[0].strip(),
        record_sha256=hashlib.sha256(block).hexdigest(),
        molblock="\n".join(lines[: end + 1]) + "\n",
        docking_score=props.get("r_i_docking_score"),
        glide_gscore=props.get("r_i_glide_gscore"),
    )


def _read_glide(path: Path, design: GlideDesign) -> StructuralReport:
    raw = path.read_bytes()
    block: list[bytes] = []
    poses: list[GlidePose] = []
    for line in raw.splitlines(keepends=True):
        block.append(line)
        if line.rstrip(b"\r\n") == b"$$$$":
            poses.append(_glide_pose(b"".join(block), len(poses) + 1))
            block = []
    if b"".join(block).strip() or not any(p.docking_score is not None for p in poses):
        raise IngestError("Expected complete $$$$-terminated poses with Glide docking score properties.")
    return StructuralReport(
        design=design,
        sources=[_source(path, raw, "raw_glide_sdf")],
        poses=poses,
        unmapped_export_ids=sorted({p.ligand for p in poses} - design.identities.keys()),
        limitations=["Each pose is preserved with its source SD record. Docking scores are heuristic scores."],
    )


def _read_rmsd(path: Path, design: DesmondDesign) -> StructuralReport:
    raw = path.read_bytes()
    lines = raw.decode("utf-8-sig").splitlines()
    header = lines[0].strip().split() if lines else []
    allowed = {"Prot_CA", "Prot_Backbone", "Prot_Sidechain", "Prot_All_Heavy", "Lig_wrt_Protein", "Lig_wrt_Ligand"}
    fields = header[2:]
    if (
        header[:2] != ["#", "frame#"]
        or not {"Prot_CA", "Lig_wrt_Protein", "Lig_wrt_Ligand"} <= set(fields)
        or (set(fields) - allowed or len(set(fields)) != len(fields))
    ):
        raise IngestError("Unrecognized Desmond protein–ligand RMSD header.")
    frames: list[RmsdFrame] = []
    for i, line in enumerate(lines[1:], 2):
        if not line.strip():
            continue
        cells = line.split()
        if len(cells) != len(fields) + 1 or not cells[0].isdecimal():
            raise IngestError(f"Malformed Desmond RMSD record at line {i}.")
        frame = int(cells[0])
        if frames and frame <= frames[-1].frame:
            raise IngestError("Desmond frames must increase strictly.")
        rmsd = {}
        for field, value in zip(fields, cells[1:], strict=True):
            val = _number(value, field)
            if val is None or val < 0:
                raise IngestError(f"Missing or negative RMSD at line {i} for {field}.")
            rmsd[field] = val
        time = (
            design.frame_zero_ps + frame * design.frame_interval_ps
            if design.frame_interval_ps is not None and design.frame_zero_ps is not None
            else None
        )
        frames.append(RmsdFrame(source_line=i, frame=frame, time_ps=time, rmsd_angstrom=rmsd))
    if not frames:
        raise IngestError("Desmond RMSD table has no frames.")
    return StructuralReport(
        design=design,
        sources=[_source(path, raw, "raw_desmond_rmsd")],
        frames=frames,
        unmapped_export_ids=sorted({design.ligand} - design.identities.keys()),
        limitations=["RMSD depends on the alignment selection. Frames are correlated samples of one trajectory."],
    )


def import_structural_output(
    path: Path, design: StructuralDesign, *, ligand_csv: Path | None = None
) -> StructuralReport:
    if isinstance(design, FepDesign):
        if design.expected_ligand_sha256 and ligand_csv is None:
            raise IngestError("The design pins a companion ligand table. Supply it with --ligands.")
        result = _read_fep(path, design, ligand_csv)
    else:
        if ligand_csv is not None:
            raise IngestError("Only FEP+ accepts the companion mean-aligned ligand table.")
        try:
            result = _read_glide(path, design) if isinstance(design, GlideDesign) else _read_rmsd(path, design)
        except UnicodeError as exc:
            raise IngestError(f"{path.name} is not a supported UTF-8 structural export.") from exc
    if design.expected_sha256 and result.sources[0].sha256 != design.expected_sha256:
        raise IngestError("Structural result file differs from its expected SHA-256.")
    return result
