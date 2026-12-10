"""Execution status of each package.

Reserved modules are importable so the repository layout matches the project
plan. Importing one does not run an analysis.
"""

from dataclasses import dataclass


@dataclass(frozen=True)
class ModuleStatus:
    """Whether a package can be executed in this version."""

    name: str
    phase: str
    execution: str
    summary: str


MODULE_STATUS: tuple[ModuleStatus, ...] = (
    ModuleStatus(
        "core",
        "P0",
        "available",
        "Study entities, closed units, explicit MW conversion, replicate collapsing, validation, "
        "observation bridge, bundles, verify-bundle, and diff.",
    ),
    ModuleStatus(
        "ingestion",
        "P0",
        "available",
        "Read and write study directories (CSV, TSV, Parquet) and declarative ingest_mapping.yaml "
        "including wide concentration mapping and raw file SHA-256 carried through study directories.",
    ),
    ModuleStatus(
        "bioanalysis",
        "P0",
        "available",
        "Auditable BLQ policies and derived observation tables without mutating raw observations.",
    ),
    ModuleStatus(
        "pk_nca",
        "P1",
        "available",
        "Single-dose rich-serial NCA for IV bolus, IV infusion, and extravascular routes, "
        "equal-dose equal-interval and declared steady-state interval NCA, "
        "finite-window AUC for single-dose destructive cohorts, and separate urine excretion NCA.",
    ),
    ModuleStatus(
        "pk_models",
        "P1",
        "partial",
        "1c IV bolus (OLS/WNLS), 1c IV infusion (CL, V), 1c extravascular (ka, CL/F, V/F), "
        "2c IV bolus (CL, V1, Q, V2) and 3c IV bolus (CL, V1, Q2, V2, Q3, V3) with SE and 95% CI.",
    ),
    ModuleStatus(
        "diagnostics",
        "P0",
        "partial",
        "SVG diagnostics, prior-vs-estimated fold errors, QikProp CSV import and matched Caco-2/logP audit.",
    ),
    ModuleStatus(
        "reporting",
        "P0",
        "partial",
        "HTML study reports, side-by-side compound comparison of verified bundles, PK/PD and plate-response figures.",
    ),
    ModuleStatus(
        "integrations",
        "P0",
        "available",
        "Compound PD/toxicity, FEP+/Glide/Desmond import, TheraWeave review and read-only study/comparison MCP, "
        "evidence guards, PharmacologyEvidence export, prediction audit, and multi-scale Ephys/Omics "
        "time alignment with clock sync checks. A caller-supplied executable starts only with a file, "
        "version, and license text; nlmixr2 and PK-Sim stay unlaunched.",
    ),
    ModuleStatus(
        "pd_models",
        "P1",
        "partial",
        "Two-arm contrasts, matched pairs, cage randomization and simultaneous intervals, raw/GDSC plates, "
        "relative IC50/EC50, direct/sigmoid Emax, "
        "and ke0/Emax/EC50 link estimation under fixed E0/Hill and 1c IV bolus PK. Indirect response is not fitted.",
    ),
    ModuleStatus(
        "pkpd",
        "P1",
        "partial",
        "Links observed effects to explicit concentrations (direct/sigmoid Emax) and 1c IV bolus PK "
        "(effect-compartment ke0 estimation). Lag-time and indirect response remain refused.",
    ),
    ModuleStatus(
        "dmpk",
        "P1",
        "partial",
        "In vitro permeability, microsomal/hepatocyte CLint, fu_plasma, fu_mic, and B:P records. "
        "Explicit-assumption well-stirred IVIVE (predicted grade only). No dose advice.",
    ),
    ModuleStatus(
        "toxicology",
        "P1",
        "partial",
        "Research-use tox endpoint records, schema, and study observation bridge. No clinical dose is produced.",
    ),
    ModuleStatus(
        "population_pk",
        "P2",
        "partial",
        "Two-stage summaries, external tables and exact marginal ML for a single-dose IV/oral one-compartment "
        "population model with a subject random intercept and shared kinetic rates.",
    ),
    ModuleStatus(
        "pbpk",
        "P2",
        "partial",
        "Caller-supplied physiology, liver/tissue steady state, dynamic perfusion-limited circulation with "
        "arterial/venous blood, lung, optional portal return and hepatic elimination.",
    ),
    ModuleStatus(
        "qsp",
        "P3",
        "partial",
        "Closed forms for linear turnover, constant inhibition, and production driven by an IV bolus "
        "concentration, and a five-pool Friberg transit/feedback network driven by explicit exposure intervals.",
    ),
    ModuleStatus(
        "simulation",
        "P4",
        "partial",
        "Single-dose, repeated-dose, steady-state, and explicit unequal-dose/unequal-interval superposition "
        "analytical exposure curves (including piecewise Cmax/Tmax and time above threshold). "
        "Three-compartment IV bolus is single-dose and explicit-schedule only. "
        "Optional caller-supplied log-parameter correlation. Not a dosing regimen or a population model.",
    ),
)

_BY_NAME = {item.name: item for item in MODULE_STATUS}


def status(name: str) -> ModuleStatus:
    """Return the execution status recorded for ``name``."""

    try:
        return _BY_NAME[name]
    except KeyError as exc:
        known = ", ".join(sorted(_BY_NAME))
        raise KeyError(f"Unknown module {name!r}. Known modules: {known}") from exc
