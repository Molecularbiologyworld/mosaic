"""Paths, assay registry, and shared constants."""

from __future__ import annotations

import os
from dataclasses import dataclass
from pathlib import Path

from dotenv import load_dotenv

load_dotenv()

REPO_ROOT = Path(__file__).resolve().parents[2]


def _path(env_var: str, default: str) -> Path:
    raw = os.getenv(env_var, default)
    p = Path(raw)
    return p if p.is_absolute() else (REPO_ROOT / p)


DATA_DIR = _path("MOSAIC_DATA_DIR", "data")
RAW_DIR = _path("MOSAIC_RAW_DIR", "data/raw")
INTERIM_DIR = _path("MOSAIC_INTERIM_DIR", "data/interim")
PROCESSED_DIR = _path("MOSAIC_PROCESSED_DIR", "data/processed")
SAMPLES_TSV = DATA_DIR / "samples.tsv"


@dataclass(frozen=True)
class Assay:
    key: str            # short id, used in paths and assay column
    label: str          # human-friendly name for UI
    raw_subdir: str     # subdir under data/raw/
    feature_type: str   # "protein" | "gene" | "glycan"


ASSAYS: dict[str, Assay] = {
    "proteomics_wc": Assay(
        key="proteomics_wc",
        label="Whole-Cell Proteomics",
        raw_subdir="proteomics_wc",
        feature_type="protein",
    ),
    "proteomics_pm": Assay(
        key="proteomics_pm",
        label="Plasma Membrane Proteomics",
        raw_subdir="proteomics_pm",
        feature_type="protein",
    ),
    "rnaseq": Assay(
        key="rnaseq",
        label="Bulk RNA-seq",
        raw_subdir="rnaseq",
        feature_type="gene",
    ),
    "glycan": Assay(
        key="glycan",
        label="Glycan Analysis",
        raw_subdir="glycan",
        feature_type="glycan",
    ),
}


@dataclass(frozen=True)
class Experiment:
    """An experiment folder, named `<gene>_<perturbation>_<cell_line>_<first>_<last>`.

    Example: `st3gal5_kd_i3a_emma_weir` → ST3GAL5 / kd / i3A / Emma / Weir
    """

    key: str            # folder name
    gene: str           # gene of interest (uppercase, e.g. "ST3GAL5")
    perturbation: str   # "kd" (knockdown) or "ko" (knockout)
    cell_line: str      # "i3N" (i3 Neurons) or "i3A" (i3 Astrocytes)
    first_name: str
    last_name: str

    @property
    def person(self) -> str:
        return f"{self.first_name} {self.last_name}"

    @property
    def label(self) -> str:
        return f"{self.gene} {self.perturbation.upper()} ({self.cell_line}) — {self.person}"


# ============================================================================
# Experiment auto-discovery
#
# EXPERIMENTS is built by scanning every assay subfolder under data/raw/ and
# data/processed/ for folders whose name matches the five-token convention
# `<gene>_<perturbation>_<cell_line>_<first_name>_<last_name>`. Each unique
# folder name parses into one Experiment. No code edit needed to register a
# new experiment — just drop a correctly-named folder in `data/`.
# ============================================================================


def _parse_experiment_name(name: str) -> Experiment | None:
    """Decode a folder name into an Experiment, or return None on mismatch.

    Convention: exactly five underscore-separated lowercase tokens, no
    underscores within any token (so multi-word names must be a single token
    or use hyphens internally).
    """
    parts = name.split("_")
    if len(parts) != 5:
        return None
    gene, perturbation, cell_line, first_name, last_name = parts
    if perturbation not in {"kd", "ko"}:
        return None
    if not cell_line.startswith("i3"):
        return None
    if not gene or not first_name or not last_name:
        return None
    return Experiment(
        key=name,
        gene=gene.upper(),
        perturbation=perturbation,
        cell_line="i3N" if cell_line == "i3n" else "i3A" if cell_line == "i3a" else cell_line,
        first_name=first_name.capitalize(),
        last_name=last_name.capitalize(),
    )


def _discover_experiments() -> dict[str, Experiment]:
    """Walk every assay folder under raw/ and processed/, collect the union
    of experiment folder names, parse each, and return a sorted dict.

    Folders that don't match the convention are skipped silently. Tests can
    rely on this function being deterministic for a given filesystem state.
    """
    discovered: dict[str, Experiment] = {}
    for stage_dir in (RAW_DIR, PROCESSED_DIR):
        if not stage_dir.exists():
            continue
        for assay_dir in stage_dir.iterdir():
            if not assay_dir.is_dir():
                continue
            for exp_dir in assay_dir.iterdir():
                if not exp_dir.is_dir():
                    continue
                if exp_dir.name in discovered:
                    continue
                parsed = _parse_experiment_name(exp_dir.name)
                if parsed is not None:
                    discovered[exp_dir.name] = parsed
    return dict(sorted(discovered.items()))


EXPERIMENTS: dict[str, Experiment] = _discover_experiments()


def experiment_dir(assay_key: str, experiment_key: str, stage: str = "raw") -> Path:
    """Return the folder for a given (assay, experiment, stage) triple.

    stage: "raw" | "interim" | "processed"

    Note: `experiment_key` is not validated against EXPERIMENTS — auto-discovery
    only finds folders that already exist, so callers may legitimately ask for
    a folder that hasn't been created yet (e.g. to write data into).
    """
    bases = {"raw": RAW_DIR, "interim": INTERIM_DIR, "processed": PROCESSED_DIR}
    if stage not in bases:
        raise ValueError(f"stage must be one of {list(bases)}, got {stage!r}")
    if assay_key not in ASSAYS:
        raise KeyError(f"Unknown assay {assay_key!r}; known: {list(ASSAYS)}")
    return bases[stage] / assay_key / experiment_key


LONG_SCHEMA = ["sample_id", "experiment", "feature_id", "feature_type", "value", "assay"]
