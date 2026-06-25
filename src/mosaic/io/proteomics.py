"""Proteomics loaders for DE exports.

Three column layouts are supported, auto-detected by column presence (checked
in this order):

1. **MOSAIC standard** (recommended) — three mandatory columns:
   * `gene` — HGNC gene symbol
   * `log2fc` — log2 fold change (KD vs control)
   * `pvalue` — raw p-value (0–1)
   Optional columns are recognised but never required: `protein_id`,
   `protein_name`, `padj`, plus any per-sample intensity columns (any column
   that isn't one of the above is treated as a sample).

2. **Spectronaut PM layout** — identity columns `Protein.Group`, `Genes`,
   `Protein.Names`; comparison files contain all sample columns (both DIVs).

3. **Spectronaut WC layout** — identity columns `Accession`, `Description`
   (gene symbol encoded as `GN=…` inside Description); each comparison file
   contains only the samples for its timepoint, plus extra QC columns
   (`# Unique Peptides`, `# Razor Peptides`).

Filename convention used by the lab:
    `<gene>_kd_<level>_vs_scrm_d<day>n.xlsx`
e.g. `st3gal5_kd_5_vs_scrm_d14n.xlsx`, `st3gal5_kd_pooled_vs_scrm_d28n.xlsx`.
"""

from __future__ import annotations

import re
from dataclasses import dataclass
from pathlib import Path

import numpy as np
import pandas as pd

# Columns common to vendor layouts that aren't science we want to surface.
_VIZ_META = {
    "Symbol color",
    "Symbol type",
    "Symbol size",
    "Show label",
    "Number Of Imputations",
}

# Per-layout column configuration. Each layout declares:
#   id_col / gene_col / name_col   — identity columns (any may be None/missing)
#   log2fc_col                      — required source of `log2fc`
#   p_col                           — required source of significance test value
#   p_is_neg_log10                  — True if p_col is already -log10(p)
#   padj_col                        — optional; surfaced only by RNA-seq loader
#   significant_col                 — vendor flag column; None → derive from cutoffs
#   extra_drop                      — columns to ignore (not treated as samples)
_LAYOUTS = {
    "mosaic": {
        "id_col": "protein_id",
        "gene_col": "gene",
        "name_col": "protein_name",
        "log2fc_col": "log2fc",
        "p_col": "pvalue",
        "p_is_neg_log10": False,
        "padj_col": "padj",
        "significant_col": None,
        "extra_drop": set(),
    },
    "pm": {
        "id_col": "Protein.Group",
        "gene_col": "Genes",
        "name_col": "Protein.Names",
        "log2fc_col": "Difference",
        "p_col": "P-value (-log)",
        "p_is_neg_log10": True,
        "padj_col": None,
        "significant_col": "Significant",
        "extra_drop": {"First.Protein.Description"},
    },
    "wc": {
        "id_col": "Accession",
        "gene_col": None,  # parsed from Description via GN=...
        "name_col": "Description",
        "log2fc_col": "Difference",
        "p_col": "P-value (-log)",
        "p_is_neg_log10": True,
        "padj_col": None,
        "significant_col": "Significant",
        "extra_drop": {"# Unique Peptides", "# Razor Peptides"},
    },
}

_GENE_FROM_DESC = re.compile(r"GN=(\S+)")
_FNAME_RE = re.compile(
    r"^(?P<gene>[a-z0-9]+)_kd_(?P<level>[a-z0-9]+)_vs_(?P<control>[a-z0-9]+)_d(?P<day>\d+)n\.xlsx$",
    re.IGNORECASE,
)


@dataclass(frozen=True)
class DEComparison:
    """One pairwise comparison file."""

    path: Path
    gene: str       # e.g. "st3gal5"
    level: str      # "5" | "6" | "pooled"
    control: str    # "scrm"
    day: int        # 14 | 28

    @property
    def key(self) -> str:
        return f"{self.gene}_kd{self.level}_vs_{self.control}_d{self.day}"

    @property
    def label(self) -> str:
        return f"{self.gene.upper()} KD{self.level} vs {self.control.upper()} — day {self.day}"


def discover_de_files(folder: str | Path) -> list[DEComparison]:
    """Find all Spectronaut DE xlsx files in a folder and parse their filenames."""
    folder = Path(folder)
    out: list[DEComparison] = []
    for p in sorted(folder.glob("*.xlsx")):
        m = _FNAME_RE.match(p.name)
        if not m:
            continue
        out.append(
            DEComparison(
                path=p,
                gene=m["gene"],
                level=m["level"],
                control=m["control"],
                day=int(m["day"]),
            )
        )
    return out


def _detect_layout(columns: pd.Index) -> str:
    cols = set(columns)
    # MOSAIC standard: gene + log2fc + (pvalue OR padj)
    if {"gene", "log2fc"}.issubset(cols) and ({"pvalue", "padj"} & cols):
        return "mosaic"
    if "Protein.Group" in cols:
        return "pm"
    if "Accession" in cols:
        return "wc"
    raise ValueError(
        "Could not detect proteomics export layout. Expected either the MOSAIC "
        "standard columns ('gene', 'log2fc', 'pvalue'), or the Spectronaut PM "
        "layout ('Protein.Group'), or the Spectronaut WC layout ('Accession'). "
        "Got: " + ", ".join(map(str, list(columns)[:15]))
    )


def _gene_from_description(s: object) -> str:
    if not isinstance(s, str):
        return ""
    m = _GENE_FROM_DESC.search(s)
    return m.group(1) if m else ""


def _stat_and_id_cols(layout: str) -> set[str]:
    """All non-sample columns for a layout (to subtract from the column list)."""
    cfg = _LAYOUTS[layout]
    cols = set(_VIZ_META) | set(cfg["extra_drop"])
    for key in ("id_col", "gene_col", "name_col", "log2fc_col", "p_col",
                "padj_col", "significant_col"):
        v = cfg.get(key)
        if v:
            cols.add(v)
    return cols


def read_de_table(path: str | Path) -> pd.DataFrame:
    """Read one proteomics DE xlsx into the standard MOSAIC schema.

    Returns columns: protein_id, gene, protein_name, log2fc, neg_log10_p, significant.
    Auto-detects the column layout (MOSAIC standard, Spectronaut PM, or
    Spectronaut WC) — see module docstring for column requirements.
    """
    raw = pd.read_excel(path, sheet_name=0, engine="openpyxl")
    layout = _detect_layout(raw.columns)
    cfg = _LAYOUTS[layout]

    # --- identity columns (all optional with sensible fallbacks) ---
    if cfg["id_col"] and cfg["id_col"] in raw.columns:
        protein_id = raw[cfg["id_col"]].astype(str)
    else:
        protein_id = pd.Series([""] * len(raw))

    if cfg["name_col"] and cfg["name_col"] in raw.columns:
        name = raw[cfg["name_col"]].astype(str)
    else:
        name = pd.Series([""] * len(raw))

    if cfg["gene_col"] and cfg["gene_col"] in raw.columns:
        gene = raw[cfg["gene_col"]].astype(str)
    elif layout == "wc":
        gene = name.map(_gene_from_description)
    else:
        gene = pd.Series([""] * len(raw))

    # --- log2 fold change ---
    log2fc = pd.to_numeric(raw[cfg["log2fc_col"]], errors="coerce")

    # --- p-value (vendor stores -log10(p), MOSAIC standard stores raw p) ---
    p_raw = pd.to_numeric(raw[cfg["p_col"]], errors="coerce")
    if cfg["p_is_neg_log10"]:
        neg_log10_p = p_raw
        # Recover raw p for deriving `significant` when no vendor flag exists.
        derived_raw_p = (10 ** (-neg_log10_p)).clip(lower=0, upper=1)
    else:
        derived_raw_p = p_raw
        neg_log10_p = -np.log10(p_raw.clip(lower=1e-300))

    # --- significant: vendor flag if present, else derive from cutoffs ---
    sig_col = cfg["significant_col"]
    if sig_col and sig_col in raw.columns:
        significant = raw[sig_col].fillna("").astype(str).str.strip().eq("+")
    else:
        significant = (derived_raw_p < 0.05) & (log2fc.abs() >= 1.0)

    return pd.DataFrame(
        {
            "protein_id": protein_id,
            "gene": gene,
            "protein_name": name,
            "log2fc": log2fc,
            "neg_log10_p": neg_log10_p,
            "significant": significant,
        }
    )


def read_intensities(path: str | Path) -> pd.DataFrame:
    """Read the per-sample log2 intensity matrix from a proteomics DE xlsx.

    Returns a long DataFrame: protein_id, gene, sample_id, value.
    Returns an empty DataFrame (with the same schema) if the file has no
    sample columns — common for the MOSAIC standard layout when the user
    only provides DE statistics.
    """
    raw = pd.read_excel(path, sheet_name=0, engine="openpyxl")
    layout = _detect_layout(raw.columns)
    cfg = _LAYOUTS[layout]
    drop = _stat_and_id_cols(layout)

    sample_cols = [c for c in raw.columns if c not in drop]

    # Empty-intensities branch — keep the page from crashing when only DE
    # statistics are supplied (perfectly valid for the MOSAIC standard format).
    if not sample_cols:
        return pd.DataFrame(columns=["protein_id", "gene", "sample_id", "value"])

    id_cols: list[str] = []
    rename_map: dict[str, str] = {}
    if cfg["id_col"] and cfg["id_col"] in raw.columns:
        id_cols.append(cfg["id_col"])
        rename_map[cfg["id_col"]] = "protein_id"
    if cfg["gene_col"] and cfg["gene_col"] in raw.columns:
        id_cols.append(cfg["gene_col"])
        rename_map[cfg["gene_col"]] = "gene"
    elif layout == "wc" and cfg["name_col"] in raw.columns:
        raw = raw.assign(_gene=raw[cfg["name_col"]].map(_gene_from_description))
        id_cols.append("_gene")
        rename_map["_gene"] = "gene"

    long = raw[id_cols + sample_cols].melt(
        id_vars=id_cols, var_name="sample_id", value_name="value"
    )
    long = long.rename(columns=rename_map)

    # Ensure all expected output columns exist even when sources were missing.
    for col in ("protein_id", "gene"):
        if col not in long.columns:
            long[col] = ""

    long["value"] = pd.to_numeric(long["value"], errors="coerce")
    long["protein_id"] = long["protein_id"].astype(str)
    long["gene"] = long["gene"].astype(str)
    long["sample_id"] = long["sample_id"].astype(str)
    return long[["protein_id", "gene", "sample_id", "value"]]


def parse_sample_id(sample_id: str) -> dict[str, str]:
    """Parse a Spectronaut sample column header into (condition, timepoint, replicate).

    Examples:
      "SCRM_D14N_1"               → {condition: "SCRM",        timepoint: "D14N", replicate: "1"}
      "ST3GAL5 KD5_D28N_2"        → {condition: "ST3GAL5 KD5", timepoint: "D28N", replicate: "2"}
      "ST3GAL5 KD5_D14N_outlier"  → {condition: "ST3GAL5 KD5", timepoint: "D14N", replicate: "outlier"}
    """
    m = re.match(r"^(?P<cond>.+?)_(?P<tp>D\d+N)_(?P<rep>\w+)$", sample_id)
    if not m:
        return {"condition": sample_id, "timepoint": "", "replicate": ""}
    return {
        "condition": m["cond"].strip(),
        "timepoint": m["tp"],
        "replicate": m["rep"],
    }
