"""Bulk RNA-seq DE loader.

Supports two on-disk layouts:

1. **Single-comparison file** — `<gene>_kd_<level>_vs_<control>_d<day>n.txt`.
   Contains the per-sample expression columns plus a single set of
   `log2FoldChange` / `pvalue` / `padj` columns.

2. **Multi-comparison ("all comparisons") file** — `all_comparisons_d<day>n.txt`.
   A single export with several pairwise contrasts embedded as
   `<prefix>vs<prefix>_log2FoldChange` (and `_pvalue`, `_padj`) columns,
   alongside per-sample raw counts (`*_count`) and FPKM (`*_fpkm`) columns.
   Each contrast becomes its own `DEComparison`, filtered to those that
   match the experiment folder's gene.

For consistency with the proteomics loader, MOSAIC treats `padj` as the
"p-value" (since the RNA-seq community standard is to call hits on adjusted
p-values). The user-facing cutoff slider's "p ≤" therefore means "padj ≤"
for RNA-seq.
"""

from __future__ import annotations

import re
from dataclasses import dataclass, field
from pathlib import Path

import numpy as np
import pandas as pd


_FNAME_RE = re.compile(
    r"^(?P<gene>[a-z0-9]+)_kd_(?P<level>[a-z0-9]+)_vs_(?P<control>[a-z0-9]+)_d(?P<day>\d+)n\.txt$",
    re.IGNORECASE,
)
_ALLCOMP_RE = re.compile(r"^all_comparisons_d(?P<day>\d+)n\.txt$", re.IGNORECASE)

# Matches the per-comparison stats columns in an "all comparisons" file, e.g.
# "ST3_KD5_GHvsSCRM_GH_log2FoldChange".
_COMP_COL_RE = re.compile(
    r"^(?P<prefix>[A-Za-z0-9_]+vs[A-Za-z0-9_]+)_(log2FoldChange|pvalue|padj)$"
)

# Column-prefix abbreviations used inside the lab's RNA-seq pipeline.
#   GH suffix → samples processed in the "G" batch (paired with SCRM_GH).
#   HB suffix → samples processed in the "HB" batch (paired with SCRM_HB).
# The user has confirmed:
#   * SCRM_HB is the control for B4GALNT1 KDs
#   * SCRM_G  is the control for ST3GAL5 KDs
_GENE_MAP = {"ST3": "st3gal5", "B4": "b4galnt1"}

# Annotation columns common to both file layouts.
_ANNOTATION_COLS = {
    "gene_id", "log2FoldChange", "pvalue", "padj",
    "gene_name", "gene_chr", "gene_start", "gene_end", "gene_strand",
    "gene_length", "gene_biotype", "gene_description", "tf_family",
}


@dataclass(frozen=True)
class DEComparison:
    """One pairwise RNA-seq comparison.

    `column_prefix` is non-empty only for entries that come from a
    multi-contrast file; it tells the readers which `<prefix>_*` columns
    to extract.
    """

    path: Path
    gene: str       # "st3gal5", "b4galnt1", ...
    level: str      # "5" | "6" | "pooled" | "1" | "2"
    control: str    # "scrm"
    day: int
    column_prefix: str = ""
    sample_batch: str = field(default="")   # "_G" or "_HB", used to filter sample cols

    @property
    def key(self) -> str:
        return f"{self.gene}_kd{self.level}_vs_{self.control}_d{self.day}"

    @property
    def label(self) -> str:
        return f"{self.gene.upper()} KD{self.level} vs {self.control.upper()} — day {self.day}"


# ---------------------------------------------------------------- discovery


def discover_de_files(folder: str | Path) -> list[DEComparison]:
    """Find all RNA-seq DE files in a folder and split into comparisons.

    For single-comparison files (`<gene>_..._dXn.txt`) one DEComparison is
    returned. For all-comparisons files one DEComparison per contrast that
    matches the folder's gene.
    """
    folder = Path(folder)
    folder_gene = _gene_from_folder_name(folder.name)
    out: list[DEComparison] = []

    for p in sorted(folder.glob("*.txt")):
        m = _FNAME_RE.match(p.name)
        if m:
            out.append(DEComparison(
                path=p,
                gene=m["gene"].lower(),
                level=m["level"].lower(),
                control=m["control"].lower(),
                day=int(m["day"]),
            ))
            continue

        m = _ALLCOMP_RE.match(p.name)
        if m:
            out.extend(_parse_all_comparisons(p, day=int(m["day"]), folder_gene=folder_gene))

    return out


def _gene_from_folder_name(name: str) -> str | None:
    """Extract the gene token from an experiment folder name like
    `st3gal5_kd_i3n_henry_barrow`."""
    parts = name.split("_")
    return parts[0].lower() if parts else None


def _parse_all_comparisons(
    path: Path,
    *,
    day: int,
    folder_gene: str | None,
) -> list[DEComparison]:
    """Inspect a multi-contrast file's header and return one DEComparison per
    KD-vs-SCRM contrast that matches the folder's gene."""
    header = _read_header(path)
    prefixes = sorted({
        m["prefix"] for col in header
        if (m := _COMP_COL_RE.match(col)) is not None
    })

    out: list[DEComparison] = []
    for prefix in prefixes:
        parsed = _parse_comparison_prefix(prefix)
        if parsed is None:
            continue
        gene, level, control, sample_batch = parsed
        if folder_gene and gene != folder_gene:
            continue
        out.append(DEComparison(
            path=path,
            gene=gene,
            level=level,
            control=control,
            day=day,
            column_prefix=prefix,
            sample_batch=sample_batch,
        ))
    # Stable order: per-construct first (numeric), then "pooled".
    return sorted(out, key=lambda c: (c.gene, c.level == "pooled", c.level))


def _read_header(path: Path) -> list[str]:
    with open(path, encoding="utf-8") as f:
        return f.readline().rstrip("\n").split("\t")


def _parse_comparison_prefix(prefix: str) -> tuple[str, str, str, str] | None:
    """Decode a column prefix into (gene, level, control, sample_batch).

    Returns None when the contrast isn't a `KD-vs-SCRM` form we want to expose
    (e.g. SCRM-vs-SCRM batch checks, KD-vs-KD comparisons).
    """
    if "vs" not in prefix:
        return None
    left, right = prefix.split("vs", 1)

    # Right side must be a SCRM control.
    rt = right.upper()
    if not rt.startswith("SCRM"):
        return None
    # Determine the sample batch from the control's suffix.
    if rt.endswith("_HB"):
        sample_batch = "_HB"
    elif rt.endswith("_GH"):
        sample_batch = "_G"
    else:
        return None

    # Left side: <GENE>_KD<level>_<batch> or <GENE>_KD_<batch> (pooled).
    m = re.match(
        r"^(?P<gene>ST3|B4)_KD(?P<level>\d*)(?P<rest>_.+)?$",
        left,
        re.IGNORECASE,
    )
    if not m:
        return None
    gene_short = m["gene"].upper()
    gene = _GENE_MAP.get(gene_short)
    if gene is None:
        return None
    level_str = m["level"]
    level = level_str if level_str else "pooled"

    return gene, level, "scrm", sample_batch


# ---------------------------------------------------------------- readers


def read_de_table(
    path: str | Path,
    column_prefix: str = "",
    p_source: str = "padj",
) -> pd.DataFrame:
    """Read a DE table into the standard MOSAIC schema.

    Args:
      column_prefix: For a single-comparison file, leave empty. For a
        multi-comparison file, pass the prefix that identifies the contrast.
      p_source: Which p-value column to use as the source for `neg_log10_p`.
        ``"padj"`` (default) for the BH-adjusted q-value (RNA-seq convention);
        ``"pvalue"`` for the raw Wald p-value. Falls back to the other one if
        the requested column isn't present in the file.
    """
    if p_source not in ("padj", "pvalue"):
        raise ValueError(f"p_source must be 'padj' or 'pvalue', got {p_source!r}")

    raw = pd.read_csv(path, sep="\t", low_memory=False)

    if "gene_id" not in raw.columns:
        raise ValueError(f"{path}: missing required column 'gene_id'.")

    if column_prefix:
        log2fc_col = f"{column_prefix}_log2FoldChange"
        if log2fc_col not in raw.columns:
            raise ValueError(
                f"{path}: missing log2FoldChange for contrast '{column_prefix}'"
            )
        # Try the requested p-source first, fall back to the other if missing.
        primary = f"{column_prefix}_{p_source}"
        secondary = f"{column_prefix}_{'pvalue' if p_source == 'padj' else 'padj'}"
        p_col_resolved = primary if primary in raw.columns else secondary
    else:
        log2fc_col = "log2FoldChange"
        primary = p_source
        secondary = "pvalue" if p_source == "padj" else "padj"
        p_col_resolved = primary if primary in raw.columns else secondary

    if p_col_resolved not in raw.columns:
        raise ValueError(
            f"{path}: neither '{primary}' nor '{secondary}' found in columns."
        )

    log2fc = pd.to_numeric(raw[log2fc_col], errors="coerce")
    pvalue = pd.to_numeric(raw[p_col_resolved], errors="coerce")

    de = pd.DataFrame({
        "protein_id": raw["gene_id"].astype(str),
        "gene": raw.get("gene_name", "").astype(str),
        "protein_name": raw.get("gene_description", "").astype(str).str.strip(),
        "log2fc": log2fc,
        "neg_log10_p": -np.log10(pvalue.clip(lower=1e-300)),
        "significant": (pvalue < 0.05) & (log2fc.abs() >= 1.0),
    })
    return de


def read_intensities(
    path: str | Path,
    column_prefix: str = "",
    sample_batch: str = "",
) -> pd.DataFrame:
    """Per-sample expression in long format.

    Strategy:
      * If `_fpkm` columns exist, use those (length- and library-normalized).
      * Otherwise, use raw sample columns (no `_count`/`_fpkm` suffix), which
        match the DESeq2-normalized counts in older single-comparison files.

    When `sample_batch` is set (e.g. "_G" or "_HB"), only sample columns whose
    name contains that token are kept. This restricts an ST3GAL5 contrast to
    G-batch samples and a B4GALNT1 contrast to HB-batch samples per the
    lab's experimental design.
    """
    raw = pd.read_csv(path, sep="\t", low_memory=False)

    fpkm_cols = [c for c in raw.columns if c.endswith("_fpkm")]
    if fpkm_cols:
        # Multi-comparison file path — strip the _fpkm suffix for display.
        sample_cols = fpkm_cols
        strip_suffix = "_fpkm"
    else:
        sample_cols = [
            c for c in raw.columns
            if c not in _ANNOTATION_COLS
            and not c.endswith("_count")
            and not c.endswith("_fpkm")
            and not _COMP_COL_RE.match(c)
        ]
        strip_suffix = ""

    if sample_batch:
        sample_cols = [c for c in sample_cols if sample_batch.lower() in c.lower()]

    id_cols = ["gene_id"]
    if "gene_name" in raw.columns:
        id_cols.append("gene_name")

    long = raw[id_cols + sample_cols].melt(
        id_vars=id_cols, var_name="sample_id", value_name="value"
    )
    rename = {"gene_id": "protein_id"}
    if "gene_name" in long.columns:
        rename["gene_name"] = "gene"
    long = long.rename(columns=rename)

    if "gene" not in long.columns:
        long["gene"] = ""

    long["value"] = pd.to_numeric(long["value"], errors="coerce")
    long["protein_id"] = long["protein_id"].astype(str)
    long["gene"] = long["gene"].astype(str)
    if strip_suffix:
        long["sample_id"] = long["sample_id"].str.removesuffix(strip_suffix)
    long["sample_id"] = long["sample_id"].astype(str)
    return long


# ---------------------------------------------------------------- sample IDs


def parse_sample_id(sample_id: str) -> dict[str, str]:
    """Parse an RNA-seq sample column header into (condition, timepoint, replicate).

    Examples:
      `A5_ST3_KD5_G`   → condition=ST3_KD5, replicate=A5
      `A1_SCRM_HB`     → condition=SCRM, replicate=A1, batch=HB
      `A4_SCRM_G`      → condition=SCRM, replicate=A4, batch=G
      `ST3_KD_GH`      → condition=ST3_KD,  replicate=GH (aggregate)
    """
    parts = sample_id.split("_")
    if not parts:
        return {"condition": sample_id, "timepoint": "", "replicate": ""}

    # Drop trailing single-letter "batch" tokens.
    tail = parts[-1] if parts[-1] in {"G", "GH", "HB"} else ""
    if tail:
        parts = parts[:-1]
    if not parts:
        return {"condition": sample_id, "timepoint": "", "replicate": tail}

    head = parts[0]
    if re.match(r"^[A-Z]\d+$", head):
        replicate = head
        condition = "_".join(parts[1:]) if len(parts) > 1 else ""
    else:
        replicate = tail
        condition = "_".join(parts)

    return {
        "condition": condition or sample_id,
        "timepoint": "",
        "replicate": replicate,
    }
