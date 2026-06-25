"""Cross-assay gene lookup.

Given a gene symbol, walk every registered (assay, experiment) and pull all
DE-table rows where the gene matches. Returns one row per (assay, experiment,
comparison) hit so the Gene Search page can show the gene's behavior across
the whole repo at once.

Currently spans the assays that work with gene symbols: WC proteomics, PM
proteomics, and bulk RNA-seq. Glycans use structural IDs (GM3, LacCer, …)
and aren't indexed here.
"""

from __future__ import annotations

from types import ModuleType

import pandas as pd

from mosaic.config import EXPERIMENTS, experiment_dir
from mosaic.io import proteomics as proteomics_loader
from mosaic.io import rnaseq as rnaseq_loader


# (assay_key, loader_module) — one row per assay that exposes per-gene DE.
GENE_LEVEL_ASSAYS: list[tuple[str, ModuleType]] = [
    ("proteomics_wc", proteomics_loader),
    ("proteomics_pm", proteomics_loader),
    ("rnaseq", rnaseq_loader),
]


def collect_all_genes() -> list[str]:
    """Union of all non-empty gene symbols across every loaded DE table."""
    genes: set[str] = set()
    for assay_key, loader in GENE_LEVEL_ASSAYS:
        for exp_key in EXPERIMENTS:
            folder = experiment_dir(assay_key, exp_key, "processed")
            if not folder.exists():
                continue
            for comp in loader.discover_de_files(folder):
                try:
                    de = _read_de(loader, comp)
                except Exception:
                    continue
                for g in de["gene"].dropna().astype(str):
                    g = g.strip()
                    if g and g.lower() != "nan":
                        genes.add(g)
    return sorted(genes)


def find_gene(gene_name: str) -> pd.DataFrame:
    """Find every DE row whose gene matches `gene_name` (case-insensitive).

    Returns columns:
      assay, experiment, comparison, comparison_key, gene, protein_id,
      protein_name, log2fc, neg_log10_p, significant_vendor
    """
    if not gene_name or not str(gene_name).strip():
        return _empty()

    g_cf = str(gene_name).strip().casefold()
    rows: list[dict] = []
    for assay_key, loader in GENE_LEVEL_ASSAYS:
        for exp_key in EXPERIMENTS:
            folder = experiment_dir(assay_key, exp_key, "processed")
            if not folder.exists():
                continue
            for comp in loader.discover_de_files(folder):
                try:
                    de = _read_de(loader, comp)
                except Exception:
                    continue
                mask = de["gene"].astype(str).str.casefold() == g_cf
                hits = de[mask]
                for _, row in hits.iterrows():
                    rows.append({
                        "assay": assay_key,
                        "experiment": exp_key,
                        "comparison": comp.label,
                        "comparison_key": comp.key,
                        "gene": row["gene"],
                        "protein_id": row["protein_id"],
                        "protein_name": row.get("protein_name", ""),
                        "log2fc": row["log2fc"],
                        "neg_log10_p": row["neg_log10_p"],
                        "significant_vendor": row["significant"],
                    })
    return pd.DataFrame(rows) if rows else _empty()


def _read_de(loader: ModuleType, comp) -> pd.DataFrame:
    """Call `loader.read_de_table` with `column_prefix` if the loader and the
    comparison both support it. Falls back to a plain call otherwise."""
    import inspect

    column_prefix = getattr(comp, "column_prefix", "") or ""
    try:
        sig_params = set(inspect.signature(loader.read_de_table).parameters)
    except (TypeError, ValueError):
        sig_params = set()
    if column_prefix and "column_prefix" in sig_params:
        return loader.read_de_table(comp.path, column_prefix=column_prefix)
    return loader.read_de_table(comp.path)


def _empty() -> pd.DataFrame:
    return pd.DataFrame(columns=[
        "assay", "experiment", "comparison", "comparison_key", "gene",
        "protein_id", "protein_name", "log2fc", "neg_log10_p",
        "significant_vendor",
    ])
