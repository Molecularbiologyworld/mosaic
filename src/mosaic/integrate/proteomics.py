"""WC ↔ PM proteomics concordance.

For a matched DE comparison (same KD level + same day) read from both the
whole-cell and plasma-membrane assays, classify each protein by whether it
changed significantly in each layer and in which direction.

Quadrant labels:
    "both_up"     — significant up in both WC and PM
    "both_down"   — significant down in both WC and PM
    "divergent"   — significant in both but opposite directions
    "pm_only_up"  — significant only in PM, up
    "pm_only_down"— significant only in PM, down
    "wc_only_up"  — significant only in WC, up
    "wc_only_down"— significant only in WC, down
    "n.s."        — significant in neither
"""

from __future__ import annotations

import pandas as pd

from mosaic.viz.volcano import classify

_MISSING_TOKENS = {"", "nan", "none", "<na>"}


def _coalesce(primary: pd.Series | None, fallback: pd.Series | None) -> pd.Series:
    """Like SQL COALESCE: take the first non-missing value per row.

    Treats empty strings and the literal "nan"/"none"/"<NA>" tokens as missing
    in addition to real NaN. Returns an empty-string-filled Series so the
    downstream tables don't show "nan" cells.
    """
    def _norm(s: pd.Series) -> pd.Series:
        if s is None:
            return pd.Series(dtype=object)
        cleaned = s.astype(str).str.strip()
        return cleaned.where(~cleaned.str.lower().isin(_MISSING_TOKENS))

    a = _norm(primary)
    b = _norm(fallback)
    return a.combine_first(b).fillna("")


_CATEGORY_ORDER = [
    "both_up",
    "both_down",
    "divergent",
    "pm_only_up",
    "pm_only_down",
    "wc_only_up",
    "wc_only_down",
    "n.s.",
]


def concordance(
    de_wc: pd.DataFrame,
    de_pm: pd.DataFrame,
    *,
    fc_threshold: float | None = None,
    p_threshold: float | None = None,
) -> pd.DataFrame:
    """Join WC and PM DE tables on `protein_id` and classify each protein.

    If `fc_threshold` and `p_threshold` are provided, significance is
    recomputed from the cutoffs (overriding the Spectronaut flag).
    Otherwise the original `significant` flag from the DE export is used.

    Returns columns:
      protein_id, gene, protein_name,
      log2fc_wc, neg_log10_p_wc, significant_wc,
      log2fc_pm, neg_log10_p_pm, significant_pm,
      category
    """
    wc = de_wc.rename(
        columns={
            "log2fc": "log2fc_wc",
            "neg_log10_p": "neg_log10_p_wc",
            "significant": "significant_wc",
        }
    )
    pm = de_pm.rename(
        columns={
            "log2fc": "log2fc_pm",
            "neg_log10_p": "neg_log10_p_pm",
            "significant": "significant_pm",
            "gene": "gene_pm",
            "protein_name": "protein_name_pm",
        }
    )
    merged = wc.merge(pm, on="protein_id", how="outer", suffixes=("", "_pm_dup"))

    # Prefer the WC gene/name where present, fall back to PM. Normalize first
    # so empty strings and the literal "nan"/"none" tokens count as missing —
    # otherwise pandas' astype(str) turns real NaN into "nan" (length 3) and
    # the fallback never fires for PM-only proteins.
    merged["gene"] = _coalesce(merged.get("gene"), merged.get("gene_pm"))
    merged["protein_name"] = _coalesce(
        merged.get("protein_name"), merged.get("protein_name_pm")
    )
    merged = merged.drop(columns=[c for c in ("gene_pm", "protein_name_pm") if c in merged.columns])

    # Override significance with user cutoffs if provided.
    if fc_threshold is not None and p_threshold is not None:
        wc_cat = classify(
            merged.rename(columns={"log2fc_wc": "log2fc", "neg_log10_p_wc": "neg_log10_p"}),
            log2fc_col="log2fc", p_col="neg_log10_p",
            fc_threshold=fc_threshold, p_threshold=p_threshold,
        )
        pm_cat = classify(
            merged.rename(columns={"log2fc_pm": "log2fc", "neg_log10_p_pm": "neg_log10_p"}),
            log2fc_col="log2fc", p_col="neg_log10_p",
            fc_threshold=fc_threshold, p_threshold=p_threshold,
        )
        merged["significant_wc"] = wc_cat.isin(("Up", "Down")).values
        merged["significant_pm"] = pm_cat.isin(("Up", "Down")).values
    else:
        merged["significant_wc"] = merged["significant_wc"].astype("boolean").fillna(False).astype(bool)
        merged["significant_pm"] = merged["significant_pm"].astype("boolean").fillna(False).astype(bool)

    merged["category"] = [
        _classify(row) for _, row in merged[
            ["significant_wc", "significant_pm", "log2fc_wc", "log2fc_pm"]
        ].iterrows()
    ]
    merged["category"] = pd.Categorical(
        merged["category"], categories=_CATEGORY_ORDER, ordered=True
    )
    return merged


def _classify(row: pd.Series) -> str:
    sw, sp = bool(row["significant_wc"]), bool(row["significant_pm"])
    fw, fp = row["log2fc_wc"], row["log2fc_pm"]

    if sw and sp:
        if pd.notna(fw) and pd.notna(fp):
            if fw > 0 and fp > 0:
                return "both_up"
            if fw < 0 and fp < 0:
                return "both_down"
            return "divergent"
        return "divergent"
    if sp and not sw:
        if pd.notna(fp):
            return "pm_only_up" if fp > 0 else "pm_only_down"
        return "pm_only_up"
    if sw and not sp:
        if pd.notna(fw):
            return "wc_only_up" if fw > 0 else "wc_only_down"
        return "wc_only_up"
    return "n.s."


def category_counts(merged: pd.DataFrame) -> pd.Series:
    """Return ordered counts of each category, including zero buckets."""
    return merged["category"].value_counts().reindex(_CATEGORY_ORDER, fill_value=0)


# ----------------------------------------------------------------- cross-assay
#
# Generic gene-symbol-based concordance. Used for WC↔RNA-seq and PM↔RNA-seq
# on the Integration page (proteomics IDs are UniProt accessions while
# RNA-seq IDs are Ensembl gene IDs, so a join on `protein_id` is impossible —
# we go through `gene` instead).


def _collapse_by_gene(de: pd.DataFrame) -> pd.DataFrame:
    """Keep one row per unique gene symbol — the most significant one.

    Both proteomics and RNA-seq DE tables can list the same gene more than
    once (protein isoforms, multiple Ensembl IDs for the same HGNC symbol,
    etc.). For a scatter we want one point per gene.
    """
    d = de.copy()
    d["gene_norm"] = d["gene"].astype(str).str.strip().str.upper()
    d = d[d["gene_norm"].isin(_MISSING_TOKENS_UPPER) == False]
    d = d.sort_values("neg_log10_p", ascending=False, na_position="last")
    d = d.drop_duplicates(subset=["gene_norm"], keep="first")
    return d


_MISSING_TOKENS_UPPER = {t.upper() for t in _MISSING_TOKENS}


def gene_concordance(
    de_a: pd.DataFrame,
    de_b: pd.DataFrame,
    *,
    label_a: str,
    label_b: str,
    fc_threshold: float,
    p_threshold: float,
) -> pd.DataFrame:
    """Join two DE tables on the **gene symbol** and classify each gene.

    The categories use the dynamic labels `<label_a>_only_*` / `<label_b>_only_*`
    instead of the hard-coded `wc_*` / `pm_*` of `concordance()`, so this
    can be reused for any two layers (e.g. WC vs RNA-seq).

    Returns columns:
      gene, gene_norm,
      log2fc_<a>, neg_log10_p_<a>, significant_<a>, protein_id_<a>,
      log2fc_<b>, neg_log10_p_<b>, significant_<b>, protein_id_<b>,
      category
    """
    a = _collapse_by_gene(de_a)
    b = _collapse_by_gene(de_b)

    rename_a = {
        "log2fc": f"log2fc_{label_a}",
        "neg_log10_p": f"neg_log10_p_{label_a}",
        "significant": f"significant_{label_a}",
        "protein_id": f"protein_id_{label_a}",
        "protein_name": f"protein_name_{label_a}",
    }
    rename_b = {
        "log2fc": f"log2fc_{label_b}",
        "neg_log10_p": f"neg_log10_p_{label_b}",
        "significant": f"significant_{label_b}",
        "protein_id": f"protein_id_{label_b}",
        "protein_name": f"protein_name_{label_b}",
        "gene": "gene_b",
    }
    a_r = a.rename(columns=rename_a)
    b_r = b.rename(columns=rename_b)

    merged = a_r.merge(b_r, on="gene_norm", how="outer", suffixes=("", "_b"))
    merged["gene"] = _coalesce(merged.get("gene"), merged.get("gene_b"))
    merged = merged.drop(columns=[c for c in ("gene_b",) if c in merged.columns])

    # Reclassify significance from user cutoffs (the vendor flag is layer-
    # specific and not directly comparable across assays).
    sig_a = classify(
        merged.rename(columns={
            f"log2fc_{label_a}": "log2fc",
            f"neg_log10_p_{label_a}": "neg_log10_p",
        }),
        log2fc_col="log2fc", p_col="neg_log10_p",
        fc_threshold=fc_threshold, p_threshold=p_threshold,
    )
    sig_b = classify(
        merged.rename(columns={
            f"log2fc_{label_b}": "log2fc",
            f"neg_log10_p_{label_b}": "neg_log10_p",
        }),
        log2fc_col="log2fc", p_col="neg_log10_p",
        fc_threshold=fc_threshold, p_threshold=p_threshold,
    )
    merged[f"significant_{label_a}"] = sig_a.isin(("Up", "Down")).values
    merged[f"significant_{label_b}"] = sig_b.isin(("Up", "Down")).values

    merged["category"] = [
        _classify_pair(row, label_a=label_a, label_b=label_b)
        for _, row in merged.iterrows()
    ]
    return merged


def _classify_pair(row: pd.Series, *, label_a: str, label_b: str) -> str:
    sa = bool(row.get(f"significant_{label_a}", False))
    sb = bool(row.get(f"significant_{label_b}", False))
    fa = row.get(f"log2fc_{label_a}")
    fb = row.get(f"log2fc_{label_b}")

    if sa and sb:
        if pd.notna(fa) and pd.notna(fb):
            if fa > 0 and fb > 0:
                return "both_up"
            if fa < 0 and fb < 0:
                return "both_down"
            return "divergent"
        return "divergent"
    if sa and not sb:
        if pd.notna(fa):
            return f"{label_a}_only_up" if fa > 0 else f"{label_a}_only_down"
        return f"{label_a}_only_up"
    if sb and not sa:
        if pd.notna(fb):
            return f"{label_b}_only_up" if fb > 0 else f"{label_b}_only_down"
        return f"{label_b}_only_up"
    return "n.s."


def find_rnaseq_for_comparison(comparison_key: str):
    """Search every registered experiment's RNA-seq folder for a contrast
    whose `key` matches `comparison_key`. Returns the first match as
    `(path, column_prefix)` or None.

    The all-comparisons file is shared across folders, so the same contrast
    may live in more than one place. We just take the first hit.
    """
    from mosaic.config import EXPERIMENTS, experiment_dir
    from mosaic.io import rnaseq as rnaseq_loader

    for exp_key in EXPERIMENTS:
        folder = experiment_dir("rnaseq", exp_key, "processed")
        if not folder.exists():
            continue
        try:
            comps = rnaseq_loader.discover_de_files(folder)
        except Exception:
            continue
        for comp in comps:
            if comp.key == comparison_key:
                return comp.path, comp.column_prefix, exp_key
    return None
