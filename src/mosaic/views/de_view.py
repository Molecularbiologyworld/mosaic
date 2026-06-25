"""Generic differential-expression page renderer.

Works for any assay whose loader module exposes:
  - `discover_de_files(folder) -> list[DEComparison]`
  - `read_de_table(path) -> DataFrame[protein_id, gene, protein_name,
                                       log2fc, neg_log10_p, significant]`
  - `read_intensities(path) -> DataFrame[protein_id, gene, sample_id, value]`
  - `parse_sample_id(sample_id) -> {condition, timepoint, replicate}`

Used by the WC proteomics, PM proteomics, and Bulk RNA-seq pages.
"""

from __future__ import annotations

from types import ModuleType

import pandas as pd
import plotly.express as px
import streamlit as st

from mosaic.config import ASSAYS, EXPERIMENTS, experiment_dir
from mosaic.viz.theme import show
from mosaic.viz.volcano import classify, volcano


@st.cache_data(show_spinner="Reading DE table…")
def _load_de(
    path: str,
    loader_name: str,
    column_prefix: str = "",
    p_source: str = "padj",
) -> pd.DataFrame:
    """Cached DE-table read. The cache key includes `loader_name`,
    `column_prefix`, and `p_source` so different choices don't collide."""
    import importlib

    loader = importlib.import_module(loader_name)
    sig = _safe_signature_params(loader.read_de_table)
    kwargs = {}
    if "column_prefix" in sig:
        kwargs["column_prefix"] = column_prefix
    if "p_source" in sig:
        kwargs["p_source"] = p_source
    return loader.read_de_table(path, **kwargs)


@st.cache_data(show_spinner="Reading intensities…")
def _load_intensities(
    path: str,
    loader_name: str,
    column_prefix: str = "",
    sample_batch: str = "",
) -> pd.DataFrame:
    import importlib

    loader = importlib.import_module(loader_name)
    sig = _safe_signature_params(loader.read_intensities)
    kwargs = {}
    if "column_prefix" in sig:
        kwargs["column_prefix"] = column_prefix
    if "sample_batch" in sig:
        kwargs["sample_batch"] = sample_batch
    return loader.read_intensities(path, **kwargs)


def _safe_signature_params(fn) -> set[str]:
    """Return the parameter names of a function; empty set on any failure."""
    import inspect

    try:
        return set(inspect.signature(fn).parameters)
    except (TypeError, ValueError):
        return set()


def render(assay_key: str, loader: ModuleType) -> None:
    """Render an interactive DE page for the given assay.

    `loader` is a module exposing discover_de_files / read_de_table /
    read_intensities / parse_sample_id (e.g. mosaic.io.proteomics or
    mosaic.io.rnaseq).
    """
    assay = ASSAYS[assay_key]
    st.title(assay.label)

    experiments_with_data = [
        k for k in EXPERIMENTS
        if (d := experiment_dir(assay_key, k, stage="processed")).exists()
        and loader.discover_de_files(d)
    ]

    if not experiments_with_data:
        st.warning(
            "No processed DE files found under "
            f"`data/processed/{assay_key}/<experiment>/`. "
            "Drop a DE export there to populate this page."
        )
        return

    exp_key = st.sidebar.selectbox(
        "Experiment",
        experiments_with_data,
        format_func=lambda k: EXPERIMENTS[k].label,
        key=f"{assay_key}_exp",
    )
    folder = experiment_dir(assay_key, exp_key, stage="processed")
    comparisons = loader.discover_de_files(folder)

    if not comparisons:
        st.warning(f"No DE files matched the expected filename pattern in {folder}.")
        return

    st.sidebar.markdown("**Comparison**")
    comp_idx = st.sidebar.radio(
        "Pick a comparison",
        options=list(range(len(comparisons))),
        format_func=lambda i: comparisons[i].label,
        label_visibility="collapsed",
        key=f"{assay_key}_comp",
    )
    comp = comparisons[comp_idx]

    # --- cutoffs ---
    st.sidebar.markdown("---")
    st.sidebar.markdown("**Significance cutoffs**")

    # RNA-seq: let the user choose between adjusted (padj) and raw (pvalue).
    p_source = "padj"
    if assay_key == "rnaseq":
        p_source_label = st.sidebar.radio(
            "P-value source",
            options=["Adjusted (padj)", "Raw (pvalue)"],
            index=0,
            horizontal=True,
            help="DESeq2 reports both. padj is the BH-adjusted q-value (recommended for hit-calling); pvalue is the raw Wald test.",
            key=f"{assay_key}_psource",
        )
        p_source = "padj" if "Adjusted" in p_source_label else "pvalue"

    p_label = ("padj" if p_source == "padj" else "p-value") if assay_key == "rnaseq" else "p-value"
    p_cut = st.sidebar.number_input(
        f"{p_label} ≤",
        min_value=0.00001, max_value=1.0, value=0.05, step=0.005, format="%.4f",
        key=f"{assay_key}_p",
    )
    fc_cut = st.sidebar.number_input(
        "|log2 FC| ≥",
        min_value=0.0, value=1.0, step=0.1, format="%.2f",
        help="Type any non-negative value.",
        key=f"{assay_key}_fc",
    )
    st.sidebar.caption(
        f"A {assay.feature_type} counts as significant when {p_label} ≤ {p_cut:g} "
        f"**and** |log2 FC| ≥ {fc_cut:g}."
    )

    st.subheader(comp.label)
    st.caption(f"Source: `{comp.path.name}`")

    column_prefix = getattr(comp, "column_prefix", "") or ""
    sample_batch = getattr(comp, "sample_batch", "") or ""
    de = _load_de(
        str(comp.path),
        loader.__name__,
        column_prefix=column_prefix,
        p_source=p_source,
    )
    intens = _load_intensities(
        str(comp.path),
        loader.__name__,
        column_prefix=column_prefix,
        sample_batch=sample_batch,
    )

    # --- gene search (highlights on the volcano) ---
    st.sidebar.markdown("---")
    st.sidebar.markdown("**Gene search**")
    gene_options = sorted(g for g in de["gene"].dropna().unique() if str(g).strip())
    highlight_genes = st.sidebar.multiselect(
        "Highlight genes on volcano",
        options=gene_options,
        default=[],
        help="Type to search. Matched genes get a yellow-outlined marker and a label on the volcano.",
        key=f"{assay_key}_highlight",
    )

    # --- volcano axis ranges ---
    st.sidebar.markdown("---")
    st.sidebar.markdown("**Volcano axis ranges**")
    manual_range = st.sidebar.checkbox(
        "Set ranges manually",
        value=False,
        help="When off, axes auto-fit the data. Turn on to lock the volcano to a fixed range (useful when comparing figures).",
        key=f"{assay_key}_manual_range",
    )
    x_range = y_range = None
    if manual_range:
        fc_lo = float(pd.to_numeric(de["log2fc"], errors="coerce").min())
        fc_hi = float(pd.to_numeric(de["log2fc"], errors="coerce").max())
        p_hi = float(pd.to_numeric(de["neg_log10_p"], errors="coerce").max())
        pad_x = max(0.5, abs(fc_hi - fc_lo) * 0.05)
        cx1, cx2 = st.sidebar.columns(2)
        x_min = cx1.number_input(
            "X min", value=round(fc_lo - pad_x, 2), step=0.5,
            key=f"{assay_key}_xmin",
        )
        x_max = cx2.number_input(
            "X max", value=round(fc_hi + pad_x, 2), step=0.5,
            key=f"{assay_key}_xmax",
        )
        cy1, cy2 = st.sidebar.columns(2)
        y_min = cy1.number_input(
            "Y min", value=0.0, step=1.0,
            key=f"{assay_key}_ymin",
        )
        y_max = cy2.number_input(
            "Y max", value=round(p_hi * 1.05, 1) if p_hi > 0 else 10.0, step=5.0,
            key=f"{assay_key}_ymax",
        )
        x_range = (x_min, x_max)
        y_range = (y_min, y_max)

    # Recompute categorization from user cutoffs (overrides any vendor flag).
    de = de.copy()
    de["category"] = classify(de, fc_threshold=fc_cut, p_threshold=p_cut)
    de["passes_cutoff"] = de["category"].isin(("Up", "Down"))

    # --- summary metrics ---
    feature_label = "Genes" if assay.feature_type == "gene" else "Proteins"
    n_total = len(de)
    n_sig = int(de["passes_cutoff"].sum())
    n_up = int((de["category"] == "Up").sum())
    n_down = int((de["category"] == "Down").sum())

    m1, m2, m3, m4 = st.columns(4)
    m1.metric(f"{feature_label} quantified", f"{n_total:,}")
    m2.metric("Significant (your cutoffs)", f"{n_sig:,}")
    m3.metric("Up in KD", f"{n_up:,}")
    m4.metric("Down in KD", f"{n_down:,}")

    # --- volcano ---
    st.markdown("### Volcano")
    volcano_ylabel = (
        f"−log10 {p_label}" if assay_key == "rnaseq" else "−log10 p-value"
    )
    fig = volcano(
        de,
        label_col="gene",
        fc_threshold=fc_cut,
        p_threshold=p_cut,
        highlight=highlight_genes,
        x_range=x_range,
        y_range=y_range,
        ylabel=volcano_ylabel,
        title="",
    )
    show(fig, filename=f"volcano_{assay_key}_{comp.key}")

    if highlight_genes:
        matched = sorted({
            g for g in de["gene"].dropna().astype(str)
            if g.casefold() in {h.casefold() for h in highlight_genes}
        })
        unmatched = [h for h in highlight_genes if h.casefold() not in {m.casefold() for m in matched}]
        st.caption(
            f"Highlighted: {len(matched)} gene(s) found in this comparison"
            + (f" — not in data: {', '.join(unmatched)}" if unmatched else "")
        )

    # --- top hits ---
    st.markdown("### Top significant hits")
    sig = de[de["passes_cutoff"]].copy()
    sig["abs_log2fc"] = sig["log2fc"].abs()
    sig = sig.sort_values(["abs_log2fc", "neg_log10_p"], ascending=False)
    if sig.empty:
        st.info("No features pass the current cutoffs.")
        top = sig
    else:
        n_show = st.slider("How many to show", 5, 100, 25, key=f"{assay_key}_nshow")
        cols = ["category", "gene", "protein_id", "protein_name",
                "log2fc", "neg_log10_p", "significant"]
        cols = [c for c in cols if c in sig.columns]
        top = sig.head(n_show)
        st.dataframe(top[cols], width="stretch", hide_index=True)

    # --- heatmap ---
    st.markdown("### Per-sample values of top hits")
    top_ids = top["protein_id"].tolist() if not top.empty else []
    sub = intens[intens["protein_id"].isin(top_ids)].copy()
    sub["gene"] = sub["gene"].replace("", pd.NA).fillna(sub["protein_id"])

    if sub.empty:
        st.info("No per-sample data for the selected hits.")
    else:
        mat = sub.pivot_table(index="gene", columns="sample_id", values="value", aggfunc="mean")
        z = mat.sub(mat.mean(axis=1), axis=0).div(mat.std(axis=1).replace(0, pd.NA), axis=0)

        meta = pd.DataFrame({"sample_id": z.columns})
        parsed = meta["sample_id"].apply(loader.parse_sample_id).apply(pd.Series)
        meta = pd.concat([meta, parsed], axis=1)
        meta = meta.sort_values(["timepoint", "condition", "replicate"])
        z = z[meta["sample_id"].tolist()]

        fig_hm = px.imshow(
            z,
            aspect="auto",
            color_continuous_scale="RdBu_r",
            zmin=-2, zmax=2,
            labels=dict(color="z-score"),
        )
        fig_hm.update_layout(height=max(350, 18 * len(z)))
        show(fig_hm, filename=f"heatmap_{assay_key}_{comp.key}")

    # --- sample metadata expander ---
    with st.expander("Sample columns parsed from the file"):
        sample_ids = sorted(intens["sample_id"].unique())
        parsed = pd.DataFrame([loader.parse_sample_id(s) for s in sample_ids])
        parsed.insert(0, "sample_id", sample_ids)
        st.dataframe(parsed, width="stretch", hide_index=True)
