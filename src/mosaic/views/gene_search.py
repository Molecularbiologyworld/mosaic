"""Gene Search page renderer."""

from __future__ import annotations

import pandas as pd
import plotly.express as px
import streamlit as st

from mosaic.config import ASSAYS, EXPERIMENTS
from mosaic.integrate.gene_search import collect_all_genes, find_gene
from mosaic.viz.theme import show
from mosaic.viz.volcano import classify


@st.cache_data(show_spinner="Indexing genes across all loaded data…")
def _all_genes_cached() -> list[str]:
    return collect_all_genes()


@st.cache_data(show_spinner="Searching all datasets…")
def _find_gene_cached(gene_name: str) -> pd.DataFrame:
    return find_gene(gene_name)


def render() -> None:
    st.title("Gene Search")
    st.caption(
        "Pick a gene symbol; the page shows its behavior in every assay, "
        "experiment, and comparison MOSAIC has loaded — so you can see at a "
        "glance where it changes and where it doesn't."
    )

    # --- sidebar ---------------------------------------------------------
    all_genes = _all_genes_cached()
    if not all_genes:
        st.warning(
            "No genes found in any loaded dataset yet. Add processed DE xlsx "
            "files under `data/processed/proteomics_*/` first."
        )
        return

    gene = st.sidebar.selectbox(
        "Gene symbol",
        options=[""] + all_genes,
        index=0,
        help=f"Type to filter. {len(all_genes):,} gene symbols across all loaded proteomics data.",
        key="gene_search_gene",
    )

    st.sidebar.markdown("---")
    st.sidebar.markdown("**Significance cutoffs**")
    p_cut = st.sidebar.number_input(
        "p-value ≤",
        min_value=0.00001, max_value=1.0, value=0.05,
        step=0.005, format="%.4f", key="gene_search_p",
    )
    fc_cut = st.sidebar.number_input(
        "|log2 FC| ≥",
        min_value=0.0, value=1.0, step=0.1, format="%.2f",
        help="Type any non-negative value.",
        key="gene_search_fc",
    )
    st.sidebar.caption(
        f"Significance recomputed live: p ≤ {p_cut:g} **and** |log2 FC| ≥ {fc_cut:g}."
    )

    if not gene:
        st.info(
            f"Pick a gene in the sidebar. {len(all_genes):,} genes available "
            "across all loaded proteomics experiments."
        )
        _show_assay_status_table()
        return

    hits = _find_gene_cached(gene)
    if hits.empty:
        st.warning(f"**{gene}** was not found in any loaded proteomics DE table.")
        return

    # --- identity card ---------------------------------------------------
    protein_ids = sorted(hits["protein_id"].dropna().astype(str).unique())
    protein_names = sorted({
        n.strip() for n in hits["protein_name"].dropna().astype(str)
        if n.strip() and n.strip().lower() not in {"nan", "none"}
    })
    n_assays = hits["assay"].nunique()
    n_experiments = hits["experiment"].nunique()
    n_comparisons = hits[["assay", "experiment", "comparison_key"]].drop_duplicates().shape[0]

    st.subheader(gene)
    cols = st.columns(3)
    cols[0].markdown(f"**UniProt accession(s)**\n\n{', '.join(protein_ids) or '—'}")
    cols[1].markdown(
        f"**Protein name(s)**\n\n{' / '.join(protein_names[:2]) if protein_names else '—'}"
    )
    cols[2].metric("Assays × Comparisons", f"{n_assays} × {n_comparisons}")

    # Apply current cutoffs to a working copy
    hits = hits.copy()
    hits["category"] = classify(hits, fc_threshold=fc_cut, p_threshold=p_cut)
    hits["abs_log2fc"] = hits["log2fc"].abs()

    # --- per-assay sections ----------------------------------------------
    # Determine for each assay whether the experiment×comparison was actually
    # checked (any DE table loaded), so we can distinguish "not significant"
    # from "no data at all".
    for assay_key in ["proteomics_wc", "proteomics_pm", "rnaseq"]:
        sub = hits[hits["assay"] == assay_key].copy()
        st.markdown("---")
        st.markdown(f"### {ASSAYS[assay_key].label}")
        if sub.empty:
            st.info(
                f"**{gene}** had no row in any DE table for this assay. "
                "(Either it wasn't quantified, or no experiment with this "
                "assay has loaded data.)"
            )
            continue

        sub = sub.sort_values(["experiment", "comparison"])

        # Forest plot
        fig = px.scatter(
            sub,
            x="log2fc",
            y="comparison",
            color="category",
            color_discrete_map={"Up": "#d62728", "Down": "#2ca02c", "n.s.": "#bcbcbc"},
            category_orders={"category": ["Up", "Down", "n.s."]},
            facet_col="experiment" if sub["experiment"].nunique() > 1 else None,
            hover_data=["experiment", "neg_log10_p", "significant_vendor", "protein_id"],
            labels={"log2fc": "log2 FC", "comparison": ""},
        )
        fig.add_vline(x=0, line_color="grey", line_width=1, opacity=0.6)
        fig.add_vline(x=fc_cut, line_dash="dash", line_color="grey", opacity=0.5)
        fig.add_vline(x=-fc_cut, line_dash="dash", line_color="grey", opacity=0.5)
        fig.update_traces(marker=dict(size=14, line=dict(width=1, color="white")))
        fig.update_layout(
            height=max(280, 38 * len(sub) + 120),
            legend_title_text="",
        )
        fig.for_each_annotation(lambda a: a.update(text=a.text.split("=")[-1]))
        show(fig, filename=f"gene_search_{gene}_{assay_key}")

        # Table
        st.dataframe(
            sub[[
                "experiment", "comparison", "log2fc", "neg_log10_p",
                "category", "significant_vendor", "protein_id",
            ]],
            width="stretch",
            hide_index=True,
        )

    # --- glycans note ----------------------------------------------------
    st.markdown("---")
    st.markdown(f"### {ASSAYS['glycan'].label}")
    st.info(
        "Glycans are tracked by structural ID (`GM3`, `LacCer`, `GD1a`, …), not "
        "gene symbols, so there's no direct row to fetch here. If your gene is "
        "a glycosyltransferase or glycosidase (e.g. **ST3GAL5**, **B4GALNT1**), "
        "look at its substrate/product glycans on the Glycan Analysis or "
        "Integration page — the relevant downstream GSLs will move."
    )


def _show_assay_status_table() -> None:
    """Tiny inventory of what's loaded right now — shown before a gene is picked."""
    from mosaic.config import experiment_dir
    rows = []
    for assay_key, assay in ASSAYS.items():
        for exp_key in EXPERIMENTS:
            folder = experiment_dir(assay_key, exp_key, "processed")
            n_xlsx = len(list(folder.glob("*.xlsx"))) if folder.exists() else 0
            if n_xlsx:
                rows.append({
                    "assay": assay.label,
                    "experiment": exp_key,
                    "files": n_xlsx,
                })
    if rows:
        st.markdown("#### What's loaded")
        st.dataframe(pd.DataFrame(rows), width="stretch", hide_index=True)
