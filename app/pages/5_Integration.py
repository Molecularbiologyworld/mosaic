"""Cross-assay integration — WC ↔ PM proteomics concordance."""

from __future__ import annotations

import pandas as pd
import plotly.express as px
import streamlit as st

from mosaic.config import EXPERIMENTS, experiment_dir
from mosaic.integrate.glycan import (
    assign_features as gly_assign_features,
    cell_types_for_level,
    find_control,
    glycan_de,
)
from mosaic.integrate.proteomics import (
    category_counts,
    concordance,
    find_rnaseq_for_comparison,
    gene_concordance,
)
from mosaic.io.glycan import load as load_glycan
from mosaic.io.proteomics import discover_de_files, read_de_table
from mosaic.io.rnaseq import read_de_table as read_rnaseq_de_table
from mosaic.viz.concordance import concordance_scatter, make_color_map
from mosaic.viz.theme import show
from mosaic.viz.volcano import classify

st.set_page_config(page_title="Integration", layout="wide")
st.title("Cross-Assay Integration — WC vs PM")

st.caption(
    "For a chosen comparison, join the whole-cell and plasma-membrane DE "
    "results on UniProt accession and classify each protein. PM-only changes "
    "are especially interesting for glyco-pathway perturbations: the protein "
    "is still expressed but its surface presentation changed."
)


# --- find experiments with data in BOTH assays ----------------------------

def _has_xlsx(folder) -> bool:
    return folder.exists() and any(folder.glob("*.xlsx"))


eligible_exps = [
    k for k in EXPERIMENTS
    if _has_xlsx(experiment_dir("proteomics_wc", k, "processed"))
    and _has_xlsx(experiment_dir("proteomics_pm", k, "processed"))
]

if not eligible_exps:
    st.warning(
        "No experiment has data in **both** `proteomics_wc` and `proteomics_pm`. "
        "Drop matching DE xlsx files under each assay's experiment folder to "
        "enable integration."
    )
    st.stop()

exp_key = st.sidebar.selectbox(
    "Experiment",
    eligible_exps,
    format_func=lambda k: EXPERIMENTS[k].label,
)


# --- find comparisons that exist in both ---------------------------------

wc_folder = experiment_dir("proteomics_wc", exp_key, "processed")
pm_folder = experiment_dir("proteomics_pm", exp_key, "processed")
wc_comps = {c.key: c for c in discover_de_files(wc_folder)}
pm_comps = {c.key: c for c in discover_de_files(pm_folder)}
shared = sorted(set(wc_comps) & set(pm_comps))

if not shared:
    st.warning(
        f"No comparison filenames match between `{wc_folder.name}` and "
        f"`{pm_folder.name}`. Make sure both assays use the same filename "
        "convention (`<gene>_kd_<level>_vs_<control>_d<day>n.xlsx`)."
    )
    st.stop()

comp_key = st.sidebar.radio(
    "Comparison",
    options=shared,
    format_func=lambda k: wc_comps[k].label,
)
wc_comp = wc_comps[comp_key]
pm_comp = pm_comps[comp_key]

st.sidebar.markdown("---")
st.sidebar.markdown("**Significance cutoffs**")
p_cut = st.sidebar.number_input(
    "p-value ≤",
    min_value=0.00001, max_value=1.0, value=0.05, step=0.005, format="%.4f",
    key="integration_p",
)
fc_cut = st.sidebar.number_input(
    "|log2 FC| ≥",
    min_value=0.0, value=1.0, step=0.1, format="%.2f",
    help="Type any non-negative value.",
    key="integration_fc",
)
st.sidebar.caption(
    f"Applied to WC, PM, and glycans. p ≤ {p_cut:g} and |log2 FC| ≥ {fc_cut:g}."
)

# RNA-seq p-value source (only relevant for the WC↔RNA / PM↔RNA scatters below)
rna_p_source_label = st.sidebar.radio(
    "RNA-seq p-value source",
    options=["Adjusted (padj)", "Raw (pvalue)"],
    index=0,
    horizontal=True,
    help="Used for the WC↔RNA-seq and PM↔RNA-seq concordance sections.",
    key="integration_rna_psource",
)
rna_p_source = "padj" if "Adjusted" in rna_p_source_label else "pvalue"

st.sidebar.markdown("---")
st.sidebar.markdown("**Glycan options**")
gly_value = st.sidebar.radio(
    "Glycan value",
    options=["Area", "% Area"],
    horizontal=True,
    key="integration_gly_value",
)
gly_inc_unknown = st.sidebar.checkbox(
    "Include unidentified peaks",
    value=True,
    key="integration_gly_unknown",
)
gly_rt_tol = st.sidebar.slider(
    "RT tolerance (min)",
    min_value=0.0, max_value=0.5, value=0.10, step=0.01,
    key="integration_gly_rt_tol",
)
gly_area_cutoff = st.sidebar.number_input(
    "Minimum peak area",
    min_value=0.0, value=0.0, step=1000.0, format="%.0f",
    help="Drop peaks whose raw Area is below this value before computing DE.",
    key="integration_gly_area_cutoff",
)

st.subheader(wc_comp.label)
st.caption(
    f"WC source: `{wc_comp.path.name}` &nbsp;·&nbsp; "
    f"PM source: `{pm_comp.path.name}`"
)


# --- load + merge --------------------------------------------------------

@st.cache_data(show_spinner="Reading WC DE table…")
def _load_de(path: str) -> pd.DataFrame:
    return read_de_table(path)


de_wc = _load_de(str(wc_comp.path))
de_pm = _load_de(str(pm_comp.path))
merged = concordance(de_wc, de_pm, fc_threshold=fc_cut, p_threshold=p_cut)

st.info(
    "To look up a specific gene across all loaded datasets, use the "
    "**Gene Search** page in the sidebar.",
    icon="🔎",
)

n_wc = de_wc["protein_id"].nunique()
n_pm = de_pm["protein_id"].nunique()
n_shared = merged[
    merged["protein_id"].isin(de_wc["protein_id"])
    & merged["protein_id"].isin(de_pm["protein_id"])
]["protein_id"].nunique()

m1, m2, m3 = st.columns(3)
m1.metric("Proteins in WC", f"{n_wc:,}")
m2.metric("Proteins in PM", f"{n_pm:,}")
m3.metric("Shared (WC ∩ PM)", f"{n_shared:,}")


# --- category breakdown --------------------------------------------------

st.markdown("### Category breakdown")
counts = category_counts(merged).rename("n").reset_index().rename(columns={"index": "category"})
st.dataframe(counts, width="stretch", hide_index=True)


# --- concordance scatter -------------------------------------------------

st.markdown("### Concordance scatter — WC vs PM")
st.caption(
    "Each point is one protein. Diagonal = perfect WC↔PM agreement. "
    "Points off the diagonal toward the y-axis = PM-specific changes."
)
# Limit the scatter to proteins quantified in both assays (the merge inner-set)
both = merged.dropna(subset=["log2fc_wc", "log2fc_pm"]).copy()
fig = concordance_scatter(both, title="")
show(fig, filename=f"concordance_{exp_key}_{comp_key}")


# --- cross-assay concordance with RNA-seq --------------------------------

st.markdown("---")
st.markdown("### Concordance with RNA-seq")
st.caption(
    "For this comparison, MOSAIC looks across every RNA-seq experiment folder "
    "for a matching contrast (same gene, level, control, day) and joins it "
    "to WC and PM **by gene symbol** — UniProt accessions and Ensembl IDs "
    "can't be merged directly. Genes appearing more than once in either "
    "table are collapsed to their most-significant row."
)


@st.cache_data(show_spinner="Reading RNA-seq DE table…")
def _load_rnaseq_de(path: str, column_prefix: str, p_source: str) -> pd.DataFrame:
    return read_rnaseq_de_table(path, column_prefix=column_prefix, p_source=p_source)


rna_match = find_rnaseq_for_comparison(comp_key)
if rna_match is None:
    st.info(
        f"No RNA-seq contrast matches `{comp_key}` in any loaded RNA-seq folder "
        "— skipping the WC↔RNA-seq and PM↔RNA-seq scatters."
    )
else:
    rna_path, rna_prefix, rna_exp_key = rna_match
    de_rna = _load_rnaseq_de(str(rna_path), rna_prefix, rna_p_source)
    rna_p_label = "padj" if rna_p_source == "padj" else "p-value"
    st.caption(
        f"RNA-seq source: `{rna_path.name}` "
        f"(experiment folder: `{rna_exp_key}`"
        + (f", contrast prefix: `{rna_prefix}`" if rna_prefix else "")
        + f", p-value source: `{rna_p_label}`)"
    )

    for label_p, label_p_full, de_p in (
        ("wc", "Whole-Cell Proteomics", de_wc),
        ("pm", "Plasma Membrane Proteomics", de_pm),
    ):
        st.markdown(f"#### {label_p_full} vs RNA-seq")

        merged_pr = gene_concordance(
            de_p, de_rna,
            label_a=label_p, label_b="rna",
            fc_threshold=fc_cut, p_threshold=p_cut,
        )

        # Counts for headline metrics, then drop orphans for the scatter.
        n_pr_total = len(merged_pr)
        both_quant = merged_pr.dropna(
            subset=[f"log2fc_{label_p}", "log2fc_rna"]
        ).copy()
        n_both = len(both_quant)
        n_concordant = int(
            both_quant["category"].isin(["both_up", "both_down"]).sum()
        )
        n_divergent = int((both_quant["category"] == "divergent").sum())

        c1, c2, c3, c4 = st.columns(4)
        c1.metric(f"Genes in {label_p.upper()}", f"{int(merged_pr[f'log2fc_{label_p}'].notna().sum()):,}")
        c2.metric("Genes in RNA-seq", f"{int(merged_pr['log2fc_rna'].notna().sum()):,}")
        c3.metric("Quantified in both", f"{n_both:,}")
        c4.metric("Concordant (both ↑ or both ↓)", f"{n_concordant:,}")

        if both_quant.empty:
            st.info("No genes are quantified in both layers for this comparison.")
            continue

        cmap = make_color_map(label_p, "rna")
        fig_pr = concordance_scatter(
            both_quant,
            x=f"log2fc_{label_p}",
            y="log2fc_rna",
            label_col="gene",
            color_map=cmap,
            xlabel=f"log2 FC — {label_p.upper()} proteomics",
            ylabel="log2 FC — RNA-seq",
            sig_a_col=f"significant_{label_p}",
            sig_b_col="significant_rna",
            title="",
        )
        show(fig_pr, filename=f"concordance_{label_p}_vs_rna_{exp_key}_{comp_key}")

        # Per-quadrant hits for whatever non-empty categories exist.
        candidate_cats = [
            "both_up", "both_down", "divergent",
            f"{label_p}_only_up", f"{label_p}_only_down",
            "rna_only_up", "rna_only_down",
        ]
        present = [c for c in candidate_cats if (both_quant["category"] == c).any()]
        if present:
            with st.expander(f"Top hits by category ({label_p.upper()} vs RNA-seq)"):
                cat = st.selectbox(
                    "Category",
                    present,
                    format_func=lambda c: f"{c} ({int((both_quant['category'] == c).sum())})",
                    key=f"{label_p}_rna_cat",
                )
                sub = both_quant[both_quant["category"] == cat].copy()
                sub["abs_score"] = (
                    sub[f"log2fc_{label_p}"].abs() + sub["log2fc_rna"].abs()
                ) / 2
                sub = sub.sort_values("abs_score", ascending=False)
                show_cols = [
                    "gene", "category",
                    f"log2fc_{label_p}", f"neg_log10_p_{label_p}", f"significant_{label_p}",
                    "log2fc_rna", "neg_log10_p_rna", "significant_rna",
                ]
                show_cols = [c for c in show_cols if c in sub.columns]
                st.dataframe(sub[show_cols].head(50), width="stretch", hide_index=True)


st.markdown("---")
# --- per-category top hits ----------------------------------------------

st.markdown("### Top hits by category")

interesting = [
    "both_up", "both_down", "divergent",
    "pm_only_up", "pm_only_down", "wc_only_up", "wc_only_down",
]
present = [c for c in interesting if (merged["category"] == c).any()]
if not present:
    st.info("No significant proteins in any category for this comparison.")
else:
    cat = st.selectbox(
        "Category",
        present,
        format_func=lambda c: f"{c} ({int((merged['category'] == c).sum())})",
    )
    sub = merged[merged["category"] == cat].copy()
    # Sort by combined evidence: prefer larger |log2FC| in the relevant assay
    if cat.startswith("pm_only") or cat == "divergent":
        sub["sort_key"] = sub["log2fc_pm"].abs()
    elif cat.startswith("wc_only"):
        sub["sort_key"] = sub["log2fc_wc"].abs()
    else:  # both_up / both_down
        sub["sort_key"] = sub[["log2fc_wc", "log2fc_pm"]].abs().mean(axis=1)
    sub = sub.sort_values("sort_key", ascending=False).drop(columns="sort_key")

    cols = [
        "gene", "protein_id", "protein_name",
        "log2fc_pm", "neg_log10_p_pm", "significant_pm",
        "log2fc_wc", "neg_log10_p_wc", "significant_wc",
    ]
    cols = [c for c in cols if c in sub.columns]
    st.dataframe(sub[cols].head(50), width="stretch", hide_index=True)


# --- download -----------------------------------------------------------

with st.expander("Download full merged table"):
    csv = merged.to_csv(index=False).encode("utf-8")
    st.download_button(
        "Download CSV",
        data=csv,
        file_name=f"integration_{exp_key}_{comp_key}.csv",
        mime="text/csv",
    )


# =========================================================================
# Glycan response
# =========================================================================
st.markdown("---")
st.markdown("### Glycan response")
st.caption(
    "Same comparison, third layer. log2FC = mean(KD batches) / mean(SCRM batches); "
    "p-value from Welch's t-test on log2-transformed per-batch values. Bars "
    "use the same significance cutoffs as the WC/PM views above."
)


@st.cache_data(show_spinner="Reading glycan table…")
def _load_glycan(path: str) -> pd.DataFrame:
    return load_glycan(path)


glycan_folder = experiment_dir("glycan", exp_key, "processed")
glycan_files = sorted(glycan_folder.glob("*.xlsx")) if glycan_folder.exists() else []

if not glycan_files:
    st.info(f"No glycan data for experiment `{exp_key}` — skipping.")
else:
    gly_raw = _load_glycan(str(glycan_files[0]))
    all_cell_types = sorted(gly_raw["Cell type"].unique())
    kd_cells = cell_types_for_level(all_cell_types, wc_comp.gene, wc_comp.level)
    ctl_cell = find_control(all_cell_types, wc_comp.gene)

    if not kd_cells or not ctl_cell:
        st.warning(
            f"Could not map comparison **{comp_key}** to glycan cell types.\n\n"
            f"Detected — KD: `{kd_cells}`, control: `{ctl_cell}`. "
            f"Available cell types: `{all_cell_types}`."
        )
    else:
        st.caption(
            f"**Mapping:** `{', '.join(kd_cells)}` vs `{ctl_cell}` at DIV {wc_comp.day} · "
            f"value = `{gly_value}` · RT tolerance = {gly_rt_tol:.2f} min · "
            f"unidentified peaks = {'included' if gly_inc_unknown else 'excluded'}."
        )

        gly_filtered = gly_raw
        if gly_area_cutoff > 0:
            gly_filtered = gly_raw[gly_raw["Area"].fillna(0) >= gly_area_cutoff].copy()
        gly_feat = gly_assign_features(
            gly_filtered,
            rt_tolerance=gly_rt_tol,
            include_unidentified=gly_inc_unknown,
        )
        gly_de = glycan_de(
            gly_feat,
            kd_cell_types=kd_cells,
            control_cell_type=ctl_cell,
            div=int(wc_comp.day),
            value_col=gly_value,
        )

        if gly_de.empty:
            st.warning(f"No glycan samples at DIV {wc_comp.day} for the chosen cell types.")
        else:
            gly_de["category"] = classify(gly_de, fc_threshold=fc_cut, p_threshold=p_cut)

            n_up = int((gly_de["category"] == "Up").sum())
            n_down = int((gly_de["category"] == "Down").sum())
            n_known = int((gly_de["kind"] == "known GSL").sum())

            g1, g2, g3, g4 = st.columns(4)
            g1.metric("Glycan features", f"{len(gly_de):,}")
            g2.metric("Known GSLs", f"{n_known:,}")
            g3.metric("Up in KD", f"{n_up:,}")
            g4.metric("Down in KD", f"{n_down:,}")

            # Order bars chromatographically (by mean RT)
            gly_de_sorted = gly_de.sort_values("mean_rt")
            import math as _math
            neg_log_p_cut = -_math.log10(p_cut) if p_cut > 0 else 0.0

            fig_g = px.bar(
                gly_de_sorted,
                x="feature",
                y="log2fc",
                color="category",
                color_discrete_map={"Up": "#d62728", "Down": "#2ca02c", "n.s.": "#bcbcbc"},
                category_orders={"category": ["Up", "Down", "n.s."]},
                hover_data=["kind", "mean_rt", "p_value", "neg_log10_p",
                            "mean_kd", "mean_ctl", "n_kd", "n_ctl"],
                labels={
                    "log2fc": f"log2 FC ({'+'.join(kd_cells)} / {ctl_cell})",
                    "feature": "",
                },
            )
            fig_g.add_hline(y=fc_cut, line_dash="dash", line_color="grey", opacity=0.5)
            fig_g.add_hline(y=-fc_cut, line_dash="dash", line_color="grey", opacity=0.5)
            fig_g.add_hline(y=0, line_color="grey", line_width=1, opacity=0.6)
            fig_g.update_xaxes(tickangle=-45)
            fig_g.update_layout(height=480, legend_title_text="")
            show(fig_g, filename=f"integration_glycan_{exp_key}_{comp_key}")

            # Hits table — significant first
            st.markdown("#### Glycan hits at current cutoffs")
            hits = gly_de_sorted[gly_de_sorted["category"].isin(["Up", "Down"])].copy()
            hits["abs_log2fc"] = hits["log2fc"].abs()
            hits = hits.sort_values(["abs_log2fc", "neg_log10_p"], ascending=False)
            if hits.empty:
                st.info("No glycan features pass the current cutoffs.")
            else:
                st.dataframe(
                    hits[[
                        "feature", "kind", "mean_rt", "log2fc", "p_value",
                        "neg_log10_p", "mean_kd", "mean_ctl", "n_kd", "n_ctl",
                    ]],
                    width="stretch",
                    hide_index=True,
                )

            with st.expander("Full glycan DE table"):
                st.dataframe(
                    gly_de_sorted[[
                        "feature", "kind", "mean_rt", "log2fc", "p_value",
                        "neg_log10_p", "category", "mean_kd", "mean_ctl",
                        "n_kd", "n_ctl",
                    ]],
                    width="stretch",
                    hide_index=True,
                )
