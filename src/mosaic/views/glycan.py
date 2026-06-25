"""Streamlit renderer for the Glycan Analysis page."""

from __future__ import annotations

import pandas as pd
import plotly.express as px
import streamlit as st

from mosaic.config import ASSAYS, EXPERIMENTS, experiment_dir
from mosaic.integrate.glycan import (
    assign_features,
    feature_matrix,
    feature_representative_rt,
    pca_scores,
    sample_metadata,
)
from mosaic.io.glycan import load as load_glycan
from mosaic.viz.theme import show


# Cell-type colors for the PCA scatter (and any future visuals that key on
# cell type). Marker outline is always black; the fill comes from this map.
CELL_TYPE_COLORS = {
    "SCRM": "#FFFFFF",
    "ST3GAL5 KD5": "#F4A6A6",
    "ST3GAL5 KD6": "#C41E3A",
}


@st.cache_data(show_spinner="Reading glycan table…")
def _load(path: str) -> pd.DataFrame:
    return load_glycan(path)


def _ordered_features(df_feat: pd.DataFrame) -> list[str]:
    """Known GSLs first (sorted by mean RT), then RT_ clusters in RT order."""
    rt_per_feature = feature_representative_rt(df_feat)
    known = [f for f in rt_per_feature.index if not f.startswith("RT_")]
    unknown = [f for f in rt_per_feature.index if f.startswith("RT_")]
    return list(known) + list(unknown)


def render() -> None:
    assay = ASSAYS["glycan"]
    st.title(assay.label)

    # Find experiments with glycan xlsx files
    experiments_with_data = [
        k for k in EXPERIMENTS
        if (d := experiment_dir("glycan", k, stage="processed")).exists()
        and any(d.glob("*.xlsx"))
    ]
    if not experiments_with_data:
        st.warning(
            "No processed `.xlsx` files found under `data/processed/glycan/<experiment>/`."
        )
        return

    exp_key = st.sidebar.selectbox(
        "Experiment",
        experiments_with_data,
        format_func=lambda k: EXPERIMENTS[k].label,
        key="glycan_exp",
    )
    folder = experiment_dir("glycan", exp_key, stage="processed")
    xlsx_files = sorted(folder.glob("*.xlsx"))
    if not xlsx_files:
        st.warning("No xlsx file in this experiment folder.")
        return
    if len(xlsx_files) == 1:
        path = xlsx_files[0]
    else:
        path = st.sidebar.selectbox(
            "File", xlsx_files, format_func=lambda p: p.name, key="glycan_file"
        )

    st.caption(f"Source: `{path.name}`")

    # --- sidebar controls -------------------------------------------------
    st.sidebar.markdown("---")
    st.sidebar.markdown("**Quantification**")
    value_col = st.sidebar.radio(
        "Value to use",
        options=["Area", "% Area"],
        horizontal=True,
        key="glycan_value",
    )
    include_unknown = st.sidebar.checkbox(
        "Include unidentified peaks (matched by retention time)",
        value=True,
        key="glycan_inc_unknown",
    )
    rt_tol = st.sidebar.slider(
        "RT match tolerance (min)",
        min_value=0.0, max_value=0.5, value=0.10, step=0.01,
        help="Two unidentified peaks within this many minutes are treated as the same compound.",
        key="glycan_rt_tol",
    )
    area_cutoff = st.sidebar.number_input(
        "Minimum peak area",
        min_value=0.0,
        value=0.0,
        step=1000.0,
        format="%.0f",
        help=(
            "Drop individual peaks whose raw Area is below this value. "
            "Applied before feature assignment, so it shrinks PCA, bar graphs, "
            "and DE all together. Note: filter is on Area even if you display % Area."
        ),
        key="glycan_area_cutoff",
    )

    # --- load + engineer features ----------------------------------------
    df = _load(str(path))
    n_total_peaks = len(df)
    if area_cutoff > 0:
        df = df[df["Area"].fillna(0) >= area_cutoff].copy()
    n_kept = len(df)
    df_feat = assign_features(df, rt_tolerance=rt_tol, include_unidentified=include_unknown)
    df_feat = df_feat.dropna(subset=["feature"])
    if area_cutoff > 0:
        st.caption(
            f"Area cutoff active: kept {n_kept:,} / {n_total_peaks:,} peaks "
            f"(removed {n_total_peaks - n_kept:,} peaks with Area < {area_cutoff:g})."
        )

    matrix = feature_matrix(df_feat, value_col=value_col)
    meta = sample_metadata(df_feat)

    # --- overview metrics ------------------------------------------------
    n_known = df_feat.loc[~df_feat["feature"].astype(str).str.startswith("RT_"), "feature"].nunique()
    n_unknown = df_feat.loc[df_feat["feature"].astype(str).str.startswith("RT_"), "feature"].nunique()
    m1, m2, m3, m4 = st.columns(4)
    m1.metric("Samples", f"{matrix.shape[0]}")
    m2.metric("Features (total)", f"{matrix.shape[1]}")
    m3.metric("Known GSLs", f"{n_known}")
    m4.metric("RT-clustered peaks", f"{n_unknown}")

    cell_types = sorted(meta["Cell type"].unique())
    divs = sorted(meta["DIV"].dropna().astype(int).unique().tolist())

    # =====================================================================
    # PCA section
    # =====================================================================
    st.markdown("---")
    st.markdown("### PCA")
    st.caption(
        "Each point is one replicate (Cell type × DIV × Batch). Pick two "
        "cell types to focus the comparison; replicates should cluster by "
        "cell type if the perturbation produces a consistent glycan signature."
    )

    c1, c2, c3 = st.columns([1, 1, 1])
    pick = c1.multiselect(
        "Cell types to compare",
        options=cell_types,
        default=cell_types[:2] if len(cell_types) >= 2 else cell_types,
        key="glycan_pca_cells",
    )
    div_pick = c2.multiselect(
        "DIV(s) to include",
        options=divs,
        default=divs,
        format_func=lambda d: f"DIV {d}",
        key="glycan_pca_div",
    )
    color_by = c3.selectbox(
        "Color by",
        options=["Cell type", "DIV", "Batch"],
        key="glycan_pca_color",
    )

    sel_samples = meta[meta["Cell type"].isin(pick)] if pick else meta.iloc[0:0]
    if div_pick:
        sel_samples = sel_samples[sel_samples["DIV"].astype("Int64").isin(div_pick)]
    else:
        sel_samples = sel_samples.iloc[0:0]

    if sel_samples.empty or len(sel_samples) < 2:
        st.info("Select at least two replicates (pick cell types and DIVs with data).")
    else:
        mat_sub = matrix.loc[matrix.index.intersection(sel_samples.index)]
        if mat_sub.shape[1] < 2 or mat_sub.shape[0] < 2:
            st.info("Not enough features or samples for PCA after filtering.")
        else:
            scores, var, loadings = pca_scores(mat_sub, n_components=2)
            joined = scores.join(meta, how="left").reset_index()
            joined["Batch"] = joined["Batch"].astype(str)
            joined["DIV"] = joined["DIV"].astype(str)
            symbol = "DIV" if color_by != "DIV" else None
            scatter_kwargs = dict(
                data_frame=joined,
                x="PC1", y="PC2",
                color=color_by,
                symbol=symbol,
                hover_data=["sample_id", "Cell type", "DIV", "Batch"],
                labels={
                    "PC1": f"PC1 ({var[0]*100:.1f}%)" if var else "PC1",
                    "PC2": f"PC2 ({var[1]*100:.1f}%)" if len(var) > 1 else "PC2",
                },
            )
            if color_by == "Cell type":
                scatter_kwargs["color_discrete_map"] = CELL_TYPE_COLORS
                scatter_kwargs["category_orders"] = {
                    "Cell type": [ct for ct in CELL_TYPE_COLORS if ct in joined["Cell type"].unique()]
                }
            fig = px.scatter(**scatter_kwargs)
            fig.update_traces(
                marker=dict(size=14, opacity=1.0, line=dict(width=1.5, color="black"))
            )
            fig.update_layout(height=550, legend_title_text="")
            show(fig, filename=f"glycan_pca_{exp_key}")

            # --- PC1 / PC2 loadings ---
            st.markdown("#### PCA loadings")
            st.caption(
                "Each feature's coefficient in the linear combination that "
                "defines a PC. Top features by |loading| drive the separation "
                "you see on that axis."
            )
            n_load = st.slider(
                "Top features per PC",
                min_value=3,
                max_value=min(40, max(3, loadings.shape[0])),
                value=min(15, max(3, loadings.shape[0])),
                key="glycan_pca_nload",
            )
            l1, l2 = st.columns(2)
            for col, pc, container, fname in [
                ("PC1", "PC1", l1, f"glycan_pca_loadings_PC1_{exp_key}"),
                ("PC2", "PC2", l2, f"glycan_pca_loadings_PC2_{exp_key}"),
            ]:
                if pc not in loadings.columns:
                    continue
                top = (
                    loadings[[pc]]
                    .assign(abs_load=loadings[pc].abs())
                    .sort_values("abs_load", ascending=False)
                    .head(n_load)
                    .sort_values(pc)
                    .reset_index()
                )
                top["direction"] = top[pc].apply(
                    lambda v: "positive" if v >= 0 else "negative"
                )
                fig_l = px.bar(
                    top,
                    x=pc,
                    y="feature",
                    orientation="h",
                    color="direction",
                    color_discrete_map={"positive": "#d62728", "negative": "#1f77b4"},
                    title=f"{pc} loadings",
                )
                fig_l.update_layout(
                    height=max(280, 22 * len(top)),
                    yaxis_title="",
                    showlegend=False,
                )
                fig_l.add_vline(x=0, line_color="grey", line_width=1, opacity=0.6)
                with container:
                    show(fig_l, filename=fname)

            with st.expander("Full loadings table"):
                st.dataframe(
                    loadings.reset_index().sort_values(
                        "PC1", key=lambda s: s.abs() if s.name == "PC1" else s,
                        ascending=False,
                    ),
                    width="stretch",
                    hide_index=True,
                )

    # =====================================================================
    # Bar plots
    # =====================================================================
    st.markdown("---")
    st.markdown("### Bar graphs")
    st.caption(
        "Mean across batches with error bars (SD). Pick one or more features; "
        "each gets a subplot, x-axis = cell type, color = DIV."
    )

    feature_order = _ordered_features(df_feat)
    default_feats = [f for f in feature_order if not f.startswith("RT_")][:4] or feature_order[:4]
    chosen = st.multiselect(
        "Features to show",
        options=feature_order,
        default=default_feats,
        key="glycan_bar_feats",
    )
    div_pick_bar = st.multiselect(
        "DIV(s) to include",
        options=divs,
        default=divs,
        format_func=lambda d: f"DIV {d}",
        key="glycan_bar_div",
    )
    cells_for_bar = st.multiselect(
        "Cell types",
        options=cell_types,
        default=cell_types,
        key="glycan_bar_cells",
    )

    if not chosen or not cells_for_bar or not div_pick_bar:
        st.info("Pick at least one feature, one cell type, and one DIV.")
    else:
        sub = df_feat[df_feat["feature"].isin(chosen) & df_feat["Cell type"].isin(cells_for_bar)]
        sub = sub[sub["DIV"].astype("Int64").isin(div_pick_bar)]
        if sub.empty:
            st.info("No data for the current selection.")
        else:
            # Collapse multi-peak-same-feature within each sample first
            per_sample = (
                sub.groupby(["sample_id", "Cell type", "DIV", "Batch", "feature"], as_index=False)[
                    value_col
                ]
                .sum()
            )
            agg = (
                per_sample.groupby(["feature", "Cell type", "DIV"], as_index=False)[value_col]
                .agg(["mean", "std", "count"])
                .reset_index()
                .rename(columns={"mean": "mean_val", "std": "sd_val", "count": "n"})
            )
            agg["DIV"] = agg["DIV"].astype(str)
            agg["feature"] = pd.Categorical(agg["feature"], categories=chosen, ordered=True)

            fig_bar = px.bar(
                agg,
                x="Cell type",
                y="mean_val",
                color="DIV",
                error_y="sd_val",
                facet_col="feature",
                facet_col_wrap=min(3, len(chosen)),
                category_orders={"Cell type": cells_for_bar, "feature": chosen},
                barmode="group",
                labels={"mean_val": value_col},
            )
            fig_bar.for_each_annotation(lambda a: a.update(text=a.text.split("=")[-1]))
            fig_bar.update_layout(
                height=max(380, 320 * ((len(chosen) + 2) // 3)),
                legend_title_text="DIV",
            )
            show(fig_bar, filename=f"glycan_bars_{exp_key}")

            with st.expander("Underlying values"):
                st.dataframe(
                    agg[["feature", "Cell type", "DIV", "mean_val", "sd_val", "n"]],
                    width="stretch",
                    hide_index=True,
                )

    # =====================================================================
    # Feature inventory
    # =====================================================================
    with st.expander("Feature inventory (RT, known vs unknown)"):
        rt_per_feature = feature_representative_rt(df_feat)
        inv = pd.DataFrame({
            "feature": rt_per_feature.index,
            "kind": ["known GSL" if not f.startswith("RT_") else "RT cluster" for f in rt_per_feature.index],
            "mean RT (min)": rt_per_feature.values.round(3),
            "n peaks total": [
                int((df_feat["feature"] == f).sum()) for f in rt_per_feature.index
            ],
        })
        st.dataframe(inv, width="stretch", hide_index=True)
