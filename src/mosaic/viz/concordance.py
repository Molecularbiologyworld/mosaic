"""Concordance scatter for two paired DE comparisons (WC vs PM)."""

from __future__ import annotations

import numpy as np
import pandas as pd
import plotly.express as px
import plotly.graph_objects as go

from mosaic.viz.volcano import _add_highlight_callouts

_CATEGORY_COLORS = {
    "both_up": "#d62728",
    "both_down": "#1f77b4",
    "divergent": "#9467bd",
    "pm_only_up": "#ff7f0e",
    "pm_only_down": "#17becf",
    "wc_only_up": "#bcbd22",
    "wc_only_down": "#8c564b",
    "n.s.": "#cccccc",
}


def make_color_map(label_a: str, label_b: str) -> dict[str, str]:
    """Build a category → color map for an `a` vs `b` concordance scatter.

    Reuses the canonical WC↔PM palette as the template — `<a>_only_*` gets the
    "PM-only-like" colors (orange/cyan) and `<b>_only_*` gets the "WC-only-like"
    colors (olive/brown), so the visual cues feel consistent across the page.
    """
    return {
        "both_up": "#d62728",
        "both_down": "#1f77b4",
        "divergent": "#9467bd",
        f"{label_a}_only_up": "#ff7f0e",
        f"{label_a}_only_down": "#17becf",
        f"{label_b}_only_up": "#bcbd22",
        f"{label_b}_only_down": "#8c564b",
        "n.s.": "#cccccc",
    }


def concordance_scatter(
    merged: pd.DataFrame,
    x: str = "log2fc_wc",
    y: str = "log2fc_pm",
    label_col: str = "gene",
    highlight: list[str] | None = None,
    color_map: dict[str, str] | None = None,
    xlabel: str = "log2 FC — whole cell",
    ylabel: str = "log2 FC — plasma membrane",
    sig_a_col: str = "significant_wc",
    sig_b_col: str = "significant_pm",
    title: str = "",
) -> go.Figure:
    """log2FC × log2FC scatter, colored by integration category.

    Defaults render the WC↔PM concordance. Pass `color_map`, `xlabel`,
    `ylabel`, and the significance column names to repurpose the same scatter
    for WC↔RNA-seq or PM↔RNA-seq.
    """
    d = merged.copy()
    d[x] = pd.to_numeric(d[x], errors="coerce")
    d[y] = pd.to_numeric(d[y], errors="coerce")
    d = d.dropna(subset=[x, y])

    cmap = color_map or _CATEGORY_COLORS
    hover_cols = [label_col, x, y]
    if sig_a_col in d.columns:
        hover_cols.append(sig_a_col)
    if sig_b_col in d.columns:
        hover_cols.append(sig_b_col)

    fig = px.scatter(
        d,
        x=x,
        y=y,
        color="category",
        color_discrete_map=cmap,
        category_orders={"category": list(cmap)},
        hover_data=hover_cols,
        title=title,
        labels={x: xlabel, y: ylabel},
    )

    # Axis lines + identity line for visual reference
    fig.add_hline(y=0, line_color="grey", line_width=1, opacity=0.5)
    fig.add_vline(x=0, line_color="grey", line_width=1, opacity=0.5)

    lo = float(np.nanmin([d[x].min(), d[y].min()]))
    hi = float(np.nanmax([d[x].max(), d[y].max()]))
    span = hi - lo
    pad = span * 0.05 if span > 0 else 1.0
    rng = [lo - pad, hi + pad]
    fig.add_shape(
        type="line", x0=rng[0], y0=rng[0], x1=rng[1], y1=rng[1],
        line=dict(color="grey", width=1, dash="dot"),
    )

    fig.update_traces(marker=dict(size=6, opacity=0.7))
    fig.update_xaxes(range=rng, constrain="domain")
    fig.update_yaxes(range=rng, scaleanchor="x", scaleratio=1)
    fig.update_layout(height=650, legend_title_text="")

    if highlight:
        _add_highlight_callouts(fig, d, highlight, x_col=x, y_col=y, label_col=label_col)
    return fig


def pm_only_highlight(
    merged: pd.DataFrame,
    n_labels: int = 15,
    label_col: str = "gene",
    highlight: list[str] | None = None,
    title: str = "",
) -> go.Figure:
    """WC vs PM scatter with PM-only proteins highlighted and the top N labeled.

    Background (n.s. + WC-affected) is shown in light grey so the PM-only
    points pop. Top N labels are chosen by |log2FC_PM|.
    """
    d = merged.copy()
    d["log2fc_wc"] = pd.to_numeric(d["log2fc_wc"], errors="coerce")
    d["log2fc_pm"] = pd.to_numeric(d["log2fc_pm"], errors="coerce")
    d = d.dropna(subset=["log2fc_wc", "log2fc_pm"])

    is_pm_only = d["category"].astype(str).str.startswith("pm_only")
    bg = d[~is_pm_only]
    pm_up = d[d["category"].astype(str) == "pm_only_up"]
    pm_down = d[d["category"].astype(str) == "pm_only_down"]

    pm_all = d[is_pm_only].copy()
    pm_all["abs_pm"] = pm_all["log2fc_pm"].abs()
    top = pm_all.sort_values("abs_pm", ascending=False).head(n_labels)

    fig = go.Figure()

    fig.add_trace(go.Scatter(
        x=bg["log2fc_wc"], y=bg["log2fc_pm"],
        mode="markers",
        name="other",
        marker=dict(size=5, color="#dddddd", opacity=0.5),
        hovertext=bg[label_col] if label_col in bg.columns else None,
        hoverinfo="text+x+y",
    ))
    fig.add_trace(go.Scatter(
        x=pm_up["log2fc_wc"], y=pm_up["log2fc_pm"],
        mode="markers",
        name=f"PM-only up ({len(pm_up)})",
        marker=dict(size=8, color="#ff7f0e", opacity=0.85, line=dict(width=0.5, color="white")),
        hovertext=pm_up[label_col] if label_col in pm_up.columns else None,
        hoverinfo="text+x+y",
    ))
    fig.add_trace(go.Scatter(
        x=pm_down["log2fc_wc"], y=pm_down["log2fc_pm"],
        mode="markers",
        name=f"PM-only down ({len(pm_down)})",
        marker=dict(size=8, color="#17becf", opacity=0.85, line=dict(width=0.5, color="white")),
        hovertext=pm_down[label_col] if label_col in pm_down.columns else None,
        hoverinfo="text+x+y",
    ))
    if len(top):
        fig.add_trace(go.Scatter(
            x=top["log2fc_wc"], y=top["log2fc_pm"],
            mode="text",
            text=top[label_col].fillna(top["protein_id"]).astype(str),
            textposition="top center",
            textfont=dict(size=10, color="black"),
            showlegend=False,
            hoverinfo="skip",
        ))

    lo = float(np.nanmin([d["log2fc_wc"].min(), d["log2fc_pm"].min()]))
    hi = float(np.nanmax([d["log2fc_wc"].max(), d["log2fc_pm"].max()]))
    span = hi - lo
    pad = span * 0.05 if span > 0 else 1.0
    rng = [lo - pad, hi + pad]
    fig.add_shape(type="line", x0=rng[0], y0=rng[0], x1=rng[1], y1=rng[1],
                  line=dict(color="grey", width=1, dash="dot"))
    fig.add_hline(y=0, line_color="grey", line_width=1, opacity=0.5)
    fig.add_vline(x=0, line_color="grey", line_width=1, opacity=0.5)

    fig.update_xaxes(range=rng, constrain="domain")
    fig.update_yaxes(range=rng, scaleanchor="x", scaleratio=1)
    fig.update_layout(
        height=650,
        title=title,
        xaxis_title="log2 FC — whole cell",
        yaxis_title="log2 FC — plasma membrane",
        legend_title_text="",
    )

    if highlight:
        _add_highlight_callouts(
            fig, d, highlight,
            x_col="log2fc_wc", y_col="log2fc_pm", label_col=label_col,
        )
    return fig
