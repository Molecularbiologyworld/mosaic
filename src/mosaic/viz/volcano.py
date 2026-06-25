"""Volcano plot for DE results.

Categorization is driven by user-supplied cutoffs on |log2FC| and raw p-value.
Color scheme: up = red, down = green, n.s. = grey.
"""

from __future__ import annotations

import math

import numpy as np
import pandas as pd
import plotly.express as px
import plotly.graph_objects as go


_COLORS = {
    "Up": "#d62728",
    "Down": "#2ca02c",
    "n.s.": "#bcbcbc",
}


def classify(
    df: pd.DataFrame,
    *,
    log2fc_col: str = "log2fc",
    p_col: str = "neg_log10_p",
    fc_threshold: float = 1.0,
    p_threshold: float = 0.05,
) -> pd.Series:
    """Return an "Up"/"Down"/"n.s." Series for `df` given cutoffs.

    `p_threshold` is given as a raw p-value (e.g. 0.05); it's converted
    internally against `-log10(p)` values in `p_col`.
    """
    neg_log_p_cutoff = -math.log10(p_threshold) if p_threshold > 0 else math.inf
    fc = pd.to_numeric(df[log2fc_col], errors="coerce")
    p = pd.to_numeric(df[p_col], errors="coerce")
    cat = pd.Series(np.where(
        (p >= neg_log_p_cutoff) & (fc >= fc_threshold), "Up",
        np.where((p >= neg_log_p_cutoff) & (fc <= -fc_threshold), "Down", "n.s."),
    ), index=df.index, dtype=object)
    cat[fc.isna() | p.isna()] = "n.s."
    return cat


def volcano(
    df: pd.DataFrame,
    *,
    log2fc_col: str = "log2fc",
    p_col: str = "neg_log10_p",
    label_col: str = "gene",
    fc_threshold: float = 1.0,
    p_threshold: float = 0.05,
    highlight: list[str] | None = None,
    x_range: tuple[float, float] | None = None,
    y_range: tuple[float, float] | None = None,
    ylabel: str = "−log10 p-value",
    title: str = "",
) -> go.Figure:
    """Return a Plotly volcano figure with user-defined cutoffs.

    Args:
      fc_threshold: |log2FC| cutoff (e.g. 1.0 → at least 2-fold).
      p_threshold: raw p-value cutoff (e.g. 0.05); compared against `p_col`
        which is expected to hold `-log10(p)` values.
      highlight: gene names to outline + label on the plot (case-insensitive
        match against `label_col`).
      x_range: optional `(min, max)` for the log2FC axis. None = auto.
      y_range: optional `(min, max)` for the −log10 p-value axis. None = auto.
    """
    d = df.copy()
    d[log2fc_col] = pd.to_numeric(d[log2fc_col], errors="coerce")
    d[p_col] = pd.to_numeric(d[p_col], errors="coerce")
    d = d.dropna(subset=[log2fc_col, p_col])
    d["category"] = classify(
        d,
        log2fc_col=log2fc_col,
        p_col=p_col,
        fc_threshold=fc_threshold,
        p_threshold=p_threshold,
    )

    fig = px.scatter(
        d,
        x=log2fc_col,
        y=p_col,
        color="category",
        color_discrete_map=_COLORS,
        category_orders={"category": ["Up", "Down", "n.s."]},
        hover_data=[label_col, log2fc_col, p_col],
        title=title,
        labels={log2fc_col: "log2 fold change", p_col: ylabel},
    )

    neg_log_p_cutoff = -math.log10(p_threshold) if p_threshold > 0 else 0
    fig.add_hline(y=neg_log_p_cutoff, line_dash="dash", line_color="grey", opacity=0.5)
    fig.add_vline(x=fc_threshold, line_dash="dash", line_color="grey", opacity=0.5)
    fig.add_vline(x=-fc_threshold, line_dash="dash", line_color="grey", opacity=0.5)
    fig.update_traces(marker=dict(size=6, opacity=0.75))
    fig.update_layout(height=550, legend_title_text="")

    if x_range is not None:
        fig.update_xaxes(range=list(x_range))
    if y_range is not None:
        fig.update_yaxes(range=list(y_range))

    if highlight:
        _add_highlight_callouts(fig, d, highlight, x_col=log2fc_col, y_col=p_col, label_col=label_col)
    return fig


def _add_highlight_callouts(
    fig: go.Figure,
    d: pd.DataFrame,
    highlight: list[str],
    *,
    x_col: str,
    y_col: str,
    label_col: str,
) -> None:
    """Outline each searched point with a yellow ring and place a labeled
    callout box above it with an arrow pointing down to the data point.

    Labels are rendered as annotations (not text traces), which keeps them on
    top of the plot regardless of scatter density and gives them a high-contrast
    background so they're readable against the data cloud.
    """
    wanted = {str(g).strip().casefold() for g in highlight if str(g).strip()}
    if not wanted or label_col not in d.columns:
        return
    hl = d[d[label_col].astype(str).str.casefold().isin(wanted)]
    if hl.empty:
        return
    # Use a layout shape (layer="above") rather than a Scatter trace so the
    # highlight is guaranteed to render on top of every data point, regardless
    # of how Plotly batches the underlying scatter (WebGL vs SVG, trace order,
    # etc.). Diameter ≈ 11 px — half of the previous Scatter marker size.
    for _, row in hl.iterrows():
        fig.add_shape(
            type="circle",
            xref="x", yref="y",
            xsizemode="pixel", ysizemode="pixel",
            xanchor=row[x_col], yanchor=row[y_col],
            x0=-5.5, y0=-5.5, x1=5.5, y1=5.5,
            line=dict(color="#ffcc00", width=2.5),
            fillcolor="rgba(255, 204, 0, 0.55)",
            layer="above",
        )

    for _, row in hl.iterrows():
        fig.add_annotation(
            x=row[x_col],
            y=row[y_col],
            text=str(row[label_col]),
            showarrow=True,
            arrowhead=2,
            arrowcolor="#ffcc00",
            arrowwidth=1.6,
            arrowsize=1,
            ax=0,
            ay=-42,
            font=dict(color="black", size=13),
            bgcolor="rgba(255,255,255,0.92)",
            bordercolor="#ffcc00",
            borderwidth=1.5,
            borderpad=4,
        )
