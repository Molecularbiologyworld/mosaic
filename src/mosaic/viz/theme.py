"""Shared rendering defaults for all Plotly figures in MOSAIC.

Every chart in the app should go through `show()` (or be touched by
`make_transparent()`) so the downloaded PNGs have:
  - transparent paper + plot background
  - high resolution (scale=12.5 → ≈ 1200 DPI at the typical 96-DPI baseline)
"""

from __future__ import annotations

import plotly.graph_objects as go
import streamlit as st

TRANSPARENT = "rgba(0,0,0,0)"
EXPORT_SCALE = 12.5  # ≈ 1200 DPI; browsers render Plotly at ~96 DPI, so 96 × 12.5 = 1200


def make_transparent(fig: go.Figure) -> go.Figure:
    """Set both the paper and plot backgrounds to transparent, and force every
    text element (axis titles, tick labels, legend, title, annotations) to
    black so the exported PNGs are readable on a white background.

    This overrides Streamlit's dark-theme text color, so on a dark Streamlit
    theme the in-app text will also be black — pick a light Streamlit theme
    if that's an issue, or relax this override per-figure if needed.
    """
    fig.update_layout(
        paper_bgcolor=TRANSPARENT,
        plot_bgcolor=TRANSPARENT,
        font=dict(color="black"),
        # Generous right margin so the legend (which Plotly puts outside the
        # plot area) is inside the exported PNG bounds. Bottom margin allows
        # angled tick labels (bar charts) to fit. Axes use automargin below to
        # extend margins further if labels are long (heatmap row names, etc.).
        margin=dict(l=80, r=200, t=60, b=100),
        legend=dict(
            font=dict(color="black"),
            xanchor="left",
            x=1.02,
            yanchor="top",
            y=1.0,
        ),
    )
    axis_style = dict(
        title_font=dict(color="black"),
        tickfont=dict(color="black"),
        color="black",
        showline=True,
        linecolor="black",
        linewidth=1.5,
        mirror=False,
        ticks="outside",
        tickcolor="black",
        tickwidth=1.2,
        # Let long row labels (heatmap genes) or angled tick labels push the
        # margin out further so they don't get chopped on PNG export.
        automargin=True,
    )
    fig.update_xaxes(**axis_style)
    fig.update_yaxes(**axis_style)
    return fig


def export_config(filename: str = "mosaic_plot") -> dict:
    """Plotly modebar config so the "Download plot as a PNG" button produces
    a high-resolution PNG that inherits the figure's transparent background.
    """
    return {
        "toImageButtonOptions": {
            "format": "png",
            "filename": filename,
            "scale": EXPORT_SCALE,
        }
    }


def show(
    fig: go.Figure,
    *,
    filename: str = "mosaic_plot",
    width: str = "stretch",
    **kwargs,
) -> None:
    """Render a Plotly figure with MOSAIC export defaults applied."""
    make_transparent(fig)
    kwargs.setdefault("config", export_config(filename))
    st.plotly_chart(fig, width=width, **kwargs)
