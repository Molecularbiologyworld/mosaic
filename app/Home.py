"""MOSAIC home page."""

import pandas as pd
import streamlit as st

from mosaic.config import ASSAYS, EXPERIMENTS, REPO_ROOT, SAMPLES_TSV, experiment_dir
from mosaic.utils.samples import load_samples

st.set_page_config(page_title="MOSAIC", layout="wide")

st.title("MOSAIC")
st.caption("Multi-Omics Synthesis And Integration Console")

# --- welcome + hero image (side by side) ------------------------------------
left, right = st.columns([3, 2], gap="large")

with left:
    st.markdown(
        "Welcome. Use the sidebar to explore each assay or jump to the integration view."
    )
    st.markdown(
        "> *Science is organised knowledge. Wisdom is organised life.*  \n"
        "> — Immanuel Kant"
    )
    st.markdown("**Registered assays:**")
    for assay in ASSAYS.values():
        st.markdown(f"- **{assay.label}** (`{assay.key}`, feature type: `{assay.feature_type}`)")

with right:
    hero = REPO_ROOT / "mosaic.png"
    if hero.exists():
        st.image(str(hero), use_container_width=True)

# --- inventory: live file counts per (assay, experiment) -------------------
st.divider()
st.subheader("Data inventory")
st.caption(
    "Auto-discovered every time MOSAIC starts. Drop a new experiment folder "
    "(named `<gene>_<perturbation>_<cell_line>_<first>_<last>`) under "
    "`data/processed/<assay>/`, restart the app, and it shows up here."
)

if not EXPERIMENTS:
    st.info(
        "No experiments found yet. Create a folder under "
        "`data/processed/<assay>/<experiment>/` following the five-token "
        "naming convention, drop files into it, and restart MOSAIC."
    )
else:
    inventory_rows = []
    totals = {ak: 0 for ak in ASSAYS}
    for exp_key, exp in EXPERIMENTS.items():
        row: dict[str, object] = {"experiment": exp_key, "researcher": exp.person}
        for assay_key in ASSAYS:
            folder = experiment_dir(assay_key, exp_key, "processed")
            if not folder.exists():
                row[assay_key] = 0
                continue
            n_files = sum(
                1 for p in folder.iterdir()
                if p.is_file() and p.suffix.lower() in {".xlsx", ".txt", ".tsv", ".csv", ".parquet"}
            )
            row[assay_key] = n_files
            totals[assay_key] += n_files
        inventory_rows.append(row)

    cols = st.columns(len(ASSAYS))
    for col, (assay_key, assay) in zip(cols, ASSAYS.items()):
        col.metric(assay.label, f"{totals[assay_key]} files")

    inv_df = pd.DataFrame(inventory_rows)
    with st.expander(f"Per-experiment breakdown ({len(EXPERIMENTS)} experiments)"):
        st.dataframe(inv_df, width="stretch", hide_index=True)


# --- sample sheet status (full width) --------------------------------------
st.divider()
st.subheader("Sample sheet status")

if not SAMPLES_TSV.exists():
    st.warning(
        f"No master sample sheet found at `{SAMPLES_TSV}`. "
        "Copy `data/samples.tsv.example` to `data/samples.tsv` to get started."
    )
else:
    try:
        samples = load_samples()
        st.success(f"Loaded {len(samples)} samples from `{SAMPLES_TSV.name}`.")
        cols = st.columns(len(ASSAYS))
        for col, assay in zip(cols, ASSAYS.values()):
            flag = f"assay_{assay.key}"
            n = int(samples[flag].astype(bool).sum()) if flag in samples.columns else 0
            col.metric(assay.label, f"{n} samples")
        with st.expander("Preview samples.tsv"):
            st.dataframe(samples, width="stretch")
    except Exception as e:  # noqa: BLE001
        st.error(f"Could not load samples.tsv: {e}")
