"""Sample-metadata helpers."""

from __future__ import annotations

import pandas as pd

from mosaic.config import ASSAYS, EXPERIMENTS, SAMPLES_TSV


def load_samples() -> pd.DataFrame:
    """Load the master sample sheet. Expected columns:

    sample_id, experiment, subject_id, condition, batch, assay_proteomics_wc,
    assay_proteomics_pm, assay_rnaseq, assay_glycan, notes
    """
    if not SAMPLES_TSV.exists():
        raise FileNotFoundError(
            f"Master sample sheet not found at {SAMPLES_TSV}. "
            "Copy data/samples.tsv.example to data/samples.tsv to start."
        )
    df = pd.read_csv(SAMPLES_TSV, sep="\t", dtype={"sample_id": str})
    _validate(df)
    return df


def samples_for_assay(assay_key: str) -> pd.DataFrame:
    df = load_samples()
    col = f"assay_{assay_key}"
    if col not in df.columns:
        raise KeyError(f"Missing column {col!r} in samples.tsv")
    return df[df[col].astype(bool)].copy()


def _validate(df: pd.DataFrame) -> None:
    if "sample_id" not in df.columns:
        raise ValueError("samples.tsv must have a 'sample_id' column")
    if df["sample_id"].duplicated().any():
        dupes = df.loc[df["sample_id"].duplicated(), "sample_id"].tolist()
        raise ValueError(f"Duplicate sample_id values in samples.tsv: {dupes}")
    if "experiment" not in df.columns:
        raise ValueError("samples.tsv must have an 'experiment' column")
    unknown = set(df["experiment"]) - set(EXPERIMENTS)
    if unknown:
        raise ValueError(
            f"samples.tsv has unknown experiment(s): {sorted(unknown)}. "
            f"Known: {sorted(EXPERIMENTS)}"
        )
    for key in ASSAYS:
        col = f"assay_{key}"
        if col not in df.columns:
            raise ValueError(f"samples.tsv missing assay flag column {col!r}")
