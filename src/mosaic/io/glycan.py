"""Glycan analysis loader.

Reads an HPLC peak table where each row is one peak from one sample, with
columns: Cell type, Batch, DIV, Peak, GSL, Retention Time, Peak Codes,
Area, % Area, Height, Int Type, GU.

`GSL` is the structural assignment for identified peaks (e.g. LacCer, GA2);
unidentified peaks have a blank/NaN `GSL` and must be matched across samples
by their `Retention Time`.
"""

from __future__ import annotations

from pathlib import Path

import pandas as pd

EXPECTED = {
    "Cell type", "Batch", "DIV", "Peak", "GSL", "Retention Time",
    "Area", "% Area",
}


def load(path: str | Path) -> pd.DataFrame:
    """Read the glycan peak table into a tidy long DataFrame.

    Adds:
      - `sample_id`  ── "<celltype>_DIV<div>_B<batch>" with spaces in cell
        type replaced by underscores
      - clean `Cell type` / `Batch` / `DIV` dtypes
      - `GSL` becomes pd.NA where blank
    """
    df = pd.read_excel(path, sheet_name=0, engine="openpyxl")
    df.columns = [c.strip() for c in df.columns]

    missing = EXPECTED - set(df.columns)
    if missing:
        raise ValueError(
            f"Glycan xlsx missing expected columns: {sorted(missing)}; "
            f"got: {list(df.columns)}"
        )

    df["Cell type"] = df["Cell type"].astype(str).str.strip()
    df["Batch"] = pd.to_numeric(df["Batch"], errors="coerce").astype("Int64")
    df["DIV"] = pd.to_numeric(df["DIV"], errors="coerce").astype("Int64")
    df["Retention Time"] = pd.to_numeric(df["Retention Time"], errors="coerce")
    df["Area"] = pd.to_numeric(df["Area"], errors="coerce")
    df["% Area"] = pd.to_numeric(df["% Area"], errors="coerce")

    gsl = df["GSL"].astype(str).str.strip()
    df["GSL"] = gsl.where(gsl.str.len() > 0, pd.NA)
    df["GSL"] = df["GSL"].where(~gsl.str.lower().isin({"nan", "none"}), pd.NA)

    df["sample_id"] = (
        df["Cell type"].str.replace(" ", "_", regex=False)
        + "_DIV" + df["DIV"].astype(str)
        + "_B" + df["Batch"].astype(str)
    )
    return df
