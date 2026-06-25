"""Glycan feature engineering: match peaks across samples, build matrices, run PCA."""

from __future__ import annotations

import numpy as np
import pandas as pd
from scipy import stats
from sklearn.decomposition import PCA
from sklearn.preprocessing import StandardScaler


def cluster_retention_times(rts: list[float], tolerance: float) -> dict[float, str]:
    """Greedy single-linkage cluster of retention times.

    Two RTs go into the same cluster when they are within `tolerance` minutes
    of the most-recent member. Each cluster gets a label `"RT_<centroid>"`
    where centroid is the mean of cluster members.

    Returns a mapping from each input RT → cluster label.
    """
    if not rts:
        return {}
    sorted_rts = sorted(set(float(r) for r in rts if pd.notna(r)))
    if not sorted_rts:
        return {}
    clusters: list[list[float]] = [[sorted_rts[0]]]
    for rt in sorted_rts[1:]:
        if rt - clusters[-1][-1] <= tolerance:
            clusters[-1].append(rt)
        else:
            clusters.append([rt])

    mapping: dict[float, str] = {}
    for cl in clusters:
        centroid = sum(cl) / len(cl)
        label = f"RT_{centroid:.2f}"
        for rt in cl:
            mapping[rt] = label
    return mapping


def assign_features(
    df: pd.DataFrame,
    *,
    rt_tolerance: float = 0.1,
    include_unidentified: bool = True,
) -> pd.DataFrame:
    """Add a `feature` column to the long peak table.

    Identified peaks (GSL known) use the GSL name. Unidentified peaks get
    grouped by retention time within `rt_tolerance` minutes. When
    `include_unidentified=False`, unknown peaks get `pd.NA` and are excluded
    from downstream matrices.
    """
    out = df.copy()
    has_gsl = out["GSL"].notna() & (out["GSL"].astype(str).str.len() > 0)
    out["feature"] = pd.NA

    out.loc[has_gsl, "feature"] = out.loc[has_gsl, "GSL"].astype(str).str.strip()

    if include_unidentified:
        unknown = out.loc[~has_gsl, "Retention Time"]
        mapping = cluster_retention_times(unknown.dropna().tolist(), rt_tolerance)
        out.loc[~has_gsl, "feature"] = unknown.map(mapping)

    return out


def feature_matrix(
    df_with_features: pd.DataFrame,
    *,
    value_col: str = "Area",
) -> pd.DataFrame:
    """Pivot the feature-annotated peak table to `sample_id × feature`.

    Multiple peaks of the same feature within one sample are summed.
    Missing combinations become 0.
    """
    d = df_with_features.dropna(subset=["feature"]).copy()
    mat = d.pivot_table(
        index="sample_id",
        columns="feature",
        values=value_col,
        aggfunc="sum",
        fill_value=0.0,
    )
    return mat


def sample_metadata(df: pd.DataFrame) -> pd.DataFrame:
    """One row per sample with Cell type / Batch / DIV preserved."""
    return (
        df[["sample_id", "Cell type", "Batch", "DIV"]]
        .drop_duplicates()
        .set_index("sample_id")
    )


def pca_scores(
    matrix: pd.DataFrame,
    *,
    n_components: int = 2,
    scale: bool = True,
) -> tuple[pd.DataFrame, list[float], pd.DataFrame]:
    """Run PCA on a sample × feature matrix.

    Returns:
      scores DataFrame indexed by sample_id (rows) with PC1..PCn columns,
      list of explained-variance ratios per component,
      loadings DataFrame indexed by feature with PC1..PCn columns
        (entries are the eigenvector components, i.e. each feature's
        coefficient in the linear combination that produces a PC).
    """
    empty_loadings = pd.DataFrame(index=matrix.columns)
    if matrix.empty or matrix.shape[1] < 2:
        return pd.DataFrame(index=matrix.index), [], empty_loadings

    X = matrix.values
    if scale:
        X = StandardScaler().fit_transform(X)

    n_components = min(n_components, matrix.shape[0], matrix.shape[1])
    if n_components < 1:
        return pd.DataFrame(index=matrix.index), [], empty_loadings
    pca = PCA(n_components=n_components)
    scores = pca.fit_transform(X)
    cols = [f"PC{i+1}" for i in range(n_components)]
    out = pd.DataFrame(scores, columns=cols, index=matrix.index)
    loadings = pd.DataFrame(pca.components_.T, columns=cols, index=matrix.columns)
    loadings.index.name = "feature"
    return out, [float(v) for v in pca.explained_variance_ratio_], loadings


def feature_representative_rt(df_with_features: pd.DataFrame) -> pd.Series:
    """For each feature, return its mean retention time across all peaks."""
    return (
        df_with_features.dropna(subset=["feature"])
        .groupby("feature")["Retention Time"]
        .mean()
        .sort_values()
    )


# ----------------------------------------------------------------------- DE


def cell_types_for_level(all_cell_types: list[str], gene: str, level: str) -> list[str]:
    """Map a comparison `level` to the matching KD cell types in the data.

    `gene` is lowercase (e.g. "st3gal5"); cell types in the data are like
    "ST3GAL5 KD5". `level` is "5", "6", or "pooled".
    """
    gene_upper = gene.upper()
    gene_matches = [ct for ct in all_cell_types if gene_upper in ct.upper()]
    if level == "pooled":
        return gene_matches
    target = f"KD{level}"
    return [ct for ct in gene_matches if target in ct.upper().replace(" ", "")]


def find_control(all_cell_types: list[str], gene: str) -> str | None:
    """Pick the control cell type: the one that does NOT contain the gene name."""
    gene_upper = gene.upper()
    for ct in all_cell_types:
        if gene_upper not in ct.upper():
            return ct
    return None


def glycan_de(
    df_with_features: pd.DataFrame,
    *,
    kd_cell_types: list[str],
    control_cell_type: str,
    div: int,
    value_col: str = "Area",
) -> pd.DataFrame:
    """Per-feature DE between KD and control batches at a single DIV.

    log2FC is computed on mean values (`log2((mean_KD + ε) / (mean_ctl + ε))`).
    p-value is Welch's t-test on log2-transformed per-batch values.

    Returns columns:
      feature, kind, mean_rt, log2fc, p_value, neg_log10_p,
      n_kd, n_ctl, mean_kd, mean_ctl
    """
    eps = 1.0
    d = df_with_features.dropna(subset=["feature"]).copy()
    d = d[d["DIV"].astype("Int64") == int(div)]

    per_sample = (
        d.groupby(["sample_id", "Cell type", "Batch", "feature"], as_index=False)[value_col]
        .sum()
    )
    kd = per_sample[per_sample["Cell type"].isin(kd_cell_types)]
    ctl = per_sample[per_sample["Cell type"] == control_cell_type]

    if kd.empty or ctl.empty:
        return pd.DataFrame(columns=[
            "feature", "kind", "mean_rt", "log2fc", "p_value", "neg_log10_p",
            "n_kd", "n_ctl", "mean_kd", "mean_ctl",
        ])

    features = sorted(set(kd["feature"]) | set(ctl["feature"]))
    kd_pivot = (
        kd.pivot_table(index="feature", columns="sample_id", values=value_col,
                       aggfunc="sum", fill_value=0.0)
          .reindex(features, fill_value=0.0)
    )
    ctl_pivot = (
        ctl.pivot_table(index="feature", columns="sample_id", values=value_col,
                        aggfunc="sum", fill_value=0.0)
           .reindex(features, fill_value=0.0)
    )

    mean_kd = kd_pivot.values.mean(axis=1)
    mean_ctl = ctl_pivot.values.mean(axis=1)
    log2fc = np.log2((mean_kd + eps) / (mean_ctl + eps))

    kd_log = np.log2(kd_pivot.values + eps)
    ctl_log = np.log2(ctl_pivot.values + eps)

    p_values: list[float] = []
    for i in range(len(features)):
        kv = kd_log[i]
        cv = ctl_log[i]
        if np.allclose(kv, kv[0]) and np.allclose(cv, cv[0]):
            p_values.append(1.0)
            continue
        try:
            _, p = stats.ttest_ind(kv, cv, equal_var=False)
            p_values.append(float(p) if not np.isnan(p) else 1.0)
        except Exception:
            p_values.append(1.0)

    rt_map = feature_representative_rt(d)
    out = pd.DataFrame({
        "feature": features,
        "kind": ["RT cluster" if str(f).startswith("RT_") else "known GSL" for f in features],
        "mean_rt": [rt_map.get(f, np.nan) for f in features],
        "log2fc": log2fc,
        "p_value": p_values,
        "neg_log10_p": -np.log10(np.clip(p_values, 1e-300, 1.0)),
        "n_kd": kd_pivot.shape[1],
        "n_ctl": ctl_pivot.shape[1],
        "mean_kd": mean_kd,
        "mean_ctl": mean_ctl,
    })
    return out
