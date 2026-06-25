# Data layout

Nothing in `raw/`, `interim/`, or `processed/` is committed. Reproducibility comes
from `scripts/` and pinned versions in `pyproject.toml`.

```
data/
├── samples.tsv                       master sample sheet (committed if non-sensitive)
├── raw/                              vendor outputs, untouched
│   └── <assay>/<experiment>/         e.g. proteomics_pm/st3gal5_kd_i3n_george_han/
├── interim/                          long-format Parquet per (assay, experiment)
│   └── <assay>/<experiment>/         e.g. proteomics_pm/st3gal5_kd_i3n_george_han/long.parquet
└── processed/                        analyzed exports MOSAIC reads from
    └── <assay>/<experiment>/
```

## Assays

Registered in `src/mosaic/config.py::ASSAYS`:

| key            | label                          | feature type |
| -------------- | ------------------------------ | ------------ |
| `proteomics_wc`| Whole-Cell Proteomics          | protein      |
| `proteomics_pm`| Plasma Membrane Proteomics     | protein      |
| `rnaseq`       | Bulk RNA-seq                   | gene         |
| `glycan`       | Glycan Analysis                | glycan       |

## Experiments — auto-discovered from the filesystem

There is **no manual registry**. At startup, MOSAIC scans every assay folder
under `data/raw/` and `data/processed/` and registers any subfolder whose name
matches the five-token convention:

```
<gene>_<perturbation>_<cell_line>_<first_name>_<last_name>
```

All lowercase, underscores as separators only (no underscores inside any
single token):

| token            | values                                              |
| ---------------- | --------------------------------------------------- |
| `gene`           | gene of interest, e.g. `st3gal5`, `b4galnt1`        |
| `perturbation`   | `kd` (knockdown) or `ko` (knockout)                 |
| `cell_line`      | `i3n` (i3 Neurons) or `i3a` (i3 Astrocytes)         |
| `first_name`     | researcher's first name (no underscores)            |
| `last_name`      | researcher's last name (no underscores)             |

Folders that don't match are silently skipped. The Home page inventory always
reflects the live filesystem state — drop a new correctly-named folder, restart
MOSAIC, and the experiment appears everywhere.

**To add an experiment:** create matching folders under each assay you have
data for, drop in your files, restart. No code edit required.

---

# Input file requirements

This is the contract between the lab and MOSAIC. Files that don't follow these rules
won't be picked up by the GUI. All files live under
`data/processed/<assay>/<experiment>/`.

## Proteomics (both `proteomics_wc` and `proteomics_pm`)

**Source:** any DE export, one `.xlsx` per pairwise comparison.

**Filename convention** — all lowercase, underscores, no spaces:

```
<gene>_kd_<level>_vs_<control>_d<day>n.xlsx
```

| token         | values                                                          |
| ------------- | --------------------------------------------------------------- |
| `gene`        | gene of interest, e.g. `st3gal5`                                |
| `level`       | `5`, `6`, or `pooled` (which KD construct, or the pooled call)  |
| `control`     | `scrm` (scrambled siRNA control)                                |
| `day`         | day in vitro for the timepoint, e.g. `14`, `28`                 |

Examples:
- `st3gal5_kd_5_vs_scrm_d14n.xlsx`
- `st3gal5_kd_pooled_vs_scrm_d28n.xlsx`

**Sheet layout** — single sheet. MOSAIC auto-detects **three** column layouts
(checked in this order):

### Layout 1 — MOSAIC standard (recommended for new data)

Three columns required, everything else optional. The names are case-sensitive.

| column         | required | notes                                                                 |
| -------------- | -------- | --------------------------------------------------------------------- |
| `gene`         | **yes**  | HGNC gene symbol                                                      |
| `log2fc`       | **yes**  | log2 fold change (KD vs control)                                      |
| `pvalue`       | **yes**  | raw p-value (0–1). MOSAIC computes `-log10(pvalue)` internally        |
| `protein_id`   | no       | UniProt accession (used as the merge key on the Integration page)     |
| `protein_name` | no       | full description                                                      |
| `padj`         | no       | BH-adjusted q-value (recognised but not currently used for proteomics)|
| any other      | no       | treated as a per-sample intensity column for the heatmap              |

`significant` is computed live on the page from your sidebar cutoffs
(`pvalue < cutoff AND |log2fc| ≥ cutoff`).

If you provide only the three required columns, the volcano and top-hits table
still render — the heatmap section simply shows "no per-sample data."

### Layout 2 — Spectronaut PM (legacy)

Auto-detected when `Protein.Group` is present.

| column                  | required | notes                                                  |
| ----------------------- | -------- | ------------------------------------------------------ |
| `Protein.Group`         | yes      | UniProt accession — used as `feature_id`               |
| `Genes`                 | yes      | HGNC gene symbol                                       |
| `Protein.Names`         | yes      | UniProt protein name                                   |
| `Significant`           | yes      | `+` or blank/NaN                                       |
| `P-value (-log)`        | yes      | `-log10` p-value                                       |
| `Difference`            | yes      | log2 fold change (KD vs control)                       |
| `Symbol *`, `Show label`, `Number Of Imputations` | optional | vendor viz metadata; ignored |
| `<sample>_D<day>N_<rep>` | yes     | per-sample log2 intensity columns; all 18 (both DIVs)  |

Sample column names use `<CellType>_D<day>N_<replicate>`, e.g.
`SCRM_D14N_1`, `ST3GAL5 KD5_D28N_2`, or `ST3GAL5 KD5_D14N_outlier`.

### Layout 3 — Spectronaut WC (legacy)

Auto-detected when `Accession` is present.

| column                  | required | notes                                                       |
| ----------------------- | -------- | ----------------------------------------------------------- |
| `Accession`             | yes      | UniProt accession — used as `feature_id`                    |
| `Description`           | yes      | UniProt description; gene parsed from embedded `GN=…`       |
| `Significant`           | yes      | `+` or blank/NaN                                            |
| `P-value (-log)`        | yes      | `-log10` p-value                                            |
| `Difference`            | yes      | log2 fold change (KD vs control)                            |
| `# Unique Peptides`, `# Razor Peptides`, `Symbol *`, `Show label`, `Number Of Imputations` | optional | ignored |
| `<sample>_D<day>N_<rep>` | yes     | per-sample log2 intensity columns; 9 (one timepoint only)   |

The "outlier" replicate token is supported (e.g. `ST3GAL5 KD5_D14N_outlier`).

### What MOSAIC does with proteomics files

- Discovery: each `.xlsx` matching the filename pattern becomes one
  `DEComparison` (parsed in `mosaic.io.proteomics.discover_de_files`).
- The DE table powers the volcano + top-hits + heatmap on the WC/PM pages.
- The intensity matrix powers the heatmap and (for integration) the
  WC↔PM concordance scatter.

## Bulk RNA-seq

Two file layouts are supported. **Use whichever the analyst gives you.**

### Layout A — single-comparison file (one contrast per file)

**Filename:** same convention as proteomics, with `.txt`:

```
<gene>_kd_<level>_vs_<control>_d<day>n.txt
```

Example: `st3gal5_kd_5_vs_scrm_d14n.txt`.

**Columns (tab-separated):**

| column                                          | required | notes                                           |
| ----------------------------------------------- | -------- | ----------------------------------------------- |
| `gene_id`                                       | yes      | Ensembl ID — used as `feature_id`               |
| `gene_name`                                     | yes      | HGNC symbol                                     |
| `gene_description`                              | yes      | UniProt-style description                       |
| `log2FoldChange`, `pvalue`, `padj`              | yes      | DE statistics; `padj` is preferred              |
| `gene_chr`, `gene_start`, `gene_end`, `gene_strand`, `gene_length`, `gene_biotype`, `tf_family` | optional | annotation, ignored |
| per-sample columns                              | yes      | DESeq2-normalized counts (no suffix); optional `_count` (raw) and `_fpkm` columns are ignored |

### Layout B — multi-comparison "all comparisons" file (multiple contrasts in one file)

**Filename:**

```
all_comparisons_d<day>n.txt
```

Each contrast is represented by a group of `<prefix>vs<prefix>_*` columns in
the header — e.g.

```
ST3_KD5_GHvsSCRM_GH_log2FoldChange
ST3_KD5_GHvsSCRM_GH_pvalue
ST3_KD5_GHvsSCRM_GH_padj
ST3_KD6_GHvsSCRM_GH_log2FoldChange
…
B4_KD1_HBvsSCRM_HB_log2FoldChange
…
```

MOSAIC parses the header, finds every `<KD>vs<SCRM>` prefix, decodes
`(gene, level, control)` from it, and presents each as a selectable comparison.

**Decoding rules (defined in `mosaic.io.rnaseq._parse_comparison_prefix`):**

- Left side must start with `ST3` (→ `st3gal5`) or `B4` (→ `b4galnt1`).
- The `_KD<n>` suffix gives the construct level (e.g. `KD5` → `5`); `_KD_` alone → `pooled`.
- Right side must start with `SCRM`.
- Trailing `_HB` → samples from Henry's "HB" batch (SCRM_HB is paired with B4GALNT1 KDs).
- Trailing `_GH` → samples from the "G" batch (SCRM_G is paired with ST3GAL5 KDs).

**Sample columns:** raw counts (`*_count`) and FPKM (`*_fpkm`) per replicate.
MOSAIC uses FPKM (length- and library-normalized) for the heatmap and filters
to samples that match the contrast's batch token (`_G` or `_HB`).

**Sharing one file across experiments:** if the file contains comparisons for
multiple experiments (e.g. both B4GALNT1 and ST3GAL5 contrasts), drop a copy
into each experiment folder. The loader filters by the folder's gene so each
page shows only its own contrasts.

**What MOSAIC does with these files**

- Both formats land on the **Bulk RNA-seq** page, identical layout to the
  proteomics pages.
- The user-facing `p ≤` cutoff slider applies to `padj` (RNA-seq convention).
- The `gene_id` becomes `protein_id` (slightly weird, but keeps the schema
  uniform across assays).

## Glycan analysis

**Source:** HPLC peak table from glycan profiling, one `.xlsx` per experiment
(no comparison-level split — all conditions are in one sheet).

**Filename:** any `.xlsx` in the experiment folder will be loaded
(MOSAIC picks the first one alphabetically if multiple are present).
Suggested name: `<experiment>_peaks.xlsx`, or whatever your pipeline produces.

**Sheet layout** — single sheet, one row per peak per sample.

| column           | required | notes                                                                   |
| ---------------- | -------- | ----------------------------------------------------------------------- |
| `Cell type`      | yes      | e.g. `SCRM`, `ST3GAL5 KD5`, `ST3GAL5 KD6` — string, exact match used    |
| `Batch`          | yes      | integer; biological replicate                                           |
| `DIV`            | yes      | integer; days in vitro, e.g. `14` or `28`                               |
| `Peak`           | yes      | integer; peak index within the run (1, 2, 3, …)                         |
| `GSL`            | yes      | structural ID for identified peaks (e.g. `LacCer`, `GM3`, `GD1a`); blank or NaN for unidentified peaks |
| `Retention Time` | yes      | float, minutes; used to match unidentified peaks across samples         |
| `Area`           | yes      | integrated peak area (raw)                                              |
| `% Area`         | yes      | peak area as percent of total in the sample                             |
| `Peak Codes`, `Height`, `Int Type`, `GU` | optional | additional QC metadata; ignored               |

**Identifying peaks across samples**

- Peaks with a non-blank `GSL` are matched by GSL name across all samples.
- Peaks with a blank/NaN `GSL` are *clustered* across samples by retention time,
  with a configurable tolerance (default 0.10 min, set on the Glycan page sidebar).
  Each cluster gets a label like `RT_9.30`. Two peaks within tolerance of each
  other are treated as the same compound.

**Minimum peak area filter (Glycan page + Integration page sidebar):** drops
individual peaks below the chosen Area threshold *before* feature assignment,
so PCA, bar graphs, and DE all see the same filtered set.

**What MOSAIC does with this file**

- Builds a `samples × features` matrix (using `Area` or `% Area`, user choice).
- PCA across all batches as separate points, with PC1/PC2 loadings, with a
  fixed cell-type color palette: SCRM = `#FFFFFF`, ST3GAL5 KD5 = `#F4A6A6`,
  ST3GAL5 KD6 = `#C41E3A`.
- Bar charts of per-feature means with SD across batches, faceted by feature,
  colored by DIV.
- DE on the integration page: `log2FC = mean(KD batches) / mean(SCRM batches)`,
  p-value from Welch's t-test on log2-transformed batch values. Bars are
  classified by the same user p and |log2FC| cutoffs as the proteomics views.

---

## Sample metadata — `data/samples.tsv`

A single tab-separated file with one row per biological sample. Required columns:

| column                  | type     | notes                                          |
| ----------------------- | -------- | ---------------------------------------------- |
| `sample_id`             | string   | unique across all assays                       |
| `experiment`            | string   | must match an `EXPERIMENTS` key                |
| `assay_proteomics_wc`   | 0 / 1    | did this sample go through whole-cell prot?    |
| `assay_proteomics_pm`   | 0 / 1    | …plasma membrane proteomics?                   |
| `assay_rnaseq`          | 0 / 1    | …bulk RNA-seq?                                 |
| `assay_glycan`          | 0 / 1    | …glycan analysis?                              |

Optional but recommended: `subject_id`, `condition`, `batch`, `notes`.

Validation runs every time the Home page loads — duplicate `sample_id`s or unknown
`experiment` values raise an error.

A starter template lives at `data/samples.tsv.example`.

---

## Long schema (interim Parquet)

When loaders are wired through `scripts/ingest.py`, they emit Parquet files in
`data/interim/<assay>/<experiment>/` with this schema:

| column         | type   | notes                                          |
| -------------- | ------ | ---------------------------------------------- |
| `sample_id`    | str    | matches `samples.tsv.sample_id`                |
| `experiment`   | str    | matches an `EXPERIMENTS` key                   |
| `feature_id`   | str    | UniProt acc, Ensembl gene, glycan structure ID |
| `feature_type` | str    | `"protein"`, `"gene"`, `"glycan"`              |
| `value`        | float  | normalized abundance / count / intensity       |
| `assay`        | str    | matches an `ASSAYS` key                        |

The Streamlit pages currently read directly from the `processed/` files;
the long-format Parquet is the planned ingest target as the pipeline matures.

## Helper

```python
from mosaic.config import experiment_dir
experiment_dir("proteomics_pm", "st3gal5_kd_i3a_emma_weir", stage="processed")
# → <repo>/data/processed/proteomics_pm/st3gal5_kd_i3a_emma_weir
```
