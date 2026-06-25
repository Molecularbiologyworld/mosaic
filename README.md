# MOSAIC

**Multi-Omics Synthesis And Integration Console**

An open-source Streamlit app that ingests, QC's, and integrates multi-omics
data from a single lab project:

- **Whole-cell proteomics** (Spectronaut DE exports, or any DE table)
- **Plasma membrane proteomics** (Spectronaut DE exports, or any DE table)
- **Bulk RNA-seq** (DESeq2 TSV exports, single- or multi-contrast)
- **Glycan analysis** (HPLC peak tables)

Cross-assay views (WC↔PM concordance, WC↔RNA-seq and PM↔RNA-seq concordance,
glycan response, gene search across every DE table) live on the **Integration**
and **Gene Search** pages.

## What MOSAIC does for you out of the box

- **Auto-discovers experiments.** Drop a correctly-named folder under `data/`
  and restart — MOSAIC picks it up without any code edit.
- **Auto-counts files on the Home page.** A live inventory of every assay ×
  experiment combination is displayed at startup.
- **Supports a unified column convention** for proteomics DE files — only three
  required columns: `gene`, `log2fc`, `pvalue`. Spectronaut PM and WC vendor
  layouts are also auto-detected for backward compatibility.
- **Publication-ready PNG exports** out of every plot — transparent
  background, black text, ~1200 DPI via the camera-icon toolbar.
- **No vendor lock-in.** Any tool that produces a tidy DE table can feed MOSAIC.

## Quickstart

```cmd
:: install uv if you don't have it: https://docs.astral.sh/uv/
uv sync
uv run streamlit run app/Home.py
```

Then open <http://localhost:8501>.

If `uv` isn't on your PATH (common on Windows after `pip install --user uv`),
you can call Streamlit directly out of the project's virtual environment:

```cmd
"C:\path\to\mosaic\.venv\Scripts\streamlit.exe" run "C:\path\to\mosaic\app\Home.py"
```

For a step-by-step recipe (including launching on a fresh machine, sharing on a
LAN, and handing over to a non-technical user), see **[`HANDOFF.md`](HANDOFF.md)**.

## Layout

```
data/                        raw, interim, processed (gitignored — see data/README.md)
src/mosaic/                  library code
├── config.py                ASSAYS, auto-discovered EXPERIMENTS, paths
├── io/                      per-assay file loaders
│   ├── proteomics.py        MOSAIC standard + Spectronaut PM + Spectronaut WC (auto-detected)
│   ├── rnaseq.py            DESeq2 TSV (single- and multi-contrast)
│   └── glycan.py            HPLC peak tables
├── integrate/               cross-assay analytics
│   ├── proteomics.py        WC↔PM concordance + gene-symbol bridge to RNA-seq
│   ├── glycan.py            feature engineering + glycan DE
│   └── gene_search.py       cross-assay gene lookup
├── views/                   reusable page renderers
│   ├── de_view.py           generic DE-page (used by WC, PM, RNA-seq)
│   ├── glycan.py            PCA + bar graphs page
│   └── gene_search.py       Gene Search page
├── viz/                     plotting primitives
│   ├── volcano.py           volcano + gene-name highlight callouts
│   ├── concordance.py       layer-vs-layer scatter + PM-only highlight
│   └── theme.py             transparent bg + 1200 DPI export + black text
└── utils/samples.py         master sample-sheet loader/validator
app/                         Streamlit UI
├── Home.py                  landing page (welcome + live inventory + sample-sheet status)
└── pages/                   numbered = sidebar order in Streamlit
.streamlit/config.toml       forces a white light theme app-wide
scripts/ingest.py            CLI stub for future rebuild-from-raw pipelines
tests/test_config.py         smoke tests over the registry + parser
data/                        see data/README.md
```

## Adding a new experiment (zero-code workflow)

1. Pick a folder name following the five-token convention:
   ```
   <gene>_<perturbation>_<cell_line>_<first_name>_<last_name>
   ```
   All lowercase, underscores only, exactly five tokens. Examples:
   `st3gal5_kd_i3n_george_han`, `b4galnt1_ko_i3a_emma_weir`.
2. Create matching folders under `data/raw/<assay>/<exp>/` and
   `data/processed/<assay>/<exp>/` for each assay you have data for.
3. Drop your processed files into `data/processed/<assay>/<exp>/` following
   the per-assay file-format contract in `data/README.md`.
4. Restart MOSAIC. The new experiment appears on the Home page inventory and
   in every per-assay sidebar selector.

No edits to `src/mosaic/config.py` are required — the registry is
auto-discovered from the filesystem at startup.

## Input data — what to drop where

| Assay              | Where files go                                | Format                                                                 |
| ------------------ | --------------------------------------------- | ---------------------------------------------------------------------- |
| `proteomics_wc`    | `data/processed/proteomics_wc/<experiment>/`  | DE xlsx. **Recommended:** MOSAIC standard (3 required columns); Spectronaut WC auto-detected as backward-compat |
| `proteomics_pm`    | `data/processed/proteomics_pm/<experiment>/`  | Same as WC                                                              |
| `rnaseq`           | `data/processed/rnaseq/<experiment>/`         | DESeq2-style TSV — `<gene>_kd_<level>_vs_scrm_d<day>n.txt` (single-contrast) or `all_comparisons_d<day>n.txt` (multi-contrast, shared across experiment folders) |
| `glycan`           | `data/processed/glycan/<experiment>/`         | HPLC peak table xlsx, one row per peak per sample                      |

Sample metadata: `data/samples.tsv` — one row per biological sample, with
`assay_*` flag columns. Start from `data/samples.tsv.example`.

Full per-assay column-by-column specs in **[`data/README.md`](data/README.md#input-file-requirements)**.

### The MOSAIC standard column format (proteomics)

For maximum portability, your DE export can use this minimal format:

| column         | required | notes                                                                |
| -------------- | -------- | -------------------------------------------------------------------- |
| `gene`         | **yes**  | HGNC gene symbol                                                     |
| `log2fc`       | **yes**  | log2 fold change (KD vs control)                                     |
| `pvalue`       | **yes**  | raw p-value (0–1)                                                    |
| `protein_id`   | no       | UniProt accession                                                    |
| `protein_name` | no       | full description                                                     |
| `padj`         | no       | BH-adjusted q-value                                                  |
| any other      | no       | treated as a per-sample intensity column                             |

Any column not in this set is treated as a sample-intensity column for the
heatmap. If you only provide the three required columns, the volcano and
top-hits table still work — the heatmap section just renders empty.

The legacy Spectronaut PM (`Protein.Group`-based) and WC (`Accession`-based)
layouts are still auto-detected, so existing data continues to work.

## Adding a new assay (less common)

1. Add a loader in `src/mosaic/io/<assay>.py` exposing
   `discover_de_files`, `read_de_table`, `read_intensities`, `parse_sample_id`
   (or follow the glycan model for non-DE assays).
2. Add an entry to `src/mosaic/config.py::ASSAYS`.
3. Add a Streamlit page under `app/pages/`. For DE-style assays, this is a
   one-line wrapper around `mosaic.views.de_view.render(assay_key, loader)`.
4. Document the file-format contract in `data/README.md`.

## Pages

| Page                          | What it shows                                                                                                                                                                                                                |
| ----------------------------- | ------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------ |
| Home                          | Welcome + Kant quote + hero image, **live inventory of files per assay × experiment**, sample-sheet status                                                                                                                  |
| Whole Cell Proteomics         | Per-comparison volcano (with user p and \|log2FC\| cutoffs, gene-name highlight, optional manual axis ranges), top hits, intensity heatmap                                                                                       |
| Plasma Membrane Proteomics    | Same layout as WC                                                                                                                                                                                                              |
| Bulk RNA-seq                  | Same layout as WC/PM, with a sidebar toggle for **adjusted (padj) vs raw (pvalue)** as the significance source. Supports both single-comparison and multi-contrast files                                                       |
| Glycan Analysis               | PCA (with PC1/PC2 loadings, cell-type color palette) + per-feature bar graphs; choose Area or % Area; configurable RT match tolerance and minimum-area cutoff                                                                  |
| Integration                   | WC↔PM concordance scatter (square axes), WC↔RNA-seq and PM↔RNA-seq scatters (joined by gene symbol), top hits by category, glycan response panel                                                                              |
| Gene Search                   | Type a gene symbol; the page surfaces every (assay, experiment, comparison) row that matches across WC, PM, and RNA-seq                                                                                                       |

### Plot defaults (apply to every figure)

- Transparent paper + plot background — drop a PNG export onto any slide
- 1200-DPI scale on the "Download plot as a PNG" toolbar button
- Black axis text, ticks, lines, and titles — readable on a white background
- Generous right + bottom margins so the legend isn't chopped in the PNG
- Axis lines on both x and y (not boxed; bottom + left only)

### Theme

`.streamlit/config.toml` forces a white-background light theme for everyone
who launches MOSAIC out of this repo, regardless of OS dark-mode preference.

## Tests

```cmd
uv run pytest
```

## License

MIT — see [`LICENSE`](LICENSE).
