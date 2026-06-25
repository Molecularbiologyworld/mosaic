# MOSAIC handoff

A one-page primer for whoever inherits MOSAIC after the original author moves on.
Pair this with the technical detail in [`README.md`](README.md) and
[`data/README.md`](data/README.md).

---

## What MOSAIC is

MOSAIC is an internal Streamlit web app that lets lab members explore the lab's
multi-omics data in one place — no Python required after launch.

It currently spans four assays and any number of experiments:

- **Whole-cell proteomics** (Spectronaut DE exports)
- **Plasma membrane proteomics** (Spectronaut DE exports)
- **Bulk RNA-seq** (DESeq2 TSV exports)
- **Glycan analysis** (HPLC peak tables)

Pages include per-assay DE views (volcano + heatmap + top hits), a Glycan PCA
page, an Integration page (WC↔PM concordance + glycan response), and a cross-
assay Gene Search page that surfaces a gene's behavior in every loaded
comparison at once.

---

## How to launch it (Windows)

Open **Command Prompt** and paste this one line:

```cmd
"C:\Users\<you>\OneDrive\mosaic\.venv\Scripts\streamlit.exe" run "C:\Users\<you>\OneDrive\mosaic\app\Home.py"
```

Replace `<you>` with the Windows username of whoever's launching it. Streamlit
will open a browser tab at <http://localhost:8501> after ~5 seconds. Leave the
cmd window open while you use the app; press **Ctrl+C** in it to stop.

### If the `.venv` doesn't exist yet (first time on a new machine)

You need Python (3.11+) and `uv` installed once:

```cmd
:: install uv as the current user
pip install --user uv

:: create the project's virtual environment with all dependencies pinned
"C:\Users\<you>\AppData\Roaming\Python\Python312\Scripts\uv.exe" sync --directory "C:\Users\<you>\OneDrive\mosaic"
```

Then run the launcher line above.

### Sharing with lab members on the same network

Once Streamlit is running on the host machine, other lab members can open it in
their browser at the host's local IP — Streamlit prints both URLs when it
starts:

```
Local URL:    http://localhost:8501
Network URL:  http://10.x.x.x:8501          ← share this on the LAN
```

You may need to allow port 8501 through Windows Firewall the first time.

---

## How the data is organized

```
data/
├── samples.tsv                 master sample sheet (manually curated)
├── raw/<assay>/<experiment>/   vendor outputs (untouched; gitignored)
└── processed/<assay>/<exp>/    analyzed exports MOSAIC reads from
```

Experiment folders follow a five-token lowercase convention:

```
<gene>_<perturbation>_<cell_line>_<first_name>_<last_name>
```

Examples: `st3gal5_kd_i3n_george_han`, `b4galnt1_kd_i3n_henry_barrow`,
`st3gal5_kd_i3a_emma_weir`.

Files inside each experiment folder follow a per-assay naming convention.
**See [`data/README.md`](data/README.md#input-file-requirements) for the full
spec.** TL;DR:

- Proteomics (WC + PM): `st3gal5_kd_5_vs_scrm_d14n.xlsx`-style Spectronaut DE exports
- RNA-seq: same convention with `.txt` (DESeq2 TSV), OR a single
  `all_comparisons_d14n.txt` shared across experiments
- Glycan: any `.xlsx` peak table in the experiment folder

---

## Adding a new experiment

1. Pick a folder name that follows the five-token convention.
2. Create the matching folders under each assay you have data for:
   ```cmd
   mkdir "data\raw\proteomics_wc\<new-experiment>"
   mkdir "data\processed\proteomics_wc\<new-experiment>"
   :: …and repeat for proteomics_pm, rnaseq, glycan as needed
   ```
3. Open `src/mosaic/config.py` and add a new entry to `EXPERIMENTS` following
   the existing pattern (gene, perturbation, cell_line, first_name, last_name).
4. Add a row to the experiments table in `data/README.md`.
5. Drop your processed files into the right folders. MOSAIC discovers new
   files on the next page reload — no code change required beyond step 3.

---

## Where to look when things break

| Symptom                                              | Where to look                                                              |
| ---------------------------------------------------- | -------------------------------------------------------------------------- |
| A page shows "No processed files found"              | The file isn't matching the filename convention; check `data/README.md`    |
| A page shows "No DE files matched the expected …"   | Filename regex mismatch in `src/mosaic/io/<assay>.py::_FNAME_RE`           |
| Gene names missing in a table                        | Look in `src/mosaic/integrate/proteomics.py::_coalesce`                    |
| Integration page misses a comparison                 | The same comparison key (`st3gal5_kd5_vs_scrm_d14`) must exist in both WC and PM folders |
| RNA-seq lookup returns nothing                       | The `column_prefix` plumbing in `_load_de` / `gene_search._read_de`        |
| Plot exports look chopped / wrong colors             | `src/mosaic/viz/theme.py` (margins, font color, axis lines, scale=12.5)    |
| Streamlit theme isn't white                          | `.streamlit/config.toml` got deleted or moved                              |

---

## Architectural shape (if you need to extend it)

- **`src/mosaic/io/<assay>.py`** is the *only* place that knows the vendor file
  format. If a new vendor changes their export columns, only this file needs
  updating.
- **`src/mosaic/views/de_view.py`** is a generic DE renderer parametrised by a
  loader module — `proteomics`, `rnaseq`, and anything new that exposes the
  same `discover_de_files` / `read_de_table` / `read_intensities` /
  `parse_sample_id` interface can reuse it for free.
- **`src/mosaic/viz/theme.py::show(fig, filename=...)`** is the canonical way
  to render any Plotly figure. It applies the transparent-background + 1200 DPI
  + black-text defaults so PNGs from the camera-icon export are publication-
  ready as-is.

---

## Known limitations and possible follow-ups

These are the things the original author would have done given more time. None
are blocking.

1. **RNA-seq isn't on the Integration page yet.** A transcript-vs-protein
   concordance scatter (RNA-seq log2FC × WC log2FC) would catch post-
   transcriptional regulation. ~half a day of work.
2. **`data/samples.tsv` is the dummy 4-row example.** Populating it with the
   actual ~50–60 samples per assay would make the Home page metrics and the
   "samples with ≥2 assays" view meaningful.
3. **Only one regression test (`tests/test_config.py`).** Add loader smoke
   tests as new vendor formats land.
4. **Glycan integration assumes ST3GAL5/B4GALNT1 sample naming.** If a glycan
   experiment lands with different cell-type strings, update
   `mosaic.integrate.glycan.cell_types_for_level` and `find_control`.
5. **No data versioning.** Files in `data/` are gitignored; reproducibility
   depends on the OneDrive history and on keeping the analyst's source files.
   Consider a `data/CHANGELOG.md` for material updates.

---

## Who to ask

If you find a real bug or you want to make a non-trivial change and the
original author is reachable, the code is small enough that a quick walkthrough
will save you hours. Otherwise, this doc + `README.md` + `data/README.md`
+ the code itself should be enough to get unstuck.
