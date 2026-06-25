"""Re-run all loaders and rebuild data/interim/*.parquet.

Usage:
    uv run python scripts/ingest.py [--assay proteomics_wc]
"""

from __future__ import annotations

import argparse

from mosaic.config import ASSAYS


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--assay", choices=list(ASSAYS), help="Limit to a single assay")
    args = ap.parse_args()

    keys = [args.assay] if args.assay else list(ASSAYS)
    for key in keys:
        print(f"[ingest] {ASSAYS[key].label} ({key}) — TODO: wire up mosaic.io.{key}")


if __name__ == "__main__":
    main()
