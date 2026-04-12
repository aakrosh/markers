#!/usr/bin/env python3
"""
Convert markers.parquet into per-tissue JSON files for the static web app.

Output structure:
  docs/data/tissues.json          -- sorted list of {name, slug, n_cell_types}
  docs/data/markers_<slug>.json   -- {cell_type: [{g, s, r}, ...], ...}

Usage:
    uv run python build_app_data.py [--markers markers.parquet] [--output-dir docs/data]
"""

import argparse
import json
import logging
import re
from pathlib import Path

import pandas as pd

logging.basicConfig(
    level=logging.INFO,
    format="%(asctime)s %(levelname)s %(message)s",
    datefmt="%H:%M:%S",
)
logger = logging.getLogger(__name__)


def slugify(name: str) -> str:
    """Convert tissue name to a safe filename slug."""
    name = name.lower()
    name = re.sub(r"[^a-z0-9]+", "_", name)
    return name.strip("_")


def main() -> None:
    parser = argparse.ArgumentParser(
        description="Build static JSON data files for the marker web app.",
        formatter_class=argparse.ArgumentDefaultsHelpFormatter,
    )
    parser.add_argument("--markers", default="markers.parquet", help="Input markers parquet")
    parser.add_argument("--output-dir", default="docs/data", help="Output directory")
    args = parser.parse_args()

    output_dir = Path(args.output_dir)
    output_dir.mkdir(parents=True, exist_ok=True)

    logger.info(f"Loading {args.markers} ...")
    df = pd.read_parquet(args.markers)
    logger.info(f"  {len(df):,} rows, {df['tissue'].nunique()} tissues")

    tissues_meta = []

    for tissue, group in df.groupby("tissue"):
        slug = slugify(tissue)
        n_cell_types = group["cell_type"].nunique()

        # Build {cell_type: {cl, markers: [{g, s, r}]}}
        # Embedding the CL ontology ID avoids a label-based lookup in the app.
        tissue_data: dict[str, dict] = {}
        for cell_type, ct_group in group.groupby("cell_type"):
            ct_group = ct_group.sort_values("rank")
            cl_id = ct_group["cell_type_ontology_term_id"].iloc[0]
            tissue_data[cell_type] = {
                "cl": cl_id,
                "markers": [
                    {
                        "g": row["gene_symbol"],
                        "s": round(float(row["marker_score"]), 4),
                        "r": int(row["rank"]),
                    }
                    for _, row in ct_group.iterrows()
                ],
            }

        out_path = output_dir / f"markers_{slug}.json"
        with open(out_path, "w") as f:
            json.dump(tissue_data, f, separators=(",", ":"))

        tissues_meta.append(
            {
                "name": tissue,
                "slug": slug,
                "n_cell_types": n_cell_types,
            }
        )

    # Sort alphabetically for the dropdown
    tissues_meta.sort(key=lambda t: t["name"].lower())

    tissues_path = output_dir / "tissues.json"
    with open(tissues_path, "w") as f:
        json.dump(tissues_meta, f, separators=(",", ":"))

    logger.info(f"Wrote {len(tissues_meta)} tissue files to {output_dir}/")
    logger.info(f"Wrote tissue list -> {tissues_path}")

    # Report file sizes
    sizes = [
        (output_dir / f"markers_{slugify(t['name'])}.json").stat().st_size
        for t in tissues_meta
    ]
    logger.info(
        f"Per-tissue file sizes: min={min(sizes)/1024:.1f}KB "
        f"max={max(sizes)/1024:.1f}KB "
        f"total={sum(sizes)/1024/1024:.1f}MB"
    )


if __name__ == "__main__":
    main()
