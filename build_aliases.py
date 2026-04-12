#!/usr/bin/env python3
"""
Build a gene alias map from the HGNC complete set.

For every gene symbol present in markers.parquet, maps all known aliases
and previous symbols to the canonical Census symbol. Saves the reverse
map as docs/data/aliases.json for use by the web app.

Usage:
    uv run python build_aliases.py [--markers markers.parquet] [--output docs/data/aliases.json]
"""

import argparse
import json
import logging
import urllib.request
from pathlib import Path

import pandas as pd

HGNC_URL = (
    "https://www.genenames.org/cgi-bin/download/custom"
    "?col=gd_app_sym&col=gd_aliases&col=gd_prev_sym"
    "&status=Approved&hgnc_dbtag=on&order_by=gd_app_sym_sort&format=text&submit=submit"
)

logging.basicConfig(
    level=logging.INFO,
    format="%(asctime)s %(levelname)s %(message)s",
    datefmt="%H:%M:%S",
)
logger = logging.getLogger(__name__)


def download_hgnc(dest: Path) -> None:
    logger.info(f"Downloading HGNC complete set -> {dest}")
    urllib.request.urlretrieve(HGNC_URL, dest)
    logger.info(f"Downloaded ({dest.stat().st_size / 1_000_000:.1f} MB)")


def build_alias_map(hgnc_path: Path, census_symbols: set[str]) -> dict[str, str]:
    """
    Return {alias_lower: canonical_symbol} for all census symbols.
    Covers approved symbol, alias_symbol, and prev_symbol columns.
    """
    hgnc = pd.read_csv(hgnc_path, sep="\t", low_memory=False, na_values=["", "N/A"])

    # Index by approved symbol for fast lookup
    hgnc = hgnc.set_index("Approved symbol")

    alias_map: dict[str, str] = {}
    missing = 0

    for symbol in census_symbols:
        # Always map the canonical symbol to itself
        alias_map[symbol.lower()] = symbol

        if symbol not in hgnc.index:
            missing += 1
            continue

        row = hgnc.loc[symbol]

        for col in ("Alias symbols", "Previous symbols"):
            val = row.get(col)
            if pd.isna(val):
                continue
            for alias in str(val).split(","):
                alias = alias.strip()
                if alias:
                    alias_map[alias.lower()] = symbol

    logger.info(
        f"Built alias map: {len(alias_map):,} entries for {len(census_symbols):,} genes "
        f"({missing} not found in HGNC)"
    )
    return alias_map


def main() -> None:
    parser = argparse.ArgumentParser(
        description="Build gene alias JSON from HGNC for the marker web app.",
        formatter_class=argparse.ArgumentDefaultsHelpFormatter,
    )
    parser.add_argument("--markers", default="markers.parquet", help="Input markers parquet")
    parser.add_argument(
        "--hgnc-cache",
        default="hgnc_complete_set.txt",
        help="Local cache path for the HGNC TSV (downloaded if absent)",
    )
    parser.add_argument(
        "--output",
        default="docs/data/aliases.json",
        help="Output alias map JSON path",
    )
    args = parser.parse_args()

    hgnc_path = Path(args.hgnc_cache)
    if not hgnc_path.exists():
        download_hgnc(hgnc_path)
    else:
        logger.info(f"Using cached HGNC file: {hgnc_path}")

    markers = pd.read_parquet(args.markers)
    census_symbols = set(markers["gene_symbol"].unique())
    logger.info(f"Loaded {len(census_symbols):,} unique gene symbols from {args.markers}")

    alias_map = build_alias_map(hgnc_path, census_symbols)

    output = Path(args.output)
    output.parent.mkdir(parents=True, exist_ok=True)
    with open(output, "w") as f:
        json.dump(alias_map, f, separators=(",", ":"))

    logger.info(f"Saved alias map -> {output} ({output.stat().st_size / 1000:.1f} KB)")


if __name__ == "__main__":
    main()
