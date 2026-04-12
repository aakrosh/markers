#!/usr/bin/env python3
"""
Build a CL ontology ancestor map for all cell types in markers.parquet.

For each cell type ontology ID present in the data, records its label and
all ancestor term IDs with their graph distances. Used by the web app to
reconstruct parent-child relationships among matched cell types.

Output:
  docs/data/cl_ontology.json  -- {CL_ID: {label, ancestors: {CL_ID: distance}}}

Usage:
    uv run python build_ontology.py [--markers markers.parquet] [--output docs/data/cl_ontology.json]
"""

import argparse
import json
import logging
from pathlib import Path

import pandas as pd
from cellxgene_ontology_guide.ontology_parser import OntologyParser

logging.basicConfig(
    level=logging.INFO,
    format="%(asctime)s %(levelname)s %(message)s",
    datefmt="%H:%M:%S",
)
logger = logging.getLogger(__name__)


def main() -> None:
    parser = argparse.ArgumentParser(
        description="Build CL ontology ancestor map for the marker web app.",
        formatter_class=argparse.ArgumentDefaultsHelpFormatter,
    )
    parser.add_argument("--markers", default="markers.parquet")
    parser.add_argument("--output", default="docs/data/cl_ontology.json")
    args = parser.parse_args()

    logger.info("Loading markers ...")
    df = pd.read_parquet(args.markers)
    cell_types = (
        df[["cell_type", "cell_type_ontology_term_id"]]
        .drop_duplicates()
        .set_index("cell_type_ontology_term_id")["cell_type"]
        .to_dict()
    )
    logger.info(f"  {len(cell_types)} unique cell types")

    logger.info("Building ancestor map ...")
    op = OntologyParser()
    ontology: dict = {}
    errors = 0

    for cl_id, label in cell_types.items():
        try:
            ancestors = op.get_term_ancestors(cl_id, include_self=False)
            # ancestors is {term_id: distance}
            ontology[cl_id] = {
                "label": label,
                "ancestors": ancestors,
            }
        except Exception as e:
            logger.warning(f"  Could not get ancestors for {cl_id} ({label}): {e}")
            ontology[cl_id] = {"label": label, "ancestors": {}}
            errors += 1

    logger.info(f"  Done ({errors} errors)")

    output = Path(args.output)
    output.parent.mkdir(parents=True, exist_ok=True)
    with open(output, "w") as f:
        json.dump(ontology, f, separators=(",", ":"))

    size_kb = output.stat().st_size / 1024
    logger.info(f"Saved -> {output} ({size_kb:.1f} KB)")


if __name__ == "__main__":
    main()
