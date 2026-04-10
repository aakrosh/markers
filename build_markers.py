#!/usr/bin/env python3
"""
Build a flat parquet file of top marker genes per (tissue, cell_type).

Methodology mirrors CellXGene Discover's Gene Expression feature:
  - Expression: normalized ln(CPM+1) from Census
  - Effect size: Cohen's d for each gene, pairwise (cell type A vs each other
    cell type in the same tissue)
  - Marker score per gene: 10th percentile of Cohen's d across all pairwise
    comparisons (conservative — gene must be a marker even in the hardest cases)
  - Output: top N genes ranked by marker score, per (tissue, cell_type)

Only healthy (PATO:0000461) primary data cells are used.

Usage:
    uv run python build_markers.py [options]

    uv run python build_markers.py --workers 8 --output markers.parquet
    uv run python build_markers.py --min-tissue-cells 5000  # stricter filter
"""

import argparse
import logging
import sys
from concurrent.futures import ProcessPoolExecutor, as_completed
from pathlib import Path

import cellxgene_census
import numpy as np
import pandas as pd

CENSUS_VERSION = "2025-11-08"
ORGANISM = "homo_sapiens"
BASE_FILTER = "is_primary_data == True and disease_ontology_term_id == 'PATO:0000461'"

logging.basicConfig(
    level=logging.INFO,
    format="%(asctime)s %(levelname)s %(message)s",
    datefmt="%H:%M:%S",
)
logger = logging.getLogger(__name__)


def _compute_stats(X_sparse):
    """Return (mean, var) per gene from a scipy sparse matrix."""
    mean = np.asarray(X_sparse.mean(axis=0)).ravel()
    mean_sq = np.asarray(X_sparse.power(2).mean(axis=0)).ravel()
    var = np.maximum(mean_sq - mean**2, 0.0)  # clamp floating-point negatives
    return mean, var


def process_tissue(
    tissue: str,
    census_version: str,
    min_cells: int,
    max_cells_per_celltype: int,
    top_n: int,
    tiledb_threads: int,
) -> pd.DataFrame:
    """
    Compute marker genes for every qualifying cell type in one tissue.
    Designed to run inside a subprocess (ProcessPoolExecutor worker).
    """
    import warnings
    import cellxgene_census
    import numpy as np
    import pandas as pd

    warnings.filterwarnings("ignore", message="Transforming to str index", category=UserWarning)

    rng = np.random.default_rng(seed=42)

    # Limit TileDB's internal thread pool to avoid exhausting system threads
    # when many workers run concurrently.
    soma_context = cellxgene_census.get_default_soma_context(
        tiledb_config={"sm.num_threads": tiledb_threads, "sm.io_concurrency_level": tiledb_threads}
    )

    try:
        # Escape single quotes in tissue name for the filter string
        tissue_escaped = tissue.replace("'", "\\'")
        tissue_filter = f"{BASE_FILTER} and tissue == '{tissue_escaped}'"

        with cellxgene_census.open_soma(census_version=census_version, context=soma_context) as census:
            # Pull obs for this tissue (soma_joinid, cell_type, ontology IDs)
            obs = cellxgene_census.get_obs(
                census,
                ORGANISM,
                value_filter=tissue_filter,
                column_names=[
                    "soma_joinid",
                    "tissue_ontology_term_id",
                    "cell_type",
                    "cell_type_ontology_term_id",
                ],
            )

            if obs.empty:
                return pd.DataFrame()

            tissue_ontology_term_id = obs["tissue_ontology_term_id"].iloc[0]

            # Sample soma_joinids per cell type
            sampled_joinids = []
            cell_type_meta = {}

            for (ct, ct_id), grp in obs.groupby(
                ["cell_type", "cell_type_ontology_term_id"], observed=True
            ):
                joinids = grp["soma_joinid"].values
                if len(joinids) < min_cells:
                    continue
                n = min(len(joinids), max_cells_per_celltype)
                if len(joinids) > max_cells_per_celltype:
                    joinids = rng.choice(joinids, max_cells_per_celltype, replace=False)
                sampled_joinids.extend(joinids.tolist())
                cell_type_meta[ct] = {"ontology_id": ct_id, "n": n}

            if len(cell_type_meta) < 2:
                return pd.DataFrame()

            # Load normalized expression for sampled cells only
            adata = cellxgene_census.get_anndata(
                census,
                organism=ORGANISM,
                X_name="normalized",
                obs_coords=sampled_joinids,
                obs_column_names=["cell_type"],
            )

    except Exception as e:
        logger.error(f"[{tissue}] Census query failed: {e}")
        return pd.DataFrame()

    genes = adata.var["feature_name"].values

    # Per-cell-type statistics
    stats = {}
    for ct, meta in cell_type_meta.items():
        mask = adata.obs["cell_type"] == ct
        X_ct = adata[mask].X
        n = int(mask.sum())
        if n < min_cells:
            continue
        mean, var = _compute_stats(X_ct)
        stats[ct] = {**meta, "mean": mean, "var": var, "n": n}

    valid_cts = list(stats.keys())
    if len(valid_cts) < 2:
        return pd.DataFrame()

    # Pairwise Cohen's d → marker scores → top N
    results = []
    for ct_A in valid_cts:
        sA = stats[ct_A]
        d_per_comparison = []

        for ct_B in valid_cts:
            if ct_A == ct_B:
                continue
            sB = stats[ct_B]
            nA, nB = sA["n"], sB["n"]

            pooled_std = np.sqrt(
                ((nA - 1) * sA["var"] + (nB - 1) * sB["var"]) / (nA + nB - 2)
            )
            # Avoid divide-by-zero for genes with zero variance in both groups
            pooled_std = np.where(pooled_std > 0, pooled_std, 1e-10)
            d = (sA["mean"] - sB["mean"]) / pooled_std
            d_per_comparison.append(d)

        # Conservative marker score: 10th percentile across all pairwise Cohen's d
        d_matrix = np.vstack(d_per_comparison)  # (n_comparisons, n_genes)
        marker_scores = np.percentile(d_matrix, 10, axis=0)

        top_idx = np.argsort(marker_scores)[::-1][:top_n]
        for rank, idx in enumerate(top_idx):
            results.append(
                {
                    "tissue": tissue,
                    "tissue_ontology_term_id": tissue_ontology_term_id,
                    "cell_type": ct_A,
                    "cell_type_ontology_term_id": sA["ontology_id"],
                    "gene_symbol": genes[idx],
                    "marker_score": float(marker_scores[idx]),
                    "rank": rank + 1,
                }
            )

    return pd.DataFrame(results)


def main():
    parser = argparse.ArgumentParser(
        description="Build marker gene flat file from CellXGene Census.",
        formatter_class=argparse.ArgumentDefaultsHelpFormatter,
    )
    parser.add_argument("--output", default="markers.parquet", help="Output parquet path")
    parser.add_argument(
        "--census-version", default=CENSUS_VERSION, help="Census release to use"
    )
    parser.add_argument(
        "--min-tissue-cells",
        type=int,
        default=1000,
        help="Skip tissues with fewer total healthy primary cells than this",
    )
    parser.add_argument(
        "--min-cells",
        type=int,
        default=25,
        help="Minimum cells required for a cell type to be included",
    )
    parser.add_argument(
        "--max-cells-per-celltype",
        type=int,
        default=5000,
        help="Cap on cells sampled per cell type (controls memory and runtime)",
    )
    parser.add_argument(
        "--top-n", type=int, default=25, help="Number of top marker genes to retain"
    )
    parser.add_argument(
        "--workers",
        type=int,
        default=4,
        help="Number of parallel worker processes",
    )
    parser.add_argument(
        "--tiledb-threads",
        type=int,
        default=2,
        help="TileDB internal threads per worker (reduce to avoid thread exhaustion on HPC)",
    )
    args = parser.parse_args()

    output = Path(args.output)

    # Resume from checkpoint if output already exists
    done_tissues: set[str] = set()
    chunks: list[pd.DataFrame] = []
    if output.exists():
        existing = pd.read_parquet(output)
        done_tissues = set(existing["tissue"].unique())
        chunks.append(existing)
        logger.info(f"Resuming: {len(done_tissues)} tissues already complete")

    # One-time obs query to enumerate tissues and their cell counts
    logger.info("Querying Census for tissue cell counts ...")
    with cellxgene_census.open_soma(census_version=args.census_version) as census:
        obs_summary = cellxgene_census.get_obs(
            census,
            ORGANISM,
            value_filter=BASE_FILTER,
            column_names=["tissue"],
        )

    tissue_counts = obs_summary["tissue"].value_counts()
    eligible = tissue_counts[tissue_counts >= args.min_tissue_cells]
    # Sort ascending by cell count so workers tackle small tissues first,
    # avoiding all workers simultaneously loading the largest tissues (OOM risk).
    eligible = eligible.sort_values(ascending=True).index.tolist()
    pending = [t for t in eligible if t not in done_tissues]

    logger.info(
        f"{len(eligible)} tissues with >= {args.min_tissue_cells} cells; "
        f"{len(pending)} remaining to process"
    )

    if not pending:
        logger.info("Nothing to do.")
        sys.exit(0)

    completed = 0
    failed = 0

    with ProcessPoolExecutor(max_workers=args.workers) as executor:
        futures = {
            executor.submit(
                process_tissue,
                tissue,
                args.census_version,
                args.min_cells,
                args.max_cells_per_celltype,
                args.top_n,
                args.tiledb_threads,
            ): tissue
            for tissue in pending
        }

        for future in as_completed(futures):
            tissue = futures[future]
            try:
                result = future.result()
            except Exception as e:
                logger.error(f"[{tissue}] Worker raised: {e}")
                failed += 1
                continue

            if result.empty:
                logger.warning(f"[{tissue}] No results (too few qualifying cell types)")
                failed += 1
            else:
                n_ct = result["cell_type"].nunique()
                logger.info(f"[{tissue}] Done — {n_ct} cell types")
                chunks.append(result)
                completed += 1

            # Checkpoint after every completed tissue
            if chunks:
                pd.concat(chunks, ignore_index=True).to_parquet(output, index=False)

    logger.info(
        f"Finished. {completed} tissues written, {failed} skipped/failed. "
        f"Output: {output}"
    )


if __name__ == "__main__":
    main()
