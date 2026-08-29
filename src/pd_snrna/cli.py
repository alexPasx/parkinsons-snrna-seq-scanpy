from __future__ import annotations

import argparse

from .config import PipelineConfig
from .pipeline import run_pipeline


def build_parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(
        description="Run the Parkinson substantia nigra Scanpy workflow."
    )
    parser.add_argument("--input", required=True, help="H5AD, 10x H5 or 10x MTX directory")
    parser.add_argument("--output", required=True, help="Output directory")
    parser.add_argument("--min-genes", type=int, default=200)
    parser.add_argument("--max-genes", type=int, default=7_000)
    parser.add_argument("--min-counts", type=int, default=500)
    parser.add_argument("--max-counts", type=int)
    parser.add_argument("--max-pct-mt", type=float, default=5.0)
    parser.add_argument("--n-top-genes", type=int, default=3_000)
    parser.add_argument("--n-pcs", type=int, default=30)
    parser.add_argument("--n-neighbors", type=int, default=15)
    parser.add_argument("--resolution", type=float, default=0.6)
    parser.add_argument("--max-cells", type=int)
    parser.add_argument("--seed", type=int, default=42)
    return parser


def main() -> None:
    args = build_parser().parse_args()
    cfg = PipelineConfig(
        min_genes=args.min_genes,
        max_genes=args.max_genes,
        min_counts=args.min_counts,
        max_counts=args.max_counts,
        max_pct_mt=args.max_pct_mt,
        n_top_genes=args.n_top_genes,
        n_pcs=args.n_pcs,
        n_neighbors=args.n_neighbors,
        leiden_resolution=args.resolution,
        max_cells=args.max_cells,
        random_state=args.seed,
    )
    adata = run_pipeline(args.input, args.output, cfg)
    print(
        f"Completed: {adata.n_obs:,} nuclei, {adata.n_vars:,} HVGs, "
        f"{adata.obs['leiden'].nunique()} clusters"
    )


if __name__ == "__main__":
    main()

