from __future__ import annotations

import argparse
import json
from pathlib import Path

import scanpy as sc
import matplotlib.pyplot as plt


def build_parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(
        description="Apply a reviewed cluster-to-cell-type annotation mapping."
    )
    parser.add_argument("--input", required=True, help="Processed H5AD file")
    parser.add_argument("--mapping", required=True, help="JSON cluster mapping")
    parser.add_argument("--output", required=True, help="Output directory")
    return parser


def main() -> None:
    args = build_parser().parse_args()

    input_path = Path(args.input)
    mapping_path = Path(args.mapping)
    output_dir = Path(args.output)
    figure_dir = output_dir / "figures"
    table_dir = output_dir / "tables"

    figure_dir.mkdir(parents=True, exist_ok=True)
    table_dir.mkdir(parents=True, exist_ok=True)

    adata = sc.read_h5ad(input_path)
    labels = json.loads(mapping_path.read_text(encoding="utf-8-sig"))

    observed_clusters = set(adata.obs["leiden"].astype(str))
    missing_clusters = sorted(observed_clusters - set(labels))

    if missing_clusters:
        raise ValueError(
            f"Annotation mapping is missing clusters: {missing_clusters}"
        )

    adata.obs["cell_type_manual"] = (
        adata.obs["leiden"]
        .astype(str)
        .map(labels)
        .astype("category")
    )

    summary = (
        adata.obs.groupby(
            ["leiden", "cell_type_manual"],
            observed=True,
        )
        .size()
        .reset_index(name="n_nuclei")
    )
    summary["percentage"] = 100 * summary["n_nuclei"] / adata.n_obs

    summary.to_csv(
        table_dir / "manual_cluster_annotation.csv",
        index=False,
    )

    sc.set_figure_params(facecolor="white", dpi=100)
    sc.pl.umap(
        adata,
        color="cell_type_manual",
        title="Substantia nigra cell populations",
        frameon=False,
        legend_loc="right margin",
        show=False,
    )
    plt.savefig(
        figure_dir / "umap_manual_cell_type.png",
        dpi=300,
        bbox_inches="tight",
    )
    plt.close("all")

    adata.write_h5ad(
        output_dir / "processed_manual_annotation.h5ad",
        compression="gzip",
    )

    print(summary.to_string(index=False))


if __name__ == "__main__":
    main()
