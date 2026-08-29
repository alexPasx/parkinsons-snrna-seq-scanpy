from __future__ import annotations

from pathlib import Path

import anndata as ad
import matplotlib.pyplot as plt
import scanpy as sc


def save_qc_plot(adata: ad.AnnData, output: Path, title: str) -> None:
    sc.pl.violin(
        adata,
        ["n_genes_by_counts", "total_counts", "pct_counts_mt"],
        jitter=0.25,
        multi_panel=True,
        show=False,
    )
    plt.suptitle(title)
    plt.savefig(output, dpi=180, bbox_inches="tight")
    plt.close("all")


def save_result_plots(
    adata: ad.AnnData,
    figure_dir: Path,
    marker_panel: dict[str, list[str]],
) -> None:
    sc.pl.pca_variance_ratio(adata, log=True, show=False)
    plt.savefig(figure_dir / "pca_variance_ratio.png", dpi=180, bbox_inches="tight")
    plt.close("all")

    sc.pl.umap(adata, color="leiden", legend_loc="on data", show=False)
    plt.savefig(figure_dir / "umap_leiden.png", dpi=180, bbox_inches="tight")
    plt.close("all")

    sc.pl.umap(adata, color="candidate_cell_type", show=False)
    plt.savefig(
        figure_dir / "umap_candidate_cell_type.png", dpi=180, bbox_inches="tight"
    )
    plt.close("all")

    sc.pl.rank_genes_groups(
        adata, key="rank_genes_groups", n_genes=10, sharey=False, show=False
    )
    plt.savefig(figure_dir / "top_markers.png", dpi=180, bbox_inches="tight")
    plt.close("all")

    sc.pl.dotplot(
        adata,
        marker_panel,
        groupby="leiden",
        use_raw=True,
        standard_scale="var",
        show=False,
    )
    plt.savefig(figure_dir / "marker_dotplot.png", dpi=180, bbox_inches="tight")
    plt.close("all")

