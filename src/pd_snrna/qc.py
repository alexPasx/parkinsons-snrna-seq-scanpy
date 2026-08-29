from __future__ import annotations

import anndata as ad
import pandas as pd
import scanpy as sc

from .config import PipelineConfig


def calculate_qc_metrics(adata: ad.AnnData) -> None:
    names = adata.var_names.astype(str)
    upper_names = names.str.upper()
    adata.var["mt"] = upper_names.str.startswith("MT-")
    adata.var["ribo"] = upper_names.str.startswith(("RPS", "RPL"))
    sc.pp.calculate_qc_metrics(
        adata,
        qc_vars=["mt", "ribo"],
        percent_top=None,
        log1p=True,
        inplace=True,
    )


def filter_low_quality(adata: ad.AnnData, cfg: PipelineConfig) -> ad.AnnData:
    mask = (
        (adata.obs["n_genes_by_counts"] >= cfg.min_genes)
        & (adata.obs["total_counts"] >= cfg.min_counts)
        & (adata.obs["pct_counts_mt"] <= cfg.max_pct_mt)
    )
    if cfg.max_genes is not None:
        mask &= adata.obs["n_genes_by_counts"] <= cfg.max_genes
    if cfg.max_counts is not None:
        mask &= adata.obs["total_counts"] <= cfg.max_counts

    filtered = adata[mask].copy()
    sc.pp.filter_genes(filtered, min_cells=cfg.min_cells_per_gene)
    if filtered.n_obs == 0 or filtered.n_vars == 0:
        raise ValueError(
            "Filtering removed all nuclei or genes. Inspect QC distributions and "
            "relax the thresholds."
        )
    return filtered


def qc_summary(before: ad.AnnData, after: ad.AnnData) -> pd.DataFrame:
    rows: list[dict[str, int | float | str]] = []
    for stage, obj in (("before_filtering", before), ("after_filtering", after)):
        rows.append(
            {
                "stage": stage,
                "n_nuclei": obj.n_obs,
                "n_genes": obj.n_vars,
                "median_genes_per_nucleus": float(
                    obj.obs["n_genes_by_counts"].median()
                ),
                "median_counts_per_nucleus": float(obj.obs["total_counts"].median()),
                "median_pct_mt": float(obj.obs["pct_counts_mt"].median()),
            }
        )
    return pd.DataFrame(rows)

