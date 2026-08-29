from __future__ import annotations

import anndata as ad
import pandas as pd
import scanpy as sc

from .config import PipelineConfig
from .markers import CELL_TYPE_MARKERS


def preprocess_and_cluster(adata: ad.AnnData, cfg: PipelineConfig) -> ad.AnnData:
    """Normalize counts, select HVGs and compute PCA, UMAP and Leiden clusters."""
    adata.layers["counts"] = adata.X.copy()
    sc.pp.normalize_total(adata, target_sum=cfg.target_sum)
    sc.pp.log1p(adata)
    adata.raw = adata

    sc.pp.highly_variable_genes(
        adata,
        n_top_genes=min(cfg.n_top_genes, adata.n_vars),
        flavor="seurat",
        subset=False,
    )
    adata = adata[:, adata.var["highly_variable"]].copy()
    sc.pp.scale(adata, max_value=10)

    available_pcs = max(2, min(cfg.n_pcs, adata.n_obs - 1, adata.n_vars - 1))
    sc.tl.pca(adata, n_comps=available_pcs, svd_solver="arpack")
    sc.pp.neighbors(
        adata,
        n_neighbors=min(cfg.n_neighbors, max(2, adata.n_obs - 1)),
        n_pcs=available_pcs,
        random_state=cfg.random_state,
    )
    sc.tl.umap(adata, random_state=cfg.random_state)
    sc.tl.leiden(
        adata,
        resolution=cfg.leiden_resolution,
        random_state=cfg.random_state,
        key_added="leiden",
        flavor="igraph",
        n_iterations=2,
        directed=False,
    )
    return adata


def rank_cluster_markers(adata: ad.AnnData) -> pd.DataFrame:
    sc.tl.rank_genes_groups(
        adata,
        groupby="leiden",
        method="wilcoxon",
        use_raw=True,
        pts=True,
        key_added="rank_genes_groups",
    )
    frames = []
    for cluster in adata.obs["leiden"].cat.categories:
        frame = sc.get.rank_genes_groups_df(
            adata, group=cluster, key="rank_genes_groups"
        ).head(25)
        frame.insert(0, "cluster", str(cluster))
        frames.append(frame)
    return pd.concat(frames, ignore_index=True)


def add_candidate_annotations(
    adata: ad.AnnData,
) -> tuple[pd.DataFrame, pd.DataFrame, dict[str, list[str]]]:
    """Score canonical markers and assign a review-required cluster candidate."""
    raw_names = set(map(str, adata.raw.var_names))
    usable = {
        cell_type: [gene for gene in genes if gene in raw_names]
        for cell_type, genes in CELL_TYPE_MARKERS.items()
    }
    usable = {cell_type: genes for cell_type, genes in usable.items() if genes}
    if not usable:
        raise ValueError(
            "No canonical marker genes were found. Check whether var_names contain "
            "gene symbols rather than Ensembl IDs."
        )

    score_columns: list[str] = []
    for cell_type, genes in usable.items():
        column = f"score_{cell_type.lower().replace(' ', '_')}"
        sc.tl.score_genes(
            adata,
            gene_list=genes,
            score_name=column,
            use_raw=True,
            random_state=0,
        )
        score_columns.append(column)

    cluster_scores = adata.obs.groupby("leiden", observed=True)[score_columns].mean()
    name_by_column = {
        f"score_{cell_type.lower().replace(' ', '_')}": cell_type
        for cell_type in usable
    }
    candidates = cluster_scores.idxmax(axis=1).map(name_by_column)
    mapping = candidates.to_dict()
    adata.obs["candidate_cell_type"] = (
        adata.obs["leiden"].astype(str).map(mapping).astype("category")
    )
    candidate_table = candidates.rename("candidate_cell_type").reset_index()
    return cluster_scores.reset_index(), candidate_table, usable

