from __future__ import annotations

import json
from pathlib import Path

import anndata as ad
import numpy as np
import scanpy as sc

from .analysis import (
    add_candidate_annotations,
    preprocess_and_cluster,
    rank_cluster_markers,
)
from .config import PipelineConfig
from .io import load_expression_data
from .plots import save_qc_plot, save_result_plots
from .qc import calculate_qc_metrics, filter_low_quality, qc_summary


def run_pipeline(
    input_path: str | Path,
    output_dir: str | Path,
    cfg: PipelineConfig | None = None,
) -> ad.AnnData:
    cfg = cfg or PipelineConfig()
    output = Path(output_dir).expanduser().resolve()
    figure_dir = output / "figures"
    table_dir = output / "tables"
    figure_dir.mkdir(parents=True, exist_ok=True)
    table_dir.mkdir(parents=True, exist_ok=True)

    sc.settings.verbosity = 2
    sc.set_figure_params(facecolor="white", dpi=100)
    np.random.seed(cfg.random_state)

    adata = load_expression_data(input_path)
    if cfg.max_cells is not None and adata.n_obs > cfg.max_cells:
        sc.pp.subsample(
            adata,
            n_obs=cfg.max_cells,
            random_state=cfg.random_state,
            copy=False,
        )

    calculate_qc_metrics(adata)
    save_qc_plot(adata, figure_dir / "qc_before_filtering.png", "Before filtering")

    filtered = filter_low_quality(adata, cfg)
    calculate_qc_metrics(filtered)
    save_qc_plot(
        filtered, figure_dir / "qc_after_filtering.png", "After filtering"
    )
    qc_summary(adata, filtered).to_csv(table_dir / "qc_summary.csv", index=False)

    analyzed = preprocess_and_cluster(filtered, cfg)
    markers = rank_cluster_markers(analyzed)
    markers.to_csv(table_dir / "top_markers_by_cluster.csv", index=False)

    scores, candidates, usable_markers = add_candidate_annotations(analyzed)
    scores.to_csv(table_dir / "cluster_annotation_scores.csv", index=False)
    candidates.to_csv(
        table_dir / "cluster_cell_type_candidates.csv", index=False
    )
    save_result_plots(analyzed, figure_dir, usable_markers)

    analyzed.uns["pipeline_config"] = cfg.to_dict()
    analyzed.uns["dataset_note"] = "Designed for GEO GSE184950 substantia nigra snRNA-seq"
    analyzed.write_h5ad(output / "processed_snrna.h5ad", compression="gzip")
    (output / "run_config.json").write_text(
        json.dumps(cfg.to_dict(), indent=2), encoding="utf-8"
    )
    return analyzed


