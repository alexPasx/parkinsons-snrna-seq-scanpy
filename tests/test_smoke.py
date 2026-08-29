from __future__ import annotations

import anndata as ad
import numpy as np
import pandas as pd
import pytest

from pd_snrna.config import PipelineConfig
from pd_snrna.pipeline import run_pipeline


@pytest.mark.filterwarnings("ignore")
def test_end_to_end_synthetic_h5ad(tmp_path):
    rng = np.random.default_rng(42)
    marker_groups = {
        "Neuron": ["RBFOX3", "SNAP25", "SYT1"],
        "Astrocyte": ["GFAP", "AQP4", "SLC1A3", "ALDH1L1"],
        "Microglia": ["P2RY12", "CX3CR1", "C1QA", "C1QB"],
        "Oligodendrocyte": ["MBP", "MOG", "PLP1", "OLIG1"],
    }
    genes = [gene for group in marker_groups.values() for gene in group]
    genes += ["MT-ND1", "MT-CO1"] + [f"GENE_{i}" for i in range(182)]
    cell_types = list(marker_groups)
    labels = np.repeat(cell_types, 60)
    counts = rng.poisson(1.0, size=(len(labels), len(genes))).astype(np.float32)
    gene_index = {gene: i for i, gene in enumerate(genes)}
    for row, label in enumerate(labels):
        for gene in marker_groups[label]:
            counts[row, gene_index[gene]] += rng.poisson(12.0)

    adata = ad.AnnData(
        X=counts,
        obs=pd.DataFrame(index=[f"nucleus_{i}" for i in range(len(labels))]),
        var=pd.DataFrame(index=genes),
    )
    input_file = tmp_path / "synthetic.h5ad"
    output_dir = tmp_path / "results"
    adata.write_h5ad(input_file)

    cfg = PipelineConfig(
        min_genes=10,
        max_genes=None,
        min_counts=10,
        max_pct_mt=50,
        min_cells_per_gene=1,
        n_top_genes=100,
        n_pcs=15,
        n_neighbors=10,
        leiden_resolution=0.5,
    )
    result = run_pipeline(input_file, output_dir, cfg)

    assert result.n_obs > 0
    assert "leiden" in result.obs
    assert "candidate_cell_type" in result.obs
    assert (output_dir / "processed_snrna.h5ad").exists()
    assert (output_dir / "figures" / "umap_leiden.png").exists()
    assert (output_dir / "tables" / "top_markers_by_cluster.csv").exists()

