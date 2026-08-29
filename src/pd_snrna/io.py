from __future__ import annotations

from pathlib import Path

import anndata as ad
import scanpy as sc


def load_expression_data(path: str | Path) -> ad.AnnData:
    """Load H5AD, 10x HDF5 or an extracted 10x Matrix Market directory."""
    input_path = Path(path).expanduser().resolve()
    if not input_path.exists():
        raise FileNotFoundError(f"Input does not exist: {input_path}")

    if input_path.is_dir():
        adata = sc.read_10x_mtx(input_path, var_names="gene_symbols", cache=False)
    elif input_path.suffix.lower() == ".h5ad":
        adata = sc.read_h5ad(input_path)
    elif input_path.suffix.lower() in {".h5", ".hdf5"}:
        adata = sc.read_10x_h5(input_path)
    else:
        raise ValueError(
            "Supported inputs are .h5ad, 10x .h5/.hdf5, or a 10x MTX directory."
        )

    if adata.n_obs == 0 or adata.n_vars == 0:
        raise ValueError("The expression matrix is empty.")

    adata.var_names_make_unique()
    adata.obs_names_make_unique()
    return adata

