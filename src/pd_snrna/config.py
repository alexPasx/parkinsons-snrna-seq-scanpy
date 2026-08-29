from __future__ import annotations

from dataclasses import asdict, dataclass


@dataclass(slots=True)
class PipelineConfig:
    """Parameters for one reproducible Scanpy run."""

    min_genes: int = 200
    max_genes: int | None = 7_000
    min_counts: int = 500
    max_counts: int | None = None
    max_pct_mt: float = 5.0
    min_cells_per_gene: int = 3
    target_sum: float = 10_000.0
    n_top_genes: int = 3_000
    n_pcs: int = 30
    n_neighbors: int = 15
    leiden_resolution: float = 0.6
    random_state: int = 42
    max_cells: int | None = None

    def to_dict(self) -> dict[str, int | float | None]:
        return asdict(self)

