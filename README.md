# Parkinson's Disease Single-Nucleus RNA-seq Analysis

An end-to-end Scanpy workflow for quality control, clustering, marker-gene analysis, and reviewed cell-population annotation in human substantia nigra single-nucleus RNA-seq data.

## Research question

Can major brain cell populations be identified in human substantia nigra single-nucleus RNA-seq data using a standard, reproducible Scanpy workflow?

This project identifies cell populations within one selected sample. It does not claim a new Parkinson's disease biomarker and does not perform Parkinson-versus-control differential expression.

## Dataset

- GEO series: [GSE184950](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE184950)
- Sample analysed: `GSM5602316_A15`
- Tissue: postmortem human substantia nigra
- Assay: 10x Genomics single-nucleus RNA sequencing
- Input nuclei: 11,760
- Input genes: 33,538

Patient-derived expression matrices are not distributed in this repository. See [DATASET.md](DATASET.md) for acquisition instructions.

## Workflow

```text
10x count matrix
  -> quality-control metrics
  -> nucleus and gene filtering
  -> total-count normalization
  -> log1p transformation
  -> highly variable gene selection
  -> scaling
  -> PCA
  -> nearest-neighbour graph
  -> UMAP
  -> Leiden clustering
  -> marker ranking
  -> candidate marker scoring
  -> reviewed cluster annotation
```

## Installation

Python 3.12 or 3.13 is required.

### Windows PowerShell

```powershell
python -m venv .venv
.venv\Scripts\Activate.ps1
python -m pip install --upgrade pip
pip install -e ".[dev]"
```

### Linux and macOS

```bash
python -m venv .venv
source .venv/bin/activate
python -m pip install --upgrade pip
pip install -e ".[dev]"
```

## Supported input formats

- `.h5ad`
- 10x `.h5` or `.hdf5`
- An extracted 10x Matrix Market directory containing `matrix.mtx(.gz)`, `features.tsv(.gz)`, and `barcodes.tsv(.gz)`

## Reproduce the A15 analysis

```powershell
pd-snrna-run `
  --input ".\data\raw\GSM5602316_A15\filtered_feature_bc_matrix" `
  --output ".\results\A15_final" `
  --min-genes 300 `
  --max-genes 6000 `
  --min-counts 500 `
  --max-counts 30000 `
  --max-pct-mt 30 `
  --n-top-genes 2000 `
  --n-pcs 30 `
  --n-neighbors 15 `
  --resolution 0.5 `
  --seed 42
```

The exact parameters are stored in [`configs/A15_final.json`](configs/A15_final.json).

Apply the reviewed cluster annotations:

```powershell
python ".\scripts\apply_curated_annotation.py" `
  --input ".\results\A15_final\processed_snrna.h5ad" `
  --mapping ".\configs\A15_cluster_annotations.json" `
  --output ".\results\A15_final"
```

Cluster numbers are specific to this run. They must not be transferred to a different sample or clustering result without renewed marker validation.

## Quality-control results

| Stage | Nuclei | Genes | Median genes/nucleus | Median counts/nucleus | Median mitochondrial % |
|---|---:|---:|---:|---:|---:|
| Before filtering | 11,760 | 33,538 | 971 | 1,853 | 10.33 |
| After filtering | 10,338 | 23,092 | 1,076 | 2,086.5 | 8.77 |

The workflow retained 87.91% of nuclei and produced 2,000 highly variable genes and 11 Leiden clusters.

![QC before filtering](docs/figures/qc_before_filtering.png)

![QC after filtering](docs/figures/qc_after_filtering.png)

## Clustering and reviewed annotation

![Leiden clusters](docs/figures/umap_leiden.png)

![Reviewed cell populations](docs/figures/umap_cell_types.png)

| Cluster | Annotation | Nuclei | Percentage |
|---:|---|---:|---:|
| 0 | Oligodendrocyte | 1,460 | 14.12% |
| 1 | Oligodendrocyte | 1,991 | 19.26% |
| 2 | Neuron | 873 | 8.44% |
| 3 | Mitochondria-rich oligodendrocyte | 2,601 | 25.16% |
| 4 | OPC | 589 | 5.70% |
| 5 | Microglia-like | 859 | 8.31% |
| 6 | Astrocyte | 1,012 | 9.79% |
| 7 | Endothelial | 672 | 6.50% |
| 8 | Pericyte | 213 | 2.06% |
| 9 | Immune/lymphocyte-like | 47 | 0.45% |
| 10 | VLMC/fibroblast-like | 21 | 0.20% |

The mitochondria-rich oligodendrocyte cluster is retained for transparency. It is a QC-associated state and should not be interpreted as an independent biological cell type or included uncritically in population-frequency comparisons.

The `Microglia-like` label is deliberately cautious because the cluster contains supportive immune markers but is not treated as an unequivocally pure microglial population.

No distinct dopaminergic-neuron population was identified confidently from `TH`, `SLC6A3`, `SLC18A2`, and `NR4A2`.

## Marker evidence

![Canonical marker dot plot](docs/figures/marker_dotplot.png)

Candidate annotations produced by marker-score argmax are exploratory only. Final labels were assigned after reviewing multiple positive markers, conflicting expression patterns, and cluster-level QC.

The reviewed mapping is stored in [`configs/A15_cluster_annotations.json`](configs/A15_cluster_annotations.json).

## Repository structure

```text
configs/       Reproducible run parameters and reviewed annotations
data/          Local raw and processed data; excluded from Git
docs/figures/  Selected final figures
docs/tables/   Selected final result tables
notebooks/     Exploratory workflow
results/       Generated pipeline outputs; excluded from Git
scripts/       Curated annotation utilities
src/pd_snrna/  Installable analysis package
tests/         Automated tests
```

## Testing

```powershell
python -m pytest
```

## Scientific limitations

- Only one sample is analysed in this version.
- Donor integration and batch correction are not performed.
- Cell-type proportions must not be generalized to Parkinson's disease.
- Reviewed annotations are specific to the final A15 clustering.
- A distinct dopaminergic-neuron cluster was not detected confidently.
- Donor-aware statistical models are required for valid case-control analysis.
