# Dataset acquisition: GSE184950

## Why this dataset

GSE184950 contains 10x Genomics single-nucleus RNA-seq data from postmortem
human substantia nigra, including control and idiopathic Parkinson's disease
donors. It directly matches the tissue, disease and assay required by this
project.

Official record:

https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE184950

Direct processed archive:

https://ftp.ncbi.nlm.nih.gov/geo/series/GSE184nnn/GSE184950/suppl/GSE184950_RAW.tar

The archive is approximately 1.7 GB. Do not commit it to Git.

## Recommended first run

1. Download `GSE184950_RAW.tar` from the official GEO page.
2. Extract it into a temporary folder outside the Git repository.
3. Inspect the extracted filenames. GEO series archives commonly contain one
   nested archive or one 10x file set per sample.
4. Extract **one sample only** into `data/raw/<sample_id>/`.
5. Confirm that the sample directory contains:
   `matrix.mtx.gz`, `features.tsv.gz` and `barcodes.tsv.gz`.
6. Run the pipeline on that directory.

Example:

```powershell
pd-snrna-run --input data/raw/A10 --output results/A10_initial --max-cells 10000
```

## Required validation before the final run

Open these files from the initial result:

- `figures/qc_before_filtering.png`
- `figures/qc_after_filtering.png`
- `tables/qc_summary.csv`

Then choose filtering thresholds from the observed distributions. The defaults
are not evidence-based thresholds for every nucleus or donor.

## Important scope decision

The first project version analyzes cell populations within selected expression
data. Combining donors introduces batch and donor effects and requires an
integration strategy. A simple concatenation of all samples followed by
clustering is not an acceptable final analysis unless donor structure has been
assessed.

