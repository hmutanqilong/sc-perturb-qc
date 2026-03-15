# Perturb-seq Metadata QC

R-based QC visualization workflow for perturb-seq scRNA-seq metadata, with bundled `RPE1` and `HepG2` example datasets.

## Repository layout

```text
.
├── R/                  # reusable QC utilities
├── scripts/            # CLI entrypoint and runnable examples
├── tests/              # testthat coverage
├── docs/               # workflow and implementation notes
├── data/
│   ├── RPE1/           # bundled RPE1 metadata
│   └── HepG2/          # bundled HepG2 metadata
└── outputs/
    ├── rpe1_qc/        # generated RPE1 QC outputs
    └── hepg2_qc/       # generated HepG2 QC outputs
```

## Included QC outputs

The workflow generates four overview pages:

- `cell_qc_overview`
- `gem_group_qc_overview`
- `guide_qc_overview`
- `feature_gene_qc_overview`

Target-level outputs are intentionally disabled in the published version.

## R dependencies

Install the packages used by the workflow:

```r
install.packages(c("readr", "dplyr", "ggplot2", "patchwork", "testthat", "ggrepel", "scales"))
```

If `patchwork` is unavailable, the workflow falls back to base `grid` for overview-page assembly.

## Git LFS

This repository tracks bundled metadata TSV files with Git LFS. Before cloning or immediately after cloning, make sure `git-lfs` is installed and initialized:

```bash
git lfs install
```

## CLI usage

Default CLI run on bundled RPE1 data:

```bash
Rscript scripts/rpe1_meta_qc_report.R \
  --dataset-label RPE1
```

Minimal CLI run on bundled HepG2 data:

```bash
Rscript scripts/rpe1_meta_qc_report.R \
  --cell-meta data/HepG2/HepG2_Nadig_2025_essential_cell_meta.tsv \
  --gene-meta data/HepG2/HepG2_Nadig_2025_essential_gene_meta.tsv \
  --outdir outputs/hepg2_qc \
  --dataset-label HepG2 \
  --col-gem-group gem_group \
  --col-gene gene \
  --col-sgid sgID_AB \
  --col-total-counts total_counts \
  --col-mt-pct pct_mt_pre \
  --col-n-genes n_genes_by_counts \
  --gene-col-gene-name gene_name \
  --gene-col-in-matrix in_matrix \
  --gene-col-mean-counts mean_counts \
  --gene-col-pct-dropout pct_dropout_by_counts \
  --gene-col-fano fano
```

If a dataset lacks `fano`, omit `--gene-col-fano` and provide `--gene-col-mean` plus `--gene-col-std` instead.

## R usage

Minimal R example on bundled RPE1 data:

```r
source("R/rpe1_meta_qc_utils.R")

result <- run_meta_qc(
  cell_meta_path = "data/RPE1/RPE1_Reploge_2022_essential_cell_meta.tsv",
  gene_meta_path = "data/RPE1/RPE1_Reploge_2022_essential_gene_meta.tsv",
  outdir = "outputs/rpe1_qc",
  dataset_label = "RPE1"
)
```

Minimal R example on bundled HepG2 data:

```r
source("R/rpe1_meta_qc_utils.R")

result <- run_meta_qc(
  cell_meta_path = "data/HepG2/HepG2_Nadig_2025_essential_cell_meta.tsv",
  gene_meta_path = "data/HepG2/HepG2_Nadig_2025_essential_gene_meta.tsv",
  outdir = "outputs/hepg2_qc",
  dataset_label = "HepG2",
  cell_columns = list(
    gem_group = "gem_group",
    gene = "gene",
    sgid = "sgID_AB",
    total_counts = "total_counts",
    mt_pct = "pct_mt_pre",
    n_genes = "n_genes_by_counts"
  ),
  gene_columns = list(
    gene_name = "gene_name",
    in_matrix = "in_matrix",
    mean_counts = "mean_counts",
    pct_dropout = "pct_dropout_by_counts",
    fano = "fano"
  )
)
```

Runnable script examples are also included:

- [run_rpe1_qc.R](/mnt/c/Users/hmuta/Desktop/sce/scripts/examples/run_rpe1_qc.R)
- [run_hepg2_qc.R](/mnt/c/Users/hmuta/Desktop/sce/scripts/examples/run_hepg2_qc.R)

## Testing

Run the test suite from the repository root:

```bash
Rscript tests/testthat.R
```

## Notes

- Overview titles are controlled by `dataset_label`. If omitted, titles remain generic.
- The main workflow description is in [2026-03-14-rpe1-meta-qc-workflow.md](/mnt/c/Users/hmuta/Desktop/sce/docs/plans/2026-03-14-rpe1-meta-qc-workflow.md).
- The repository also includes generated example outputs under `outputs/` for immediate inspection.
