# RPE1 Perturb-seq Meta QC Workflow

## Goal
Use the RPE1 perturb-seq metadata tables to produce reusable R-based QC visualizations at four levels:

1. Cell-level QC
2. Per gem group QC
3. sgRNA guide-level QC
4. Feature gene-level QC

The workflow is implemented by [scripts/rpe1_meta_qc_report.R](/mnt/c/Users/hmuta/Desktop/sce/scripts/rpe1_meta_qc_report.R) and helper functions in [R/rpe1_meta_qc_utils.R](/mnt/c/Users/hmuta/Desktop/sce/R/rpe1_meta_qc_utils.R).

The reusable public API is now split into:
- `read_meta_qc_inputs()`
- `prepare_meta_qc_data()`
- `run_meta_qc()`

`run_rpe1_meta_qc()` is retained as a backward-compatible wrapper around `run_meta_qc()`. The CLI script is a thin wrapper around `run_meta_qc()`.

## Inputs
- [data/RPE1/RPE1_Reploge_2022_essential_cell_meta.tsv](/mnt/c/Users/hmuta/Desktop/sce/data/RPE1/RPE1_Reploge_2022_essential_cell_meta.tsv)
- [data/RPE1/RPE1_Reploge_2022_essential_gene_meta.tsv](/mnt/c/Users/hmuta/Desktop/sce/data/RPE1/RPE1_Reploge_2022_essential_gene_meta.tsv)

## Metric definitions
- `counts` = `total_counts`
- `MT pct` = `pct_mt_pre`
- `cell_rank` = descending rank of `total_counts`
- `nontargeting` = `gene == "non-targeting"`
- target-level scale metric = `cells_per_guide = n_cells / n_guides`
- `fano` priority:
  - use input `fano` when available
  - otherwise derive from `std^2 / mean`
  - otherwise derive from `std^2 / mean_counts`

`mitopercent * 100` is retained only as a consistency check against `pct_mt_pre`.

## Plots
### 1. Cell-level QC
- `total_counts` histogram with a fixed cutoff at `1500`
- the main cutoff line is annotated with its numeric value
- right-side inset for the left tail of count depth, focused on `1500-5000`
- `n_genes_by_counts` histogram with a fixed cutoff at `300`
- barcode rank curve with a matplotlib-style log Y axis
- `n_genes_by_counts vs total_counts` scatter colored by `pct_mt_pre`

### 2. Per gem group QC
- absolute stacked bar chart of `nontargeting` vs `targeting`
- proportional stacked bar chart of `nontargeting` vs `targeting`
- both bar charts are ordered by `gem_group` index, not by ranking
- both bar charts include red dashed reference lines and a shared bottom legend

### 3. sgRNA guide-level QC
- guide-level grouping is by `sgID_AB`
- `cells_per_guide` histogram with a fixed cutoff at `20`
- right-side inset focused on `20-200`
- a horizontal dashed reference-line legend is drawn inside the main histogram
- `cells_per_guide vs median_total_counts` scatter highlights `nontargeting` guides
- the scatter includes a `non-targeting` reference region and a monotonic compressed X-axis tail beyond `500`

### 4. Feature gene-level QC
- `log10(mean_counts + 1) vs Gene detection rate (%)`
- `log10(mean_counts + 1) vs Gene expression variance / mean`
- `detection_rate = 100 - pct_dropout_by_counts`
- genes matched to perturbation targets are highlighted as `sgRNA target genes`
- the variance / mean panel includes a left-top inset violin + boxplot comparing `non-perturb gene` vs `perturb gene`
- the inset keeps all values but compresses the upper tail after the 99th percentile
- inset Y-axis labels are thinned to stay readable without overlapping
- mitochondrial genes are not highlighted in the final workflow

## Outputs
Default output directory: `outputs/rpe1_qc/`

Generated files include:
- `cell_qc_overview.png` / `.pdf`
- `gem_group_qc_overview.png` / `.pdf`
- `guide_qc_overview.png` / `.pdf`
- `feature_gene_qc_overview.png` / `.pdf`
- summary tables under `outputs/rpe1_qc/tables/`

## Usage
Use the full pipeline inside R:

```r
source("R/rpe1_meta_qc_utils.R")

result <- run_meta_qc(
  cell_meta_path = "data/RPE1/RPE1_Reploge_2022_essential_cell_meta.tsv",
  gene_meta_path = "data/RPE1/RPE1_Reploge_2022_essential_gene_meta.tsv",
  outdir = "outputs/rpe1_qc",
  dataset_label = "RPE1"
)
```

You can also split the workflow manually:

```r
inputs <- read_meta_qc_inputs(
  cell_meta_path = "data/RPE1/RPE1_Reploge_2022_essential_cell_meta.tsv",
  gene_meta_path = "data/RPE1/RPE1_Reploge_2022_essential_gene_meta.tsv"
)

prepared <- prepare_meta_qc_data(
  cell_meta = inputs$cell_meta,
  gene_meta = inputs$gene_meta
)
```

Or run from the project root in command-line mode:

```bash
Rscript scripts/rpe1_meta_qc_report.R
```

Override inputs or output directory if needed:

```bash
Rscript scripts/rpe1_meta_qc_report.R \
  --cell-meta /path/to/cell_meta.tsv \
  --gene-meta /path/to/gene_meta.tsv \
  --outdir /path/to/output_dir \
  --dataset-label MyDataset
```

Optional column mappings can be passed as partial overrides. You only need to specify fields that differ from the defaults:

```r
result <- run_meta_qc(
  cell_meta_path = "cell.tsv",
  gene_meta_path = "gene.tsv",
  outdir = "outputs/custom_qc",
  cell_columns = list(
    sgid = "guide_id",
    total_counts = "count_depth",
    n_genes = "genes_detected"
  ),
  gene_columns = list(
    gene_name = "symbol",
    mean_counts = "mean_expr",
    pct_dropout = "dropout_pct",
    fano = "variance_mean_ratio"
  )
)
```

If `fano` is missing but your gene metadata includes `std` and `mean` or `mean_counts`, you can omit `fano` and let the pipeline derive it:

```r
result <- run_meta_qc(
  cell_meta_path = "cell.tsv",
  gene_meta_path = "gene.tsv",
  outdir = "outputs/custom_qc",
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
    mean = "mean",
    std = "std"
  )
)
```

The same partial overrides are available on the CLI, for example:

```bash
Rscript scripts/rpe1_meta_qc_report.R \
  --cell-meta /path/to/cell.tsv \
  --gene-meta /path/to/gene.tsv \
  --outdir /path/to/output_dir \
  --col-sgid guide_id \
  --col-total-counts count_depth \
  --col-n-genes genes_detected \
  --gene-col-gene-name symbol \
  --gene-col-mean-counts mean_expr
```

If `fano` is missing, add `--gene-col-mean` and `--gene-col-std` instead of `--gene-col-fano`.

### Minimal HepG2 examples
Current HepG2 metadata already includes `fano`, so the minimal CLI run is:

```bash
Rscript /mnt/c/Users/hmuta/Desktop/sce/scripts/rpe1_meta_qc_report.R \
  --cell-meta /mnt/c/Users/hmuta/Desktop/sce/data/HepG2/HepG2_Nadig_2025_essential_cell_meta.tsv \
  --gene-meta /mnt/c/Users/hmuta/Desktop/sce/data/HepG2/HepG2_Nadig_2025_essential_gene_meta.tsv \
  --outdir /mnt/c/Users/hmuta/Desktop/sce/outputs/hepg2_qc \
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

Equivalent minimal R code:

```r
source("/mnt/c/Users/hmuta/Desktop/sce/R/rpe1_meta_qc_utils.R")

result <- run_meta_qc(
  cell_meta_path = "/mnt/c/Users/hmuta/Desktop/sce/data/HepG2/HepG2_Nadig_2025_essential_cell_meta.tsv",
  gene_meta_path = "/mnt/c/Users/hmuta/Desktop/sce/data/HepG2/HepG2_Nadig_2025_essential_gene_meta.tsv",
  outdir = "/mnt/c/Users/hmuta/Desktop/sce/outputs/hepg2_qc",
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

If `dataset_label` is not provided, overview titles stay generic and do not try to infer a dataset name automatically.

## Notes
- The code uses medium-density comments: each module and non-obvious metric or plotting decision is documented, but routine pipelines are not over-commented.
- The workflow prefers `patchwork` for plot assembly. If `patchwork` is unavailable in the runtime, it falls back to base `grid` so the report still renders.
- feature gene highlighting is based on direct matching between `cell_meta$gene` and `gene_meta$gene_name`, so unmatched target names remain unhighlighted.
- custom compressed axes are now driven by adaptive helper settings rather than hard-coded plot-local values.
- Column mappings use a `default + partial override` model rather than requiring every logical field to be provided.
- Layers are validated independently. If a layer is missing required logical fields, that layer is skipped and the reason is written to `run_summary.txt`.
