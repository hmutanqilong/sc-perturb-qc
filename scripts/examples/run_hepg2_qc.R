get_example_root <- function() {
  args <- commandArgs(trailingOnly = FALSE)
  file_arg <- grep("^--file=", args, value = TRUE)
  if (length(file_arg) == 0) {
    return(normalizePath(file.path(getwd(), "..", ".."), winslash = "/", mustWork = TRUE))
  }

  script_path <- sub("^--file=", "", file_arg[1])
  normalizePath(file.path(dirname(script_path), "..", ".."), winslash = "/", mustWork = TRUE)
}

project_root <- get_example_root()
source(file.path(project_root, "R", "rpe1_meta_qc_utils.R"))

result <- run_meta_qc(
  cell_meta_path = file.path(project_root, "data", "HepG2", "HepG2_Nadig_2025_essential_cell_meta.tsv"),
  gene_meta_path = file.path(project_root, "data", "HepG2", "HepG2_Nadig_2025_essential_gene_meta.tsv"),
  outdir = file.path(project_root, "outputs", "hepg2_qc"),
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

print(result$plot_paths)
