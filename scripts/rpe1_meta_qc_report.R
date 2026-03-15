#!/usr/bin/env Rscript

# Report-style entrypoint for the RPE1 perturb-seq metadata QC workflow.
# The script reads cell and gene metadata, derives agreed QC metrics, and
# writes per-level plots plus reusable summary tables.

source(file.path("R", "rpe1_meta_qc_utils.R"))

get_script_root <- function() {
  command_args <- commandArgs(trailingOnly = FALSE)
  file_arg <- grep("^--file=", command_args, value = TRUE)
  if (length(file_arg) == 0) {
    return(normalizePath(getwd(), winslash = "/", mustWork = TRUE))
  }

  script_path <- sub("^--file=", "", file_arg[1])
  normalizePath(file.path(dirname(script_path), ".."), winslash = "/", mustWork = TRUE)
}

parse_cli_args <- function(defaults) {
  cli_args <- commandArgs(trailingOnly = TRUE)
  parsed_args <- defaults

  if (length(cli_args) == 0) {
    return(parsed_args)
  }

  if (length(cli_args) %% 2 != 0) {
    stop("Arguments must be supplied as --key value pairs.", call. = FALSE)
  }

  for (index in seq(1, length(cli_args), by = 2)) {
    key <- sub("^--", "", cli_args[index])
    value <- cli_args[index + 1]
    if (!key %in% names(parsed_args)) {
      stop(sprintf("Unknown argument: %s", cli_args[index]), call. = FALSE)
    }
    parsed_args[[key]] <- value
  }

  parsed_args
}

collect_mapping_from_cli <- function(cli, prefix, field_map) {
  mapping <- list()
  for (field_name in names(field_map)) {
    cli_name <- paste0(prefix, field_map[[field_name]])
    value <- cli[[cli_name]]
    if (!is.null(value) && nzchar(value)) {
      mapping[[field_name]] <- value
    }
  }
  mapping
}

main <- function() {
  project_root <- get_script_root()
  defaults <- list(
    `cell-meta` = file.path(project_root, "data", "RPE1", "RPE1_Reploge_2022_essential_cell_meta.tsv"),
    `gene-meta` = file.path(project_root, "data", "RPE1", "RPE1_Reploge_2022_essential_gene_meta.tsv"),
    outdir = file.path(project_root, "outputs", "rpe1_qc"),
    `dataset-label` = "",
    `col-cell-barcode` = "",
    `col-gem-group` = "",
    `col-gene` = "",
    `col-sgid` = "",
    `col-total-counts` = "",
    `col-mt-pct` = "",
    `col-mt-fraction` = "",
    `col-umi-count` = "",
    `col-mt-counts` = "",
    `col-n-genes` = "",
    `gene-col-gene-id` = "",
    `gene-col-gene-name` = "",
    `gene-col-in-matrix` = "",
    `gene-col-mean` = "",
    `gene-col-std` = "",
    `gene-col-mean-counts` = "",
    `gene-col-log1p-mean-counts` = "",
    `gene-col-pct-dropout` = "",
    `gene-col-cv` = "",
    `gene-col-fano` = "",
    `gene-col-is-mito` = "",
    `gene-col-n-cells-by-counts` = "",
    `gene-col-total-counts` = ""
  )

  cli <- parse_cli_args(defaults)
  cell_columns <- collect_mapping_from_cli(
    cli,
    prefix = "col-",
    field_map = c(
      cell_barcode = "cell-barcode",
      gem_group = "gem-group",
      gene = "gene",
      sgid = "sgid",
      total_counts = "total-counts",
      mt_pct = "mt-pct",
      mt_fraction = "mt-fraction",
      umi_count = "umi-count",
      mt_counts = "mt-counts",
      n_genes = "n-genes"
    )
  )
  gene_columns <- collect_mapping_from_cli(
    cli,
    prefix = "gene-col-",
    field_map = c(
      gene_id = "gene-id",
      gene_name = "gene-name",
      in_matrix = "in-matrix",
      mean = "mean",
      std = "std",
      mean_counts = "mean-counts",
      log1p_mean_counts = "log1p-mean-counts",
      pct_dropout = "pct-dropout",
      cv = "cv",
      fano = "fano",
      is_mito = "is-mito",
      n_cells_by_counts = "n-cells-by-counts",
      total_counts = "total-counts"
    )
  )

  invisible(run_meta_qc(
    cell_meta_path = cli$`cell-meta`,
    gene_meta_path = cli$`gene-meta`,
    outdir = cli$outdir,
    dataset_label = cli$`dataset-label`,
    cell_columns = cell_columns,
    gene_columns = gene_columns
  ))
}

main()
