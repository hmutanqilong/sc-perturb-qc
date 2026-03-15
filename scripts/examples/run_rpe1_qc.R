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
  cell_meta_path = file.path(project_root, "data", "RPE1", "RPE1_Reploge_2022_essential_cell_meta.tsv"),
  gene_meta_path = file.path(project_root, "data", "RPE1", "RPE1_Reploge_2022_essential_gene_meta.tsv"),
  outdir = file.path(project_root, "outputs", "rpe1_qc"),
  dataset_label = "RPE1"
)

print(result$plot_paths)
