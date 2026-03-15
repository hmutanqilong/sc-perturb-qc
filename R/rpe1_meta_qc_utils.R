# Shared helpers for the RPE1 perturb-seq metadata QC workflow.

MATPLOTLIB_BLUE <- "#1f77b4"
REFERENCE_RED <- "#d62728"

validate_runtime <- function() {
  required_packages <- c("dplyr", "ggplot2", "readr")
  missing_packages <- required_packages[
    !vapply(required_packages, requireNamespace, logical(1), quietly = TRUE)
  ]

  if (length(missing_packages) > 0) {
    stop(
      sprintf(
        "Missing required package(s): %s",
        paste(missing_packages, collapse = ", ")
      ),
      call. = FALSE
    )
  }

  invisible(
    list(
      has_patchwork = requireNamespace("patchwork", quietly = TRUE)
    )
  )
}

default_cell_columns <- function() {
  list(
    cell_barcode = "cell_barcode",
    gem_group = "gem_group",
    gene = "gene",
    sgid = "sgID_AB",
    total_counts = "total_counts",
    mt_pct = "pct_mt_pre",
    mt_fraction = "mitopercent",
    umi_count = "UMI_count",
    mt_counts = "mt_counts_pre",
    n_genes = "n_genes_by_counts"
  )
}

default_gene_columns <- function() {
  list(
    gene_id = "gene_id",
    gene_name = "gene_name",
    in_matrix = "in_matrix",
    mean = "mean",
    std = "std",
    mean_counts = "mean_counts",
    log1p_mean_counts = "log1p_mean_counts",
    pct_dropout = "pct_dropout_by_counts",
    cv = "cv",
    fano = "fano",
    is_mito = "is_mito",
    n_cells_by_counts = "n_cells_by_counts",
    total_counts = "total_counts"
  )
}

merge_column_mapping <- function(defaults, overrides = list()) {
  if (is.null(overrides) || length(overrides) == 0) {
    return(defaults)
  }

  unknown_fields <- setdiff(names(overrides), names(defaults))
  if (length(unknown_fields) > 0) {
    stop(
      sprintf(
        "Unknown logical column mapping field(s): %s",
        paste(unknown_fields, collapse = ", ")
      ),
      call. = FALSE
    )
  }

  utils::modifyList(defaults, overrides)
}

standardize_columns <- function(data, mapping, standard_names, data_name) {
  standardized <- data

  for (logical_name in names(mapping)) {
    source_name <- mapping[[logical_name]]
    target_name <- standard_names[[logical_name]]

    if (is.null(source_name) || is.null(target_name) || !nzchar(source_name)) {
      next
    }

    if (!source_name %in% names(data)) {
      next
    }

    standardized[[target_name]] <- data[[source_name]]
  }

  attr(standardized, "column_mapping") <- mapping
  attr(standardized, "data_name") <- data_name
  standardized
}

standardize_cell_columns <- function(cell_meta, cell_columns = list()) {
  mapping <- merge_column_mapping(default_cell_columns(), cell_columns)
  standard_names <- list(
    cell_barcode = "cell_barcode",
    gem_group = "gem_group",
    gene = "gene",
    sgid = "sgID_AB",
    total_counts = "total_counts",
    mt_pct = "pct_mt_pre",
    mt_fraction = "mitopercent",
    umi_count = "UMI_count",
    mt_counts = "mt_counts_pre",
    n_genes = "n_genes_by_counts"
  )

  standardize_columns(cell_meta, mapping, standard_names, "cell metadata")
}

standardize_gene_columns <- function(gene_meta, gene_columns = list()) {
  mapping <- merge_column_mapping(default_gene_columns(), gene_columns)
  standard_names <- list(
    gene_id = "gene_id",
    gene_name = "gene_name",
    in_matrix = "in_matrix",
    mean = "mean",
    std = "std",
    mean_counts = "mean_counts",
    log1p_mean_counts = "log1p_mean_counts",
    pct_dropout = "pct_dropout_by_counts",
    cv = "cv",
    fano = "fano",
    is_mito = "is_mito",
    n_cells_by_counts = "n_cells_by_counts",
    total_counts = "total_counts"
  )

  standardize_columns(gene_meta, mapping, standard_names, "gene metadata")
}

new_layer_status <- function(layer, required_columns, optional_columns, available_columns, extra_reason = NULL) {
  missing_required <- setdiff(required_columns, available_columns)
  missing_optional <- setdiff(optional_columns, available_columns)
  can_run <- length(missing_required) == 0

  skip_reason <- NULL
  if (!is.null(extra_reason)) {
    skip_reason <- extra_reason
    can_run <- FALSE
  } else if (!can_run) {
    skip_reason <- sprintf(
      "missing required field(s): %s",
      paste(missing_required, collapse = ", ")
    )
  }

  list(
    layer = layer,
    can_run = can_run,
    missing_required = missing_required,
    missing_optional = missing_optional,
    completed = FALSE,
    skipped = !can_run,
    skip_reason = skip_reason
  )
}

available_logical_fields <- function(data, standard_names) {
  names(standard_names)[vapply(standard_names, function(column_name) column_name %in% names(data), logical(1))]
}

check_cell_level_requirements <- function(cell_meta) {
  standard_names <- c(
    total_counts = "total_counts",
    n_genes = "n_genes_by_counts",
    mt_pct = "pct_mt_pre",
    cell_barcode = "cell_barcode"
  )
  available_columns <- available_logical_fields(cell_meta, standard_names)
  new_layer_status(
    layer = "cell",
    required_columns = c("total_counts", "n_genes"),
    optional_columns = c("mt_pct", "cell_barcode"),
    available_columns = available_columns
  )
}

check_gem_level_requirements <- function(cell_meta) {
  standard_names <- c(
    gem_group = "gem_group",
    gene = "gene",
    mt_pct = "pct_mt_pre",
    n_genes = "n_genes_by_counts"
  )
  available_columns <- available_logical_fields(cell_meta, standard_names)
  new_layer_status(
    layer = "gem_group",
    required_columns = c("gem_group", "gene"),
    optional_columns = c("mt_pct", "n_genes"),
    available_columns = available_columns
  )
}

check_guide_level_requirements <- function(cell_meta) {
  standard_names <- c(
    sgid = "sgID_AB",
    gene = "gene",
    total_counts = "total_counts",
    mt_pct = "pct_mt_pre",
    n_genes = "n_genes_by_counts"
  )
  available_columns <- available_logical_fields(cell_meta, standard_names)
  new_layer_status(
    layer = "guide",
    required_columns = c("sgid", "gene", "total_counts"),
    optional_columns = c("mt_pct", "n_genes"),
    available_columns = available_columns
  )
}

check_target_level_requirements <- function(cell_meta) {
  standard_names <- c(
    gene = "gene",
    sgid = "sgID_AB",
    total_counts = "total_counts",
    mt_pct = "pct_mt_pre",
    n_genes = "n_genes_by_counts"
  )
  available_columns <- available_logical_fields(cell_meta, standard_names)
  new_layer_status(
    layer = "target",
    required_columns = c("gene", "sgid", "total_counts"),
    optional_columns = c("mt_pct", "n_genes"),
    available_columns = available_columns
  )
}

check_feature_gene_level_requirements <- function(gene_meta) {
  if (is.null(gene_meta)) {
    return(new_layer_status(
      layer = "feature_gene",
      required_columns = character(),
      optional_columns = c("mean_counts", "pct_dropout", "fano"),
      available_columns = character(),
      extra_reason = "gene metadata not supplied"
    ))
  }

  standard_names <- c(
    gene_name = "gene_name",
    mean = "mean",
    std = "std",
    mean_counts = "mean_counts",
    pct_dropout = "pct_dropout_by_counts",
    fano = "fano",
    in_matrix = "in_matrix"
  )
  available_columns <- available_logical_fields(gene_meta, standard_names)
  status <- new_layer_status(
    layer = "feature_gene",
    required_columns = c("gene_name", "mean_counts"),
    optional_columns = c("pct_dropout", "fano", "mean", "std", "in_matrix"),
    available_columns = available_columns
  )

  has_fano_inputs <- all(c("std", "mean") %in% available_columns) ||
    all(c("std", "mean_counts") %in% available_columns)

  if (status$can_run && !("pct_dropout" %in% available_columns) && !("fano" %in% available_columns) && !has_fano_inputs) {
    status$can_run <- FALSE
    status$skipped <- TRUE
    status$skip_reason <- "missing both feature-gene metrics: pct_dropout and usable fano inputs"
  }

  status
}

require_columns <- function(data, required_columns, data_name) {
  missing_columns <- setdiff(required_columns, names(data))
  if (length(missing_columns) > 0) {
    stop(
      sprintf(
        "%s is missing required columns: %s",
        data_name,
        paste(missing_columns, collapse = ", ")
      ),
      call. = FALSE
    )
  }
}

coerce_columns <- function(data, numeric_columns = character(), logical_columns = character()) {
  for (column_name in intersect(numeric_columns, names(data))) {
    data[[column_name]] <- as.numeric(data[[column_name]])
  }

  for (column_name in intersect(logical_columns, names(data))) {
    column_values <- data[[column_name]]
    if (!is.logical(column_values)) {
      data[[column_name]] <- tolower(as.character(column_values)) %in% c("true", "t", "1")
    }
  }

  data
}

prepare_cell_metadata <- function(cell_meta) {
  require_columns(
    cell_meta,
    c("gem_group", "gene", "total_counts"),
    "cell metadata"
  )

  if (!"sgID_AB" %in% names(cell_meta)) {
    cell_meta$sgID_AB <- NA_character_
  }
  if (!"n_genes_by_counts" %in% names(cell_meta)) {
    cell_meta$n_genes_by_counts <- NA_real_
  }

  cell_meta <- coerce_columns(
    cell_meta,
    numeric_columns = c(
      "total_counts", "pct_mt_pre", "mitopercent", "UMI_count",
      "mt_counts_pre", "n_genes_by_counts"
    )
  )

  if (!"cell_barcode" %in% names(cell_meta)) {
    cell_meta$cell_barcode <- sprintf("cell_%d", seq_len(nrow(cell_meta)))
  }

  if (!"pct_mt_pre" %in% names(cell_meta)) {
    if ("mitopercent" %in% names(cell_meta)) {
      cell_meta$pct_mt_pre <- cell_meta$mitopercent * 100
    } else {
      cell_meta$pct_mt_pre <- NA_real_
    }
  }

  if (!"mitopercent" %in% names(cell_meta)) {
    if (all(c("mt_counts_pre", "UMI_count") %in% names(cell_meta))) {
      cell_meta$mitopercent <- cell_meta$mt_counts_pre / cell_meta$UMI_count
    } else if ("pct_mt_pre" %in% names(cell_meta)) {
      cell_meta$mitopercent <- cell_meta$pct_mt_pre / 100
    } else {
      cell_meta$mitopercent <- NA_real_
    }
  }

  if (!"UMI_count" %in% names(cell_meta)) {
    cell_meta$UMI_count <- cell_meta$total_counts
  }

  if (!"mt_counts_pre" %in% names(cell_meta)) {
    if (all(c("pct_mt_pre", "UMI_count") %in% names(cell_meta))) {
      cell_meta$mt_counts_pre <- (cell_meta$pct_mt_pre / 100) * cell_meta$UMI_count
    } else {
      cell_meta$mt_counts_pre <- NA_real_
    }
  }

  rank_order <- order(-cell_meta$total_counts, seq_len(nrow(cell_meta)))
  cell_rank <- integer(nrow(cell_meta))
  cell_rank[rank_order] <- seq_len(nrow(cell_meta))

  cell_meta$counts <- cell_meta$total_counts
  cell_meta$mt_pct <- cell_meta$pct_mt_pre
  cell_meta$mitopercent_pct <- cell_meta$mitopercent * 100
  cell_meta$cell_rank <- as.integer(cell_rank)
  cell_meta$target_class <- ifelse(
    cell_meta$gene == "non-targeting",
    "nontargeting",
    "targeting"
  )

  cell_meta
}

check_mt_consistency <- function(cell_meta) {
  mt_ratio_pct <- (cell_meta$mt_counts_pre / cell_meta$UMI_count) * 100
  mt_delta <- cell_meta$mt_pct - mt_ratio_pct

  data.frame(
    metric = c("mean_abs_delta", "median_abs_delta", "max_abs_delta"),
    value = c(
      mean(abs(mt_delta), na.rm = TRUE),
      stats::median(abs(mt_delta), na.rm = TRUE),
      max(abs(mt_delta), na.rm = TRUE)
    ),
    stringsAsFactors = FALSE
  )
}

summarise_gem_groups <- function(cell_meta) {
  dplyr::group_by(cell_meta, gem_group) |>
    dplyr::summarise(
      n_cells = dplyr::n(),
      n_nontargeting_cells = sum(target_class == "nontargeting", na.rm = TRUE),
      n_targeting_cells = sum(target_class == "targeting", na.rm = TRUE),
      nontargeting_fraction = n_nontargeting_cells / n_cells,
      targeting_fraction = n_targeting_cells / n_cells,
      median_total_counts = stats::median(counts, na.rm = TRUE),
      median_mt_pct = stats::median(mt_pct, na.rm = TRUE),
      median_n_genes = stats::median(n_genes_by_counts, na.rm = TRUE),
      .groups = "drop"
    ) |>
    dplyr::arrange(dplyr::desc(n_cells))
}

summarise_gem_composition <- function(cell_meta) {
  gem_composition <- dplyr::count(
    cell_meta,
    gem_group,
    target_class,
    name = "n_cells"
  )

  gem_totals <- dplyr::group_by(gem_composition, gem_group) |>
    dplyr::summarise(total_cells = sum(n_cells), .groups = "drop")

  dplyr::left_join(gem_composition, gem_totals, by = "gem_group") |>
    dplyr::mutate(fraction = n_cells / total_cells)
}

summarise_targets <- function(cell_meta) {
  dplyr::group_by(cell_meta, gene) |>
    dplyr::summarise(
      target_class = ifelse(dplyr::first(gene) == "non-targeting", "nontargeting", "targeting"),
      n_cells = dplyr::n(),
      n_guides = dplyr::n_distinct(sgID_AB),
      cells_per_guide = n_cells / n_guides,
      median_total_counts = stats::median(counts, na.rm = TRUE),
      median_mt_pct = stats::median(mt_pct, na.rm = TRUE),
      median_n_genes_by_counts = stats::median(n_genes_by_counts, na.rm = TRUE),
      .groups = "drop"
    ) |>
    dplyr::arrange(dplyr::desc(cells_per_guide), dplyr::desc(n_cells))
}

summarise_guides <- function(cell_meta) {
  dplyr::group_by(cell_meta, sgID_AB) |>
    dplyr::summarise(
      guide_class = ifelse(any(gene == "non-targeting"), "nontargeting", "targeting"),
      n_cells = dplyr::n(),
      cells_per_guide = n_cells,
      median_total_counts = stats::median(counts, na.rm = TRUE),
      median_mt_pct = stats::median(mt_pct, na.rm = TRUE),
      median_n_genes_by_counts = stats::median(n_genes_by_counts, na.rm = TRUE),
      .groups = "drop"
    ) |>
    dplyr::arrange(dplyr::desc(cells_per_guide), dplyr::desc(median_total_counts))
}

prepare_feature_gene_metadata <- function(gene_meta) {
  require_columns(
    gene_meta,
    c("gene_name", "mean_counts"),
    "gene metadata"
  )

  gene_meta <- coerce_columns(
    gene_meta,
    numeric_columns = c(
      "mean", "std", "mean_counts", "log1p_mean_counts", "pct_dropout_by_counts",
      "cv", "fano", "n_cells_by_counts", "total_counts"
    ),
    logical_columns = c("in_matrix", "is_mito")
  )

  if (!"in_matrix" %in% names(gene_meta)) {
    gene_meta$in_matrix <- TRUE
  }
  if (!"pct_dropout_by_counts" %in% names(gene_meta)) {
    gene_meta$pct_dropout_by_counts <- NA_real_
  }
  if (!"log1p_mean_counts" %in% names(gene_meta)) {
    gene_meta$log1p_mean_counts <- log1p(gene_meta$mean_counts)
  }
  if (!"cv" %in% names(gene_meta)) {
    gene_meta$cv <- NA_real_
  }
  if (!"fano" %in% names(gene_meta)) {
    gene_meta$fano <- NA_real_
  }
  if (!"mean" %in% names(gene_meta)) {
    gene_meta$mean <- NA_real_
  }
  if (!"std" %in% names(gene_meta)) {
    gene_meta$std <- NA_real_
  }
  if (!"is_mito" %in% names(gene_meta)) {
    gene_meta$is_mito <- FALSE
  }
  if (!"n_cells_by_counts" %in% names(gene_meta)) {
    gene_meta$n_cells_by_counts <- NA_real_
  }
  if (!"total_counts" %in% names(gene_meta)) {
    gene_meta$total_counts <- gene_meta$mean_counts
  }
  if (!"gene_id" %in% names(gene_meta)) {
    gene_meta$gene_id <- gene_meta$gene_name
  }

  usable_fano <- is.finite(gene_meta$fano)
  derive_from_mean <- !usable_fano & is.finite(gene_meta$std) & is.finite(gene_meta$mean) & gene_meta$mean > 0
  derive_from_mean_counts <- !usable_fano & !derive_from_mean & is.finite(gene_meta$std) & is.finite(gene_meta$mean_counts) & gene_meta$mean_counts > 0

  gene_meta$fano[derive_from_mean] <- (gene_meta$std[derive_from_mean]^2) / gene_meta$mean[derive_from_mean]
  gene_meta$fano[derive_from_mean_counts] <- (gene_meta$std[derive_from_mean_counts]^2) / gene_meta$mean_counts[derive_from_mean_counts]
  gene_meta$fano_source <- ifelse(
    usable_fano,
    "input",
    ifelse(
      derive_from_mean,
      "derived_from_std_mean",
      ifelse(derive_from_mean_counts, "derived_from_std_mean_counts", "missing")
    )
  )

  dplyr::filter(gene_meta, in_matrix) |>
    dplyr::mutate(
      detection_rate = 100 - pct_dropout_by_counts,
      log10_mean_counts = log10(mean_counts + 1)
    )
}

annotate_feature_target_genes <- function(feature_gene_meta, target_genes) {
  feature_gene_meta |>
    dplyr::mutate(
      target_gene_group = ifelse(
        gene_name %in% target_genes,
        "sgRNA target genes",
        "other genes"
      )
    )
}

sort_group_levels <- function(values) {
  values_chr <- as.character(values)
  suppressWarnings(values_num <- as.numeric(values_chr))
  if (all(!is.na(values_num))) {
    values_chr[order(values_num)]
  } else {
    sort(values_chr)
  }
}

compute_threshold_lines <- function(values, probs) {
  stats::quantile(values, probs = probs, na.rm = TRUE, names = FALSE)
}

select_extreme_rows <- function(data, metric_column, n_extremes = 8, include_low = TRUE, include_high = TRUE) {
  if (!metric_column %in% names(data)) {
    stop(sprintf("Metric column '%s' not found.", metric_column), call. = FALSE)
  }

  metric_values <- data[[metric_column]]
  finite_index <- is.finite(metric_values)
  if (!any(finite_index)) {
    return(data[0, , drop = FALSE])
  }

  finite_data <- data[finite_index, , drop = FALSE]
  finite_values <- finite_data[[metric_column]]

  selected_rows <- list()
  if (include_low) {
    low_n <- min(n_extremes, nrow(finite_data))
    low_index <- order(finite_values, na.last = NA)[seq_len(low_n)]
    selected_rows[[length(selected_rows) + 1]] <- finite_data[low_index, , drop = FALSE]
  }
  if (include_high) {
    high_n <- min(n_extremes, nrow(finite_data))
    high_index <- order(-finite_values, na.last = NA)[seq_len(high_n)]
    selected_rows[[length(selected_rows) + 1]] <- finite_data[high_index, , drop = FALSE]
  }

  if (length(selected_rows) == 0) {
    return(finite_data[0, , drop = FALSE])
  }

  combined <- do.call(rbind, selected_rows)
  combined[!duplicated(rownames(combined)), , drop = FALSE]
}

base_qc_theme <- function() {
  ggplot2::theme_classic(base_size = 11) +
    ggplot2::theme(
      axis.line = ggplot2::element_line(colour = "black", linewidth = 0.4),
      axis.line.x = ggplot2::element_line(colour = "black", linewidth = 0.4),
      axis.line.y = ggplot2::element_line(colour = "black", linewidth = 0.4),
      plot.title = ggplot2::element_text(face = "bold"),
      legend.position = "top"
    )
}

zero_pad_y_scale <- function(labels = ggplot2::waiver()) {
  ggplot2::scale_y_continuous(
    labels = labels,
    expand = ggplot2::expansion(mult = c(0, 0.02))
  )
}

format_overview_title <- function(section_title, dataset_label = "") {
  if (is.null(dataset_label) || !nzchar(dataset_label)) {
    return(section_title)
  }

  sprintf("%s %s", dataset_label, section_title)
}

reduce_breaks_for_labels <- function(breaks, max_labels = 6) {
  numeric_breaks <- sort(unique(breaks[is.finite(breaks)]))
  if (length(numeric_breaks) <= max_labels) {
    return(numeric_breaks)
  }

  selected_indices <- unique(round(seq(1, length(numeric_breaks), length.out = max_labels)))
  numeric_breaks[selected_indices]
}

select_lower_focused_breaks <- function(breaks, max_labels = 5) {
  numeric_breaks <- sort(unique(breaks[is.finite(breaks)]))
  if (length(numeric_breaks) <= max_labels) {
    return(numeric_breaks)
  }

  lower_limit_index <- max(2, ceiling(length(numeric_breaks) * 0.7))
  lower_candidates <- numeric_breaks[seq_len(lower_limit_index)]
  lower_slots <- max(1, max_labels - 1)
  lower_indices <- unique(round(seq(1, length(lower_candidates), length.out = lower_slots)))
  selected_breaks <- unique(c(lower_candidates[lower_indices], utils::tail(numeric_breaks, 1)))

  if (length(selected_breaks) > max_labels) {
    selected_breaks <- selected_breaks[seq_len(max_labels)]
  }

  selected_breaks
}

make_selected_break_labels <- function(selected_breaks, accuracy = 0.1) {
  numeric_selected <- sort(unique(selected_breaks[is.finite(selected_breaks)]))
  formatter <- scales::label_number(accuracy = accuracy)

  function(x) {
    if (length(numeric_selected) == 0) {
      return(rep("", length(x)))
    }

    vapply(x, function(value) {
      if (!is.finite(value)) {
        return("")
      }

      tolerance <- max(1e-8, abs(value) * 1e-6)
      matched <- abs(numeric_selected - value) <= tolerance
      if (!any(matched)) {
        return("")
      }

      formatter(value)
    }, character(1))
  }
}

log10_minor_breaks <- function(limits) {
  positive_limits <- limits[is.finite(limits) & limits > 0]
  if (length(positive_limits) == 0) {
    return(NULL)
  }

  min_power <- floor(log10(min(positive_limits)))
  max_power <- ceiling(log10(max(positive_limits)))
  break_values <- unlist(lapply(min_power:max_power, function(power) (2:9) * 10^power))
  break_values[break_values >= min(positive_limits) & break_values <= max(positive_limits)]
}

log10_major_breaks <- function(limits) {
  positive_limits <- limits[is.finite(limits) & limits > 0]
  if (length(positive_limits) == 0) {
    return(NULL)
  }

  min_power <- floor(log10(min(positive_limits)))
  max_power <- ceiling(log10(max(positive_limits)))
  10^(min_power:max_power)
}

log10_label_expressions <- function(values) {
  exponents <- log10(values)
  as.expression(lapply(exponents, function(exponent) bquote(10^.(exponent))))
}

make_compressed_tail_trans <- function(threshold, maximum, tail_fraction = 0.36) {
  if (!is.finite(maximum) || maximum <= threshold) {
    return(scales::identity_trans())
  }

  compressed_tail <- threshold * tail_fraction
  tail_span <- maximum - threshold

  scales::trans_new(
    name = sprintf("compressed-tail-%s-%s", threshold, maximum),
    transform = function(x) {
      ifelse(
        x <= threshold,
        x,
        threshold + ((x - threshold) / tail_span) * compressed_tail
      )
    },
    inverse = function(x) {
      ifelse(
        x <= threshold,
        x,
        threshold + ((x - threshold) / compressed_tail) * tail_span
      )
    }
  )
}

compute_tail_axis_settings <- function(values, threshold_quantile = 0.99, tail_fraction = 0.36,
                                       threshold_cap = NULL, base_breaks = NULL, rounding_base = NULL) {
  finite_values <- values[is.finite(values)]
  if (length(finite_values) == 0) {
    stop("Cannot compute axis settings for empty values.", call. = FALSE)
  }

  minimum <- min(finite_values, na.rm = TRUE)
  maximum <- max(finite_values, na.rm = TRUE)
  threshold <- stats::quantile(finite_values, probs = threshold_quantile, na.rm = TRUE, names = FALSE)
  if (!is.null(threshold_cap)) {
    threshold <- min(threshold, threshold_cap)
  }
  threshold <- min(threshold, maximum)
  use_identity <- !is.finite(threshold) ||
    maximum <= threshold ||
    ((maximum - threshold) / max(maximum, 1)) < 0.05

  pretty_breaks <- scales::breaks_pretty(n = 6)(c(minimum, maximum))

  breaks <- if (is.null(base_breaks)) {
    pretty_breaks
  } else {
    top_break <- if (maximum > max(base_breaks)) {
      if (is.null(rounding_base)) {
        maximum
      } else {
        ceiling(maximum / rounding_base) * rounding_base
      }
    } else {
      NULL
    }
    sort(unique(c(base_breaks[base_breaks <= maximum], pretty_breaks, top_break)))
  }

  trans <- if (use_identity) {
    scales::identity_trans()
  } else {
    make_compressed_tail_trans(threshold, maximum, tail_fraction = tail_fraction)
  }

  list(
    threshold = threshold,
    maximum = maximum,
    tail_fraction = tail_fraction,
    display_span = threshold * tail_fraction,
    breaks = breaks,
    trans = trans
  )
}

compressed_tail_breaks <- function(maximum, threshold = 500) {
  if (!is.finite(maximum) || maximum <= threshold) {
    return(scales::breaks_pretty(n = 6))
  }

  function(limits) {
    lower_breaks <- seq(0, threshold, by = 100)
    sort(unique(c(lower_breaks, maximum)))
  }
}

add_vertical_reference_lines <- function(plot_object, cutoff_values, labels = NULL) {
  if (length(cutoff_values) == 0) {
    return(plot_object)
  }

  line_data <- data.frame(
    xintercept = cutoff_values,
    label = if (is.null(labels)) rep("", length(cutoff_values)) else labels,
    stringsAsFactors = FALSE
  )

  plot_object +
    ggplot2::geom_vline(
      data = line_data,
      ggplot2::aes(xintercept = xintercept),
      linetype = "dashed",
      linewidth = 0.4,
      colour = "#D55E00",
      inherit.aes = FALSE
    )
}

add_horizontal_reference_lines <- function(plot_object, cutoff_values, labels = NULL) {
  if (length(cutoff_values) == 0) {
    return(plot_object)
  }

  line_data <- data.frame(
    yintercept = cutoff_values,
    label = if (is.null(labels)) rep("", length(cutoff_values)) else labels,
    stringsAsFactors = FALSE
  )

  plot_object +
    ggplot2::geom_hline(
      data = line_data,
      ggplot2::aes(yintercept = yintercept),
      linetype = "dashed",
      linewidth = 0.4,
      colour = "#D55E00",
      inherit.aes = FALSE
    ) +
    ggplot2::geom_text(
      data = line_data,
      ggplot2::aes(x = -Inf, y = yintercept, label = label),
      inherit.aes = FALSE,
      hjust = -0.1,
      vjust = -0.4,
      size = 3,
      colour = "#A24600"
    )
}

add_threshold_lines <- function(plot_object, threshold_lines) {
  if (length(threshold_lines) == 0) {
    return(plot_object)
  }

  add_vertical_reference_lines(plot_object, threshold_lines)
}

plot_simple_histogram <- function(values, x_label, title, threshold_lines = numeric(), bins = 60, fill = "#4C78A8") {
  histogram_data <- data.frame(value = values[is.finite(values)])
  plot_object <- ggplot2::ggplot(histogram_data, ggplot2::aes(x = value)) +
    ggplot2::geom_histogram(bins = bins, fill = fill, color = fill, linewidth = 0.2) +
    ggplot2::labs(title = title, x = x_label, y = "Frequency") +
    zero_pad_y_scale() +
    base_qc_theme()

  add_threshold_lines(plot_object, threshold_lines)
}

plot_histogram_with_inset <- function(values, x_label, title, threshold_lines = numeric(),
                                      inset_quantile = 0.1, inset_min = NULL, inset_max = NULL, bins = 60,
                                      fill = "#4C78A8", inset_position = c("left", "right"),
                                      show_main_threshold_lines = TRUE) {
  finite_values <- values[is.finite(values)]
  if (length(finite_values) == 0) {
    stop("Cannot plot histogram with inset for empty values.", call. = FALSE)
  }
  inset_position <- match.arg(inset_position)

  histogram_data <- data.frame(value = finite_values)

  inset_cutoff <- if (is.null(inset_max)) {
    stats::quantile(finite_values, inset_quantile, na.rm = TRUE, names = FALSE)
  } else {
    inset_max
  }
  inset_left_bound <- if (is.null(inset_min)) {
    if (length(threshold_lines) > 0) min(threshold_lines) else min(finite_values)
  } else {
    inset_min
  }

  inset_values <- finite_values[finite_values >= inset_left_bound & finite_values <= inset_cutoff]
  if (length(inset_values) < 2) {
    inset_values <- finite_values[order(finite_values)][seq_len(min(length(finite_values), 5))]
  }

  inset_thresholds <- threshold_lines[threshold_lines <= inset_cutoff]
  inset_plot <- ggplot2::ggplot(data.frame(value = inset_values), ggplot2::aes(x = value)) +
    ggplot2::geom_histogram(
      bins = max(10, min(30, length(unique(inset_values)) * 2)),
      fill = fill,
      color = fill,
      linewidth = 0.2
    ) +
    ggplot2::labs(title = "Left tail", x = NULL, y = NULL) +
    ggplot2::theme_classic(base_size = 7) +
    ggplot2::theme(
      axis.text = ggplot2::element_text(size = 6),
      plot.title = ggplot2::element_text(face = "bold", size = 8),
      plot.margin = ggplot2::margin(2, 2, 2, 2)
    )

  if (length(inset_thresholds) > 0) {
    inset_plot <- inset_plot +
      ggplot2::geom_vline(
        xintercept = inset_thresholds,
        linetype = "dashed",
        linewidth = 0.3,
        colour = "#D55E00"
      )
  }
  inset_plot <- inset_plot +
    ggplot2::coord_cartesian(xlim = c(inset_left_bound, inset_cutoff)) +
    ggplot2::scale_x_continuous(labels = scales::label_number(big.mark = ",")) +
    zero_pad_y_scale() +
    ggplot2::theme(
      axis.line = ggplot2::element_line(colour = "black", linewidth = 0.3),
      axis.line.x = ggplot2::element_line(colour = "black", linewidth = 0.3),
      axis.line.y = ggplot2::element_line(colour = "black", linewidth = 0.3)
    )

  plot_object <- ggplot2::ggplot(histogram_data, ggplot2::aes(x = value)) +
    ggplot2::geom_histogram(bins = bins, fill = fill, color = fill, linewidth = 0.2) +
    ggplot2::labs(title = title, x = x_label, y = "Frequency") +
    base_qc_theme() +
    ggplot2::scale_x_continuous(labels = scales::label_number(big.mark = ",")) +
    zero_pad_y_scale()

  if (show_main_threshold_lines) {
    plot_object <- add_vertical_reference_lines(plot_object, threshold_lines)
  }

  if (requireNamespace("patchwork", quietly = TRUE)) {
    inset_bounds <- if (inset_position == "right") {
      c(left = 0.44, right = 0.95, bottom = 0.56, top = 0.96)
    } else {
      c(left = 0.05, right = 0.56, bottom = 0.56, top = 0.96)
    }

    combined_plot <- (
      plot_object +
        patchwork::inset_element(
          inset_plot,
          left = inset_bounds[["left"]],
          bottom = inset_bounds[["bottom"]],
          right = inset_bounds[["right"]],
          top = inset_bounds[["top"]],
          align_to = "panel"
        )
    )
    attr(combined_plot, "inset_xlim") <- c(inset_left_bound, inset_cutoff)
    return(combined_plot)
  }

  x_range <- range(finite_values)
  x_span <- diff(x_range)
  if (x_span == 0) {
    x_span <- max(abs(x_range[1]), 1)
    x_range <- c(x_range[1] - 0.5 * x_span, x_range[2] + 0.5 * x_span)
  }
  main_histogram <- graphics::hist(finite_values, plot = FALSE, breaks = bins)
  main_y_max <- max(main_histogram$counts, 1)

  if (inset_position == "right") {
    inset_xmin <- x_range[1] + 0.54 * x_span
    inset_xmax <- x_range[1] + 0.94 * x_span
  } else {
    inset_xmin <- x_range[1] + 0.04 * x_span
    inset_xmax <- x_range[1] + 0.44 * x_span
  }

  combined_plot <- (
    plot_object +
    ggplot2::annotation_custom(
      ggplot2::ggplotGrob(inset_plot),
      xmin = inset_xmin,
      xmax = inset_xmax,
      ymin = 0.58 * main_y_max,
      ymax = 0.92 * main_y_max
    )
  )
  attr(combined_plot, "inset_xlim") <- c(inset_left_bound, inset_cutoff)
  combined_plot
}

plot_rank_curve <- function(cell_meta) {
  ggplot2::ggplot(cell_meta, ggplot2::aes(x = cell_rank, y = counts)) +
    ggplot2::geom_line(color = "#4C78A8", linewidth = 0.5, alpha = 0.9) +
    ggplot2::scale_x_continuous(labels = scales::label_number(big.mark = ",")) +
    ggplot2::scale_y_log10(
      breaks = log10_major_breaks,
      labels = log10_label_expressions,
      minor_breaks = log10_minor_breaks
    ) +
    ggplot2::annotation_logticks(sides = "l", short = grid::unit(0.08, "cm"), mid = grid::unit(0.12, "cm"), long = grid::unit(0.16, "cm")) +
    ggplot2::labs(
      title = "Barcode rank curve",
      x = "Barcode rank",
      y = "Count depth (total_counts)"
    ) +
    base_qc_theme() +
    ggplot2::theme(
      panel.grid.major.y = ggplot2::element_blank(),
      panel.grid.minor.y = ggplot2::element_blank()
    )
}

plot_counts_vs_mt <- function(cell_meta) {
  ggplot2::ggplot(cell_meta, ggplot2::aes(x = counts, y = mt_pct, colour = target_class)) +
    ggplot2::geom_point(alpha = 0.20, size = 0.4) +
    ggplot2::scale_x_log10() +
    ggplot2::scale_colour_manual(values = c(nontargeting = "#F58518", targeting = "#4C78A8")) +
    ggplot2::labs(
      title = "Counts vs MT pct",
      x = "Total counts",
      y = "MT pct",
      colour = NULL
    ) +
    base_qc_theme()
}

plot_n_genes_vs_counts <- function(cell_meta) {
  ggplot2::ggplot(cell_meta, ggplot2::aes(x = counts, y = n_genes_by_counts, colour = target_class)) +
    ggplot2::geom_point(alpha = 0.20, size = 0.4) +
    ggplot2::scale_x_log10() +
    ggplot2::scale_y_log10() +
    ggplot2::scale_colour_manual(values = c(nontargeting = "#F58518", targeting = "#4C78A8")) +
    ggplot2::labs(
      title = "Detected genes vs total counts",
      x = "Total counts",
      y = "n_genes_by_counts",
      colour = NULL
    ) +
    base_qc_theme()
}

plot_count_depth_histogram <- function(cell_meta, cutoff = 1500) {
  plot_object <- plot_histogram_with_inset(
    values = cell_meta$counts,
    x_label = "Count depth (total_counts)",
    title = "Count depth histogram",
    threshold_lines = cutoff,
    inset_max = 5000,
    bins = 60,
    fill = MATPLOTLIB_BLUE,
    inset_position = "right"
  )

  histogram_values <- cell_meta$counts[is.finite(cell_meta$counts)]
  histogram_counts <- graphics::hist(histogram_values, plot = FALSE, breaks = 60)$counts
  label_data <- data.frame(
    x = cutoff,
    y = max(histogram_counts, na.rm = TRUE) * 0.9,
    label = "cutoff = 1,500",
    stringsAsFactors = FALSE
  )

  main_plot <- if (inherits(plot_object, "patchwork")) {
    plot_object$patches$plots[[1]]
  } else {
    plot_object
  }

  main_plot <- main_plot +
    ggplot2::geom_text(
      data = label_data,
      ggplot2::aes(x = x, y = y, label = label),
      inherit.aes = FALSE,
      angle = 90,
      vjust = -0.4,
      hjust = 1,
      size = 3,
      colour = "#A24600"
    )

  if (inherits(plot_object, "patchwork")) {
    plot_object$patches$plots[[1]] <- main_plot
    return(plot_object)
  }

  main_plot
}

plot_n_genes_histogram <- function(cell_meta, cutoff = 300) {
  histogram_data <- data.frame(value = cell_meta$n_genes_by_counts[is.finite(cell_meta$n_genes_by_counts)])
  plot_object <- ggplot2::ggplot(histogram_data, ggplot2::aes(x = value)) +
    ggplot2::geom_histogram(bins = 60, fill = MATPLOTLIB_BLUE, color = MATPLOTLIB_BLUE, linewidth = 0.2) +
    ggplot2::labs(
      title = "Number of genes histogram",
      x = "Number of genes",
      y = "Frequency"
    ) +
    ggplot2::scale_x_continuous(labels = scales::label_number(big.mark = ",")) +
    zero_pad_y_scale() +
    base_qc_theme()

  add_vertical_reference_lines(plot_object, cutoff, labels = "cutoff = 300")
}

plot_rank_vs_count_depth <- function(cell_meta) {
  plot_rank_curve(cell_meta)
}

plot_n_genes_vs_count_depth <- function(cell_meta, count_cutoff = 1500, gene_cutoff = 300) {
  plot_object <- ggplot2::ggplot(
    cell_meta,
    ggplot2::aes(x = counts, y = n_genes_by_counts, colour = mt_pct)
  ) +
    ggplot2::geom_point(alpha = 0.35, size = 0.45) +
    ggplot2::scale_x_continuous(labels = scales::label_number(big.mark = ",")) +
    ggplot2::scale_y_continuous(labels = scales::label_number(big.mark = ",")) +
    ggplot2::scale_colour_viridis_c(option = "C") +
    ggplot2::labs(
      title = "Number of genes vs count depth",
      x = "Count depth (total_counts)",
      y = "Number of genes",
      colour = "pct_mt_pre"
    ) +
    base_qc_theme()

  plot_object |>
    add_vertical_reference_lines(count_cutoff, labels = "cutoff = 1,500") |>
    add_horizontal_reference_lines(gene_cutoff, labels = "cutoff = 300")
}

plot_guide_cells_histogram <- function(guide_summary, cutoff = 20) {
  plot_object <- plot_histogram_with_inset(
    values = guide_summary$cells_per_guide,
    x_label = "Cells per guide",
    title = "Guide-level cells per guide",
    threshold_lines = cutoff,
    inset_min = cutoff,
    inset_max = 200,
    bins = 50,
    fill = MATPLOTLIB_BLUE,
    inset_position = "right",
    show_main_threshold_lines = FALSE
  )

  reference_line <- data.frame(
    xintercept = cutoff,
    reference = sprintf("Reference cutoff = %s", cutoff),
    stringsAsFactors = FALSE
  )

  main_plot <- if (inherits(plot_object, "patchwork")) {
    plot_object$patches$plots[[1]]
  } else {
    plot_object
  }

  histogram_values <- guide_summary$cells_per_guide[is.finite(guide_summary$cells_per_guide)]
  histogram_counts <- graphics::hist(histogram_values, plot = FALSE, breaks = 50)$counts
  legend_x <- max(histogram_values, na.rm = TRUE) * 0.58
  legend_y <- max(histogram_counts, na.rm = TRUE) * 0.10
  legend_segment <- data.frame(
    x = legend_x,
    xend = legend_x + 0.12 * max(histogram_values, na.rm = TRUE),
    y = legend_y,
    yend = legend_y,
    stringsAsFactors = FALSE
  )

  main_plot <- main_plot +
    ggplot2::geom_vline(
      data = reference_line,
      ggplot2::aes(xintercept = xintercept, colour = reference),
      linewidth = 0.5,
      linetype = "dashed",
      inherit.aes = FALSE,
      show.legend = FALSE
    ) +
    ggplot2::geom_segment(
      data = legend_segment,
      ggplot2::aes(x = x, xend = xend, y = y, yend = yend),
      inherit.aes = FALSE,
      colour = REFERENCE_RED,
      linewidth = 0.5,
      linetype = "dashed"
    ) +
    ggplot2::annotate(
      "text",
      x = legend_segment$xend + 0.02 * max(histogram_values, na.rm = TRUE),
      y = legend_y,
      label = reference_line$reference,
      hjust = 0,
      vjust = 0.5,
      size = 3.3,
      colour = "#333333"
    )

  if (inherits(plot_object, "patchwork")) {
    plot_object$patches$plots[[1]] <- main_plot
  } else {
    plot_object <- main_plot
  }

  attr(plot_object, "inset_xlim") <- c(cutoff, 200)
  plot_object
}

plot_guide_qc_scatter <- function(guide_summary) {
  plot_data <- guide_summary
  plot_data$guide_class <- factor(plot_data$guide_class, levels = c("targeting", "nontargeting"))
  reference_points <- plot_data[plot_data$guide_class == "nontargeting", , drop = FALSE]
  x_axis_settings <- compute_tail_axis_settings(
    values = plot_data$cells_per_guide,
    threshold_quantile = 0.99,
    tail_fraction = 0.36,
    threshold_cap = 500,
    base_breaks = c(0, 100, 200, 300, 400, 500)
  )
  x_break_threshold <- x_axis_settings$threshold
  x_break_max <- x_axis_settings$maximum

  reference_region <- if (nrow(reference_points) > 0) {
    data.frame(
      xmin = stats::quantile(reference_points$cells_per_guide, 0.1, na.rm = TRUE, names = FALSE),
      xmax = stats::quantile(reference_points$cells_per_guide, 0.9, na.rm = TRUE, names = FALSE),
      ymin = stats::quantile(reference_points$median_total_counts, 0.1, na.rm = TRUE, names = FALSE),
      ymax = stats::quantile(reference_points$median_total_counts, 0.9, na.rm = TRUE, names = FALSE),
      reference_fill = "Non-targeting reference",
      stringsAsFactors = FALSE
    )
  } else {
    data.frame(
      xmin = numeric(), xmax = numeric(), ymin = numeric(), ymax = numeric(),
      reference_fill = character(), stringsAsFactors = FALSE
    )
  }

  plot_object <- ggplot2::ggplot(
    plot_data,
    ggplot2::aes(x = cells_per_guide, y = median_total_counts, colour = guide_class)
  ) +
    ggplot2::geom_rect(
      data = reference_region,
      ggplot2::aes(xmin = xmin, xmax = xmax, ymin = ymin, ymax = ymax, fill = reference_fill),
      inherit.aes = FALSE,
      alpha = 0.18,
      colour = NA,
      show.legend = TRUE
    ) +
    ggplot2::geom_point(
      data = plot_data[plot_data$guide_class == "targeting", , drop = FALSE],
      alpha = 0.82,
      size = 1.8
    ) +
    ggplot2::geom_point(
      data = plot_data[plot_data$guide_class == "nontargeting", , drop = FALSE],
      alpha = 0.95,
      size = 2.3
    ) +
    ggplot2::scale_y_continuous(labels = scales::label_number(big.mark = ",")) +
    ggplot2::scale_colour_manual(values = c(targeting = MATPLOTLIB_BLUE, nontargeting = "#F58518")) +
    ggplot2::scale_fill_manual(values = c(`Non-targeting reference` = "#F2B27E")) +
    ggplot2::labs(
      title = "Guide QC: cells per guide vs median total counts",
      x = "Cells per guide",
      y = "Median total counts",
      colour = NULL,
      fill = NULL
    ) +
    ggplot2::guides(
      colour = ggplot2::guide_legend(order = 1),
      fill = ggplot2::guide_legend(order = 2)
    ) +
    base_qc_theme() +
    ggplot2::theme(axis.text.x = ggplot2::element_text(angle = 45, hjust = 1, size = 8))

  guide_breaks <- reduce_breaks_for_labels(x_axis_settings$breaks, max_labels = 5)
  plot_object <- plot_object +
    ggplot2::scale_x_continuous(
      trans = x_axis_settings$trans,
      breaks = guide_breaks,
      labels = scales::label_number(big.mark = ","),
      expand = ggplot2::expansion(mult = c(0, 0.02))
    )

  attr(plot_object, "x_break_threshold") <- x_break_threshold
  attr(plot_object, "x_break_max") <- x_break_max
  attr(plot_object, "x_break_display_span") <- if (x_break_max > x_break_threshold) x_axis_settings$display_span else 0
  plot_object
}

plot_gem_target_count_bars <- function(gem_composition) {
  plot_data <- gem_composition
  gem_levels <- unique(sort_group_levels(plot_data$gem_group))
  plot_data$gem_group <- factor(
    plot_data$gem_group,
    levels = gem_levels
  )
  mean_total_cells <- mean(unique(plot_data$total_cells))
  reference_data <- data.frame(
    yintercept = mean_total_cells,
    reference_label = "Reference: mean total cells across gem groups"
  )

  ggplot2::ggplot(plot_data, ggplot2::aes(x = gem_group, y = n_cells, fill = target_class)) +
    ggplot2::geom_col(width = 0.72) +
    zero_pad_y_scale() +
    ggplot2::geom_hline(
      data = reference_data,
      ggplot2::aes(yintercept = yintercept, linetype = reference_label, colour = reference_label),
      inherit.aes = FALSE,
      linewidth = 0.5
    ) +
    ggplot2::scale_fill_manual(values = c(nontargeting = "#F58518", targeting = "#4C78A8")) +
    ggplot2::scale_linetype_manual(values = c(`Reference: mean total cells across gem groups` = "dashed"), name = NULL) +
    ggplot2::scale_colour_manual(values = c(`Reference: mean total cells across gem groups` = REFERENCE_RED), name = NULL) +
    ggplot2::labs(
      title = "Gem group composition by absolute cell counts",
      x = "Gem group",
      y = "Cell count",
      fill = NULL
    ) +
    base_qc_theme() +
    ggplot2::theme(axis.text.x = ggplot2::element_text(angle = 60, vjust = 1, hjust = 1, size = 7))
}

plot_gem_target_fraction_bars <- function(gem_composition) {
  plot_data <- gem_composition
  gem_levels <- unique(sort_group_levels(plot_data$gem_group))
  plot_data$gem_group <- factor(
    plot_data$gem_group,
    levels = gem_levels
  )
  targeting_fraction <- sum(plot_data$n_cells[plot_data$target_class == "targeting"]) / sum(plot_data$n_cells)
  reference_data <- data.frame(
    yintercept = targeting_fraction,
    reference_label = "Reference: overall targeting fraction"
  )

  ggplot2::ggplot(plot_data, ggplot2::aes(x = gem_group, y = fraction, fill = target_class)) +
    ggplot2::geom_col(width = 0.72) +
    ggplot2::geom_hline(
      data = reference_data,
      ggplot2::aes(yintercept = yintercept, linetype = reference_label, colour = reference_label),
      inherit.aes = FALSE,
      linewidth = 0.5
    ) +
    ggplot2::scale_fill_manual(values = c(nontargeting = "#F58518", targeting = "#4C78A8")) +
    ggplot2::scale_linetype_manual(values = c(`Reference: overall targeting fraction` = "dashed"), name = NULL) +
    ggplot2::scale_colour_manual(values = c(`Reference: overall targeting fraction` = REFERENCE_RED), name = NULL) +
    ggplot2::scale_y_continuous(
      labels = scales::label_percent(accuracy = 1),
      expand = ggplot2::expansion(mult = c(0, 0.02))
    ) +
    ggplot2::labs(
      title = "Gem group composition by targeting fraction",
      x = "Gem group",
      y = "Fraction of cells",
      fill = NULL
    ) +
    base_qc_theme() +
    ggplot2::theme(axis.text.x = ggplot2::element_text(angle = 60, vjust = 1, hjust = 1, size = 7))
}

plot_sorted_metric <- function(data, id_column, metric_column, title, y_label,
                               reference_label = NULL, n_labels = 10, log_y = FALSE) {
  plot_data <- data[order(data[[metric_column]], decreasing = FALSE), , drop = FALSE]
  plot_data$rank_position <- seq_len(nrow(plot_data))
  extreme_rows <- select_extreme_rows(plot_data, metric_column, n_extremes = n_labels)

  if (is.null(reference_label)) {
    plot_object <- ggplot2::ggplot(
      plot_data,
      ggplot2::aes(x = rank_position, y = .data[[metric_column]])
    ) +
      ggplot2::geom_point(alpha = 0.8, size = 1.3, colour = "#4C78A8") +
      ggplot2::labs(
        title = title,
        x = "Ranked feature index",
        y = y_label
      ) +
      base_qc_theme() +
      ggplot2::theme(legend.position = "none")
  } else {
    plot_data$reference_group <- ifelse(
      plot_data[[id_column]] == reference_label,
      "non-targeting reference",
      "other targets"
    )

    plot_object <- ggplot2::ggplot(
      plot_data,
      ggplot2::aes(x = rank_position, y = .data[[metric_column]], colour = reference_group)
    ) +
      ggplot2::geom_point(alpha = 0.8, size = 1.3) +
      ggplot2::scale_colour_manual(
        values = c(`other targets` = "#4C78A8", `non-targeting reference` = "#F58518")
      ) +
      ggplot2::labs(
        title = title,
        x = "Ranked feature index",
        y = y_label,
        colour = NULL
      ) +
      base_qc_theme()
  }

  if (log_y) {
    plot_object <- plot_object + ggplot2::scale_y_log10()
  }

  if (nrow(extreme_rows) > 0) {
    plot_object <- plot_object +
      ggplot2::geom_text(
        data = extreme_rows,
        ggplot2::aes(
          x = rank_position,
          y = .data[[metric_column]],
          label = .data[[id_column]]
        ),
        inherit.aes = FALSE,
        size = 2.4,
        check_overlap = TRUE,
        vjust = -0.4
      )
  }

  plot_object
}

plot_target_qc_scatter <- function(target_summary) {
  plot_data <- target_summary
  plot_data$reference_group <- ifelse(
    plot_data$gene == "non-targeting",
    "non-targeting reference",
    "other targets"
  )
  extreme_rows <- unique(rbind(
    select_extreme_rows(plot_data, "cells_per_guide", n_extremes = 5),
    select_extreme_rows(plot_data, "median_total_counts", n_extremes = 5)
  ))

  ggplot2::ggplot(
    plot_data,
    ggplot2::aes(x = cells_per_guide, y = median_total_counts, colour = median_mt_pct)
  ) +
    ggplot2::geom_point(alpha = 0.85, size = ifelse(plot_data$reference_group == "non-targeting reference", 2.6, 1.5)) +
    ggplot2::scale_colour_viridis_c(option = "C") +
    ggplot2::geom_text(
      data = extreme_rows,
      ggplot2::aes(label = gene),
      inherit.aes = TRUE,
      size = 2.4,
      check_overlap = TRUE,
      vjust = -0.5
    ) +
    ggplot2::labs(
      title = "Target-level QC: cells per guide vs median counts",
      x = "Cells per guide",
      y = "Median total counts",
      colour = "Median MT pct"
    ) +
    base_qc_theme()
}

plot_feature_gene_scatter <- function(feature_gene_meta, y_column, title, y_label, n_labels = 8,
                                      include_low_labels = TRUE, include_high_labels = TRUE) {
  plot_data <- feature_gene_meta
  if (!"target_gene_group" %in% names(plot_data)) {
    plot_data$target_gene_group <- "other genes"
  }
  plot_data$target_gene_group <- factor(
    plot_data$target_gene_group,
    levels = c("other genes", "sgRNA target genes")
  )
  extreme_rows <- select_extreme_rows(
    plot_data[plot_data$target_gene_group == "sgRNA target genes", , drop = FALSE],
    y_column,
    n_extremes = n_labels,
    include_low = include_low_labels,
    include_high = include_high_labels
  )

  ggplot2::ggplot(
    plot_data,
    ggplot2::aes(x = log10_mean_counts, y = .data[[y_column]])
  ) +
    ggplot2::geom_point(
      data = plot_data[plot_data$target_gene_group == "other genes", , drop = FALSE],
      ggplot2::aes(colour = target_gene_group),
      alpha = 0.50,
      size = 1.0
    ) +
    ggplot2::geom_point(
      data = plot_data[plot_data$target_gene_group == "sgRNA target genes", , drop = FALSE],
      ggplot2::aes(colour = target_gene_group),
      alpha = 0.75,
      size = 1.4
    ) +
    ggplot2::scale_colour_manual(values = c(`other genes` = "#B8B8B8", `sgRNA target genes` = "#E45756")) +
    ggplot2::geom_text(
      data = extreme_rows,
      ggplot2::aes(label = gene_name),
      inherit.aes = TRUE,
      size = 2.3,
      check_overlap = TRUE,
      vjust = -0.5
    ) +
    ggplot2::labs(
      title = title,
      x = "log10(mean counts + 1)",
      y = y_label,
      colour = NULL
    ) +
    base_qc_theme()
}

plot_feature_gene_fano_scatter <- function(feature_gene_meta, n_labels = 8) {
  main_plot <- plot_feature_gene_scatter(
    feature_gene_meta,
    y_column = "fano",
    title = "Feature gene variance / mean vs abundance",
    y_label = "Gene expression variance / mean",
    n_labels = n_labels
  )

  violin_data <- feature_gene_meta
  violin_data$perturbation_group <- ifelse(
    violin_data$target_gene_group == "sgRNA target genes",
    "perturb gene",
    "non-perturb gene"
  )
  violin_data$perturbation_group <- factor(
    violin_data$perturbation_group,
    levels = c("non-perturb gene", "perturb gene")
  )
  violin_group_counts <- as.data.frame(table(violin_data$perturbation_group), stringsAsFactors = FALSE)
  names(violin_group_counts) <- c("perturbation_group", "n")
  violin_ready_groups <- violin_group_counts$perturbation_group[violin_group_counts$n >= 2]
  violin_breaks_n <- 6
  y_axis_settings <- compute_tail_axis_settings(
    values = violin_data$fano,
    threshold_quantile = 0.99,
    tail_fraction = 0.35,
    base_breaks = c(0, 1, 2, 5, 10, 20, 40, 80, 120, 160),
    rounding_base = 20
  )
  violin_threshold <- y_axis_settings$threshold
  violin_breaks <- y_axis_settings$breaks
  violin_label_breaks <- select_lower_focused_breaks(violin_breaks, max_labels = 5)
  violin_label_function <- make_selected_break_labels(violin_label_breaks, accuracy = 0.1)
  violin_axis_labels <- violin_label_function(violin_breaks)

  inset_plot <- ggplot2::ggplot(
    violin_data,
    ggplot2::aes(x = perturbation_group, y = fano, fill = perturbation_group)
  ) +
    ggplot2::geom_violin(
      data = violin_data[violin_data$perturbation_group %in% violin_ready_groups, , drop = FALSE],
      scale = "width",
      colour = NA,
      alpha = 0.85,
      width = 0.9
    ) +
    ggplot2::geom_boxplot(width = 0.18, outlier.shape = NA, fill = "white", colour = "black", linewidth = 0.3) +
    ggplot2::scale_fill_manual(values = c(`non-perturb gene` = "#B8B8B8", `perturb gene` = "#E45756")) +
    ggplot2::scale_y_continuous(
      trans = y_axis_settings$trans,
      breaks = violin_breaks,
      labels = violin_label_function,
      expand = ggplot2::expansion(mult = c(0, 0.02))
    ) +
    ggplot2::labs(title = "Gene expression variance / mean distribution", x = NULL, y = NULL) +
    ggplot2::guides(fill = "none") +
    ggplot2::theme_classic(base_size = 7) +
    ggplot2::theme(
      legend.position = "none",
      axis.text.x = ggplot2::element_text(size = 6),
      axis.text.y = ggplot2::element_text(size = 5.5),
      plot.title = ggplot2::element_text(face = "bold", size = 8),
      plot.margin = ggplot2::margin(2, 4, 2, 2)
    )

  if (requireNamespace("patchwork", quietly = TRUE)) {
    combined_plot <- main_plot +
      patchwork::inset_element(
        inset_plot,
        left = 0.03,
        bottom = 0.54,
        right = 0.40,
        top = 0.97,
        align_to = "panel"
      )
    attr(combined_plot, "has_violin_inset") <- TRUE
    attr(combined_plot, "violin_groups") <- levels(violin_data$perturbation_group)
    attr(combined_plot, "violin_threshold") <- violin_threshold
    attr(combined_plot, "violin_tail_compressed") <- TRUE
    attr(combined_plot, "violin_has_legend") <- FALSE
    attr(combined_plot, "inset_title") <- "Gene expression variance / mean distribution"
    attr(combined_plot, "inset_position") <- "left-top"
    attr(combined_plot, "violin_breaks_n") <- violin_breaks_n
    attr(combined_plot, "violin_breaks") <- violin_breaks
    attr(combined_plot, "violin_label_breaks") <- violin_label_breaks
    attr(combined_plot, "violin_axis_labels") <- violin_axis_labels
    return(combined_plot)
  }

  combined_plot <- main_plot +
    ggplot2::annotation_custom(
      ggplot2::ggplotGrob(inset_plot),
      xmin = 1.35,
      xmax = 2.30,
      ymin = stats::quantile(feature_gene_meta$fano, 0.55, na.rm = TRUE),
      ymax = stats::quantile(feature_gene_meta$fano, 0.98, na.rm = TRUE)
    )
  attr(combined_plot, "has_violin_inset") <- TRUE
  attr(combined_plot, "violin_groups") <- levels(violin_data$perturbation_group)
  attr(combined_plot, "violin_threshold") <- violin_threshold
  attr(combined_plot, "violin_tail_compressed") <- TRUE
  attr(combined_plot, "violin_has_legend") <- FALSE
  attr(combined_plot, "inset_title") <- "Gene expression variance / mean distribution"
  attr(combined_plot, "inset_position") <- "left-top"
  attr(combined_plot, "violin_breaks_n") <- violin_breaks_n
  attr(combined_plot, "violin_breaks") <- violin_breaks
  attr(combined_plot, "violin_label_breaks") <- violin_label_breaks
  attr(combined_plot, "violin_axis_labels") <- violin_axis_labels
  combined_plot
}

read_meta_qc_inputs <- function(cell_meta_path, gene_meta_path = NULL) {
  inputs <- list(
    cell_meta = readr::read_tsv(cell_meta_path, show_col_types = FALSE, progress = FALSE),
    gene_meta = NULL
  )

  if (!is.null(gene_meta_path) && nzchar(gene_meta_path)) {
    inputs$gene_meta <- readr::read_tsv(gene_meta_path, show_col_types = FALSE, progress = FALSE)
  }

  inputs
}

prepare_meta_qc_data <- function(cell_meta, gene_meta = NULL, cell_columns = list(), gene_columns = list()) {
  standardized_cell_meta <- standardize_cell_columns(cell_meta, cell_columns)
  prepared_cell_meta <- prepare_cell_metadata(standardized_cell_meta)

  standardized_gene_meta <- NULL
  prepared_feature_gene_meta <- NULL
  if (!is.null(gene_meta)) {
    standardized_gene_meta <- standardize_gene_columns(gene_meta, gene_columns)
    if (all(c("gene_name", "mean_counts") %in% names(standardized_gene_meta))) {
      prepared_feature_gene_meta <- prepare_feature_gene_metadata(standardized_gene_meta)
    }
  }

  if (!is.null(prepared_feature_gene_meta)) {
    feature_target_genes <- sort(unique(
      prepared_cell_meta$gene[
        prepared_cell_meta$gene != "non-targeting" & !is.na(prepared_cell_meta$gene)
      ]
    ))
    prepared_feature_gene_meta <- annotate_feature_target_genes(prepared_feature_gene_meta, feature_target_genes)
  }

  layer_status <- list(
    cell = check_cell_level_requirements(standardized_cell_meta),
    gem_group = check_gem_level_requirements(standardized_cell_meta),
    guide = check_guide_level_requirements(standardized_cell_meta),
    target = check_target_level_requirements(standardized_cell_meta),
    feature_gene = check_feature_gene_level_requirements(standardized_gene_meta)
  )

  list(
    cell_meta = prepared_cell_meta,
    gene_meta = standardized_gene_meta,
    feature_gene_meta = prepared_feature_gene_meta,
    layer_status = layer_status,
    column_mapping = list(
      cell = merge_column_mapping(default_cell_columns(), cell_columns),
      gene = merge_column_mapping(default_gene_columns(), gene_columns)
    )
  )
}

run_meta_qc <- function(cell_meta_path,
                        gene_meta_path = NULL,
                        outdir,
                        dataset_label = "",
                        cell_columns = list(),
                        gene_columns = list(),
                        cutoffs = list(),
                        axis_options = list(),
                        plot_options = list(),
                        runtime = validate_runtime(),
                        message_progress = TRUE) {
  dir.create(outdir, recursive = TRUE, showWarnings = FALSE)
  dir.create(file.path(outdir, "tables"), recursive = TRUE, showWarnings = FALSE)

  if (message_progress) {
    message("Reading metadata tables...")
  }

  inputs <- read_meta_qc_inputs(cell_meta_path, gene_meta_path)
  prepared <- prepare_meta_qc_data(
    cell_meta = inputs$cell_meta,
    gene_meta = inputs$gene_meta,
    cell_columns = cell_columns,
    gene_columns = gene_columns
  )

  prepared_cell_meta <- prepared$cell_meta
  prepared_feature_gene_meta <- prepared$feature_gene_meta
  layer_status <- prepared$layer_status

  summaries <- list()
  outliers <- list()
  thresholds <- data.frame(metric = character(), value = numeric(), stringsAsFactors = FALSE)
  plot_objects <- list()

  table_paths <- list(
    mt_consistency = file.path(outdir, "tables", "mt_consistency_check.tsv"),
    gem_group_summary = file.path(outdir, "tables", "gem_group_summary.tsv"),
    gem_group_composition = file.path(outdir, "tables", "gem_group_composition.tsv"),
    guide_summary = file.path(outdir, "tables", "guide_summary.tsv"),
    feature_gene_summary = file.path(outdir, "tables", "feature_gene_summary.tsv"),
    feature_gene_outliers = file.path(outdir, "tables", "feature_gene_outliers.tsv"),
    thresholds = file.path(outdir, "tables", "thresholds.tsv")
  )
  plot_paths <- list(
    cell_png = file.path(outdir, "cell_qc_overview.png"),
    cell_pdf = file.path(outdir, "cell_qc_overview.pdf"),
    gem_group_png = file.path(outdir, "gem_group_qc_overview.png"),
    gem_group_pdf = file.path(outdir, "gem_group_qc_overview.pdf"),
    guide_png = file.path(outdir, "guide_qc_overview.png"),
    guide_pdf = file.path(outdir, "guide_qc_overview.pdf"),
    feature_gene_png = file.path(outdir, "feature_gene_qc_overview.png"),
    feature_gene_pdf = file.path(outdir, "feature_gene_qc_overview.pdf")
  )

  mt_consistency <- NULL
  if (all(is.finite(prepared_cell_meta$pct_mt_pre)) &&
      all(is.finite(prepared_cell_meta$UMI_count)) &&
      all(is.finite(prepared_cell_meta$mt_counts_pre))) {
    mt_consistency <- check_mt_consistency(prepared_cell_meta)
    readr::write_tsv(mt_consistency, table_paths$mt_consistency)
    if (message_progress) {
      message(
        sprintf(
          "MT consistency check: mean abs delta = %.4f, median abs delta = %.4f, max abs delta = %.4f",
          mt_consistency$value[mt_consistency$metric == "mean_abs_delta"],
          mt_consistency$value[mt_consistency$metric == "median_abs_delta"],
          mt_consistency$value[mt_consistency$metric == "max_abs_delta"]
        )
      )
    }
  }

  if (layer_status$cell$can_run) {
    cell_count_thresholds <- compute_threshold_lines(prepared_cell_meta$counts, probs = c(0.05, 0.95))
    thresholds <- rbind(
      thresholds,
      data.frame(
        metric = c("cell_total_counts_q05", "cell_total_counts_q95"),
        value = as.numeric(cell_count_thresholds),
        stringsAsFactors = FALSE
      )
    )
    cell_plots <- list(
      plot_count_depth_histogram(prepared_cell_meta, cutoff = 1500),
      plot_n_genes_histogram(prepared_cell_meta, cutoff = 300),
      plot_rank_vs_count_depth(prepared_cell_meta),
      plot_n_genes_vs_count_depth(prepared_cell_meta, count_cutoff = 1500, gene_cutoff = 300)
    )
    plot_objects$cell <- save_plot_collection(
      cell_plots,
      out_base = file.path(outdir, "cell_qc_overview"),
      ncol = 2,
      width = 15,
      height = 12,
      title = format_overview_title("Cell-level QC", dataset_label = dataset_label)
    )
    layer_status$cell$completed <- TRUE
    layer_status$cell$skipped <- FALSE
  }

  if (layer_status$gem_group$can_run) {
    gem_summary <- summarise_gem_groups(prepared_cell_meta)
    gem_composition <- summarise_gem_composition(prepared_cell_meta)
    summaries$gem_summary <- gem_summary
    summaries$gem_composition <- gem_composition
    write_table(gem_summary, table_paths$gem_group_summary)
    write_table(gem_composition, table_paths$gem_group_composition)
    plot_objects$gem_group <- save_plot_collection(
      list(
        plot_gem_target_count_bars(gem_composition),
        plot_gem_target_fraction_bars(gem_composition)
      ),
      out_base = file.path(outdir, "gem_group_qc_overview"),
      ncol = 2,
      width = 16.5,
      height = 7,
      title = format_overview_title("Gem-group QC", dataset_label = dataset_label),
      collect_guides = TRUE,
      legend_position = "bottom"
    )
    layer_status$gem_group$completed <- TRUE
    layer_status$gem_group$skipped <- FALSE
  }

  target_summary <- NULL
  if (layer_status$guide$can_run) {
    guide_summary <- summarise_guides(prepared_cell_meta)
    summaries$guide_summary <- guide_summary
    write_table(guide_summary, table_paths$guide_summary)
    plot_objects$guide <- save_plot_collection(
      list(
        plot_guide_cells_histogram(guide_summary, cutoff = 20),
        plot_guide_qc_scatter(guide_summary)
      ),
      out_base = file.path(outdir, "guide_qc_overview"),
      ncol = 2,
      width = 16,
      height = 7,
      title = format_overview_title("sgRNA guide QC", dataset_label = dataset_label)
    )
    layer_status$guide$completed <- TRUE
    layer_status$guide$skipped <- FALSE
  }

  if (layer_status$target$can_run) {
    target_summary <- summarise_targets(prepared_cell_meta)
    layer_status$target$completed <- TRUE
    layer_status$target$skipped <- FALSE
  }

  if (!is.null(prepared_feature_gene_meta) && layer_status$feature_gene$can_run) {
    feature_gene_summary <- prepared_feature_gene_meta
    feature_gene_plots <- list()
    feature_gene_metric_columns <- character()
    has_usable_fano <- any(is.finite(feature_gene_summary$fano))
    has_usable_detection <- any(is.finite(feature_gene_summary$detection_rate))

    summaries$feature_gene_summary <- feature_gene_summary
    write_table(feature_gene_summary, table_paths$feature_gene_summary)

    if (all(c("fano", "log10_mean_counts") %in% names(feature_gene_summary)) && has_usable_fano) {
      feature_gene_plots[[length(feature_gene_plots) + 1]] <- plot_feature_gene_fano_scatter(feature_gene_summary)
      feature_gene_metric_columns <- c(feature_gene_metric_columns, "fano")
    }
    if (all(c("detection_rate", "log10_mean_counts") %in% names(feature_gene_summary)) && has_usable_detection) {
      feature_gene_plots[[length(feature_gene_plots) + 1]] <- plot_feature_gene_scatter(
        feature_gene_summary,
        "detection_rate",
        "Feature gene detection rate vs abundance",
        "Gene detection rate (%)",
        n_labels = 6,
        include_high_labels = FALSE
      )
      feature_gene_metric_columns <- c(feature_gene_metric_columns, "detection_rate")
    }

    if (length(feature_gene_metric_columns) > 0) {
      feature_gene_outliers <- collect_outliers(
        feature_gene_summary,
        id_column = "gene_name",
        metric_columns = feature_gene_metric_columns,
        n_extremes = 8
      )
      outliers$feature_gene_outliers <- feature_gene_outliers
      write_table(feature_gene_outliers, table_paths$feature_gene_outliers)
      plot_objects$feature_gene <- save_plot_collection(
        feature_gene_plots,
        out_base = file.path(outdir, "feature_gene_qc_overview"),
        ncol = 2,
        width = 15,
        height = 7,
        title = format_overview_title("Feature gene QC", dataset_label = dataset_label)
      )
      layer_status$feature_gene$completed <- TRUE
      layer_status$feature_gene$skipped <- FALSE
    }
  }

  if (nrow(thresholds) > 0) {
    write_table(thresholds, table_paths$thresholds)
  }

  session_lines <- c(
    sprintf("patchwork_available\t%s", runtime$has_patchwork),
    sprintf("cells\t%d", nrow(prepared_cell_meta)),
    sprintf("gem_groups\t%d", dplyr::n_distinct(prepared_cell_meta$gem_group)),
    sprintf("sgID_AB\t%d", dplyr::n_distinct(prepared_cell_meta$sgID_AB, na.rm = TRUE)),
    sprintf("perturbation_targets\t%d", if (is.null(target_summary)) 0 else nrow(target_summary)),
    sprintf("feature_genes_in_matrix\t%d", if (is.null(prepared_feature_gene_meta)) 0 else nrow(prepared_feature_gene_meta))
  )
  layer_lines <- unlist(lapply(
    names(layer_status),
    function(layer_name) {
      status <- layer_status[[layer_name]]
      c(
        sprintf("layer_%s_status\t%s", layer_name, if (status$completed) "completed" else "skipped"),
        sprintf("layer_%s_reason\t%s", layer_name, ifelse(is.null(status$skip_reason), "", status$skip_reason))
      )
    }
  ))

  run_summary_path <- file.path(outdir, "run_summary.txt")
  writeLines(c(session_lines, layer_lines), run_summary_path)
  if (message_progress) {
    message("QC report generation completed.")
  }

  list(
    summaries = summaries,
    outliers = outliers,
    thresholds = thresholds,
    plot_paths = plot_paths,
    table_paths = c(table_paths, list(run_summary = run_summary_path)),
    plot_objects = plot_objects,
    runtime_info = list(
      has_patchwork = runtime$has_patchwork,
      mt_consistency = mt_consistency,
      column_mapping = prepared$column_mapping
    ),
    layer_status = layer_status
  )
}

run_rpe1_meta_qc <- function(cell_meta_path, gene_meta_path, outdir,
                             runtime = validate_runtime(), message_progress = TRUE,
                             dataset_label = "") {
  run_meta_qc(
    cell_meta_path = cell_meta_path,
    gene_meta_path = gene_meta_path,
    outdir = outdir,
    dataset_label = dataset_label,
    runtime = runtime,
    message_progress = message_progress
  )
}

collect_outliers <- function(data, id_column, metric_columns, n_extremes = 8) {
  outlier_rows <- lapply(
    metric_columns,
    function(metric_column) {
      rows <- select_extreme_rows(data, metric_column, n_extremes = n_extremes)
      rows$outlier_metric <- metric_column
      rows
    }
  )

  combined <- do.call(rbind, outlier_rows)
  combined[order(combined[[id_column]], combined$outlier_metric), , drop = FALSE]
}

render_plot_grid <- function(plot_list, ncol = 2, title = NULL) {
  total_plots <- length(plot_list)
  if (total_plots == 0) {
    stop("No plots supplied for rendering.", call. = FALSE)
  }

  nrow_layout <- ceiling(total_plots / ncol)
  title_rows <- if (is.null(title)) 0 else 1
  layout_heights <- if (title_rows == 1) {
    grid::unit.c(grid::unit(0.6, "in"), grid::unit(rep(1, nrow_layout), "null"))
  } else {
    grid::unit(rep(1, nrow_layout), "null")
  }

  grid::grid.newpage()
  grid::pushViewport(grid::viewport(layout = grid::grid.layout(nrow_layout + title_rows, ncol, heights = layout_heights)))

  if (!is.null(title)) {
    grid::grid.text(
      label = title,
      vp = grid::viewport(layout.pos.row = 1, layout.pos.col = seq_len(ncol)),
      y = grid::unit(0.5, "npc"),
      gp = grid::gpar(fontsize = 14, fontface = "bold")
    )
  }

  for (plot_index in seq_along(plot_list)) {
    row_position <- ceiling(plot_index / ncol) + title_rows
    col_position <- ((plot_index - 1) %% ncol) + 1
    print(
      plot_list[[plot_index]],
      vp = grid::viewport(layout.pos.row = row_position, layout.pos.col = col_position)
    )
  }
}

save_plot_collection <- function(plot_list, out_base, ncol = 2, width = 14, height = 10, title = NULL,
                                 collect_guides = FALSE, legend_position = "top") {
  runtime <- validate_runtime()

  if (runtime$has_patchwork) {
    combined_plot <- patchwork::wrap_plots(plotlist = plot_list, ncol = ncol)
    if (collect_guides) {
      combined_plot <- combined_plot + patchwork::plot_layout(guides = "collect")
    }
    if (!is.null(title)) {
      combined_plot <- combined_plot + patchwork::plot_annotation(title = title)
    }
    combined_plot <- combined_plot & ggplot2::theme(legend.position = legend_position)

    ggplot2::ggsave(
      filename = paste0(out_base, ".png"),
      plot = combined_plot,
      width = width,
      height = height,
      dpi = 300
    )
    ggplot2::ggsave(
      filename = paste0(out_base, ".pdf"),
      plot = combined_plot,
      width = width,
      height = height
    )
    return(invisible(combined_plot))
  }

  grDevices::png(
    filename = paste0(out_base, ".png"),
    width = width,
    height = height,
    units = "in",
    res = 300
  )
  render_plot_grid(plot_list, ncol = ncol, title = title)
  grDevices::dev.off()

  grDevices::pdf(
    file = paste0(out_base, ".pdf"),
    width = width,
    height = height
  )
  render_plot_grid(plot_list, ncol = ncol, title = title)
  grDevices::dev.off()

  invisible(NULL)
}

write_table <- function(data, path) {
  readr::write_tsv(data, path)
}
