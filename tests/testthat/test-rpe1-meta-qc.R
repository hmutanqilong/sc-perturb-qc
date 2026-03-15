source(file.path("..", "..", "R", "rpe1_meta_qc_utils.R"))

library(testthat)

test_that("prepare_cell_metadata derives key QC fields", {
  cell_meta <- data.frame(
    cell_barcode = c("cell1", "cell2", "cell3"),
    gem_group = c("1", "1", "2"),
    gene = c("non-targeting", "GENE1", "GENE1"),
    sgID_AB = c("nt_1", "g1_a", "g1_b"),
    total_counts = c(100, 300, 200),
    pct_mt_pre = c(2, 4, 6),
    mitopercent = c(0.02, 0.04, 0.06),
    UMI_count = c(100, 300, 200),
    mt_counts_pre = c(2, 12, 12),
    n_genes_by_counts = c(10, 30, 20),
    stringsAsFactors = FALSE
  )

  prepared <- prepare_cell_metadata(cell_meta)

  expect_equal(prepared$counts, c(100, 300, 200))
  expect_equal(prepared$mt_pct, c(2, 4, 6))
  expect_equal(prepared$cell_rank, c(3L, 1L, 2L))
  expect_equal(prepared$target_class, c("nontargeting", "targeting", "targeting"))
})

test_that("summarise_gem_groups keeps target and nontargeting counts plus medians", {
  cell_meta <- data.frame(
    cell_barcode = paste0("cell", 1:6),
    gem_group = c("1", "1", "1", "2", "2", "2"),
    gene = c("non-targeting", "GENE1", "GENE2", "non-targeting", "GENE1", "GENE1"),
    sgID_AB = c("nt_1", "g1_a", "g2_a", "nt_2", "g1_a", "g1_b"),
    total_counts = c(100, 200, 300, 50, 150, 250),
    pct_mt_pre = c(2, 3, 4, 5, 6, 7),
    mitopercent = c(0.02, 0.03, 0.04, 0.05, 0.06, 0.07),
    UMI_count = c(100, 200, 300, 50, 150, 250),
    mt_counts_pre = c(2, 6, 12, 3, 9, 18),
    n_genes_by_counts = c(10, 20, 30, 8, 18, 28),
    stringsAsFactors = FALSE
  )

  prepared <- prepare_cell_metadata(cell_meta)
  gem_summary <- summarise_gem_groups(prepared)

  gem1 <- gem_summary[gem_summary$gem_group == "1", ]
  gem2 <- gem_summary[gem_summary$gem_group == "2", ]

  expect_equal(gem1$n_cells, 3L)
  expect_equal(gem1$n_nontargeting_cells, 1L)
  expect_equal(gem1$n_targeting_cells, 2L)
  expect_equal(gem1$median_total_counts, 200)
  expect_equal(gem2$median_mt_pct, 6)
})

test_that("summarise_targets computes cells per guide from gene-level groups", {
  cell_meta <- data.frame(
    cell_barcode = paste0("cell", 1:7),
    gem_group = c("1", "1", "1", "2", "2", "3", "3"),
    gene = c("GENE1", "GENE1", "GENE1", "GENE1", "GENE2", "non-targeting", "non-targeting"),
    sgID_AB = c("g1_a", "g1_a", "g1_b", "g1_b", "g2_a", "nt_1", "nt_2"),
    total_counts = c(100, 200, 300, 400, 500, 600, 700),
    pct_mt_pre = c(2, 3, 4, 5, 6, 7, 8),
    mitopercent = c(0.02, 0.03, 0.04, 0.05, 0.06, 0.07, 0.08),
    UMI_count = c(100, 200, 300, 400, 500, 600, 700),
    mt_counts_pre = c(2, 6, 12, 20, 30, 42, 56),
    n_genes_by_counts = c(10, 20, 30, 40, 50, 60, 70),
    stringsAsFactors = FALSE
  )

  prepared <- prepare_cell_metadata(cell_meta)
  target_summary <- summarise_targets(prepared)

  gene1 <- target_summary[target_summary$gene == "GENE1", ]
  nt <- target_summary[target_summary$gene == "non-targeting", ]

  expect_equal(gene1$n_cells, 4L)
  expect_equal(gene1$n_guides, 2L)
  expect_equal(gene1$cells_per_guide, 2)
  expect_equal(nt$n_cells, 2L)
  expect_equal(nt$n_guides, 2L)
  expect_equal(nt$cells_per_guide, 1)
})

test_that("plot_histogram_with_inset adds a left-tail inset annotation", {
  values <- c(10, 11, 12, 15, 16, 20, 30, 35, 100, 150)

  plot_obj <- plot_histogram_with_inset(
    values = values,
    x_label = "Counts",
    title = "Counts distribution",
    inset_quantile = 0.1,
    threshold_lines = c(12, 120)
  )

  expect_true(inherits(plot_obj, "ggplot") || inherits(plot_obj, "patchwork"))
})

test_that("cell-level count depth histogram uses a fixed 1500 cutoff and classic axes", {
  cell_meta <- prepare_cell_metadata(data.frame(
    cell_barcode = paste0("cell", 1:5),
    gem_group = c("1", "1", "1", "1", "1"),
    gene = c("GENE1", "GENE1", "GENE1", "GENE1", "GENE1"),
    sgID_AB = c("g1", "g1", "g1", "g1", "g1"),
    total_counts = c(1200, 1400, 1500, 1800, 2200),
    pct_mt_pre = c(2, 3, 4, 5, 6),
    mitopercent = c(0.02, 0.03, 0.04, 0.05, 0.06),
    UMI_count = c(1200, 1400, 1500, 1800, 2200),
    mt_counts_pre = c(24, 42, 60, 90, 132),
    n_genes_by_counts = c(200, 220, 300, 350, 400),
    stringsAsFactors = FALSE
  ))

  plot_obj <- plot_count_depth_histogram(cell_meta)

  vline_values <- unlist(lapply(
    Filter(function(layer) inherits(layer$geom, "GeomVline"), plot_obj$layers),
    function(layer) layer$data$xintercept
  ))

  if (inherits(plot_obj, "patchwork")) {
    main_plot <- plot_obj$patches$plots[[1]]
  } else {
    main_plot <- plot_obj
  }

  expect_true(inherits(plot_obj, "ggplot") || inherits(plot_obj, "patchwork"))
  expect_true(any(abs(vline_values - 1500) < 1e-8))
  expect_equal(main_plot$labels$x, "Count depth (total_counts)")
  expect_equal(main_plot$labels$y, "Frequency")
  expect_equal(main_plot$theme$axis.line.x$colour, "black")
  expect_equal(main_plot$theme$axis.line.y$colour, "black")
  expect_true(is.null(main_plot$coordinates$clip) || main_plot$coordinates$clip != "off")
  expect_equal(main_plot$layers[[1]]$aes_params$fill, "#1f77b4")
  expect_equal(main_plot$layers[[1]]$aes_params$colour, "#1f77b4")
  expect_true(any(vapply(
    Filter(function(layer) inherits(layer$geom, "GeomText"), main_plot$layers),
    function(layer) any(grepl("1,500", layer$data$label)),
    logical(1)
  )))
})

test_that("cell-level number of genes histogram uses the 300 cutoff", {
  cell_meta <- prepare_cell_metadata(data.frame(
    cell_barcode = paste0("cell", 1:4),
    gem_group = c("1", "1", "1", "1"),
    gene = c("GENE1", "GENE1", "GENE1", "GENE1"),
    sgID_AB = c("g1", "g1", "g1", "g1"),
    total_counts = c(1200, 1600, 2000, 2400),
    pct_mt_pre = c(2, 3, 4, 5),
    mitopercent = c(0.02, 0.03, 0.04, 0.05),
    UMI_count = c(1200, 1600, 2000, 2400),
    mt_counts_pre = c(24, 48, 80, 120),
    n_genes_by_counts = c(150, 300, 420, 500),
    stringsAsFactors = FALSE
  ))

  plot_obj <- plot_n_genes_histogram(cell_meta)
  vline_values <- unlist(lapply(Filter(function(layer) inherits(layer$geom, "GeomVline"), plot_obj$layers), function(layer) layer$data$xintercept))

  expect_true(any(abs(vline_values - 300) < 1e-8))
  expect_equal(plot_obj$labels$x, "Number of genes")
  expect_equal(plot_obj$labels$y, "Frequency")
  expect_equal(plot_obj$layers[[1]]$aes_params$fill, "#1f77b4")
  expect_equal(plot_obj$layers[[1]]$aes_params$colour, "#1f77b4")
})

test_that("barcode rank plot logs only the y axis", {
  cell_meta <- prepare_cell_metadata(data.frame(
    cell_barcode = paste0("cell", 1:4),
    gem_group = c("1", "1", "1", "1"),
    gene = c("GENE1", "GENE1", "GENE1", "GENE1"),
    sgID_AB = c("g1", "g1", "g1", "g1"),
    total_counts = c(1200, 1600, 2000, 2400),
    pct_mt_pre = c(2, 3, 4, 5),
    mitopercent = c(0.02, 0.03, 0.04, 0.05),
    UMI_count = c(1200, 1600, 2000, 2400),
    mt_counts_pre = c(24, 48, 80, 120),
    n_genes_by_counts = c(150, 300, 420, 500),
    stringsAsFactors = FALSE
  ))

  plot_obj <- plot_rank_vs_count_depth(cell_meta)

  expect_true(inherits(plot_obj$scales$get_scales("y"), "ScaleContinuousPosition"))
  expect_match(class(plot_obj$scales$get_scales("y")$trans)[1], "transform")
  expect_equal(plot_obj$scales$get_scales("x")$trans$name, "identity")
  expect_equal(plot_obj$scales$get_scales("y")$trans$name, "log-10")
  expect_true(length(plot_obj$scales$get_scales("y")$minor_breaks) > 0)
  y_labels <- plot_obj$scales$get_scales("y")$labels(c(1e3, 1e4))
  expect_true(is.expression(y_labels))
  expect_match(paste(deparse(y_labels[[1]]), collapse = ""), "10\\^3")
  expect_match(paste(deparse(y_labels[[2]]), collapse = ""), "10\\^4")
  expect_s3_class(plot_obj$theme$panel.grid.major.y, "element_blank")
  expect_s3_class(plot_obj$theme$panel.grid.minor.y, "element_blank")
  expect_equal(plot_obj$labels$y, "Count depth (total_counts)")
})

test_that("number of genes versus count depth scatter colors points by pct_mt_pre and adds both cutoffs", {
  cell_meta <- prepare_cell_metadata(data.frame(
    cell_barcode = paste0("cell", 1:4),
    gem_group = c("1", "1", "1", "1"),
    gene = c("GENE1", "GENE1", "GENE1", "GENE1"),
    sgID_AB = c("g1", "g1", "g1", "g1"),
    total_counts = c(1200, 1600, 2000, 2400),
    pct_mt_pre = c(2, 3, 4, 5),
    mitopercent = c(0.02, 0.03, 0.04, 0.05),
    UMI_count = c(1200, 1600, 2000, 2400),
    mt_counts_pre = c(24, 48, 80, 120),
    n_genes_by_counts = c(150, 300, 420, 500),
    stringsAsFactors = FALSE
  ))

  plot_obj <- plot_n_genes_vs_count_depth(cell_meta)
  geom_classes <- vapply(plot_obj$layers, function(layer) class(layer$geom)[1], character(1))
  vline_values <- unlist(lapply(Filter(function(layer) inherits(layer$geom, "GeomVline"), plot_obj$layers), function(layer) layer$data$xintercept))
  hline_values <- unlist(lapply(Filter(function(layer) inherits(layer$geom, "GeomHline"), plot_obj$layers), function(layer) layer$data$yintercept))

  expect_true("GeomPoint" %in% geom_classes)
  expect_true(any(abs(vline_values - 1500) < 1e-8))
  expect_true(any(abs(hline_values - 300) < 1e-8))
  expect_equal(rlang::as_label(plot_obj$mapping$colour), "mt_pct")
  expect_equal(plot_obj$labels$x, "Count depth (total_counts)")
  expect_equal(plot_obj$labels$y, "Number of genes")
})

test_that("gem-group absolute count bars follow gem_group numeric order and add a global mean reference line", {
  cell_meta <- prepare_cell_metadata(data.frame(
    cell_barcode = paste0("cell", 1:6),
    gem_group = c("10", "2", "2", "1", "10", "1"),
    gene = c("GENE1", "GENE1", "non-targeting", "GENE2", "non-targeting", "GENE2"),
    sgID_AB = c("g1", "g1", "nt1", "g2", "nt2", "g2"),
    total_counts = c(100, 200, 300, 400, 500, 600),
    pct_mt_pre = c(2, 3, 4, 5, 6, 7),
    mitopercent = c(0.02, 0.03, 0.04, 0.05, 0.06, 0.07),
    UMI_count = c(100, 200, 300, 400, 500, 600),
    mt_counts_pre = c(2, 6, 12, 20, 30, 42),
    n_genes_by_counts = c(10, 20, 30, 40, 50, 60),
    stringsAsFactors = FALSE
  ))

  gem_composition <- summarise_gem_composition(cell_meta)
  plot_obj <- plot_gem_target_count_bars(gem_composition)
  hline_values <- unlist(lapply(
    Filter(function(layer) inherits(layer$geom, "GeomHline"), plot_obj$layers),
    function(layer) layer$data$yintercept
  ))
  x_levels <- levels(plot_obj$data$gem_group)

  expect_equal(x_levels, c("1", "2", "10"))
  expect_equal(unname(hline_values), 2)
  expect_equal(plot_obj$layers[[1]]$aes_params$width, 0.72)
  expect_equal(rlang::as_label(plot_obj$layers[[2]]$mapping$colour), "reference_label")
  expect_equal(rlang::as_label(plot_obj$layers[[2]]$mapping$linetype), "reference_label")
  expect_equal(plot_obj$theme$axis.text.x$angle, 60)
  expect_equal(plot_obj$theme$axis.text.x$size, 7)
  expect_equal(rlang::as_label(plot_obj$layers[[2]]$mapping$linetype), "reference_label")
})

test_that("gem-group fraction bars follow gem_group numeric order and add the global targeting fraction reference line", {
  cell_meta <- prepare_cell_metadata(data.frame(
    cell_barcode = paste0("cell", 1:6),
    gem_group = c("10", "2", "2", "1", "10", "1"),
    gene = c("GENE1", "GENE1", "non-targeting", "GENE2", "non-targeting", "GENE2"),
    sgID_AB = c("g1", "g1", "nt1", "g2", "nt2", "g2"),
    total_counts = c(100, 200, 300, 400, 500, 600),
    pct_mt_pre = c(2, 3, 4, 5, 6, 7),
    mitopercent = c(0.02, 0.03, 0.04, 0.05, 0.06, 0.07),
    UMI_count = c(100, 200, 300, 400, 500, 600),
    mt_counts_pre = c(2, 6, 12, 20, 30, 42),
    n_genes_by_counts = c(10, 20, 30, 40, 50, 60),
    stringsAsFactors = FALSE
  ))

  gem_composition <- summarise_gem_composition(cell_meta)
  plot_obj <- plot_gem_target_fraction_bars(gem_composition)
  hline_values <- unlist(lapply(
    Filter(function(layer) inherits(layer$geom, "GeomHline"), plot_obj$layers),
    function(layer) layer$data$yintercept
  ))
  x_levels <- levels(plot_obj$data$gem_group)

  expect_equal(x_levels, c("1", "2", "10"))
  expect_equal(unname(hline_values), 4 / 6)
  expect_equal(plot_obj$layers[[1]]$aes_params$width, 0.72)
  expect_equal(rlang::as_label(plot_obj$layers[[2]]$mapping$colour), "reference_label")
  expect_equal(rlang::as_label(plot_obj$layers[[2]]$mapping$linetype), "reference_label")
  expect_equal(plot_obj$theme$axis.text.x$angle, 60)
  expect_equal(plot_obj$theme$axis.text.x$size, 7)
  expect_equal(rlang::as_label(plot_obj$layers[[2]]$mapping$linetype), "reference_label")
})

test_that("guide summaries are computed at sgID_AB level with nontargeting highlighting", {
  cell_meta <- prepare_cell_metadata(data.frame(
    cell_barcode = paste0("cell", 1:8),
    gem_group = c("1", "1", "1", "1", "2", "2", "2", "2"),
    gene = c("GENE1", "GENE1", "GENE1", "non-targeting", "GENE2", "GENE2", "non-targeting", "non-targeting"),
    sgID_AB = c("g1_a", "g1_a", "g1_b", "nt_1", "g2_a", "g2_a", "nt_2", "nt_2"),
    total_counts = c(100, 200, 300, 400, 500, 600, 700, 800),
    pct_mt_pre = c(2, 3, 4, 5, 6, 7, 8, 9),
    mitopercent = c(0.02, 0.03, 0.04, 0.05, 0.06, 0.07, 0.08, 0.09),
    UMI_count = c(100, 200, 300, 400, 500, 600, 700, 800),
    mt_counts_pre = c(2, 6, 12, 20, 30, 42, 56, 72),
    n_genes_by_counts = c(10, 20, 30, 40, 50, 60, 70, 80),
    stringsAsFactors = FALSE
  ))

  guide_summary <- summarise_guides(cell_meta)
  nt_rows <- guide_summary[guide_summary$guide_class == "nontargeting", ]

  expect_equal(nrow(guide_summary), 5L)
  expect_equal(guide_summary$cells_per_guide[guide_summary$sgID_AB == "g1_a"], 2)
  expect_equal(guide_summary$median_total_counts[guide_summary$sgID_AB == "g2_a"], 550)
  expect_equal(nrow(nt_rows), 2L)
})

test_that("guide histogram uses cutoff 20 with inset and matplotlib blue bars", {
  guide_summary <- data.frame(
    sgID_AB = paste0("g", 1:5),
    cells_per_guide = c(5, 10, 20, 30, 60),
    guide_class = c("targeting", "targeting", "targeting", "nontargeting", "targeting"),
    stringsAsFactors = FALSE
  )

  plot_obj <- plot_guide_cells_histogram(guide_summary, cutoff = 20)
  main_plot <- if (inherits(plot_obj, "patchwork")) plot_obj$patches$plots[[1]] else plot_obj
  vline_values <- unlist(lapply(
    Filter(function(layer) inherits(layer$geom, "GeomVline"), main_plot$layers),
    function(layer) layer$data$xintercept
  ))

  expect_true(any(abs(vline_values - 20) < 1e-8))
  expect_equal(main_plot$layers[[1]]$aes_params$fill, "#1f77b4")
  expect_equal(main_plot$labels$x, "Cells per guide")
  expect_equal(main_plot$labels$y, "Frequency")
  expect_equal(attr(plot_obj, "inset_xlim"), c(20, 200))
  expect_equal(rlang::as_label(main_plot$layers[[2]]$mapping$colour), "reference")
  expect_equal(main_plot$layers[[2]]$aes_params$linetype, "dashed")
  expect_equal(class(main_plot$layers[[3]]$geom)[1], "GeomSegment")
  expect_gt(main_plot$layers[[3]]$data$xend, main_plot$layers[[3]]$data$x)
  expect_equal(main_plot$layers[[3]]$data$yend, main_plot$layers[[3]]$data$y)
})

test_that("guide scatter uses a nontargeting reference region and compressed x-axis", {
  guide_summary <- data.frame(
    sgID_AB = c("g1", "g2", "g3", "nt_1", "nt_2"),
    cells_per_guide = c(10, 30, 1200, 15, 25),
    median_total_counts = c(1000, 2000, 2100, 1500, 1700),
    guide_class = c("targeting", "targeting", "targeting", "nontargeting", "nontargeting"),
    stringsAsFactors = FALSE
  )

  plot_obj <- plot_guide_qc_scatter(guide_summary)

  expect_equal(rlang::as_label(plot_obj$mapping$x), "cells_per_guide")
  expect_equal(rlang::as_label(plot_obj$mapping$y), "median_total_counts")
  expect_equal(rlang::as_label(plot_obj$mapping$colour), "guide_class")
  expect_equal(class(plot_obj$layers[[1]]$geom)[1], "GeomRect")
  expect_equal(attr(plot_obj, "x_break_threshold"), 500)
  expect_equal(attr(plot_obj, "x_break_max"), 1200)
  expect_gt(attr(plot_obj, "x_break_display_span"), 100)
  expect_false(any(vapply(plot_obj$layers, function(layer) inherits(layer$geom, "GeomText"), logical(1))))
  expect_equal(plot_obj$theme$axis.text.x$angle, 45)
  expect_equal(plot_obj$theme$axis.text.x$size, 8)
})

test_that("prepare_feature_gene_metadata adds detection rate and log10 mean counts", {
  gene_meta <- data.frame(
    gene_id = c("id1", "id2"),
    gene_name = c("GENE1", "GENE2"),
    in_matrix = c(TRUE, TRUE),
    mean_counts = c(99, 9),
    log1p_mean_counts = c(log1p(99), log1p(9)),
    pct_dropout_by_counts = c(20, 60),
    cv = c(1.2, 1.5),
    fano = c(3, 5),
    is_mito = c(FALSE, FALSE),
    n_cells_by_counts = c(80, 40),
    total_counts = c(990, 90),
    stringsAsFactors = FALSE
  )

  prepared <- prepare_feature_gene_metadata(gene_meta)

  expect_equal(prepared$detection_rate, c(80, 40))
  expect_equal(round(prepared$log10_mean_counts, 4), round(log10(c(100, 10)), 4))
})

test_that("prepare_feature_gene_metadata derives fano from std and mean when fano is missing", {
  gene_meta <- data.frame(
    gene_name = c("GENE1", "GENE2"),
    in_matrix = c(TRUE, TRUE),
    mean = c(4, 2),
    std = c(4, 3),
    mean_counts = c(10, 8),
    pct_dropout_by_counts = c(20, 40),
    stringsAsFactors = FALSE
  )

  prepared <- prepare_feature_gene_metadata(gene_meta)

  expect_equal(prepared$fano, c(4, 4.5))
})

test_that("prepare_feature_gene_metadata derives fano from std and mean_counts when mean is missing", {
  gene_meta <- data.frame(
    gene_name = c("GENE1", "GENE2", "GENE3"),
    in_matrix = c(TRUE, TRUE, TRUE),
    std = c(4, 3, 2),
    mean_counts = c(10, 8, 0),
    pct_dropout_by_counts = c(20, 40, 60),
    stringsAsFactors = FALSE
  )

  prepared <- prepare_feature_gene_metadata(gene_meta)

  expect_equal(prepared$fano[1:2], c(1.6, 1.125))
  expect_true(is.na(prepared$fano[3]))
})

test_that("annotate_feature_target_genes marks sgRNA target genes from cell metadata genes", {
  feature_gene_meta <- data.frame(
    gene_name = c("GENE1", "GENE2", "GENE3"),
    detection_rate = c(80, 60, 40),
    fano = c(2, 4, 6),
    log10_mean_counts = c(2, 1.5, 1),
    stringsAsFactors = FALSE
  )
  target_genes <- c("GENE2", "GENE4")

  annotated <- annotate_feature_target_genes(feature_gene_meta, target_genes)

  expect_equal(annotated$target_gene_group, c("other genes", "sgRNA target genes", "other genes"))
})

test_that("feature gene scatter uses log10 mean counts and highlights sgRNA target genes", {
  feature_gene_meta <- data.frame(
    gene_name = c("GENE1", "GENE2", "GENE3"),
    log10_mean_counts = c(2, 1.5, 1),
    detection_rate = c(80, 60, 40),
    fano = c(2, 4, 6),
    target_gene_group = c("other genes", "sgRNA target genes", "other genes"),
    stringsAsFactors = FALSE
  )

  plot_obj <- plot_feature_gene_scatter(
    feature_gene_meta,
    y_column = "fano",
    title = "Feature gene variance / mean vs abundance",
    y_label = "Gene expression variance / mean"
  )

  expect_equal(rlang::as_label(plot_obj$mapping$x), "log10_mean_counts")
  expect_equal(rlang::as_label(plot_obj$mapping$y), "fano")
  expect_equal(class(plot_obj$layers[[1]]$geom)[1], "GeomPoint")
  expect_equal(class(plot_obj$layers[[2]]$geom)[1], "GeomPoint")
  expect_true(all(plot_obj$layers[[1]]$data$target_gene_group == "other genes"))
  expect_true(all(plot_obj$layers[[2]]$data$target_gene_group == "sgRNA target genes"))
  expect_equal(plot_obj$labels$x, "log10(mean counts + 1)")
  expect_equal(plot_obj$labels$y, "Gene expression variance / mean")
})

test_that("feature gene detection plot can label only low-detection target genes", {
  feature_gene_meta <- data.frame(
    gene_name = c("GENE1", "GENE2", "GENE3", "GENE4"),
    log10_mean_counts = c(2, 1.5, 1.1, 0.8),
    detection_rate = c(95, 80, 20, 10),
    target_gene_group = c("sgRNA target genes", "sgRNA target genes", "sgRNA target genes", "sgRNA target genes"),
    stringsAsFactors = FALSE
  )

  plot_obj <- plot_feature_gene_scatter(
    feature_gene_meta,
    y_column = "detection_rate",
    title = "Feature gene detection rate vs abundance",
    y_label = "Gene detection rate (%)",
    n_labels = 2,
    include_high_labels = FALSE
  )

  expect_true(all(plot_obj$layers[[3]]$data$detection_rate <= 20))
  expect_equal(plot_obj$labels$y, "Gene detection rate (%)")
})

test_that("feature gene fano plot adds a perturb versus non-perturb violin inset", {
  feature_gene_meta <- data.frame(
    gene_name = paste0("GENE", 1:6),
    log10_mean_counts = c(2, 1.8, 1.4, 1.2, 0.8, 0.6),
    fano = c(5, 4, 8, 3, 2, 100),
    target_gene_group = c("sgRNA target genes", "sgRNA target genes", "other genes", "other genes", "other genes", "sgRNA target genes"),
    stringsAsFactors = FALSE
  )

  plot_obj <- plot_feature_gene_fano_scatter(feature_gene_meta)

  expect_true(inherits(plot_obj, "patchwork") || inherits(plot_obj, "ggplot"))
  expect_true(isTRUE(attr(plot_obj, "has_violin_inset")))
  expect_equal(attr(plot_obj, "violin_groups"), c("non-perturb gene", "perturb gene"))
  expect_lt(attr(plot_obj, "violin_threshold"), max(feature_gene_meta$fano))
  expect_true(isTRUE(attr(plot_obj, "violin_tail_compressed")))
  expect_false(isTRUE(attr(plot_obj, "violin_has_legend")))
  expect_equal(attr(plot_obj, "inset_title"), "Gene expression variance / mean distribution")
  expect_equal(attr(plot_obj, "violin_breaks_n"), 6)
  expect_true(all(c(0, 1, 2, 5, 10) %in% attr(plot_obj, "violin_breaks")))
  expect_true(length(attr(plot_obj, "violin_label_breaks")) <= 5)
  expect_equal(attr(plot_obj, "inset_position"), "left-top")
  expect_gt(sum(nzchar(attr(plot_obj, "violin_axis_labels"))), 1)
})

test_that("make_selected_break_labels keeps multiple readable labels for floating breaks", {
  selected_breaks <- c(0, 1, 2, 5, 10)
  labeler <- make_selected_break_labels(selected_breaks, accuracy = 0.1)

  labels <- labeler(c(0, 0.999999999, 2.000000001, 7, 10))

  expect_equal(labels[1], "0.0")
  expect_equal(labels[2], "1.0")
  expect_equal(labels[3], "2.0")
  expect_equal(labels[4], "")
  expect_equal(labels[5], "10.0")
})

test_that("compute_tail_axis_settings adapts thresholds and keeps informative breaks", {
  guide_settings <- compute_tail_axis_settings(
    values = c(10, 30, 1200, 15, 25),
    threshold_quantile = 0.99,
    tail_fraction = 0.36,
    threshold_cap = 500,
    base_breaks = c(0, 100, 200, 300, 400, 500)
  )

  feature_settings <- compute_tail_axis_settings(
    values = c(5, 4, 8, 3, 2, 100),
    threshold_quantile = 0.99,
    tail_fraction = 0.35,
    base_breaks = c(0, 1, 2, 5, 10, 20, 40, 80, 120)
  )

  expect_equal(guide_settings$threshold, 500)
  expect_equal(guide_settings$maximum, 1200)
  expect_true(all(c(0, 100, 200, 300, 400, 500) %in% guide_settings$breaks))
  expect_lt(feature_settings$threshold, feature_settings$maximum)
  expect_true(all(c(0, 1, 2, 5, 10) %in% feature_settings$breaks))
})

test_that("run_rpe1_meta_qc writes outputs and returns artifact paths", {
  temp_root <- tempfile("rpe1-qc-")
  dir.create(temp_root, recursive = TRUE, showWarnings = FALSE)
  cell_path <- file.path(temp_root, "cell_meta.tsv")
  gene_path <- file.path(temp_root, "gene_meta.tsv")
  outdir <- file.path(temp_root, "outputs")

  cell_meta <- data.frame(
    cell_barcode = paste0("cell", 1:8),
    gem_group = c("1", "1", "1", "1", "2", "2", "2", "2"),
    gene = c("GENE1", "GENE1", "GENE2", "non-targeting", "GENE2", "GENE3", "non-targeting", "GENE3"),
    gene_id = paste0("id", 1:8),
    transcript = paste0("tx", 1:8),
    gene_transcript = paste0("gtx", 1:8),
    sgID_AB = c("g1_a", "g1_a", "g2_a", "nt_1", "g2_a", "g3_a", "nt_2", "g3_a"),
    mitopercent = c(0.02, 0.03, 0.02, 0.01, 0.04, 0.03, 0.02, 0.05),
    UMI_count = c(2000, 2200, 1800, 1600, 2100, 2300, 1700, 2400),
    z_gemgroup_UMI = 0,
    core_scale_factor = 1,
    core_adjusted_UMI_count = c(2000, 2200, 1800, 1600, 2100, 2300, 1700, 2400),
    n_genes_by_counts = c(400, 420, 390, 360, 410, 430, 350, 440),
    log1p_n_genes_by_counts = log1p(c(400, 420, 390, 360, 410, 430, 350, 440)),
    total_counts = c(1900, 2100, 1700, 1500, 2000, 2200, 1600, 2300),
    log1p_total_counts = log1p(c(1900, 2100, 1700, 1500, 2000, 2200, 1600, 2300)),
    pct_counts_in_top_50_genes = 50,
    pct_counts_in_top_100_genes = 60,
    pct_counts_in_top_200_genes = 70,
    pct_counts_in_top_500_genes = 80,
    mt_counts_pre = c(40, 66, 36, 16, 84, 69, 34, 120),
    log1p_total_counts_is_mito = log1p(c(40, 66, 36, 16, 84, 69, 34, 120)),
    pct_mt_pre = c(2, 3, 2, 1, 4, 3, 2, 5),
    stringsAsFactors = FALSE
  )

  gene_meta <- data.frame(
    gene_id = c("gid1", "gid2", "gid3", "gid4"),
    gene_name = c("GENE1", "GENE2", "GENE3", "GENE4"),
    chr = c("chr1", "chr1", "chr2", "chr2"),
    start = c(1, 2, 3, 4),
    end = c(10, 20, 30, 40),
    class = "gene_version1",
    strand = c("+", "-", "+", "-"),
    length = c(1000, 1200, 900, 800),
    in_matrix = TRUE,
    mean = c(1, 1, 1, 1),
    std = c(1, 1, 1, 1),
    cv = c(1.2, 1.4, 1.1, 1.3),
    fano = c(2, 5, 3, 1.5),
    is_mito = FALSE,
    n_cells_by_counts = c(6, 5, 4, 2),
    mean_counts = c(10, 8, 6, 1),
    log1p_mean_counts = log1p(c(10, 8, 6, 1)),
    pct_dropout_by_counts = c(20, 40, 50, 80),
    total_counts = c(80, 64, 48, 8),
    log1p_total_counts = log1p(c(80, 64, 48, 8)),
    stringsAsFactors = FALSE
  )

  readr::write_tsv(cell_meta, cell_path)
  readr::write_tsv(gene_meta, gene_path)

  result <- run_rpe1_meta_qc(cell_path, gene_path, outdir, dataset_label = "")

  expect_true(file.exists(result$plot_paths$feature_gene_png))
  expect_true(file.exists(result$table_paths$feature_gene_summary))
  expect_false("perturbation_target_png" %in% names(result$plot_paths))
  expect_false("perturbation_target_summary" %in% names(result$table_paths))
  expect_false(file.exists(file.path(outdir, "perturbation_target_qc_overview.png")))
  expect_equal(nrow(result$summaries$guide_summary), 5)
  expect_true("runtime_info" %in% names(result))
})

test_that("run_meta_qc uses generic or dataset-specific overview titles", {
  temp_root <- tempfile("rpe1-qc-title-")
  dir.create(temp_root, recursive = TRUE, showWarnings = FALSE)
  cell_path <- file.path(temp_root, "cell_meta.tsv")
  gene_path <- file.path(temp_root, "gene_meta.tsv")
  outdir_generic <- file.path(temp_root, "generic")
  outdir_named <- file.path(temp_root, "named")

  cell_meta <- data.frame(
    cell_barcode = paste0("cell", 1:4),
    gem_group = c("1", "1", "2", "2"),
    gene = c("GENE1", "GENE1", "GENE2", "non-targeting"),
    sgID_AB = c("g1_a", "g1_a", "g2_a", "nt_1"),
    total_counts = c(1900, 2100, 1700, 1500),
    pct_mt_pre = c(2, 3, 2, 1),
    n_genes_by_counts = c(400, 420, 390, 360),
    stringsAsFactors = FALSE
  )
  gene_meta <- data.frame(
    gene_name = c("GENE1", "GENE2"),
    in_matrix = c(TRUE, TRUE),
    mean_counts = c(10, 8),
    pct_dropout_by_counts = c(20, 40),
    fano = c(2, 5),
    stringsAsFactors = FALSE
  )
  readr::write_tsv(cell_meta, cell_path)
  readr::write_tsv(gene_meta, gene_path)

  generic <- run_meta_qc(cell_path, gene_path, outdir_generic, dataset_label = "", message_progress = FALSE)
  named <- run_meta_qc(cell_path, gene_path, outdir_named, dataset_label = "HepG2", message_progress = FALSE)

  if (inherits(generic$plot_objects$cell, "patchwork")) {
    expect_equal(generic$plot_objects$cell$patches$annotation$title, "Cell-level QC")
    expect_equal(named$plot_objects$cell$patches$annotation$title, "HepG2 Cell-level QC")
  }
})

test_that("prepare_meta_qc_data supports partial column mapping overrides", {
  raw_cell_meta <- data.frame(
    cell_id = c("cell1", "cell2", "cell3"),
    gem = c("1", "1", "2"),
    target_gene = c("non-targeting", "GENE1", "GENE2"),
    guide_id = c("nt_1", "g1_a", "g2_a"),
    count_depth = c(100, 300, 200),
    mt_percent = c(2, 4, 6),
    genes_detected = c(10, 30, 20),
    stringsAsFactors = FALSE
  )
  raw_gene_meta <- data.frame(
    symbol = c("GENE1", "GENE2", "GENE3"),
    in_matrix = c(TRUE, TRUE, FALSE),
    mean_expr = c(10, 8, 1),
    dropout_pct = c(20, 40, 90),
    variance_mean_ratio = c(2, 5, 1),
    stringsAsFactors = FALSE
  )

  prepared <- prepare_meta_qc_data(
    cell_meta = raw_cell_meta,
    gene_meta = raw_gene_meta,
    cell_columns = list(
      cell_barcode = "cell_id",
      gem_group = "gem",
      gene = "target_gene",
      sgid = "guide_id",
      total_counts = "count_depth",
      mt_pct = "mt_percent",
      n_genes = "genes_detected"
    ),
    gene_columns = list(
      gene_name = "symbol",
      mean_counts = "mean_expr",
      pct_dropout = "dropout_pct",
      fano = "variance_mean_ratio"
    )
  )

  expect_equal(prepared$cell_meta$counts, c(100, 300, 200))
  expect_equal(prepared$cell_meta$sgID_AB, c("nt_1", "g1_a", "g2_a"))
  expect_equal(prepared$feature_gene_meta$gene_name, c("GENE1", "GENE2"))
  expect_equal(prepared$feature_gene_meta$detection_rate, c(80, 60))
  expect_true(all(c("cell", "gem_group", "guide", "target", "feature_gene") %in% names(prepared$layer_status)))
})

test_that("prepare_meta_qc_data records per-layer skip reasons when fields are missing", {
  raw_cell_meta <- data.frame(
    gem_group = c("1", "1"),
    gene = c("GENE1", "GENE2"),
    total_counts = c(100, 200),
    stringsAsFactors = FALSE
  )

  prepared <- prepare_meta_qc_data(
    cell_meta = raw_cell_meta,
    gene_meta = NULL,
    cell_columns = list(),
    gene_columns = list()
  )

  expect_true(prepared$layer_status$gem_group$can_run)
  expect_false(prepared$layer_status$cell$can_run)
  expect_true("sgid" %in% prepared$layer_status$guide$missing_required)
  expect_match(prepared$layer_status$feature_gene$skip_reason, "gene metadata not supplied")
})

test_that("read_meta_qc_inputs reads cell metadata and allows missing gene metadata", {
  temp_root <- tempfile("rpe1-qc-read-")
  dir.create(temp_root, recursive = TRUE, showWarnings = FALSE)
  cell_path <- file.path(temp_root, "cell.tsv")
  readr::write_tsv(data.frame(gem_group = "1", gene = "GENE1", total_counts = 10), cell_path)

  inputs <- read_meta_qc_inputs(cell_path, gene_meta_path = NULL)

  expect_equal(nrow(inputs$cell_meta), 1)
  expect_null(inputs$gene_meta)
})

test_that("run_meta_qc returns layer status and skips unsupported layers", {
  temp_root <- tempfile("rpe1-qc-layer-")
  dir.create(temp_root, recursive = TRUE, showWarnings = FALSE)
  cell_path <- file.path(temp_root, "cell_meta.tsv")
  outdir <- file.path(temp_root, "outputs")

  cell_meta <- data.frame(
    cell_barcode = paste0("cell", 1:4),
    gem_group = c("1", "1", "2", "2"),
    gene = c("GENE1", "GENE1", "GENE2", "non-targeting"),
    sgID_AB = c("g1_a", "g1_a", "g2_a", "nt_1"),
    total_counts = c(1900, 2100, 1700, 1500),
    n_genes_by_counts = c(400, 420, 390, 360),
    stringsAsFactors = FALSE
  )

  readr::write_tsv(cell_meta, cell_path)

  result <- run_meta_qc(
    cell_meta_path = cell_path,
    gene_meta_path = NULL,
    outdir = outdir,
    message_progress = FALSE
  )

  expect_true(result$layer_status$gem_group$completed)
  expect_true(result$layer_status$guide$completed)
  expect_false(result$layer_status$feature_gene$completed)
  expect_match(result$layer_status$feature_gene$skip_reason, "gene metadata not supplied")
  expect_false(file.exists(file.path(outdir, "feature_gene_qc_overview.png")))
  expect_true(file.exists(file.path(outdir, "guide_qc_overview.png")))
})

test_that("run_meta_qc keeps feature-gene detection output when fano cannot be derived", {
  temp_root <- tempfile("rpe1-qc-feature-partial-")
  dir.create(temp_root, recursive = TRUE, showWarnings = FALSE)
  cell_path <- file.path(temp_root, "cell_meta.tsv")
  gene_path <- file.path(temp_root, "gene_meta.tsv")
  outdir <- file.path(temp_root, "outputs")

  cell_meta <- data.frame(
    cell_barcode = paste0("cell", 1:4),
    gem_group = c("1", "1", "2", "2"),
    gene = c("GENE1", "GENE1", "GENE2", "non-targeting"),
    sgID_AB = c("g1_a", "g1_a", "g2_a", "nt_1"),
    total_counts = c(1900, 2100, 1700, 1500),
    pct_mt_pre = c(2, 3, 2, 1),
    n_genes_by_counts = c(400, 420, 390, 360),
    stringsAsFactors = FALSE
  )

  gene_meta <- data.frame(
    gene_name = c("GENE1", "GENE2", "GENE3"),
    in_matrix = c(TRUE, TRUE, TRUE),
    mean_counts = c(10, 8, 1),
    pct_dropout_by_counts = c(20, 40, 80),
    stringsAsFactors = FALSE
  )

  readr::write_tsv(cell_meta, cell_path)
  readr::write_tsv(gene_meta, gene_path)

  result <- run_meta_qc(
    cell_meta_path = cell_path,
    gene_meta_path = gene_path,
    outdir = outdir,
    message_progress = FALSE
  )

  expect_true(result$layer_status$feature_gene$completed)
  expect_true(file.exists(file.path(outdir, "feature_gene_qc_overview.png")))
  expect_true(file.exists(file.path(outdir, "tables", "feature_gene_outliers.tsv")))
  expect_true(all(result$outliers$feature_gene_outliers$outlier_metric == "detection_rate"))
  expect_true(inherits(result$plot_objects$feature_gene, "ggplot") || inherits(result$plot_objects$feature_gene, "patchwork"))
})

test_that("CLI helpers accept gene mean and std mappings", {
  script_path <- file.path("..", "..", "scripts", "rpe1_meta_qc_report.R")
  script_lines <- readLines(script_path)
  script_lines <- script_lines[!grepl("^source\\(file.path\\(\"R\", \"rpe1_meta_qc_utils.R\"\\)\\)\\s*$", script_lines)]
  script_lines <- script_lines[!grepl("^main\\(\\)\\s*$", script_lines)]
  cli_env <- new.env(parent = globalenv())
  cli_env$commandArgs <- function(trailingOnly = FALSE) {
    if (trailingOnly) {
      c("--gene-col-mean", "mean", "--gene-col-std", "std")
    } else {
      character()
    }
  }
  eval(parse(text = script_lines), envir = cli_env)

  defaults <- list(`gene-col-mean` = "", `gene-col-std` = "")
  parsed <- cli_env$parse_cli_args(defaults)
  mappings <- cli_env$collect_mapping_from_cli(
    parsed,
    prefix = "gene-col-",
    field_map = c(mean = "mean", std = "std")
  )

  expect_equal(mappings$mean, "mean")
  expect_equal(mappings$std, "std")
})
