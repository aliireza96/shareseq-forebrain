#!/usr/bin/env Rscript

suppressPackageStartupMessages({
  library(Seurat)
  library(Signac)
  library(Matrix)
  library(data.table)
  library(ggplot2)
})

options(stringsAsFactors = FALSE, warn = 1)
set.seed(20260629)

script_file <- function() {
  hit <- grep("^--file=", commandArgs(trailingOnly = FALSE), value = TRUE)
  if (!length(hit)) return(normalizePath(getwd()))
  normalizePath(sub("^--file=", "", hit[[1]]))
}

SCRIPT_DIR <- dirname(script_file())
ANALYSIS_DIR <- normalizePath(file.path(SCRIPT_DIR, ".."), mustWork = TRUE)
DOWNSTREAM_DIR <- normalizePath(file.path(ANALYSIS_DIR, ".."), mustWork = TRUE)
RESULTS_DIR <- file.path(DOWNSTREAM_DIR, "results")
source(file.path(DOWNSTREAM_DIR, "scripts", "00_telencephalic_display_labels.R"))

DIR <- list(
  analysis = ANALYSIS_DIR,
  scripts = file.path(ANALYSIS_DIR, "scripts"),
  qc = file.path(ANALYSIS_DIR, "qc"),
  peaks = file.path(ANALYSIS_DIR, "peaks"),
  da = file.path(ANALYSIS_DIR, "differential_accessibility"),
  motifs = file.path(ANALYSIS_DIR, "motifs"),
  ga = file.path(ANALYSIS_DIR, "gene_activity"),
  links = file.path(ANALYSIS_DIR, "peak_to_gene_links"),
  dorc = file.path(ANALYSIS_DIR, "DORCs"),
  potential = file.path(ANALYSIS_DIR, "chromatin_potential"),
  sensitivity = file.path(ANALYSIS_DIR, "sensitivity_analysis"),
  figures = file.path(ANALYSIS_DIR, "figures"),
  tables = file.path(ANALYSIS_DIR, "tables"),
  reports = file.path(ANALYSIS_DIR, "reports"),
  objects = file.path(ANALYSIS_DIR, "objects"),
  logs = file.path(ANALYSIS_DIR, "logs")
)
invisible(lapply(DIR, dir.create, recursive = TRUE, showWarnings = FALSE))

PATH <- list(
  atac = file.path(RESULTS_DIR, "objects", "09_run2_multiomic_all_rna.rds"),
  chromvar = file.path(RESULTS_DIR, "objects", "10_run2_chromvar.rds"),
  dorc_legacy = file.path(RESULTS_DIR, "objects", "11_run2_dorc_object.rds"),
  links_legacy = file.path(RESULTS_DIR, "tables", "11_metacell_peak_gene_links_50kb.tsv.gz"),
  motif_catalog = file.path(RESULTS_DIR, "tables", "10_motif_catalog.tsv"),
  peak_catalog = file.path(RESULTS_DIR, "atac", "09_consensus_peaks.bed"),
  peak_source_summary = file.path(RESULTS_DIR, "tables", "09_peak_source_summary.tsv"),
  annotation = file.path(RESULTS_DIR, "telencephalic_only", "tables", "telencephalic_annotation_revised.tsv"),
  pseudotime = file.path(RESULTS_DIR, "telencephalic_only", "tables", "21_pseudotime_cells.tsv.gz")
)

for (p in PATH) {
  if (!file.exists(p)) stop("Required input is missing: ", p)
}

PRIMARY_MIN_FRAGMENTS <- 200L
SENSITIVITY_MIN_FRAGMENTS <- 500L
MIN_TSS <- 2
MIN_FRIP <- 0.10
MAX_NUCLEOSOME_SIGNAL <- 4
N_RESAMPLES <- as.integer(Sys.getenv("TEL_ATAC_RESAMPLES", "200"))
if (!is.finite(N_RESAMPLES) || N_RESAMPLES < 20) N_RESAMPLES <- 200L

PRIMARY_MIN_MATCHED <- 20L
SENSITIVITY_MIN_MATCHED <- 10L
CI_LEVEL <- 0.95
SIGN_STABILITY <- 0.90

LABEL_LEVELS <- TELENCEPHALIC_TYPE_ORDER

PALETTE <- c(
  "RG1" = "#2F6690",
  "RG2" = "#73A9AD",
  "Dorsal IPC" = "#6C5CE7",
  "Cortical ExN" = "#D95F59",
  "Cajal-Retzius" = "#E9C46A",
  "Ventral IPC" = "#2A9D8F",
  "SPN" = "#1B7F5A",
  "MGE-CIN (Lhx6+)" = "#E76F51",
  "MGE-pallidal (Lhx8+)" = "#9C4A9E"
)

theme_tel <- function(base_size = 11) {
  theme_minimal(base_size = base_size) +
    theme(
      panel.grid.minor = element_blank(),
      plot.title.position = "plot",
      plot.title = element_text(face = "bold"),
      strip.text = element_text(face = "bold"),
      axis.title = element_text(face = "bold"),
      legend.title = element_text(face = "bold")
    )
}

save_plot_both <- function(plot, stem, width = 8, height = 5.5, dpi = 320) {
  ggsave(file.path(DIR$figures, paste0(stem, ".png")), plot, width = width, height = height, dpi = dpi, bg = "white")
  ggsave(file.path(DIR$figures, paste0(stem, ".pdf")), plot, width = width, height = height, device = cairo_pdf, bg = "white")
}

write_tsv <- function(x, path) {
  dir.create(dirname(path), recursive = TRUE, showWarnings = FALSE)
  data.table::fwrite(as.data.table(x), path, sep = "\t", quote = FALSE, na = "NA")
}

read_annotation <- function() {
  map <- fread(PATH$annotation)
  map[, cluster := as.character(cluster)]
  map
}

annotate_telencephalon <- function(obj) {
  map <- read_annotation()
  md <- as.data.table(obj@meta.data, keep.rownames = "cell")
  md[, cluster := as.character(cluster)]
  keep <- md$cluster %in% map$cluster
  obj <- subset(obj, cells = md$cell[keep])
  m <- match(as.character(obj$cluster), map$cluster)
  source_label <- map$original_label[m]
  display_label <- relabel_telencephalic_exact(map$revised_label[m])
  obj$updated_celltype_source <- source_label
  obj$updated_celltype <- factor(display_label, levels = LABEL_LEVELS)
  obj$updated_lineage <- map$lineage[m]
  obj$atac_qc_primary <- with(
    obj@meta.data,
    atac_nfrag >= PRIMARY_MIN_FRAGMENTS &
      TSS.enrichment >= MIN_TSS &
      FRiP_consensus >= MIN_FRIP &
      nucleosome_signal < MAX_NUCLEOSOME_SIGNAL
  )
  obj$atac_qc_high_depth <- obj$atac_qc_primary & obj$atac_nfrag >= SENSITIVITY_MIN_FRAGMENTS
  obj
}

get_layer <- function(obj, assay, layer = "counts") {
  GetAssayData(obj, assay = assay, layer = layer)
}

common_support_draw <- function(
    meta,
    group_col,
    reference,
    comparison,
    seed,
    fraction = 0.80,
    depth_col = "atac_nfrag") {
  set.seed(seed)
  z <- as.data.table(meta)
  if (!"cell" %in% names(z)) z[, cell := rownames(meta)]
  z <- z[get(group_col) %in% c(reference, comparison) & is.finite(get(depth_col))]
  z[, group__ := as.character(get(group_col))]
  z[, log_depth__ := log10(pmax(get(depth_col), 1))]
  n_ref <- sum(z$group__ == reference)
  n_cmp <- sum(z$group__ == comparison)
  if (min(n_ref, n_cmp) < 4) return(NULL)

  n_bins <- max(2L, min(5L, floor(min(n_ref, n_cmp) / 10L)))
  cuts <- unique(as.numeric(quantile(z$log_depth__, probs = seq(0, 1, length.out = n_bins + 1L), na.rm = TRUE)))
  if (length(cuts) < 3L) {
    cuts <- c(min(z$log_depth__) - 1e-8, median(z$log_depth__), max(z$log_depth__) + 1e-8)
  } else {
    cuts[1] <- cuts[1] - 1e-8
    cuts[length(cuts)] <- cuts[length(cuts)] + 1e-8
  }
  z[, bin__ := cut(log_depth__, breaks = cuts, include.lowest = TRUE, labels = FALSE)]

  draw_ref <- character()
  draw_cmp <- character()
  for (b in sort(unique(z$bin__))) {
    r <- z[bin__ == b & group__ == reference, cell]
    c <- z[bin__ == b & group__ == comparison, cell]
    n <- floor(min(length(r), length(c)) * fraction)
    if (n < 1) next
    draw_ref <- c(draw_ref, sample(r, n, replace = FALSE))
    draw_cmp <- c(draw_cmp, sample(c, n, replace = FALSE))
  }
  if (min(length(draw_ref), length(draw_cmp)) < 4) return(NULL)
  list(
    reference = draw_ref,
    comparison = draw_cmp,
    n = min(length(draw_ref), length(draw_cmp)),
    reference_depth = sum(z[cell %in% draw_ref, get(depth_col)]),
    comparison_depth = sum(z[cell %in% draw_cmp, get(depth_col)])
  )
}

summarize_effect_matrix <- function(effects, feature, draw_stats, tier, scope, contrast, min_matched) {
  alpha <- (1 - CI_LEVEL) / 2
  med <- apply(effects, 1, median, na.rm = TRUE)
  lo <- apply(effects, 1, quantile, probs = alpha, na.rm = TRUE, names = FALSE)
  hi <- apply(effects, 1, quantile, probs = 1 - alpha, na.rm = TRUE, names = FALSE)
  pos <- rowMeans(effects > 0, na.rm = TRUE)
  neg <- rowMeans(effects < 0, na.rm = TRUE)
  same_sign <- pmax(pos, neg)
  ci_excludes_zero <- lo > 0 | hi < 0
  median_n <- median(vapply(draw_stats, `[[`, numeric(1), "n"))
  out <- data.table(
    tier = tier,
    scope = scope,
    contrast = contrast,
    feature = feature,
    effect_median = med,
    ci_low = lo,
    ci_high = hi,
    sign_consistency = same_sign,
    ci_excludes_zero = ci_excludes_zero,
    median_matched_per_arm = median_n,
    median_depth_ratio = median(vapply(draw_stats, function(x) x$comparison_depth / pmax(x$reference_depth, 1), numeric(1))),
    iterations = ncol(effects)
  )
  out[, technical_stability := fifelse(
    ci_excludes_zero & sign_consistency >= SIGN_STABILITY & median_matched_per_arm >= min_matched,
    "resampling_stable",
    fifelse(ci_excludes_zero & sign_consistency >= SIGN_STABILITY, "stable_but_small_n", "not_stable")
  )]
  out
}

resample_count_effects <- function(
    mat,
    meta,
    group_col,
    reference,
    comparison,
    tier,
    scope,
    contrast,
    n_iter = N_RESAMPLES,
    min_matched = PRIMARY_MIN_MATCHED,
    seed_offset = 1000L) {
  feature <- rownames(mat)
  effects <- matrix(NA_real_, nrow = nrow(mat), ncol = n_iter)
  stats <- vector("list", n_iter)
  used <- 0L
  for (b in seq_len(n_iter)) {
    draw <- common_support_draw(meta, group_col, reference, comparison, seed_offset + b)
    if (is.null(draw)) next
    r <- Matrix::rowSums(mat[, draw$reference, drop = FALSE])
    c <- Matrix::rowSums(mat[, draw$comparison, drop = FALSE])
    lr <- sum(r)
    lc <- sum(c)
    used <- used + 1L
    effects[, used] <- log2((c / pmax(lc, 1) * 1e6 + 0.5) / (r / pmax(lr, 1) * 1e6 + 0.5))
    stats[[used]] <- draw
  }
  if (!used) return(NULL)
  effects <- effects[, seq_len(used), drop = FALSE]
  stats <- stats[seq_len(used)]
  summarize_effect_matrix(effects, feature, stats, tier, scope, contrast, min_matched)
}

resample_continuous_effects <- function(
    mat,
    meta,
    group_col,
    reference,
    comparison,
    tier,
    scope,
    contrast,
    n_iter = N_RESAMPLES,
    min_matched = PRIMARY_MIN_MATCHED,
    seed_offset = 2000L) {
  feature <- rownames(mat)
  effects <- matrix(NA_real_, nrow = nrow(mat), ncol = n_iter)
  stats <- vector("list", n_iter)
  used <- 0L
  for (b in seq_len(n_iter)) {
    draw <- common_support_draw(meta, group_col, reference, comparison, seed_offset + b)
    if (is.null(draw)) next
    used <- used + 1L
    effects[, used] <- Matrix::rowMeans(mat[, draw$comparison, drop = FALSE]) -
      Matrix::rowMeans(mat[, draw$reference, drop = FALSE])
    stats[[used]] <- draw
  }
  if (!used) return(NULL)
  effects <- effects[, seq_len(used), drop = FALSE]
  stats <- stats[seq_len(used)]
  summarize_effect_matrix(effects, feature, stats, tier, scope, contrast, min_matched)
}

resample_vector_effect <- function(
    values,
    meta,
    group_col,
    reference,
    comparison,
    tier,
    scope,
    contrast,
    n_iter = N_RESAMPLES,
    min_matched = PRIMARY_MIN_MATCHED,
    seed_offset = 3000L) {
  cells <- if ("cell" %in% colnames(meta)) as.character(meta$cell) else rownames(meta)
  mat <- Matrix::Matrix(matrix(values[cells], nrow = 1, dimnames = list("score", cells)), sparse = FALSE)
  resample_continuous_effects(
    mat, meta, group_col, reference, comparison, tier, scope, contrast,
    n_iter = n_iter, min_matched = min_matched, seed_offset = seed_offset
  )
}

analysis_scopes <- function(meta, tier_col) {
  md <- as.data.table(meta, keep.rownames = "cell")
  md <- md[get(tier_col) %in% TRUE]
  split(md$cell, as.character(md$updated_celltype))
}

message("Configured telencephalon-only ATAC analysis at: ", ANALYSIS_DIR)
