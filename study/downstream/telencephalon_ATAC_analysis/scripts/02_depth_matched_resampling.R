#!/usr/bin/env Rscript

source(file.path(dirname(normalizePath(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)[1]))), "00_config.R"))

index <- readRDS(file.path(DIR$objects, "01_telencephalon_ATAC_analysis_index.rds"))
PEAK_ITER <- min(N_RESAMPLES, 100L)

make_contrasts <- function(md, tier_col, min_raw) {
  z <- md[get(tier_col) == TRUE]
  rows <- list()
  k <- 0L
  for (ct in LABEL_LEVELS) {
    for (sx in c("Female", "Male")) {
      s <- z[updated_celltype == ct & sex == sx]
      n <- s[, .N, by = zygosity]
      if (all(c("Control", "Het") %in% n$zygosity) && min(n$N[n$zygosity %in% c("Control", "Het")]) >= min_raw) {
        k <- k + 1L
        rows[[k]] <- data.table(
          scope = ct, subset_col = "sex", subset_value = sx,
          group_col = "zygosity", reference = "Control", comparison = "Het",
          contrast = paste0(sx, "_Het_vs_Control")
        )
      }
    }
    for (gt in c("Control", "Het")) {
      s <- z[updated_celltype == ct & zygosity == gt]
      n <- s[, .N, by = sex]
      if (all(c("Female", "Male") %in% n$sex) && min(n$N[n$sex %in% c("Female", "Male")]) >= min_raw) {
        k <- k + 1L
        rows[[k]] <- data.table(
          scope = ct, subset_col = "zygosity", subset_value = gt,
          group_col = "sex", reference = "Female", comparison = "Male",
          contrast = paste0(gt, "_Male_vs_Female")
        )
      }
    }
  }
  rbindlist(rows, fill = TRUE)
}

run_count_contrasts <- function(mat, md, tier_name, tier_col, feature_type, n_iter, min_matched,
                                max_top = 250L, stable_abs = 0.25,
                                min_detection_fraction = 0,
                                min_detection_cells = 3L) {
  min_raw <- if (tier_name == "primary") 10L else 6L
  contrasts <- make_contrasts(md, tier_col, min_raw)
  out <- list()
  status <- list()
  oi <- 0L
  si <- 0L
  for (i in seq_len(nrow(contrasts))) {
    cc <- contrasts[i]
    cells <- md[
      get(tier_col) == TRUE &
        updated_celltype == cc$scope &
        get(cc$subset_col) == cc$subset_value,
      cell
    ]
    m <- mat[, cells, drop = FALSE]
    group <- md[match(cells, cell), get(cc$group_col)]
    need_ref <- max(min_detection_cells, ceiling(min_detection_fraction * sum(group == cc$reference)))
    need_cmp <- max(min_detection_cells, ceiling(min_detection_fraction * sum(group == cc$comparison)))
    keep <- Matrix::rowSums(m[, group == cc$reference, drop = FALSE] > 0) >= need_ref &
      Matrix::rowSums(m[, group == cc$comparison, drop = FALSE] > 0) >= need_cmp
    if (!any(keep)) next
    meta <- as.data.frame(md[match(cells, cell)])
    rownames(meta) <- cells
    message(feature_type, " ", tier_name, " :: ", cc$scope, " :: ", cc$contrast,
            " (", sum(keep), " tested features)")
    rr <- resample_count_effects(
      m[keep, , drop = FALSE], meta, cc$group_col, cc$reference, cc$comparison,
      tier_name, cc$scope, cc$contrast, n_iter = n_iter,
      min_matched = min_matched, seed_offset = 100000L + 1000L * i + ifelse(tier_name == "primary", 0L, 50000L)
    )
    if (is.null(rr)) next
    rr[, feature_type := feature_type]
    rr[, abs_effect := abs(effect_median)]
    stable_n <- rr[technical_stability == "resampling_stable" & abs_effect >= stable_abs, .N]
    small_n <- rr[technical_stability == "stable_but_small_n" & abs_effect >= stable_abs, .N]
    si <- si + 1L
    status[[si]] <- data.table(
      tier = tier_name, feature_type = feature_type, scope = cc$scope, contrast = cc$contrast,
      features_tested = nrow(rr), stable_features_effect_threshold = stable_n,
      stable_but_small_n = small_n, median_matched_per_arm = unique(rr$median_matched_per_arm)[1],
      median_depth_ratio = unique(rr$median_depth_ratio)[1], iterations = unique(rr$iterations)[1]
    )
    keep_rows <- rr[order(-abs_effect)][seq_len(min(max_top, .N))]
    stable_rows <- rr[technical_stability != "not_stable" & abs_effect >= stable_abs]
    oi <- oi + 1L
    out[[oi]] <- unique(rbindlist(list(keep_rows, stable_rows), fill = TRUE), by = c("tier", "scope", "contrast", "feature"))
  }
  list(results = rbindlist(out, fill = TRUE), status = rbindlist(status, fill = TRUE))
}

run_continuous_contrasts <- function(mat, md, tier_name, tier_col, feature_type, min_matched) {
  min_raw <- if (tier_name == "primary") 10L else 6L
  contrasts <- make_contrasts(md, tier_col, min_raw)
  out <- list()
  oi <- 0L
  for (i in seq_len(nrow(contrasts))) {
    cc <- contrasts[i]
    cells <- md[
      get(tier_col) == TRUE &
        updated_celltype == cc$scope &
        get(cc$subset_col) == cc$subset_value,
      cell
    ]
    meta <- as.data.frame(md[match(cells, cell)])
    rownames(meta) <- cells
    rr <- resample_continuous_effects(
      mat[, cells, drop = FALSE], meta, cc$group_col, cc$reference, cc$comparison,
      tier_name, cc$scope, cc$contrast, n_iter = N_RESAMPLES,
      min_matched = min_matched, seed_offset = 300000L + 1000L * i + ifelse(tier_name == "primary", 0L, 50000L)
    )
    if (is.null(rr)) next
    rr[, feature_type := feature_type]
    oi <- oi + 1L
    out[[oi]] <- rr
  }
  rbindlist(out, fill = TRUE)
}

message("Peak-level, depth-matched resampling.")
obj <- annotate_telencephalon(readRDS(PATH$atac))
md <- as.data.table(obj@meta.data, keep.rownames = "cell")
md[, updated_celltype := as.character(updated_celltype)]
atac <- get_layer(obj, "ATAC", "counts")
peak_mat <- atac[index$peak_names, , drop = FALSE]

peak_primary <- run_count_contrasts(
  peak_mat, md, "primary", "atac_qc_primary", "peak", PEAK_ITER,
  PRIMARY_MIN_MATCHED, max_top = 250L, stable_abs = 0.25,
  min_detection_fraction = 0.02, min_detection_cells = 3L
)
peak_high <- run_count_contrasts(
  peak_mat, md, "high_depth", "atac_qc_high_depth", "peak", PEAK_ITER,
  SENSITIVITY_MIN_MATCHED, max_top = 250L, stable_abs = 0.25,
  min_detection_fraction = 0.02, min_detection_cells = 3L
)
peak_results <- rbindlist(list(peak_primary$results, peak_high$results), fill = TRUE)
peak_status <- rbindlist(list(peak_primary$status, peak_high$status), fill = TRUE)
write_tsv(peak_results, file.path(DIR$da, "depth_matched_peak_effects_top_and_stable.tsv.gz"))
write_tsv(peak_status, file.path(DIR$da, "depth_matched_peak_resampling_status.tsv"))
write_tsv(peak_high$results, file.path(DIR$sensitivity, "high_depth_peak_effects_top_and_stable.tsv.gz"))

rm(atac, peak_mat, obj)
gc()

message("Motif activity and gene-activity resampling.")
obj <- annotate_telencephalon(readRDS(PATH$chromvar))
md <- as.data.table(obj@meta.data, keep.rownames = "cell")
md[, updated_celltype := as.character(updated_celltype)]

cv <- get_layer(obj, "chromvar", "data")
motif_catalog <- fread(PATH$motif_catalog)
motif_name <- motif_catalog$motif_name[match(rownames(cv), motif_catalog$motif_id)]
motif_name[is.na(motif_name)] <- rownames(cv)[is.na(motif_name)]
rownames(cv) <- make.unique(motif_name)

motif_primary <- run_continuous_contrasts(
  cv, md, "primary", "atac_qc_primary", "chromVAR_deviation",
  PRIMARY_MIN_MATCHED
)
motif_high <- run_continuous_contrasts(
  cv, md, "high_depth", "atac_qc_high_depth", "chromVAR_deviation",
  SENSITIVITY_MIN_MATCHED
)
motif_results <- rbindlist(list(motif_primary, motif_high), fill = TRUE)
write_tsv(motif_results, file.path(DIR$motifs, "depth_matched_chromVAR_effects.tsv.gz"))
write_tsv(motif_high, file.path(DIR$sensitivity, "high_depth_chromVAR_effects.tsv.gz"))

ga <- get_layer(obj, "GeneActivity", "counts")
ga_detect <- Matrix::rowSums(ga[, md[atac_qc_primary == TRUE, cell], drop = FALSE] > 0)
ga <- ga[ga_detect >= 20, , drop = FALSE]
ga_primary <- run_count_contrasts(
  ga, md, "primary", "atac_qc_primary", "gene_activity", N_RESAMPLES,
  PRIMARY_MIN_MATCHED, max_top = 150L, stable_abs = 0.20,
  min_detection_fraction = 0.05, min_detection_cells = 5L
)
ga_high <- run_count_contrasts(
  ga, md, "high_depth", "atac_qc_high_depth", "gene_activity", N_RESAMPLES,
  SENSITIVITY_MIN_MATCHED, max_top = 150L, stable_abs = 0.20,
  min_detection_fraction = 0.05, min_detection_cells = 5L
)
ga_results <- rbindlist(list(ga_primary$results, ga_high$results), fill = TRUE)
ga_status <- rbindlist(list(ga_primary$status, ga_high$status), fill = TRUE)
write_tsv(ga_results, file.path(DIR$ga, "depth_matched_gene_activity_effects_top_and_stable.tsv.gz"))
write_tsv(ga_status, file.path(DIR$ga, "depth_matched_gene_activity_resampling_status.tsv"))
write_tsv(ga_high$results, file.path(DIR$sensitivity, "high_depth_gene_activity_effects_top_and_stable.tsv.gz"))

message("Testing whether the two MGE identities are supported in each sample.")
mge_cells <- md[
  atac_qc_primary == TRUE &
    updated_celltype %in% c("MGE-CIN (Lhx6+)", "MGE-pallidal (Lhx8+)"),
  cell
]
mge_md <- md[match(mge_cells, cell)]

sample_identity_effects <- function(mat, assay_name, count_like = FALSE) {
  ans <- list()
  ai <- 0L
  for (su in unique(mge_md$sample_unit)) {
    z <- mge_md[sample_unit == su]
    a <- z[updated_celltype == "MGE-CIN (Lhx6+)", cell]
    b <- z[updated_celltype == "MGE-pallidal (Lhx8+)", cell]
    if (min(length(a), length(b)) < 8) next
    if (count_like) {
      x <- Matrix::rowSums(mat[, a, drop = FALSE])
      y <- Matrix::rowSums(mat[, b, drop = FALSE])
      effect <- log2((y / pmax(sum(y), 1) * 1e6 + 0.5) / (x / pmax(sum(x), 1) * 1e6 + 0.5))
    } else {
      effect <- Matrix::rowMeans(mat[, b, drop = FALSE]) - Matrix::rowMeans(mat[, a, drop = FALSE])
    }
    ai <- ai + 1L
    ans[[ai]] <- data.table(
      assay = assay_name, feature = rownames(mat), sample_unit = su,
      effect_pallidal_minus_CIN = effect, n_CIN = length(a), n_pallidal = length(b)
    )
  }
  rbindlist(ans, fill = TRUE)
}

mge_cv <- sample_identity_effects(cv, "chromVAR", FALSE)
mge_ga <- sample_identity_effects(ga, "GeneActivity", TRUE)
rna <- get_layer(obj, "SCT", "data")
rna <- rna[Matrix::rowSums(rna[, mge_cells, drop = FALSE] > 0) >= 10, , drop = FALSE]
mge_rna <- sample_identity_effects(rna, "RNA", FALSE)
mge_all <- rbindlist(list(mge_cv, mge_ga, mge_rna), fill = TRUE)
mge_all <- mge_all[is.finite(effect_pallidal_minus_CIN)]
mge_summary <- mge_all[, .(
  samples_tested = uniqueN(sample_unit),
  median_effect = median(effect_pallidal_minus_CIN, na.rm = TRUE),
  min_effect = min(effect_pallidal_minus_CIN, na.rm = TRUE),
  max_effect = max(effect_pallidal_minus_CIN, na.rm = TRUE),
  sign_consistency = max(mean(effect_pallidal_minus_CIN > 0), mean(effect_pallidal_minus_CIN < 0))
), by = .(assay, feature)]
mge_summary[, support := fifelse(samples_tested >= 3 & sign_consistency >= 0.75, "sample-consistent", "not_consistent")]
write_tsv(mge_all, file.path(DIR$tables, "MGE_two_cluster_effects_by_sample.tsv.gz"))
write_tsv(mge_summary, file.path(DIR$tables, "MGE_two_cluster_multimodal_support.tsv.gz"))

stability_join <- function(x, feature_type) {
  p <- x[tier == "primary", .(
    scope, contrast, feature,
    primary_effect = effect_median,
    primary_low = ci_low,
    primary_high = ci_high,
    primary_status = technical_stability
  )]
  h <- x[tier == "high_depth", .(
    scope, contrast, feature,
    high_effect = effect_median,
    high_low = ci_low,
    high_high = ci_high,
    high_status = technical_stability
  )]
  z <- merge(p, h, by = c("scope", "contrast", "feature"), all = FALSE)
  z[, feature_type := feature_type]
  z[, tier_concordance := fifelse(
    sign(primary_effect) == sign(high_effect) &
      primary_status == "resampling_stable" & high_status == "resampling_stable",
    "stable_both_tiers",
    fifelse(sign(primary_effect) == sign(high_effect), "direction_only", "discordant")
  )]
  z
}

cross_tier <- rbindlist(list(
  stability_join(peak_results, "peak"),
  stability_join(motif_results, "chromVAR"),
  stability_join(ga_results, "GeneActivity")
), fill = TRUE)
write_tsv(cross_tier, file.path(DIR$sensitivity, "primary_vs_high_depth_stability.tsv.gz"))

ctcf <- motif_results[grepl("^CTCF($|::|\\(|/)", feature, ignore.case = TRUE)]
write_tsv(ctcf, file.path(DIR$motifs, "CTCF_depth_matched_results.tsv"))

top_motif <- motif_results[
  tier == "primary" & grepl("Het_vs_Control", contrast) &
    technical_stability != "not_stable"
][order(-abs(effect_median))][seq_len(min(.N, 40))]
if (nrow(top_motif)) {
  top_motif[, label := paste(scope, contrast, feature, sep = " | ")]
  top_motif[, label := factor(label, levels = rev(label))]
  p <- ggplot(top_motif, aes(effect_median, label, color = effect_median > 0)) +
    geom_vline(xintercept = 0, color = "#777777", linewidth = 0.35) +
    geom_errorbarh(aes(xmin = ci_low, xmax = ci_high), height = 0.15, linewidth = 0.35) +
    geom_point(size = 1.8) +
    scale_color_manual(values = c("TRUE" = "#C84B31", "FALSE" = "#2F6690"), guide = "none") +
    labs(
      title = "Depth-matched motif activity effects",
      subtitle = "Het − Control chromVAR deviation; technical resampling intervals",
      x = "Median effect (95% empirical interval)", y = NULL
    ) + theme_tel(8)
  save_plot_both(p, "05_motif_activity_resampling_forest", 10, 10)
}

writeLines(capture.output(sessionInfo()), file.path(DIR$logs, "02_depth_matched_resampling_sessionInfo.txt"))
message("02 complete.")
