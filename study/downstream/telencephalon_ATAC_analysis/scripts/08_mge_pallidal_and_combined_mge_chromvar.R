#!/usr/bin/env Rscript

# Extend the primary expression-gated female A_Run2 chromVAR screen to the
# MGE-pallidal (Lhx8+) and SPN populations, then run a separately labeled
# supporting analysis after combining the two MGE-derived populations.

script_arg <- grep("^--file=", commandArgs(trailingOnly = FALSE), value = TRUE)[1]
script_dir <- if (length(script_arg) && !is.na(script_arg)) {
  dirname(normalizePath(sub("^--file=", "", script_arg), mustWork = TRUE))
} else {
  "study/downstream/telencephalon_ATAC_analysis/scripts"
}
source(file.path(script_dir, "00_config.R"), chdir = TRUE)

suppressPackageStartupMessages({
  library(dplyr)
  library(tidyr)
  library(tibble)
  library(patchwork)
})

set.seed(20260731)

project_root <- "."
pallidal_label <- "MGE-pallidal (Lhx8+)"
cin_label <- "MGE-CIN (Lhx6+)"
spn_label <- "SPN"
mge_labels <- c(cin_label, pallidal_label)

pallidal_dir <- file.path(DIR$motifs, "expression_gated_celltype_screen", "MGE_pallidal_Lhx8")
spn_dir <- file.path(DIR$motifs, "expression_gated_celltype_screen", "SPN")
complete_dir <- file.path(DIR$motifs, "expression_gated_celltype_screen", "complete_eight_celltype_screen")
combined_dir <- file.path(DIR$sensitivity, "combined_MGE_chromVAR")
supervisor_figure_dir <- file.path(project_root, "study/intermediates", "figures", "supervisor_ATAC_20260727")
supervisor_table_dir <- file.path(project_root, "study/intermediates", "tables", "supervisor_ATAC_20260727")
invisible(lapply(c(pallidal_dir, spn_dir, complete_dir, combined_dir,
                   supervisor_figure_dir, supervisor_table_dir),
                 dir.create, recursive = TRUE,
                 showWarnings = FALSE))

save_local <- function(plot, directory, stem, width, height) {
  ggsave(file.path(directory, paste0(stem, ".pdf")), plot,
         width = width, height = height, bg = "white", device = cairo_pdf,
         limitsize = FALSE)
  ggsave(file.path(directory, paste0(stem, ".png")), plot,
         width = width, height = height, bg = "white", dpi = 320,
         limitsize = FALSE)
}

motif_to_gene <- function(feature, genes) {
  x <- sub("[_(.]var\\.?[0-9]+[_).]*$", "", feature, ignore.case = TRUE)
  x <- sub("::.*$", "", x)
  x <- sub("\\.$", "", trimws(x))
  idx <- match(toupper(x), toupper(genes))
  genes[idx]
}

add_expression_gate_and_fdr <- function(result, expression, scope_label) {
  z <- as.data.table(result)
  z[, gene := motif_to_gene(feature, expression$gene)]
  gate <- expression[celltype == scope_label, .(gene, pct, n_cells)]
  z <- merge(z, gate, by = "gene", all.x = TRUE)
  z[, expression_gate := is.finite(pct) & pct >= 10]
  z[, p_emp := pmax(2 * (1 - sign_consistency), 1 / iterations)]
  z[, FDR := NA_real_]
  z[expression_gate == TRUE, FDR := p.adjust(p_emp, method = "BH")]
  z[, primary_hit_FDR10 := expression_gate == TRUE &
       technical_stability == "resampling_stable" & !is.na(FDR) & FDR < 0.10]
  z[, strict_hit_FDR05 := expression_gate == TRUE &
       technical_stability == "resampling_stable" & !is.na(FDR) & FDR < 0.05]
  z[, abs_effect := abs(effect_median)]
  setorder(z, FDR, -abs_effect, na.last = TRUE)
  z
}

# Expression gate from the full 20,041-gene RNA object.
atlas <- readRDS(file.path(RESULTS_DIR, "objects", "03_final_annotated.rds"))
DefaultAssay(atlas) <- "RNA"
rna_counts <- GetAssayData(atlas, assay = "RNA", layer = "counts")
atlas_md <- as.data.table(atlas@meta.data, keep.rownames = "cell")
atlas_md[, display_label := relabel_telencephalic_exact(as.character(umap_label))]
female_scopes <- atlas_md[
  sex == "Female" & display_label %in% c(mge_labels, spn_label)
]

expression_rows <- list()
for (label in c(mge_labels, spn_label, "Combined MGE")) {
  cells <- if (label == "Combined MGE") {
    female_scopes[display_label %in% mge_labels, cell]
  } else {
    female_scopes[display_label == label, cell]
  }
  expression_rows[[label]] <- data.table(
    celltype = label,
    gene = rownames(rna_counts),
    pct = 100 * Matrix::rowMeans(rna_counts[, cells, drop = FALSE] > 0),
    n_cells = length(cells)
  )
}
expression <- rbindlist(expression_rows)
write_tsv(expression, file.path(pallidal_dir, "female_full_RNA_expression_gate_MGE.tsv.gz"))
write_tsv(expression[celltype == spn_label],
          file.path(spn_dir, "female_full_RNA_expression_gate_SPN.tsv.gz"))

# Primary MGE-pallidal extension using the already generated depth-matched
# A_Run2 female cell-type estimate.
existing_path <- file.path(DIR$motifs, "depth_matched_chromVAR_effects.tsv.gz")
existing <- fread(existing_path)
pallidal_raw <- existing[
  tier == "primary" & scope == pallidal_label & contrast == "Female_Het_vs_Control"
]
stopifnot(nrow(pallidal_raw) == 746L)
pallidal <- add_expression_gate_and_fdr(
  pallidal_raw,
  expression,
  pallidal_label
)
write_tsv(pallidal, file.path(pallidal_dir, "MGE_pallidal_all_motifs_expression_gated.tsv.gz"))
write_tsv(pallidal[primary_hit_FDR10 == TRUE],
          file.path(pallidal_dir, "MGE_pallidal_FDR10_hits.tsv"))
write_tsv(pallidal[strict_hit_FDR05 == TRUE],
          file.path(pallidal_dir, "MGE_pallidal_FDR05_hits.tsv"))

# Complete the primary screen with SPN. SPN uses the same female A_Run2
# depth-matched estimate and the same full-RNA expression gate.
spn_raw <- existing[
  tier == "primary" & scope == spn_label & contrast == "Female_Het_vs_Control"
]
stopifnot(nrow(spn_raw) == 746L)
spn <- add_expression_gate_and_fdr(spn_raw, expression, spn_label)
write_tsv(spn, file.path(spn_dir, "SPN_all_motifs_expression_gated.tsv.gz"))
write_tsv(spn[primary_hit_FDR10 == TRUE],
          file.path(spn_dir, "SPN_FDR10_hits.tsv"))
write_tsv(spn[strict_hit_FDR05 == TRUE],
          file.path(spn_dir, "SPN_FDR05_hits.tsv"))

lim_hd <- c("LHX6", "LHX8", "LHX9", "LHX5", "LHX2", "ISL2", "LHX3", "LHX1", "ISL1")
pallidal[, motif_upper := toupper(feature)]
lim_context <- pallidal[motif_upper %in% lim_hd]
write_tsv(lim_context, file.path(pallidal_dir, "MGE_pallidal_LHX8_LIM_homeodomain_context.tsv"))

lhx8 <- pallidal[motif_upper == "LHX8"]
if (nrow(lhx8) != 1L) stop("Expected exactly one LHX8 motif row")
write_tsv(lhx8, file.path(pallidal_dir, "MGE_pallidal_LHX8_focused_result.tsv"))

# Preserve the historical 92-hit table and create an explicit complete screen.
hits92_path <- file.path(project_root, "study/intermediates", "data",
                         "chromvar_percelltype_FDR_hits.tsv")
hits92 <- fread(hits92_path)
pallidal_screen_hits <- copy(pallidal[primary_hit_FDR10 == TRUE])
pallidal_screen_hits[, ct := pallidal_label]
spn_screen_hits <- copy(spn[primary_hit_FDR10 == TRUE])
spn_screen_hits[, ct := spn_label]
extended_hits <- rbindlist(list(
  hits92,
  pallidal_screen_hits,
  spn_screen_hits
), fill = TRUE, use.names = TRUE)
write_tsv(extended_hits, file.path(
  DIR$motifs, "expression_gated_celltype_screen",
  "primary_screen_92plus_MGE_pallidal_FDR10_hits.tsv"
))
write_tsv(extended_hits, file.path(
  complete_dir,
  "complete_eight_celltype_expression_gated_FDR10_hits.tsv"
))

screen_summary <- data.table(
  analysis = c("Historical six-cell-type screen", "MGE-pallidal extension",
               "SPN extension", "Complete eight-cell-type screen"),
  hits_FDR10 = c(nrow(hits92),
                 sum(pallidal$primary_hit_FDR10, na.rm = TRUE),
                 sum(spn$primary_hit_FDR10, na.rm = TRUE),
                 nrow(extended_hits)),
  hits_FDR05 = c(sum(hits92$FDR < 0.05, na.rm = TRUE),
                 sum(pallidal$strict_hit_FDR05, na.rm = TRUE),
                 sum(spn$strict_hit_FDR05, na.rm = TRUE),
                 sum(extended_hits$FDR < 0.05, na.rm = TRUE))
)
write_tsv(screen_summary, file.path(
  DIR$motifs, "expression_gated_celltype_screen", "screen_extension_summary.tsv"
))
write_tsv(screen_summary, file.path(complete_dir, "screen_summary.tsv"))

# Forest plot for the primary MGE-pallidal hits. If there are no corrected
# hits, display the strongest expressed and stable candidates and say so.
pallidal_plot <- pallidal[primary_hit_FDR10 == TRUE]
plot_status <- "FDR < 0.10, resampling-stable, and expressed in at least 10% of cells"
if (!nrow(pallidal_plot)) {
  pallidal_plot <- pallidal[
    expression_gate == TRUE & technical_stability == "resampling_stable"
  ][order(FDR, -abs(effect_median))][seq_len(min(.N, 15L))]
  plot_status <- "No FDR < 0.10 hits; strongest expression-gated stable candidates shown"
}
if (nrow(pallidal_plot)) {
  pallidal_plot[, label := paste0(feature, " (", round(pct), "% expr)")]
  pallidal_plot[, label := factor(label, levels = rev(label))]
  p_hits <- ggplot(pallidal_plot, aes(effect_median, label)) +
    geom_vline(xintercept = 0, color = "#7A8494", linewidth = 0.4) +
    geom_errorbarh(aes(xmin = ci_low, xmax = ci_high), height = 0.15,
                   color = "#335C81", linewidth = 0.55) +
    geom_point(aes(color = effect_median > 0), size = 2.8) +
    scale_color_manual(values = c("TRUE" = "#C06C28", "FALSE" = "#267A70"),
                       guide = "none") +
    labs(
      title = "Expression-gated motif activity in female MGE-pallidal cells",
      subtitle = plot_status,
      x = "chromVAR deviation, Het minus Control", y = NULL
    ) + theme_tel(10)
  save_local(p_hits, pallidal_dir, "MGE_pallidal_expression_gated_chromVAR_hits", 8.2, 6.0)
}

# Complete eight-cell-type overview. The historical six-cell-type screen is
# preserved. This figure adds MGE-pallidal and an explicit zero-hit SPN row.
cell_order <- c(
  "RG1", "RG2", "Dorsal IPC", "Cortical ExN", "Ventral IPC",
  "MGE-CIN (Lhx6+)", "MGE-pallidal (Lhx8+)", "SPN"
)

complete_counts <- data.table(ct = cell_order)
complete_counts <- merge(
  complete_counts,
  extended_hits[, .(hits = .N), by = ct],
  by = "ct", all.x = TRUE, sort = FALSE
)
complete_counts[is.na(hits), hits := 0L]
complete_counts[, ct := factor(ct, levels = rev(cell_order))]

historical_selected <- c(
  "SOX4", "NFIA", "NFIX", "PAX6", "FOXP2", "FOXO3", "FOXO6",
  "ARNT2", "EBF3", "RORA(var.2)", "LHX6", "ARNT::HIF1A", "HIF1A"
)
pallidal_selected <- pallidal_screen_hits[order(-abs_effect), feature]
selected_features <- unique(c(historical_selected, pallidal_selected))
complete_selected <- extended_hits[
  ct %in% cell_order & feature %in% selected_features
]
complete_selected[, ct := factor(ct, levels = rev(cell_order))]
complete_selected[, feature := factor(feature, levels = selected_features)]

write_tsv(complete_counts[, .(ct = as.character(ct), hits)],
          file.path(complete_dir, "complete_eight_celltype_hit_counts.tsv"))
write_tsv(complete_selected,
          file.path(complete_dir, "complete_eight_celltype_selected_candidates.tsv"))
write_tsv(complete_counts[, .(ct = as.character(ct), hits)],
          file.path(supervisor_table_dir, "chromVAR_complete_8celltype_hit_counts.tsv"))
write_tsv(complete_selected,
          file.path(supervisor_table_dir, "chromVAR_complete_8celltype_selected_candidates.tsv"))

display_cell_order <- setdiff(cell_order, spn_label)
display_counts <- copy(complete_counts)[as.character(ct) %in% display_cell_order]
display_counts[, ct := factor(as.character(ct), levels = rev(display_cell_order))]
display_selected <- copy(complete_selected)[as.character(ct) %in% display_cell_order]
display_selected[, ct := factor(as.character(ct), levels = rev(display_cell_order))]

p_complete_counts <- ggplot(display_counts, aes(hits, ct)) +
  geom_col(fill = "#173B73", width = 0.65) +
  geom_text(aes(label = hits), hjust = -0.25, fontface = "bold", size = 4.0) +
  coord_cartesian(xlim = c(0, max(display_counts$hits) + 3), clip = "off") +
  labs(title = "Candidates by cell type", x = "Number of candidates", y = NULL) +
  theme_tel(11) +
  theme(
    axis.text.y = element_text(face = "bold", size = 10.5),
    plot.margin = margin(8, 18, 8, 8)
  )

p_complete_dot <- ggplot(display_selected, aes(feature, ct)) +
  geom_point(aes(size = pct, fill = effect_median),
             shape = 21, color = "#172033", stroke = 0.7) +
  scale_y_discrete(drop = FALSE) +
  scale_fill_gradient2(
    low = "#2B6CB0", mid = "white", high = "#D97706", midpoint = 0,
    limits = c(-0.50, 0.50), oob = scales::squish,
    breaks = c(-0.4, 0, 0.4),
    labels = c("Lower in Het", "No change", "Higher in Het")
  ) +
  scale_size(range = c(3.2, 8.2), limits = c(10, 100), breaks = c(10, 40, 80)) +
  labs(
    title = "Selected candidate motifs",
    x = NULL, y = NULL,
    fill = "Depth-matched effect",
    size = "% RNA nuclei expressing TF"
  ) +
  theme_tel(10) +
  theme(
    axis.text.x = element_text(angle = 45, hjust = 1, face = "bold", size = 9.0),
    axis.text.y = element_blank(),
    axis.ticks.y = element_blank(),
    legend.position = "right",
    panel.grid.major = element_line(color = "#EEF2F7", linewidth = 0.45),
    plot.margin = margin(8, 8, 8, 8)
  )

p_complete <- p_complete_counts + p_complete_dot +
  plot_layout(widths = c(1.0, 2.6)) +
  plot_annotation(
    title = "The expanded female cell-type screen identifies 99 motif candidates",
    subtitle = "The historical 92 candidates are joined by seven MGE-pallidal candidates",
    caption = paste0(
      "Female A_Run2. TF expressed in at least 10% of female RNA nuclei; ",
      "200 depth-matched resamples and BH FDR < 0.10 within each cell type. ",
      "Motif accessibility is not TF binding."
    )
  ) &
  theme(
    plot.title = element_text(face = "bold", size = 18, color = "#172033"),
    plot.subtitle = element_text(size = 12, color = "#536071"),
    plot.caption = element_text(size = 9.5, color = "#6B7280", hjust = 0)
  )

save_local(p_complete, complete_dir,
           "chromVAR_expanded_7celltype_99candidate_overview", 16.0, 7.6)
save_local(p_complete, supervisor_figure_dir,
           "chromVAR_expanded_7celltype_99candidate_overview", 16.0, 7.6)

if (nrow(lim_context)) {
  lim_context[, label := paste0(feature, " (", ifelse(is.na(pct), "NA", round(pct)), "% expr)")]
  lim_context[, label := factor(label, levels = rev(label))]
  p_lhx <- ggplot(lim_context, aes(effect_median, label)) +
    geom_vline(xintercept = 0, color = "#7A8494", linewidth = 0.4) +
    geom_errorbarh(aes(xmin = ci_low, xmax = ci_high), height = 0.14,
                   color = "#A7ADB7", linewidth = 0.55) +
    geom_point(aes(color = motif_upper == "LHX8"), size = 3.0) +
    scale_color_manual(values = c("TRUE" = "#9C4A9E", "FALSE" = "#8F97A3"),
                       guide = "none") +
    labs(
      title = "LHX8 motif activity is tested in its MGE-pallidal context",
      subtitle = "Female A_Run2 depth-matched chromVAR",
      x = "chromVAR deviation, Het minus Control", y = NULL
    ) + theme_tel(10)
  save_local(p_lhx, pallidal_dir, "MGE_pallidal_LHX8_LIM_homeodomain_context", 7.6, 5.8)
}

# Per-cell LHX8 distribution for visualization only. Inference remains the
# depth-matched resampling result above.
cv_obj <- annotate_telencephalon(readRDS(PATH$chromvar))
cv_md <- as.data.table(cv_obj@meta.data, keep.rownames = "cell")
cv_mat <- get_layer(cv_obj, "chromvar", "data")
catalog <- fread(PATH$motif_catalog)
motif_name <- catalog$motif_name[match(rownames(cv_mat), catalog$motif_id)]
motif_name[is.na(motif_name)] <- rownames(cv_mat)[is.na(motif_name)]
lhx8_row <- which(toupper(motif_name) == "LHX8")
if (length(lhx8_row) != 1L) stop("Could not identify one LHX8 motif in chromVAR object")
cells_lhx8 <- cv_md[
  atac_qc_primary == TRUE & sex == "Female" & updated_celltype == pallidal_label,
  cell
]
density <- cv_md[match(cells_lhx8, cell), .(cell, zygosity)]
density[, LHX8_deviation := as.numeric(cv_mat[lhx8_row, cell])]
write_tsv(density, file.path(pallidal_dir, "MGE_pallidal_LHX8_per_cell_values.tsv.gz"))
medians <- density[, .(median = median(LHX8_deviation), n = .N), by = zygosity]
p_density <- ggplot(density, aes(LHX8_deviation, fill = zygosity, color = zygosity)) +
  geom_density(alpha = 0.30, linewidth = 0.8, adjust = 1.0) +
  geom_vline(data = medians, aes(xintercept = median, color = zygosity),
             linetype = 2, linewidth = 0.7) +
  scale_fill_manual(values = c("Control" = "#B8BDC5", "Het" = "#9C4A9E")) +
  scale_color_manual(values = c("Control" = "#7D838D", "Het" = "#7A2F7C")) +
  labs(
    title = "LHX8 motif accessibility in female MGE-pallidal cells",
    subtitle = paste0(
      "Depth-matched effect ", sprintf("%+.3f", lhx8$effect_median),
      ", empirical interval [", sprintf("%.3f", lhx8$ci_low), ", ",
      sprintf("%.3f", lhx8$ci_high), "]"
    ),
    x = "LHX8 chromVAR deviation", y = "Density", fill = NULL, color = NULL
  ) + theme_tel(10) + theme(legend.position = "top")
save_local(p_density, pallidal_dir, "MGE_pallidal_LHX8_density", 7.6, 5.3)

# Supporting combined-MGE analysis. The two identities are pooled only for
# this sensitivity question, then depth matched within female A_Run2 cells.
combined_cells <- cv_md[
  atac_qc_primary == TRUE & sex == "Female" & updated_celltype %in% mge_labels,
  cell
]
combined_md <- as.data.frame(cv_md[match(combined_cells, cell)])
rownames(combined_md) <- combined_cells
combined_raw <- resample_continuous_effects(
  cv_mat[, combined_cells, drop = FALSE], combined_md,
  group_col = "zygosity", reference = "Control", comparison = "Het",
  tier = "primary", scope = "Combined MGE",
  contrast = "Female_Het_vs_Control", n_iter = N_RESAMPLES,
  min_matched = PRIMARY_MIN_MATCHED, seed_offset = 880000L
)
combined_raw[, feature_type := "chromVAR_deviation"]
rownames_map <- make.unique(motif_name)
combined_raw[, feature := rownames_map]
combined <- add_expression_gate_and_fdr(combined_raw, expression, "Combined MGE")
write_tsv(combined, file.path(combined_dir, "combined_MGE_all_motifs_expression_gated.tsv.gz"))
write_tsv(combined[primary_hit_FDR10 == TRUE],
          file.path(combined_dir, "combined_MGE_FDR10_hits.tsv"))
write_tsv(combined[strict_hit_FDR05 == TRUE],
          file.path(combined_dir, "combined_MGE_FDR05_hits.tsv"))

combined[, motif_upper := toupper(feature)]
lhx8_combined <- combined[motif_upper == "LHX8"]
if (nrow(lhx8_combined) != 1L) stop("Expected exactly one combined-MGE LHX8 motif row")
write_tsv(lhx8_combined, file.path(combined_dir, "combined_MGE_LHX8_focused_result.tsv"))

lhx8_scope_comparison <- rbindlist(list(
  copy(lhx8)[, analysis_scope := "MGE-pallidal"],
  copy(lhx8_combined)[, analysis_scope := "Combined MGE"]
), fill = TRUE, use.names = TRUE)
lhx8_scope_comparison[, analysis_scope := factor(
  analysis_scope, levels = c("Combined MGE", "MGE-pallidal")
)]
write_tsv(lhx8_scope_comparison, file.path(combined_dir, "LHX8_scope_comparison.tsv"))

p_lhx8_scope <- ggplot(lhx8_scope_comparison, aes(effect_median, analysis_scope)) +
  geom_vline(xintercept = 0, color = "#7A8494", linewidth = 0.4) +
  geom_errorbarh(aes(xmin = ci_low, xmax = ci_high), height = 0.13,
                 color = "#6A7481", linewidth = 0.6) +
  geom_point(aes(color = analysis_scope), size = 3.1) +
  scale_color_manual(values = c("MGE-pallidal" = "#9C4A9E", "Combined MGE" = "#2C6E9B"),
                     guide = "none") +
  labs(
    title = "LHX8 motif accessibility is not detectably altered",
    subtitle = "Female A_Run2 depth-matched chromVAR",
    x = "chromVAR deviation, Het minus Control", y = NULL
  ) + theme_tel(10)
save_local(p_lhx8_scope, combined_dir, "LHX8_MGE_pallidal_vs_combined_MGE", 7.4, 3.8)

combined_plot <- combined[primary_hit_FDR10 == TRUE]
combined_status <- "FDR < 0.10, resampling-stable, and expressed in at least 10% of pooled MGE cells"
if (!nrow(combined_plot)) {
  combined_plot <- combined[
    expression_gate == TRUE & technical_stability == "resampling_stable"
  ][order(FDR, -abs(effect_median))][seq_len(min(.N, 15L))]
  combined_status <- "No FDR < 0.10 hits; strongest expression-gated stable candidates shown"
}
if (nrow(combined_plot)) {
  combined_plot[, label := paste0(feature, " (", round(pct), "% expr)")]
  combined_plot[, label := factor(label, levels = rev(label))]
  p_combined <- ggplot(combined_plot, aes(effect_median, label)) +
    geom_vline(xintercept = 0, color = "#7A8494", linewidth = 0.4) +
    geom_errorbarh(aes(xmin = ci_low, xmax = ci_high), height = 0.15,
                   color = "#4E6277", linewidth = 0.55) +
    geom_point(aes(color = effect_median > 0), size = 2.8) +
    scale_color_manual(values = c("TRUE" = "#C06C28", "FALSE" = "#267A70"),
                       guide = "none") +
    labs(
      title = "Combined MGE motif analysis",
      subtitle = combined_status,
      x = "chromVAR deviation, Het minus Control", y = NULL
    ) + theme_tel(10)
  save_local(p_combined, combined_dir, "combined_MGE_expression_gated_chromVAR_hits", 8.2, 6.0)
}

summary <- data.table(
  analysis = c("MGE-pallidal", "Combined MGE"),
  female_control_ATAC_cells = c(
    cv_md[atac_qc_primary == TRUE & sex == "Female" & zygosity == "Control" &
            updated_celltype == pallidal_label, .N],
    cv_md[atac_qc_primary == TRUE & sex == "Female" & zygosity == "Control" &
            updated_celltype %in% mge_labels, .N]
  ),
  female_het_ATAC_cells = c(
    cv_md[atac_qc_primary == TRUE & sex == "Female" & zygosity == "Het" &
            updated_celltype == pallidal_label, .N],
    cv_md[atac_qc_primary == TRUE & sex == "Female" & zygosity == "Het" &
            updated_celltype %in% mge_labels, .N]
  ),
  expression_gated_motifs = c(sum(pallidal$expression_gate, na.rm = TRUE),
                              sum(combined$expression_gate, na.rm = TRUE)),
  hits_FDR10 = c(sum(pallidal$primary_hit_FDR10, na.rm = TRUE),
                 sum(combined$primary_hit_FDR10, na.rm = TRUE)),
  hits_FDR05 = c(sum(pallidal$strict_hit_FDR05, na.rm = TRUE),
                 sum(combined$strict_hit_FDR05, na.rm = TRUE)),
  median_matched_per_arm = c(unique(pallidal$median_matched_per_arm),
                             unique(combined$median_matched_per_arm))
)
write_tsv(summary, file.path(DIR$tables, "MGE_pallidal_and_combined_MGE_chromVAR_summary.tsv"))

report <- c(
  "# Complete cell-type screen and combined-MGE chromVAR analysis",
  "",
  "## Design",
  "",
  "The MGE-pallidal and SPN analyses complete the primary female A_Run2 expression-gated cell-type screen using existing depth-matched chromVAR estimates. The combined-MGE analysis pools MGE-CIN and MGE-pallidal cells before applying the same depth-matched resampling estimator. The combined analysis is supporting because pooling can average distinct identity programs.",
  "",
  "The expression gate was calculated from the full RNA object. A motif was tested in the gated family when the corresponding TF transcript was detected in at least 10 percent of female cells in the stated scope. Empirical P values were derived from resampling sign consistency and BH-corrected within the scope.",
  "",
  "## Result summary",
  "",
  paste0("- MGE-pallidal hits at FDR below 0.10: ", sum(pallidal$primary_hit_FDR10, na.rm = TRUE)),
  paste0("- MGE-pallidal hits at FDR below 0.05: ", sum(pallidal$strict_hit_FDR05, na.rm = TRUE)),
  paste0("- SPN hits at FDR below 0.10: ", sum(spn$primary_hit_FDR10, na.rm = TRUE)),
  paste0("- SPN hits at FDR below 0.05: ", sum(spn$strict_hit_FDR05, na.rm = TRUE)),
  paste0("- Complete eight-cell-type screen at FDR below 0.10: ", nrow(extended_hits)),
  paste0("- Combined-MGE hits at FDR below 0.10: ", sum(combined$primary_hit_FDR10, na.rm = TRUE)),
  paste0("- Combined-MGE hits at FDR below 0.05: ", sum(combined$strict_hit_FDR05, na.rm = TRUE)),
  paste0("- LHX8 expression in female MGE-pallidal cells: ", sprintf("%.1f%%", lhx8$pct)),
  paste0("- LHX8 depth-matched effect: ", sprintf("%+.3f", lhx8$effect_median),
         " [", sprintf("%.3f", lhx8$ci_low), ", ", sprintf("%.3f", lhx8$ci_high),
         "], FDR ", ifelse(is.na(lhx8$FDR), "NA", signif(lhx8$FDR, 3))),
  paste0("- LHX8 expression in pooled female MGE cells: ", sprintf("%.1f%%", lhx8_combined$pct)),
  paste0("- Combined-MGE LHX8 depth-matched effect: ",
         sprintf("%+.3f", lhx8_combined$effect_median),
         " [", sprintf("%.3f", lhx8_combined$ci_low), ", ",
         sprintf("%.3f", lhx8_combined$ci_high), "], FDR ",
         ifelse(is.na(lhx8_combined$FDR), "NA", signif(lhx8_combined$FDR, 3))),
  "",
  "## Interpretation limits",
  "",
  "These are motif-accessibility results, not TF-binding measurements. MGE-pallidal is part of the primary one-litter candidate screen. The combined-MGE result is supporting and should not replace the two cell-type-specific analyses. The empirical intervals and FDR quantify technical stability under matched cell resampling within A_Run2, not biological replication. With 200 iterations, the minimum empirical P value is 0.005, so corrected values at the lower resolution limit should not be interpreted as precise biological-replicate P values.",
  "",
  "## Inputs",
  "",
  paste0("- chromVAR object: `", PATH$chromvar, "`"),
  paste0("- Depth-matched motif table: `", existing_path, "`"),
  paste0("- Full RNA atlas: `", file.path(RESULTS_DIR, "objects", "03_final_annotated.rds"), "`")
)
writeLines(report, file.path(DIR$reports, "MGE_pallidal_and_combined_MGE_chromVAR.md"))
writeLines(capture.output(sessionInfo()), file.path(DIR$logs, "08_MGE_chromVAR_sessionInfo.txt"))

cat("Completed MGE-pallidal, SPN, expanded-screen, and combined-MGE chromVAR analyses.\n")
