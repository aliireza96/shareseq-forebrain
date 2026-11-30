#!/usr/bin/env Rscript

source(file.path(dirname(normalizePath(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)[1]))), "00_config.R"))

message("Loading fixed full-atlas ATAC feature object; raw cells and counts are unchanged.")
obj <- annotate_telencephalon(readRDS(PATH$atac))
md <- as.data.table(obj@meta.data, keep.rownames = "cell")
md[, updated_celltype := as.character(updated_celltype)]
md[, group := paste(sex, zygosity)]
md[, primary_status := fifelse(atac_qc_primary, "Primary pass", "Primary fail")]
md[, sensitivity_status := fifelse(atac_qc_high_depth, "≥500 fragments", "<500 fragments")]

qc_cells <- md[, .(
  cell, run, litter, sample, sample_unit, sex, zygosity, cluster,
  updated_celltype_source, updated_celltype, updated_lineage,
  atac_nfrag, nCount_ATAC, nFeature_ATAC,
  FRiP_consensus, TSS.enrichment, nucleosome_signal,
  atac_qc_primary, atac_qc_high_depth
)]
write_tsv(qc_cells, file.path(DIR$qc, "telencephalon_ATAC_per_cell_QC.tsv.gz"))

qc_sample <- md[, .(
  cells_all = .N,
  cells_primary = sum(atac_qc_primary),
  cells_high_depth = sum(atac_qc_high_depth),
  retained_primary_pct = 100 * mean(atac_qc_primary),
  retained_high_depth_pct = 100 * mean(atac_qc_high_depth),
  fragments_median = median(atac_nfrag),
  fragments_q25 = quantile(atac_nfrag, 0.25),
  fragments_q75 = quantile(atac_nfrag, 0.75),
  TSS_median = median(TSS.enrichment, na.rm = TRUE),
  FRiP_median = median(FRiP_consensus, na.rm = TRUE),
  nucleosome_signal_median = median(nucleosome_signal, na.rm = TRUE)
), by = .(sample_unit, sex, zygosity)]
write_tsv(qc_sample, file.path(DIR$qc, "ATAC_QC_by_sample.tsv"))

qc_cluster <- md[, .(
  cells_all = .N,
  cells_primary = sum(atac_qc_primary),
  cells_high_depth = sum(atac_qc_high_depth),
  fragments_median = median(atac_nfrag),
  TSS_median = median(TSS.enrichment, na.rm = TRUE),
  FRiP_median = median(FRiP_consensus, na.rm = TRUE),
  nucleosome_signal_median = median(nucleosome_signal, na.rm = TRUE)
), by = .(updated_celltype, sample_unit, sex, zygosity)]
setorder(qc_cluster, updated_celltype, sex, zygosity)
write_tsv(qc_cluster, file.path(DIR$qc, "ATAC_QC_and_retention_by_celltype_sample.tsv"))
write_tsv(qc_cluster, file.path(DIR$sensitivity, "retained_cells_by_sample_genotype_sex_cluster.tsv"))

thresholds <- c(100L, 200L, 300L, 500L, 750L, 1000L)
threshold_table <- rbindlist(lapply(thresholds, function(th) {
  md[, .(retained_cells = sum(atac_nfrag >= th), retained_pct = 100 * mean(atac_nfrag >= th)),
     by = .(sample_unit, sex, zygosity, updated_celltype)][, threshold := th]
}))
write_tsv(threshold_table, file.path(DIR$sensitivity, "depth_threshold_retention.tsv"))

message("Defining a telencephalon-accessible subset of the frozen, genotype-blind consensus peak catalog.")
primary_cells <- md[atac_qc_primary == TRUE, cell]
atac <- get_layer(obj, "ATAC", "counts")
detect_n <- Matrix::rowSums(atac[, primary_cells, drop = FALSE] > 0)
total_counts <- Matrix::rowSums(atac[, primary_cells, drop = FALSE])
# Retain peaks observed in at least 10 primary cells and with at least 20
# telencephalic counts. This removes atlas-only/near-empty features without
# discarding the sparse regulatory peaks expected in small neuronal clusters.
min_detect <- 10L
peak_keep <- detect_n >= min_detect & total_counts >= 20
peak_catalog <- data.table(
  peak = rownames(atac),
  cells_detected_primary = detect_n,
  total_counts_primary = total_counts,
  retained_telencephalon_catalog = peak_keep
)
write_tsv(peak_catalog, file.path(DIR$peaks, "telencephalon_peak_catalog_detection.tsv.gz"))

parse_peak <- function(x) {
  m <- regexec("^(chr[^-]+)-([0-9]+)-([0-9]+)$", x)
  z <- regmatches(x, m)
  data.table(
    chr = vapply(z, function(v) if (length(v) == 4) v[2] else NA_character_, character(1)),
    start = as.integer(vapply(z, function(v) if (length(v) == 4) v[3] else NA_character_, character(1))),
    end = as.integer(vapply(z, function(v) if (length(v) == 4) v[4] else NA_character_, character(1)))
  )
}
bed <- cbind(parse_peak(peak_catalog[retained_telencephalon_catalog == TRUE, peak]), peak_catalog[retained_telencephalon_catalog == TRUE, .(peak)])
bed <- bed[!is.na(chr)]
fwrite(bed[, .(chr, start, end, peak)], file.path(DIR$peaks, "telencephalon_fixed_peak_catalog.bed"),
       sep = "\t", col.names = FALSE, quote = FALSE)

catalog_summary <- data.table(
  catalog = c("Full-atlas frozen consensus", "Telencephalon-accessible fixed subset"),
  peaks = c(nrow(peak_catalog), sum(peak_keep)),
  role = c(
    "Genotype-blind source feature dictionary; reusable",
    "Primary/sensitivity comparison universe; identical in both tiers"
  )
)
write_tsv(catalog_summary, file.path(DIR$peaks, "peak_catalog_summary.tsv"))

source_map <- c(
  "celltype__Dorsal_radial_glia_neurogenic_proliferating_" = "RG1",
  "celltype__Radial_glia_proliferating_progenitor_glial_primed_" = "RG2",
  "celltype__Intermediate_progenitor_Tbr2_newborn_excitatory_neuron" = "Dorsal IPC",
  "celltype__Cortical_excitatory_neuron_deep_upper_layer_" = "Cortical ExN",
  "celltype__Cajal_Retzius_cell" = "Cajal-Retzius",
  "celltype__Ventral_telencephalic_GABAergic_neuroblast_LGE_CGE_Meis2_proliferating_" = "Ventral IPC",
  "celltype__Striatal_medium_spiny_neuron_LGE_derived_" = "SPN",
  "celltype__MGE_derived_GABAergic_interneuron" = "MGE-CIN (Lhx6+)",
  "celltype__Diencephalic_GABAergic_neuron_Gbx1_Gata3_" = "MGE-pallidal (Lhx8+)"
)
src <- fread(PATH$peak_source_summary)
src <- src[source_type == "celltype" & source_id %in% names(source_map)]
src[, updated_celltype := unname(source_map[source_id])]
src[, reuse_decision := "Reusable MACS2 source call: identical underlying cells; relabel and re-merge only"]
write_tsv(src, file.path(DIR$peaks, "telencephalon_MACS2_source_manifest.tsv"))

message("Computing descriptive cell-type accessibility markers on the fixed catalog.")
peak_mat <- atac[peak_keep, primary_cells, drop = FALSE]
marker_rows <- vector("list", length(LABEL_LEVELS))
for (i in seq_along(LABEL_LEVELS)) {
  ct <- LABEL_LEVELS[[i]]
  in_cells <- md[atac_qc_primary == TRUE & updated_celltype == ct, cell]
  out_cells <- setdiff(primary_cells, in_cells)
  if (length(in_cells) < 10 || length(out_cells) < 10) next
  a <- Matrix::rowSums(peak_mat[, in_cells, drop = FALSE])
  b <- Matrix::rowSums(peak_mat[, out_cells, drop = FALSE])
  effect <- log2((a / pmax(sum(a), 1) * 1e6 + 0.5) / (b / pmax(sum(b), 1) * 1e6 + 0.5))
  marker_rows[[i]] <- data.table(
    updated_celltype = ct,
    peak = rownames(peak_mat),
    log2CPM_celltype_vs_rest = effect,
    detected_cells_in = Matrix::rowSums(peak_mat[, in_cells, drop = FALSE] > 0),
    cells_in = length(in_cells)
  )[order(-log2CPM_celltype_vs_rest)][seq_len(min(250L, nrow(peak_mat)))]
}
markers <- rbindlist(marker_rows, fill = TRUE)
write_tsv(markers, file.path(DIR$peaks, "celltype_accessibility_marker_peaks_top250.tsv.gz"))

p_depth <- ggplot(md, aes(x = interaction(sex, zygosity, sep = "\n"), y = atac_nfrag, fill = zygosity)) +
  geom_violin(scale = "width", trim = TRUE, linewidth = 0.2) +
  geom_boxplot(width = 0.12, outlier.shape = NA, fill = "white", linewidth = 0.25) +
  geom_hline(yintercept = c(PRIMARY_MIN_FRAGMENTS, SENSITIVITY_MIN_FRAGMENTS),
             linetype = c("dashed", "solid"), color = c("#777777", "#B22222")) +
  scale_y_log10() +
  scale_fill_manual(values = c(Control = "#4C78A8", Het = "#E45756")) +
  labs(
    title = "ATAC fragment depth is strongly unbalanced across groups",
    subtitle = "Dashed: primary minimum (200); solid red: sensitivity minimum (500)",
    x = NULL, y = "Fragments per cell (log10)", fill = NULL
  ) + theme_tel()
save_plot_both(p_depth, "01_ATAC_fragment_depth_by_group", 7.2, 5.2)

metrics_long <- melt(
  md,
  id.vars = c("cell", "sex", "zygosity", "group"),
  measure.vars = c("TSS.enrichment", "FRiP_consensus", "nucleosome_signal"),
  variable.name = "metric", value.name = "value"
)
p_qc <- ggplot(metrics_long, aes(group, value, fill = zygosity)) +
  geom_violin(scale = "width", trim = TRUE, linewidth = 0.15) +
  geom_boxplot(width = 0.11, outlier.shape = NA, fill = "white", linewidth = 0.2) +
  facet_wrap(~metric, scales = "free_y", nrow = 1) +
  scale_fill_manual(values = c(Control = "#4C78A8", Het = "#E45756")) +
  labs(title = "Telencephalon-only ATAC quality metrics", x = NULL, y = NULL, fill = NULL) +
  theme_tel(10) + theme(axis.text.x = element_text(angle = 35, hjust = 1))
save_plot_both(p_qc, "02_ATAC_QC_metrics_by_group", 10.5, 4.2)

ret <- melt(
  qc_sample[, .(sex, zygosity, cells_primary, cells_high_depth)],
  id.vars = c("sex", "zygosity"),
  measure.vars = c("cells_primary", "cells_high_depth"),
  variable.name = "tier", value.name = "cells"
)
ret[, tier := factor(tier, levels = c("cells_primary", "cells_high_depth"),
                     labels = c("Primary (≥200 + QC)", "Sensitivity (≥500 + QC)"))]
p_ret <- ggplot(ret, aes(interaction(sex, zygosity, sep = "\n"), cells, fill = tier)) +
  geom_col(position = position_dodge(width = 0.78), width = 0.7) +
  geom_text(aes(label = cells), position = position_dodge(width = 0.78), vjust = -0.25, size = 3) +
  scale_fill_manual(values = c("#3A86A8", "#F4A261")) +
  labs(title = "Retained telencephalic cells", x = NULL, y = "Cells", fill = NULL) +
  theme_tel()
save_plot_both(p_ret, "03_retained_cells_primary_sensitivity", 7.4, 5.0)

if ("atac.umap" %in% Reductions(obj)) {
  emb <- as.data.table(Embeddings(obj, "atac.umap"), keep.rownames = "cell")
  setnames(emb, old = names(emb)[2:3], new = c("ATAC_UMAP_1", "ATAC_UMAP_2"))
  emb <- merge(emb, md[, .(cell, updated_celltype, atac_qc_primary)], by = "cell")
  emb <- emb[atac_qc_primary == TRUE]
  p_umap <- ggplot(emb, aes(ATAC_UMAP_1, ATAC_UMAP_2, color = updated_celltype)) +
    geom_point(size = 0.35, alpha = 0.65) +
    scale_color_manual(values = PALETTE, drop = FALSE) +
    guides(color = guide_legend(override.aes = list(size = 2.5, alpha = 1))) +
    coord_equal() +
    labs(
      title = "ATAC accessibility structure in primary telencephalic cells",
      subtitle = "Updated annotation retains two separate MGE populations",
      x = "ATAC UMAP 1", y = "ATAC UMAP 2", color = NULL
    ) + theme_tel(10)
  save_plot_both(p_umap, "04_ATAC_UMAP_updated_celltypes", 9.5, 6.5)
}

saveRDS(
  list(
    cells = md[, .(cell, updated_celltype_source, updated_celltype, updated_lineage,
                   sex, zygosity, sample_unit,
                   atac_nfrag, atac_qc_primary, atac_qc_high_depth)],
    peak_keep = peak_keep,
    peak_names = rownames(atac)[peak_keep],
    thresholds = list(
      primary_fragments = PRIMARY_MIN_FRAGMENTS,
      high_depth_fragments = SENSITIVITY_MIN_FRAGMENTS,
      min_TSS = MIN_TSS,
      min_FRiP = MIN_FRIP,
      max_nucleosome_signal = MAX_NUCLEOSOME_SIGNAL
    )
  ),
  file.path(DIR$objects, "01_telencephalon_ATAC_analysis_index.rds")
)

writeLines(capture.output(sessionInfo()), file.path(DIR$logs, "01_prepare_qc_sessionInfo.txt"))
message("01 complete: ", nrow(md), " telencephalic Run2 cells; ", sum(md$atac_qc_primary),
        " primary; ", sum(md$atac_qc_high_depth), " high-depth.")
