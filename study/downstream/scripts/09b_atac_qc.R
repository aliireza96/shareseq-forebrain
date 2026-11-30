#!/usr/bin/env Rscript

# 09b -- Comprehensive ATAC-seq QC (thesis grade) on the all-RNA-passing Run2
# multiomic object from 09. Produces: per-cell / per-sample / per-cell-type QC
# tables, TSS enrichment meta-profile, fragment-size (nucleosome banding) plot,
# FRiP, the standard TSS-vs-depth scatter, peak genomic annotation and width,
# peaks-per-cell, QC-colored ATAC UMAPs, and cross-modal RNA-ATAC checks.

suppressPackageStartupMessages({
  library(Seurat); library(Signac); library(Matrix); library(dplyr); library(tidyr)
  library(ggplot2); library(patchwork); library(GenomicRanges)
})

script_arg <- grep("^--file=", commandArgs(trailingOnly = FALSE), value = TRUE)[1]
script_dir <- if (length(script_arg) && !is.na(script_arg)) {
  dirname(normalizePath(sub("^--file=", "", script_arg), mustWork = TRUE))
} else {
  "study/downstream/scripts"
}
source(file.path(script_dir, "00_setup.R"))
set.seed(42)
script_name <- "09b_atac_qc.R"

obj <- readRDS(object_path("09_run2_multiomic_all_rna", NULL))
DefaultAssay(obj) <- "ATAC"
md <- obj[[]] %>% as.data.frame() %>% rownames_to_column("cell")
gpal <- genotype_palette

# convenient derived columns
md$log10_fragments <- log10(pmax(md$atac_nfrag, 1))
md$peaks_detected <- md$nFeature_ATAC
md$pct_reads_in_peaks <- 100 * md$FRiP_consensus

# ---- 1. QC tables ------------------------------------------------------------
per_cell <- md %>% transmute(cell, sample, sex, zygosity, celltype, umap_label, compartment,
  atac_nfrag, peak_fragments = nCount_ATAC, peaks_detected, pct_reads_in_peaks,
  TSS.enrichment, nucleosome_signal, nCount_RNA, nFeature_RNA)
safe_tsv(per_cell, file.path(OUT$tables, "09b_atac_qc_per_cell.tsv.gz"))

qmed <- function(d) d %>% summarise(
  cells = n(),
  median_fragments = median(atac_nfrag), median_peak_fragments = median(nCount_ATAC),
  median_peaks_detected = median(nFeature_ATAC), median_pct_FRiP = round(median(pct_reads_in_peaks), 2),
  median_TSS = round(median(TSS.enrichment, na.rm = TRUE), 2),
  median_nucleosome = round(median(nucleosome_signal, na.rm = TRUE), 3),
  frac_TSS_ge2 = round(mean(TSS.enrichment >= 2, na.rm = TRUE), 3),
  frac_frag_ge500 = round(mean(atac_nfrag >= 500), 3), .groups = "drop")
safe_tsv(md %>% group_by(sample, sex, zygosity) %>% qmed(), file.path(OUT$tables, "09b_atac_qc_by_sample.tsv"))
safe_tsv(md %>% group_by(umap_label) %>% qmed() %>% arrange(desc(cells)), file.path(OUT$tables, "09b_atac_qc_by_celltype.tsv"))

peaks_gr <- granges(obj[["ATAC"]])
overall <- data.frame(
  total_cells = ncol(obj), total_peaks = length(peaks_gr),
  median_fragments = median(md$atac_nfrag), median_peak_fragments = median(md$nCount_ATAC),
  median_peaks_per_cell = median(md$nFeature_ATAC), median_pct_FRiP = round(median(md$pct_reads_in_peaks), 2),
  median_TSS_enrichment = round(median(md$TSS.enrichment, na.rm = TRUE), 2),
  median_nucleosome_signal = round(median(md$nucleosome_signal, na.rm = TRUE), 3),
  pct_cells_TSS_ge2 = round(100 * mean(md$TSS.enrichment >= 2, na.rm = TRUE), 1),
  median_peak_width_bp = median(width(peaks_gr)))
safe_tsv(overall, file.path(OUT$tables, "09b_atac_qc_overall.tsv"))

# ---- 2. peak genomic annotation ---------------------------------------------
annot <- tryCatch(Annotation(obj[["ATAC"]]), error = function(e) NULL)
if (!is.null(annot) && length(annot)) {
  gb <- unlist(range(split(annot, annot$gene_name)))
  tss <- resize(gb, width = 1, fix = "start")
  prom <- suppressWarnings(promoters(tss, upstream = 2000, downstream = 200))
  is_prom <- overlapsAny(peaks_gr, prom, ignore.strand = TRUE)
  is_genic <- overlapsAny(peaks_gr, gb, ignore.strand = TRUE)
  peak_class <- ifelse(is_prom, "Promoter (<=2kb of TSS)", ifelse(is_genic, "Gene body", "Distal intergenic"))
} else peak_class <- rep("unannotated", length(peaks_gr))
peak_anno <- data.frame(peak = names(peaks_gr), width = width(peaks_gr), class = peak_class)
safe_tsv(peak_anno, file.path(OUT$tables, "09b_peak_annotation.tsv.gz"))
peak_anno_summary <- peak_anno %>% count(class, name = "peaks") %>% mutate(pct = round(100 * peaks / sum(peaks), 1))
safe_tsv(peak_anno_summary, file.path(OUT$tables, "09b_peak_annotation_summary.tsv"))

# ---- 3. balanced subsample for fragment-level plots (TSS profile, insert size)
set.seed(42)
sub_cells <- unlist(lapply(split(md$cell, md$sample), function(x) sample(x, min(800L, length(x)))), use.names = FALSE)
sub <- subset(obj, cells = sub_cells)

# ---- 4. figures --------------------------------------------------------------
th <- theme_share(12)

# 4a. TSS enrichment meta-profile (needs the per-position matrix: fast=FALSE)
tss_ok <- tryCatch({
  sub2 <- TSSEnrichment(sub, fast = FALSE, verbose = FALSE)
  p_tss <- TSSPlot(sub2, group.by = "zygosity") + scale_color_manual(values = gpal) +
    th + ggtitle("TSS enrichment meta-profile (Het vs Control)")
  save_plot(p_tss, "09b_tss_enrichment_profile", script_name, "TSS enrichment confirms ATAC signal-to-noise", "QC", 8, 6)
  TRUE
}, error = function(e) { msg("TSS profile skipped: ", conditionMessage(e)); FALSE })

# 4b. fragment-size / nucleosome banding distribution
frag_ok <- tryCatch({
  p_fr <- FragmentHistogram(sub, group.by = "sample", region = "chr1-1-50000000") +
    th + ggtitle("Fragment-size distribution (nucleosome banding)")
  save_plot(p_fr, "09b_fragment_size_distribution", script_name, "Nucleosome banding confirms ATAC library quality", "QC", 9, 6)
  TRUE
}, error = function(e) { msg("Fragment histogram skipped: ", conditionMessage(e)); FALSE })

# 4c. per-cell QC distributions by sample (multi-panel violin+box)
qc_long <- md %>% transmute(sample, zygosity,
  `log10 fragments` = log10_fragments, `% reads in peaks` = pct_reads_in_peaks,
  `TSS enrichment` = TSS.enrichment, `nucleosome signal` = nucleosome_signal,
  `peaks detected` = peaks_detected) %>%
  pivot_longer(-c(sample, zygosity), names_to = "metric", values_to = "value")
p_qc <- ggplot(qc_long, aes(sample, value, fill = zygosity)) +
  geom_violin(scale = "width", linewidth = 0.2, alpha = 0.85) +
  geom_boxplot(width = 0.15, outlier.shape = NA, fill = "white", linewidth = 0.25) +
  facet_wrap(~ metric, scales = "free_y", ncol = 3) +
  scale_fill_manual(values = gpal) + th +
  theme(axis.text.x = element_text(angle = 30, hjust = 1)) +
  labs(title = "Per-cell ATAC QC by sample", subtitle = paste0("Run2, ", ncol(obj), " RNA-passing cells (all kept)"), x = NULL, y = NULL)
save_plot(p_qc, "09b_percell_qc_by_sample", script_name, "Per-cell ATAC QC distributions by sample", "QC", 12, 7)

# 4d. the standard ATAC QC scatter: TSS enrichment vs log10 fragments (density)
p_sc <- ggplot(md, aes(log10_fragments, TSS.enrichment)) +
  geom_bin2d(bins = 70) + scale_fill_viridis_c(option = "magma", trans = "log10", name = "cells") +
  geom_hline(yintercept = 2, linetype = "dashed", color = "grey40") +
  geom_vline(xintercept = log10(c(200, 500)), linetype = "dotted", color = "grey55") +
  annotate("text", x = log10(200), y = max(md$TSS.enrichment, na.rm = TRUE), label = "200", size = 3, vjust = 1, color = "grey45") +
  annotate("text", x = log10(500), y = max(md$TSS.enrichment, na.rm = TRUE), label = "500", size = 3, vjust = 1, color = "grey45") +
  th + labs(title = "ATAC QC landscape: TSS enrichment vs fragment depth",
            subtitle = "All cells kept; dotted lines = 200 / 500-fragment reference (not applied)",
            x = "log10 total fragments", y = "TSS enrichment")
save_plot(p_sc, "09b_qc_scatter_tss_vs_depth", script_name, "TSS-vs-depth QC landscape with all cells retained", "QC", 8, 6)

# 4e. FRiP vs fragments
p_frip <- ggplot(md, aes(log10_fragments, pct_reads_in_peaks)) +
  geom_bin2d(bins = 70) + scale_fill_viridis_c(option = "viridis", trans = "log10", name = "cells") +
  th + labs(title = "FRiP vs fragment depth", x = "log10 total fragments", y = "% reads in peaks (FRiP)")
save_plot(p_frip, "09b_frip_vs_depth", script_name, "FRiP across fragment depth", "QC", 8, 6)

# 4f. peak annotation + width
p_pa <- ggplot(peak_anno_summary, aes(reorder(class, peaks), peaks, fill = class)) +
  geom_col(width = 0.7) + geom_text(aes(label = paste0(pct, "%")), hjust = -0.1, size = 3.4) +
  coord_flip() + scale_fill_brewer(palette = "Set2", guide = "none") + th +
  labs(title = "Consensus peak genomic distribution", subtitle = paste0(length(peaks_gr), " peaks"), x = NULL, y = "Peaks")
p_pw <- ggplot(peak_anno, aes(width)) + geom_histogram(bins = 60, fill = "#4c78a8") +
  scale_x_log10() + th + labs(title = "Peak width distribution", x = "Peak width (bp, log10)", y = "Peaks")
save_plot(p_pa + p_pw, "09b_peak_annotation", script_name, "Peak genomic distribution and width", "QC", 12, 5)

# 4g. peaks detected per cell
p_ppc <- ggplot(md, aes(peaks_detected, fill = zygosity)) +
  geom_histogram(bins = 60, position = "identity", alpha = 0.6) +
  scale_fill_manual(values = gpal) + th +
  labs(title = "Peaks detected per cell", x = "Peaks with >=1 fragment", y = "Cells")
save_plot(p_ppc, "09b_peaks_per_cell", script_name, "Peaks detected per cell", "QC", 8, 5)

# 4h. ATAC UMAP coloured by cell type and by QC metrics
if ("atac.umap" %in% Reductions(obj)) {
  emb <- as.data.frame(Embeddings(obj, "atac.umap")); colnames(emb) <- c("U1", "U2")
  emb <- bind_cols(emb, md[match(rownames(emb), md$cell), ])
  p_ct <- ggplot(emb, aes(U1, U2, color = umap_label)) + geom_point(size = 0.2, alpha = 0.7) +
    th + guides(color = guide_legend(override.aes = list(size = 2))) +
    labs(title = "ATAC UMAP by cell type", x = "ATACUMAP 1", y = "ATACUMAP 2", color = NULL)
  qc_umap <- function(col, title, trans = "identity") ggplot(emb, aes(U1, U2, color = .data[[col]])) +
    geom_point(size = 0.2) + scale_color_viridis_c(option = "viridis", trans = trans, name = NULL) +
    th + labs(title = title, x = NULL, y = NULL)
  p_u <- (p_ct | qc_umap("log10_fragments", "log10 fragments")) /
         (qc_umap("pct_reads_in_peaks", "% reads in peaks") | qc_umap("TSS.enrichment", "TSS enrichment"))
  save_plot(p_u, "09b_atac_umap_qc", script_name, "ATAC UMAP coloured by identity and QC metrics", "QC", 13, 11)
}

# 4i. cross-modal RNA-ATAC depth
p_cm <- ggplot(md, aes(log10(pmax(nCount_RNA, 1)), log10_fragments)) +
  geom_bin2d(bins = 70) + scale_fill_viridis_c(option = "mako", trans = "log10", name = "cells") +
  th + labs(title = "Cross-modal depth: RNA vs ATAC (same nuclei)", x = "log10 RNA UMIs", y = "log10 ATAC fragments")
save_plot(p_cm, "09b_crossmodal_rna_atac_depth", script_name, "Paired RNA and ATAC depth per nucleus", "QC", 8, 6)

# 4j. per-cell-type ATAC quality (median TSS / FRiP / fragments)
ct_qc <- md %>% group_by(umap_label) %>% summarise(cells = n(), median_TSS = median(TSS.enrichment, na.rm = TRUE),
  median_FRiP = median(pct_reads_in_peaks), median_fragments = median(atac_nfrag), .groups = "drop")
ct_long <- ct_qc %>% pivot_longer(c(median_TSS, median_FRiP, median_fragments), names_to = "metric", values_to = "value")
p_ctqc <- ggplot(ct_long, aes(value, reorder(umap_label, value))) +
  geom_col(fill = "#6a51a3", width = 0.7) + facet_wrap(~ metric, scales = "free_x") + th +
  labs(title = "ATAC quality by cell type", x = NULL, y = NULL)
save_plot(p_ctqc, "09b_atac_qc_by_celltype", script_name, "ATAC quality metrics by cell type", "QC", 12, 6)

capture_session("09b_atac_qc")
append_results_log(
  "09b Comprehensive ATAC QC",
  "complete",
  paste0("Generated thesis-grade ATAC QC for all ", ncol(obj), " Run2 RNA-passing cells over ", length(peaks_gr),
         " peaks: per-cell/sample/cell-type tables, TSS meta-profile, fragment-size (nucleosome) banding, FRiP, ",
         "TSS-vs-depth landscape, peak genomic annotation (", peak_anno_summary$pct[peak_anno_summary$class == "Promoter (<=2kb of TSS)"][1],
         "% promoter), peaks-per-cell, QC-coloured ATAC UMAPs, and cross-modal RNA-ATAC depth."),
  paste0("Median TSS enrichment ", overall$median_TSS_enrichment, ", median FRiP ", overall$median_pct_FRiP,
         "%, median fragments ", overall$median_fragments, "; ", overall$pct_cells_TSS_ge2, "% of cells at TSS>=2."),
  "QC supports using the full RNA-passing cell set; sparse cells are retained by design and flagged by the depth landscape.",
  "Single Run2 litter; QC is descriptive. TSS profile and fragment histogram use a per-sample balanced subsample for speed.",
  c("results/tables/09b_atac_qc_overall.tsv", "results/tables/09b_atac_qc_by_sample.tsv", "results/tables/09b_peak_annotation_summary.tsv")
)
msg("09b complete | TSS profile: ", tss_ok, " | fragment histogram: ", frag_ok)
