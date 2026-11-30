#!/usr/bin/env Rscript

# Stage 03 -- Markers and annotation (revised 2026-06-21).
#
# Annotation philosophy (replaces the prior label-transfer approach):
#   * Labels are assigned from the FULL set of significant marker genes per cluster
#     (padj < 0.05) plus developmental-biology literature, conservatively. No label
#     transfer from any prior atlas; a transferred label is not independent evidence.
#   * This script produces the structured evidence a human needs to annotate
#     (full markers, known-panel module scores, per-cluster QC, litter composition),
#     then APPLIES a human-curated annotation table. It does not invent labels.
#   * Known-panel module scores are an AID for the reviewer, never an auto-label.
#
# Flow:
#   1. Load the definitive clean atlas (02b_clean_atlas).
#   2. Full significant markers (load if already computed, else compute).
#   3. Robust per-cluster module scores against the curated marker panels.
#   4. Write per-cluster evidence + a curated-annotation TEMPLATE for review.
#   5. If a filled curated table exists, apply it -> annotated object. Otherwise
#      stop with instructions (annotation is a deliberate human step).

suppressPackageStartupMessages({
  library(Seurat); library(dplyr); library(tidyr); library(Matrix); library(future)
})
plan(sequential); options(future.globals.maxSize = 16 * 1024^3)

script_arg <- grep("^--file=", commandArgs(trailingOnly = FALSE), value = TRUE)[1]
script_dir <- if (length(script_arg) && !is.na(script_arg)) {
  dirname(normalizePath(sub("^--file=", "", script_arg), mustWork = TRUE))
} else {
  "study/downstream/scripts"
}
source(file.path(script_dir, "00_setup.R"))
set.seed(42)

atlas_path     <- object_path("02c_clean_atlas", NULL)        # finalized at resolution 0.5 (17 clusters)
markers_path   <- file.path(OUT$tables, "02c_markers_all_significant.tsv.gz")
evidence_path  <- file.path(OUT$tables, "03_cluster_marker_evidence.tsv")
template_path  <- file.path(OUT$tables, "03_curated_annotation_TEMPLATE.tsv")
curated_path   <- file.path(OUT$tables, "03_curated_annotation.tsv")
stop_missing(atlas_path)

obj <- readRDS(atlas_path)
DefaultAssay(obj) <- "SCT"
obj$cluster <- as.character(obj$cluster)
Idents(obj) <- "cluster"

# ---- 0. optional sub-cluster refinement ---------------------------------------
# Disabled by decision (2026-06-21): C2 deep/upper layers are not cleanly separable
# at E14.5, and C1 (Onecut3+ diencephalic) is kept as one label since the atlas
# already has several diencephalic clusters. Annotate at the native res-0.5 clusters.
refine_clusters <- character(0)
refined <- length(refine_clusters) > 0 && all(refine_clusters %in% obj$cluster)
if (refined) {
  obj$cluster_base <- obj$cluster
  for (tc in refine_clusters) {
    sub <- subset(obj, subset = cluster == tc)
    sub <- FindNeighbors(sub, reduction = "harmony", dims = 1:30, verbose = FALSE)
    set.seed(42); sub <- FindClusters(sub, resolution = 0.4, random.seed = 42, verbose = FALSE)
    obj$cluster[colnames(sub)] <- paste0(tc, ".", as.character(Idents(sub)))
  }
  Idents(obj) <- "cluster"
  markers_path <- file.path(OUT$tables, "02c_markers_all_significant_refined.tsv.gz")  # recompute on refined ids
  msg("Refined clusters ", paste(refine_clusters, collapse = ","), " -> ", length(unique(obj$cluster)), " total clusters")
}

# ---- 1. full significant markers (reuse if present, else compute) -------------
if (file.exists(markers_path)) {
  msg("Loading precomputed markers: ", basename(markers_path))
  sig <- suppressMessages(readr::read_tsv(markers_path, show_col_types = FALSE))
} else {
  msg("Computing markers (permissive thresholds so the cutoff cannot be blamed)")
  set.seed(42); obj <- PrepSCTFindMarkers(obj, assay = "SCT", verbose = TRUE)
  set.seed(42)
  markers <- FindAllMarkers(obj, assay = "SCT", only.pos = TRUE, min.pct = 0.05,
                            logfc.threshold = 0.1, test.use = "wilcox", random.seed = 42, verbose = TRUE)
  sig <- markers %>% filter(!is.na(p_val_adj), p_val_adj < 0.05) %>% arrange(cluster, desc(avg_log2FC))
  safe_tsv(sig, markers_path)
}
sig <- sig %>% mutate(cluster = as.character(cluster))
safe_tsv(sig %>% group_by(cluster) %>% slice_head(n = 60) %>% ungroup(),
         file.path(OUT$tables, "03_markers_top60.tsv"))

# ---- 2. robust per-cluster module scores against curated panels ---------------
# (mean z-scored panel expression across clusters; avoids the AverageExpression
#  colname-prefix bug by aggregating GetAssayData directly.)
sct  <- GetAssayData(obj, assay = "SCT", layer = "data")
clv  <- obj$cluster
cls  <- sort(unique(clv), method = "radix")
avg  <- vapply(cls, function(k) Matrix::rowMeans(sct[, clv == k, drop = FALSE]), numeric(nrow(sct)))
colnames(avg) <- cls
z <- t(scale(t(avg))); z[!is.finite(z)] <- 0
module_long <- bind_rows(lapply(names(marker_sets), function(label) {
  genes <- intersect(marker_sets[[label]], rownames(z))
  data.frame(cluster = cls, module = label,
             score = if (length(genes)) colMeans(z[genes, , drop = FALSE]) else NA_real_,
             n_panel_genes = length(genes), stringsAsFactors = FALSE)
}))
safe_tsv(module_long, file.path(OUT$tables, "03_cluster_module_scores.tsv"))
module_top <- module_long %>% filter(!is.na(score)) %>% group_by(cluster) %>%
  arrange(desc(score), .by_group = TRUE) %>%
  summarise(best_panel = module[1], best_score = round(score[1], 2),
            top3_panels = paste0(module[1:min(3, n())], " (", round(score[1:min(3, n())], 2), ")", collapse = "; "),
            .groups = "drop")

# ---- 3. per-cluster evidence table for marker + literature review -------------
md <- obj[[]]
qc <- md %>% mutate(cluster = as.character(cluster)) %>% group_by(cluster) %>%
  summarise(cells = n(), med_nGene = median(nFeature_RNA), med_nUMI = median(nCount_RNA), .groups = "drop")
litcomp <- as.data.frame.matrix(table(obj$cluster, obj$litter)); litcomp$cluster <- rownames(litcomp)
topmk <- sig %>% group_by(cluster) %>%
  summarise(n_sig = n(),
            top25_markers = paste(head(gene, 25), collapse = ", "),
            .groups = "drop")
evidence <- qc %>%
  left_join(litcomp, by = "cluster") %>%
  left_join(topmk, by = "cluster") %>%
  left_join(module_top, by = "cluster") %>%
  arrange(suppressWarnings(as.integer(cluster)))
safe_tsv(evidence, evidence_path)

# curated-annotation template: pre-filled hints, blank decision columns to fill
template <- evidence %>% transmute(
  cluster,
  celltype = "", broad_label = "", compartment = "", confidence = "",
  key_positive_markers = "", key_negative_markers = "", alternative_labels = "", rationale = "",
  suggested_panel = best_panel, top_markers_for_reference = substr(top25_markers, 1, 120))
if (!file.exists(curated_path)) safe_tsv(template, template_path)

msg("Evidence written: ", basename(evidence_path), " (", nrow(evidence), " clusters)")

# ---- 4. apply curated annotation if available --------------------------------
if (!file.exists(curated_path)) {
  msg("No curated annotation table found at: ", curated_path)
  msg("Annotate each cluster from 03_cluster_marker_evidence.tsv + the full marker table")
  msg("(03_markers_all_significant) using marker combinations + literature, fill")
  msg("03_curated_annotation_TEMPLATE.tsv, save as 03_curated_annotation.tsv, and re-run.")
  capture_session("03_markers_annotation")
  quit(status = 0)
}

curated <- suppressMessages(readr::read_tsv(curated_path, show_col_types = FALSE)) %>%
  mutate(cluster = as.character(cluster))
miss <- setdiff(cls, curated$cluster)
if (length(miss)) stop("Curated table missing clusters: ", paste(miss, collapse = ", "))
if (any(is.na(curated$celltype) | curated$celltype == "")) stop("Curated table has empty celltype labels")

lk <- function(col, default = NA) {
  v <- if (col %in% colnames(curated)) setNames(curated[[col]], curated$cluster) else setNames(rep(default, nrow(curated)), curated$cluster)
  unname(v[obj$cluster])
}
obj$celltype       <- lk("celltype")
obj$umap_label     <- lk("umap_label", default = NA)
obj$umap_label[is.na(obj$umap_label)] <- obj$celltype[is.na(obj$umap_label)]
obj$umap_label_previous <- lk("previous_umap_label", default = NA)
obj$annotation_version <- "2026-07-31_telencephalic_label_revision"
obj$broad_celltype <- lk("broad_label", default = NA)
obj$confidence     <- lk("confidence", default = NA)
# compartment: prefer curated column, else map celltype via lineage_groups
if ("compartment" %in% colnames(curated) && !all(is.na(curated$compartment) | curated$compartment == "")) {
  obj$compartment <- lk("compartment")
} else {
  obj$compartment <- case_when(
    obj$celltype %in% lineage_groups$dorsal       ~ "Dorsal telencephalon",
    obj$celltype %in% lineage_groups$ventral      ~ "Ventral telencephalon",
    obj$celltype %in% lineage_groups$diencephalic ~ "Diencephalon",
    obj$celltype %in% lineage_groups$non_neural   ~ "Non-neural",
    TRUE ~ "Other forebrain")
}
obj$include_telencephalon <- grepl("telencephalon", obj$compartment, ignore.case = TRUE)
# include_primary: prefer the curated column, else a name heuristic
if ("include_primary" %in% colnames(curated)) {
  obj$include_primary <- as.logical(lk("include_primary"))
} else {
  obj$include_primary <- !grepl("low.?quality|ambig|doublet", obj$celltype, ignore.case = TRUE)
}
# drop clusters flagged keep_in_atlas == FALSE (e.g. C12 low-quality) before saving
if ("keep_in_atlas" %in% colnames(curated)) {
  drop_ids <- curated$cluster[!as.logical(curated$keep_in_atlas)]
  if (length(drop_ids)) {
    n0 <- ncol(obj)
    obj <- subset(obj, cells = colnames(obj)[!(obj$cluster %in% drop_ids)])
    msg("Dropped keep_in_atlas=FALSE clusters [", paste(drop_ids, collapse = ","), "]: ",
        n0 - ncol(obj), " cells removed; atlas now ", ncol(obj), " cells")
  }
}

saveRDS(obj, object_path("03_final_annotated", NULL), compress = TRUE)

p_umap <- pub_umap(
  obj,
  group_col = "umap_label",
  title = "E14.5 forebrain SHARE-seq atlas",
  subtitle = paste0(ncol(obj), " nuclei  |  ", length(unique(obj$celltype)),
                    " cell types  |  2 litters (CTCF Het vs Control)"),
  pt_size = 0.65,
  label = TRUE,
  legend = FALSE
)
save_pub_plot(
  p_umap,
  "03_umap_annotated",
  script = "03_markers_annotation.R",
  claim = "Marker-supported annotation of the final E14.5 forebrain atlas",
  classification = "descriptive",
  width = 9,
  height = 8
)

ann_summary <- evidence %>% left_join(curated %>% select(any_of(c("cluster", "celltype", "umap_label", "broad_label", "compartment", "confidence", "include_primary", "keep_in_atlas"))), by = "cluster")
safe_tsv(ann_summary, file.path(OUT$tables, "03_annotation_summary.tsv"))
msg("Annotated object saved: 03_final_annotated.rds  |  ",
    length(unique(obj$celltype)), " cell types over ", length(cls), " clusters")

capture_session("03_markers_annotation")
append_results_log(
  "03 Significant markers and marker+literature annotation",
  "complete",
  paste0("Called all significant positive SCT markers for the ", length(cls),
         "-cluster clean atlas and annotated each cluster from its full marker combination plus literature (no label transfer). ",
         length(unique(obj$celltype)), " cell types assigned."),
  "Per-cluster evidence (full markers, known-panel module scores, QC, litter composition) supports each call; labels are human-curated and conservative.",
  "Clusters flagged low confidence or ambiguous should be revisited before downstream interpretation.",
  "Known-panel module scores are an aid, not evidence; a single marker is not sufficient to call a type.",
  c("results/tables/03_cluster_marker_evidence.tsv", "results/tables/03_curated_annotation.tsv",
    "results/tables/02c_markers_all_significant.tsv.gz")
)
msg("03 complete")
