#!/usr/bin/env Rscript

# ============================================================
# 09a_build_reference_bank.R
#
# Build the developmental reference bank.
#
# This script:
#   1. loads the authoritative Mayer/Di Bella reference objects
#   2. derives stage-filtered Di Bella dorsal reference subsets
#   3. records a manifest table and compact config object
#
# It does NOT yet run label transfer or pseudotime. The goal is
# to establish a stable and reusable reference layer for label transfer and pseudotime analysis.
# ============================================================

suppressPackageStartupMessages({
  library(Seurat)
  library(dplyr)
  library(readr)
})

source("study/trajectories/scripts/09_config_reference_bank.R")

msg <- function(...) {
  cat(sprintf("[%s] ", format(Sys.time(), "%Y-%m-%d %H:%M:%S")), ..., "\n", sep = "")
}

root_dir <- REFBANK$paths$root_dir
obj_dir  <- file.path(root_dir, "objects")
tbl_dir  <- file.path(root_dir, "tables")
dir.create(obj_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(tbl_dir, recursive = TRUE, showWarnings = FALSE)

required_paths <- unlist(REFBANK$paths[c(
  "dibella_full_rds",
  "mayer_ventral_broad_rds",
  "mayer_mge_rds",
  "mayer_cge_rds",
  "mayer_lge_rds"
)])
stopifnot(all(file.exists(required_paths)))

pick_first_existing_col <- function(cols, pool) {
  hit <- cols[cols %in% pool]
  if (length(hit) == 0) return(NA_character_)
  hit[1]
}

attach_reference_labels_from_csv <- function(ref_obj, cluster_col, ann_csv, prefix) {
  if (!file.exists(ann_csv) || !(cluster_col %in% colnames(ref_obj@meta.data))) {
    return(ref_obj)
  }

  ann <- readr::read_csv(ann_csv, show_col_types = FALSE)
  cluster_num_col <- pick_first_existing_col(c("Cluster Number", "cluster", "seurat_cluster"), colnames(ann))
  detailed_col <- pick_first_existing_col(c("Detailed Label", "celltype_label"), colnames(ann))
  umap_col <- pick_first_existing_col(c("UMAP Label", "umap_label"), colnames(ann))
  if (is.na(cluster_num_col)) {
    return(ref_obj)
  }

  cluster_key <- as.character(ref_obj@meta.data[[cluster_col]])
  ann_key <- as.character(ann[[cluster_num_col]])

  if (!is.na(detailed_col)) {
    map_det <- setNames(as.character(ann[[detailed_col]]), ann_key)
    ref_obj[[paste0(prefix, "_cluster_label")]] <- unname(map_det[cluster_key])
  }
  if (!is.na(umap_col)) {
    map_umap <- setNames(as.character(ann[[umap_col]]), ann_key)
    ref_obj[[paste0(prefix, "_cluster_umap_label")]] <- unname(map_umap[cluster_key])
  }
  ref_obj
}

prepare_ventral_component <- function(obj, region_name, cluster_col, ann_csv = NA_character_,
                                      prefix = region_name, include_col_candidates = NULL,
                                      include_values = NULL,
                                      exclude_label_patterns = NULL) {
  if (!is.na(cluster_col) && !is.na(ann_csv) && file.exists(ann_csv)) {
    obj <- attach_reference_labels_from_csv(obj, cluster_col, ann_csv, prefix)
  }

  include_col <- pick_first_existing_col(include_col_candidates %||% character(0), colnames(obj@meta.data))
  if (!is.na(include_col) && !is.null(include_values)) {
    keep <- !is.na(obj@meta.data[[include_col]]) & (obj@meta.data[[include_col]] %in% include_values)
    obj <- subset(obj, cells = rownames(obj@meta.data)[keep])
  }

  label_col <- pick_first_existing_col(
    c(paste0(prefix, "_cluster_label"), paste0(prefix, "_cluster_umap_label"), cluster_col),
    colnames(obj@meta.data)
  )
  short_col <- pick_first_existing_col(
    c(paste0(prefix, "_cluster_umap_label"), paste0(prefix, "_cluster_label"), cluster_col),
    colnames(obj@meta.data)
  )

  obj$ventral_source_region <- region_name
  obj$ventral_reference_cluster <- if (!is.na(cluster_col)) as.character(obj@meta.data[[cluster_col]]) else NA_character_
  obj$ventral_reference_label <- if (!is.na(label_col)) as.character(obj@meta.data[[label_col]]) else obj$ventral_reference_cluster
  obj$ventral_reference_short_label <- if (!is.na(short_col)) as.character(obj@meta.data[[short_col]]) else obj$ventral_reference_label

  if (!is.null(exclude_label_patterns) && length(exclude_label_patterns) > 0) {
    pattern <- paste(exclude_label_patterns, collapse = "|")
    keep <- !grepl(pattern, obj$ventral_reference_label %||% "", ignore.case = TRUE)
    obj <- subset(obj, cells = rownames(obj@meta.data)[keep])
  }
  obj
}

`%||%` <- function(x, y) if (is.null(x) || length(x) == 0 || all(is.na(x))) y else x

summarise_reference <- function(obj, asset_name, label_col = NA_character_) {
  out <- data.frame(
    asset_name = asset_name,
    n_cells = ncol(obj),
    n_genes = nrow(obj),
    label_col = label_col,
    stringsAsFactors = FALSE
  )
  if (!is.na(label_col) && label_col %in% colnames(obj@meta.data)) {
    top_labels <- sort(table(obj@meta.data[[label_col]]), decreasing = TRUE)
    out$label_levels <- paste(names(top_labels)[seq_len(min(6, length(top_labels)))], collapse = "; ")
  } else {
    out$label_levels <- NA_character_
  }
  if ("stage" %in% colnames(obj@meta.data)) {
    top_stage <- sort(table(obj@meta.data$stage), decreasing = TRUE)
    out$stage_levels <- paste(names(top_stage)[seq_len(min(6, length(top_stage)))], collapse = "; ")
  } else {
    out$stage_levels <- NA_character_
  }
  out
}

msg("Loading Di Bella full dorsal reference.")
dibella_full <- readRDS(REFBANK$paths$dibella_full_rds)
stopifnot("stage" %in% colnames(dibella_full@meta.data))

dibella_label_col <- REFBANK$dorsal$label_transfer$broad_label_col
stopifnot(dibella_label_col %in% colnames(dibella_full@meta.data))

msg("Subsetting Di Bella E14.5 label-transfer reference.")
dibella_e14_label <- subset(
  dibella_full,
  cells = rownames(dibella_full@meta.data)[
    dibella_full@meta.data$stage %in% REFBANK$dorsal$label_transfer$stage_keep &
      dibella_full@meta.data[[dibella_label_col]] %in% REFBANK$dorsal$label_transfer$keep_broad
  ]
)

msg("Subsetting Di Bella E13.5 + E14.5 pseudotime reference.")
dibella_e13e14_pt <- subset(
  dibella_full,
  cells = rownames(dibella_full@meta.data)[
    dibella_full@meta.data$stage %in% REFBANK$dorsal$pseudotime$stage_keep &
      dibella_full@meta.data[[dibella_label_col]] %in% REFBANK$dorsal$pseudotime$keep_broad
  ]
)

msg("Loading Mayer broad and lineage-specific references.")
mayer_broad <- readRDS(REFBANK$paths$mayer_ventral_broad_rds)
mge_ref <- readRDS(REFBANK$paths$mayer_mge_rds)
cge_ref <- readRDS(REFBANK$paths$mayer_cge_rds)
lge_ref <- readRDS(REFBANK$paths$mayer_lge_rds)

mayer_broad_label_col <- pick_first_existing_col(
  REFBANK$ventral$broad$label_col_candidates,
  colnames(mayer_broad@meta.data)
)

mge_label_col <- pick_first_existing_col(
  REFBANK$ventral$lineages$mge$label_col_candidates,
  colnames(mge_ref@meta.data)
)
cge_label_col <- pick_first_existing_col(
  REFBANK$ventral$lineages$cge$label_col_candidates,
  colnames(cge_ref@meta.data)
)
lge_label_col <- pick_first_existing_col(
  REFBANK$ventral$lineages$lge$label_col_candidates,
  colnames(lge_ref@meta.data)
)

paths_out <- list(
  dibella_e14_label_rds = file.path(obj_dir, "09a_dibella_e14_label_reference.rds"),
  dibella_e13e14_pt_rds = file.path(obj_dir, "09a_dibella_e13e14_pseudotime_reference.rds"),
  mayer_ventral_region_bank_rds = file.path(obj_dir, "09a_mayer_ventral_region_bank.rds"),
  reference_bank_paths_rds = file.path(obj_dir, "09a_reference_bank_paths.rds")
)

msg("Saving derived dorsal reference objects.")
saveRDS(dibella_e14_label, paths_out$dibella_e14_label_rds, compress = FALSE)
saveRDS(dibella_e13e14_pt, paths_out$dibella_e13e14_pt_rds, compress = FALSE)

msg("Building merged annotated ventral region bank (MGE + LGE + CGE).")
mge_bank <- prepare_ventral_component(
  mge_ref,
  region_name = "MGE",
  cluster_col = "MGE_cluster",
  ann_csv = REFBANK$paths$mayer_mge_annotation_csv,
  prefix = "MGE"
)
lge_bank <- prepare_ventral_component(
  lge_ref,
  region_name = "LGE",
  cluster_col = "LGE_cluster",
  ann_csv = REFBANK$paths$mayer_lge_annotation_csv,
  prefix = "LGE",
  include_col_candidates = REFBANK$ventral$lineages$lge$include_col_candidates,
  include_values = TRUE
)
cge_bank <- prepare_ventral_component(
  cge_ref,
  region_name = "CGE",
  cluster_col = "CGE_cluster",
  ann_csv = REFBANK$paths$mayer_cge_annotation_csv,
  prefix = "CGE",
  include_col_candidates = REFBANK$ventral$lineages$cge$include_col_candidates,
  include_values = TRUE,
  exclude_label_patterns = c("vLGE-like", "boundary", "striatal projection")
)

ventral_region_bank <- merge(
  x = mge_bank,
  y = list(lge_bank, cge_bank),
  add.cell.ids = c("MGE", "LGE", "CGE"),
  merge.data = FALSE
)
saveRDS(ventral_region_bank, paths_out$mayer_ventral_region_bank_rds, compress = FALSE)

reference_bank_paths <- list(
  dibella_e14_label_rds = paths_out$dibella_e14_label_rds,
  dibella_e13e14_pt_rds = paths_out$dibella_e13e14_pt_rds,
  mayer_ventral_region_bank_rds = paths_out$mayer_ventral_region_bank_rds,
  mayer_ventral_broad_rds = REFBANK$paths$mayer_ventral_broad_rds,
  mayer_mge_rds = REFBANK$paths$mayer_mge_rds,
  mayer_mge_annotation_csv = REFBANK$paths$mayer_mge_annotation_csv,
  mayer_cge_rds = REFBANK$paths$mayer_cge_rds,
  mayer_cge_annotation_csv = REFBANK$paths$mayer_cge_annotation_csv,
  mayer_lge_rds = REFBANK$paths$mayer_lge_rds,
  mayer_lge_annotation_csv = REFBANK$paths$mayer_lge_annotation_csv,
  dibella_label_col = dibella_label_col,
  mayer_broad_label_col = mayer_broad_label_col,
  ventral_region_label_col = "ventral_source_region",
  ventral_reference_label_col = "ventral_reference_label",
  ventral_reference_short_label_col = "ventral_reference_short_label",
  mge_label_col = mge_label_col,
  cge_label_col = cge_label_col,
  lge_label_col = lge_label_col,
  query_mapping = REFBANK$query_mapping
)
saveRDS(reference_bank_paths, paths_out$reference_bank_paths_rds)

manifest <- bind_rows(
  summarise_reference(dibella_full, "dibella_full", dibella_label_col),
  summarise_reference(dibella_e14_label, "dibella_e14_label", dibella_label_col),
  summarise_reference(dibella_e13e14_pt, "dibella_e13e14_pseudotime", dibella_label_col),
  summarise_reference(ventral_region_bank, "mayer_ventral_region_bank", "ventral_source_region"),
  summarise_reference(mayer_broad, "mayer_ventral_broad", mayer_broad_label_col),
  summarise_reference(mge_ref, "mayer_mge", mge_label_col),
  summarise_reference(cge_ref, "mayer_cge", cge_label_col),
  summarise_reference(lge_ref, "mayer_lge", lge_label_col)
)
readr::write_csv(manifest, file.path(tbl_dir, "09a_reference_bank_manifest.csv"))

stage_manifest <- bind_rows(
  dibella_full@meta.data %>%
    count(stage, name = "n_cells") %>%
    mutate(asset_name = "dibella_full"),
  dibella_e14_label@meta.data %>%
    count(stage, name = "n_cells") %>%
    mutate(asset_name = "dibella_e14_label"),
  dibella_e13e14_pt@meta.data %>%
    count(stage, name = "n_cells") %>%
    mutate(asset_name = "dibella_e13e14_pseudotime")
) %>%
  select(asset_name, stage, n_cells)
readr::write_csv(stage_manifest, file.path(tbl_dir, "09a_dibella_stage_manifest.csv"))

msg("Reference-bank scaffold complete.")
msg("Saved derived dorsal refs:")
msg("  ", paths_out$dibella_e14_label_rds)
msg("  ", paths_out$dibella_e13e14_pt_rds)
msg("Saved compact bank config:")
msg("  ", paths_out$reference_bank_paths_rds)
msg("Saved manifests:")
msg("  ", file.path(tbl_dir, "09a_reference_bank_manifest.csv"))
msg("  ", file.path(tbl_dir, "09a_dibella_stage_manifest.csv"))
