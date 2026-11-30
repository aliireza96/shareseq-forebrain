#!/usr/bin/env Rscript

# Normalization: no expression normalization is performed here.
# SoupX produces corrected integer counts; scDblFinder uses count-scale data.

suppressPackageStartupMessages({
  library(Seurat)
  library(SoupX)
  library(scDblFinder)
  library(DropletUtils)
  library(SingleCellExperiment)
  library(BiocParallel)
  library(Matrix)
  library(data.table)
  library(dplyr)
})

script_arg <- grep("^--file=", commandArgs(trailingOnly = FALSE), value = TRUE)[1]
script_dir <- if (length(script_arg) && !is.na(script_arg)) {
  dirname(normalizePath(sub("^--file=", "", script_arg), mustWork = TRUE))
} else {
  "study/downstream/scripts"
}
source(file.path(script_dir, "00_setup.R"))
set.seed(42)

stop_missing(c(
  file.path(INPUT$run2_matrix, "matrix.mtx.gz"),
  file.path(INPUT$run2_matrix, "features.tsv.gz"),
  file.path(INPUT$run2_matrix, "barcodes.tsv.gz"),
  INPUT$run2_fdr,
  INPUT$run2_atac_nfrag,
  INPUT$prev1_counts,
  INPUT$prev2_counts,
  INPUT$strict_annotation
))
if (!requireNamespace("SoupX", quietly = TRUE)) stop("SoupX is mandatory for the relaxed tier")
if (!requireNamespace("scDblFinder", quietly = TRUE)) stop("scDblFinder is mandatory for the relaxed tier")

ambient_metrics <- function(mat, metadata, stage, run_name) {
  genes <- rownames(mat)
  hb <- intersect(ambient_genes, genes)
  mt <- genes[is_mito_feature(genes)]
  data.frame(
    cell = colnames(mat),
    sample = as.character(metadata[colnames(mat), "sample"]),
    run = run_name,
    stage = stage,
    total = Matrix::colSums(mat),
    hb = if (length(hb)) Matrix::colSums(mat[hb, , drop = FALSE]) else 0,
    mito = if (length(mt)) Matrix::colSums(mat[mt, , drop = FALSE]) else 0,
    stringsAsFactors = FALSE
  ) %>%
    group_by(run, sample, stage) %>%
    summarise(
      cells = n(),
      mean_total = mean(total),
      mean_hb = mean(hb),
      percent_hb_detected = 100 * mean(hb > 0),
      mean_mito = mean(mito),
      .groups = "drop"
    )
}

strict_obj <- readRDS(INPUT$strict_annotation)
assert_no_rep2(strict_obj[[]], "strict annotation anchor")
strict_labels <- as.character(strict_obj$celltype)
names(strict_labels) <- colnames(strict_obj)
rm(strict_obj)
gc(verbose = FALSE)

msg("Loading full Run2 barcode matrix")
run2_ens <- Seurat::ReadMtx(
  mtx = file.path(INPUT$run2_matrix, "matrix.mtx.gz"),
  features = file.path(INPUT$run2_matrix, "features.tsv.gz"),
  cells = file.path(INPUT$run2_matrix, "barcodes.tsv.gz"),
  feature.column = 1
)
run2_ids <- strip_ensembl_version(rownames(run2_ens))
run2_symbol_map <- map_mouse_symbols(run2_ids)
run2_symbols <- unname(run2_symbol_map[run2_ids])
run2_symbols[is.na(run2_symbols) | run2_symbols == ""] <- run2_ids[is.na(run2_symbols) | run2_symbols == ""]
run2_bc <- colnames(run2_ens)
run2_umi <- Matrix::colSums(run2_ens)
run2_gene <- diff(run2_ens@p)
run2_mito_idx <- which(is_mito_feature(run2_symbols))
run2_mito <- if (length(run2_mito_idx)) Matrix::colSums(run2_ens[run2_mito_idx, , drop = FALSE]) else rep(0, length(run2_bc))
fdr_named <- readRDS(INPUT$run2_fdr)
if (is.null(names(fdr_named))) stop("emptyDrops FDR vector is not named")
run2_fdr <- unname(fdr_named[run2_bc])

atac_dt <- data.table::fread(INPUT$run2_atac_nfrag, header = FALSE, select = 1:2)
setnames(atac_dt, c("cell_id_norm", "atac_nfrag"))
atac_dt[, cell_id_norm := normalize_run2_barcode(cell_id_norm)]
atac_dt[, atac_nfrag := as.numeric(atac_nfrag)]

run2_meta <- data.frame(
  row.names = run2_bc,
  cell_id_original = run2_bc,
  cell_id_norm = normalize_run2_barcode(run2_bc),
  cell_id_prefixed = paste0("run2_", normalize_run2_barcode(run2_bc)),
  run = "run2",
  litter = "A_Run2",
  R1 = extract_r1(normalize_run2_barcode(run2_bc)),
  nUMI = as.numeric(run2_umi),
  nGene = as.numeric(run2_gene),
  pct_mito = ifelse(run2_umi > 0, 100 * run2_mito / run2_umi, 0),
  emptyDrops_FDR = run2_fdr,
  stringsAsFactors = FALSE
)
run2_meta$sample <- assign_sample_from_r1(run2_meta$R1)
run2_meta$sex <- sample_to_sex(run2_meta$sample)
run2_meta$zygosity <- sample_to_zygosity(run2_meta$sample)
run2_meta$sample_unit <- make_sample_unit(run2_meta$litter, run2_meta$sex, run2_meta$zygosity)
run2_meta$atac_nfrag <- atac_dt$atac_nfrag[match(run2_meta$cell_id_norm, atac_dt$cell_id_norm)]
run2_meta$atac_nfrag[is.na(run2_meta$atac_nfrag)] <- 0
for (tier in c("relaxed", "middle", "strict")) run2_meta[[paste0("pass_", tier)]] <- pass_qc_tier(run2_meta, "run2", tier)

msg("Aggregating Run2 Ensembl features to symbols")
run2_raw <- aggregate_sparse_rows(run2_ens, run2_symbols)
rm(run2_ens)
gc(verbose = FALSE)

msg("Loading previous Replicate 1 count table")
prev_dt <- data.table::fread(INPUT$prev1_counts, showProgress = TRUE)
if (!all(c("gene", "cell", "count") %in% names(prev_dt))) setnames(prev_dt, names(prev_dt)[1:3], c("gene", "cell", "count"))
prev_dt <- prev_dt[, .(gene, cell, count = as.numeric(count))]
assert_no_rep2(prev_dt$cell[seq_len(min(nrow(prev_dt), 100000L))], "prev1 counts")
if (any(grepl("P1[.]04", prev_dt$cell))) stop("P1.04 was found in previous Replicate 1")
prev_ids <- strip_ensembl_version(prev_dt$gene)
prev_symbol_map <- map_mouse_symbols(unique(prev_ids))
prev_symbols <- unname(prev_symbol_map[prev_ids])
prev_symbols[is.na(prev_symbols) | prev_symbols == ""] <- prev_ids[is.na(prev_symbols) | prev_symbols == ""]
prev_dt[, gene_symbol := prev_symbols]
prev_cells <- unique(prev_dt$cell)
prev_genes <- unique(prev_dt$gene_symbol)
prev_raw <- Matrix::sparseMatrix(
  i = match(prev_dt$gene_symbol, prev_genes),
  j = match(prev_dt$cell, prev_cells),
  x = prev_dt$count,
  dims = c(length(prev_genes), length(prev_cells)),
  dimnames = list(prev_genes, prev_cells)
)
rm(prev_dt, prev_ids, prev_symbols)
gc(verbose = FALSE)

prev_umi <- Matrix::colSums(prev_raw)
prev_gene <- diff(prev_raw@p)
prev_mito_idx <- which(is_mito_feature(rownames(prev_raw)))
prev_mito <- if (length(prev_mito_idx)) Matrix::colSums(prev_raw[prev_mito_idx, , drop = FALSE]) else rep(0, length(prev_cells))
if (file.exists(INPUT$prev1_fdr_cache)) {
  msg("Using the prior 20,000-iteration prev1 emptyDrops result")
  prev_ed <- readRDS(INPUT$prev1_fdr_cache)
  prev_fdr <- prev_ed$FDR[match(prev_cells, prev_ed$cell)]
} else {
  msg("Computing prev1 emptyDrops with lower=100 and 20,000 iterations")
  set.seed(42)
  ed <- DropletUtils::emptyDrops(prev_raw, lower = 100, niters = 20000, BPPARAM = BiocParallel::SerialParam())
  prev_fdr <- ed$FDR
  prev_ed <- data.frame(cell = prev_cells, nUMI = prev_umi, nGene = prev_gene, FDR = prev_fdr)
  saveRDS(prev_ed, file.path(OUT$objects, "01_prev1_emptyDrops_per_barcode.rds"), compress = TRUE)
}
prev_meta <- data.frame(
  row.names = prev_cells,
  cell_id_original = prev_cells,
  cell_id_norm = normalize_prev_barcode(prev_cells),
  cell_id_prefixed = paste0("prev1_", normalize_prev_barcode(prev_cells)),
  run = "prev1",
  litter = "B_prevRep1",
  R1 = extract_r1(normalize_prev_barcode(prev_cells)),
  nUMI = as.numeric(prev_umi),
  nGene = as.numeric(prev_gene),
  pct_mito = ifelse(prev_umi > 0, 100 * prev_mito / prev_umi, 0),
  emptyDrops_FDR = as.numeric(prev_fdr),
  atac_nfrag = NA_real_,
  stringsAsFactors = FALSE
)
prev_meta$sample <- assign_sample_from_r1(prev_meta$R1)
prev_meta$sex <- sample_to_sex(prev_meta$sample)
prev_meta$zygosity <- sample_to_zygosity(prev_meta$sample)
prev_meta$sample_unit <- make_sample_unit(prev_meta$litter, prev_meta$sex, prev_meta$zygosity)
for (tier in c("relaxed", "middle", "strict")) prev_meta[[paste0("pass_", tier)]] <- pass_qc_tier(prev_meta, "prev1", tier)

msg("Loading previous Replicate 2 count table")
prev2_dt <- data.table::fread(INPUT$prev2_counts, showProgress = TRUE)
if (!all(c("gene", "cell", "count") %in% names(prev2_dt))) setnames(prev2_dt, names(prev2_dt)[1:3], c("gene", "cell", "count"))
prev2_dt <- prev2_dt[, .(gene, cell, count = as.numeric(count))]
if (!all(grepl("P1[.]04$", prev2_dt$cell))) stop("Previous Replicate 2 must contain only P1.04 barcodes")
prev2_ids <- strip_ensembl_version(prev2_dt$gene)
prev2_symbol_map <- map_mouse_symbols(unique(prev2_ids))
prev2_symbols <- unname(prev2_symbol_map[prev2_ids])
prev2_symbols[is.na(prev2_symbols) | prev2_symbols == ""] <- prev2_ids[is.na(prev2_symbols) | prev2_symbols == ""]
prev2_dt[, gene_symbol := prev2_symbols]
prev2_cells <- unique(prev2_dt$cell)
prev2_genes <- unique(prev2_dt$gene_symbol)
prev2_raw <- Matrix::sparseMatrix(
  i = match(prev2_dt$gene_symbol, prev2_genes),
  j = match(prev2_dt$cell, prev2_cells),
  x = prev2_dt$count,
  dims = c(length(prev2_genes), length(prev2_cells)),
  dimnames = list(prev2_genes, prev2_cells)
)
rm(prev2_dt, prev2_ids, prev2_symbols)
gc(verbose = FALSE)
prev2_umi <- Matrix::colSums(prev2_raw)
prev2_gene <- diff(prev2_raw@p)
prev2_mito_idx <- which(is_mito_feature(rownames(prev2_raw)))
prev2_mito <- if (length(prev2_mito_idx)) Matrix::colSums(prev2_raw[prev2_mito_idx, , drop = FALSE]) else rep(0, length(prev2_cells))
prev2_fdr_path <- file.path(OUT$objects, "01_prev2_emptyDrops_per_barcode.rds")
if (file.exists(prev2_fdr_path)) {
  prev2_ed <- readRDS(prev2_fdr_path)
  prev2_fdr <- prev2_ed$FDR[match(prev2_cells, prev2_ed$cell)]
} else {
  msg("Computing Replicate 2 emptyDrops with lower=100 and 20,000 iterations")
  set.seed(42)
  ed2 <- DropletUtils::emptyDrops(prev2_raw, lower = 100, niters = 20000, BPPARAM = BiocParallel::SerialParam())
  prev2_fdr <- ed2$FDR
  prev2_ed <- data.frame(cell = prev2_cells, nUMI = prev2_umi, nGene = prev2_gene, FDR = prev2_fdr)
  saveRDS(prev2_ed, prev2_fdr_path, compress = TRUE)
}
prev2_meta <- data.frame(
  row.names = prev2_cells,
  cell_id_original = prev2_cells,
  cell_id_norm = gsub(",", "+", sub(",P1[.]04$", "", prev2_cells), fixed = TRUE),
  run = "prev2",
  litter = "C_prevRep2",
  R1 = extract_r1(gsub(",", "+", sub(",P1[.]04$", "", prev2_cells), fixed = TRUE)),
  nUMI = as.numeric(prev2_umi),
  nGene = as.numeric(prev2_gene),
  pct_mito = ifelse(prev2_umi > 0, 100 * prev2_mito / prev2_umi, 0),
  emptyDrops_FDR = as.numeric(prev2_fdr),
  atac_nfrag = NA_real_,
  stringsAsFactors = FALSE
)
prev2_meta$cell_id_prefixed <- paste0("prev2_", prev2_meta$cell_id_norm)
prev2_meta$sample <- assign_sample_from_r1(prev2_meta$R1)
prev2_meta$sex <- sample_to_sex(prev2_meta$sample)
prev2_meta$zygosity <- sample_to_zygosity(prev2_meta$sample)
prev2_meta$sample_unit <- make_sample_unit(prev2_meta$litter, prev2_meta$sex, prev2_meta$zygosity)
for (tier in c("relaxed", "middle", "strict")) prev2_meta[[paste0("pass_", tier)]] <- pass_qc_tier(prev2_meta, "prev2", tier)

safe_tsv(as_tibble(run2_meta, rownames = "barcode"), file.path(OUT$tables, "01_run2_barcode_manifest.tsv.gz"))
safe_tsv(as_tibble(prev_meta, rownames = "barcode"), file.path(OUT$tables, "01_prev1_barcode_manifest.tsv.gz"))
safe_tsv(as_tibble(prev2_meta, rownames = "barcode"), file.path(OUT$tables, "01_prev2_barcode_manifest.tsv.gz"))
safe_tsv(qc_tier_table, file.path(OUT$tables, "01_qc_tier_definitions.tsv"))

if (!all(run2_meta$pass_strict <= run2_meta$pass_middle & run2_meta$pass_middle <= run2_meta$pass_relaxed)) stop("Run2 QC tiers are not nested")
if (!all(prev_meta$pass_strict <= prev_meta$pass_middle & prev_meta$pass_middle <= prev_meta$pass_relaxed)) stop("Prev1 QC tiers are not nested")
if (!all(prev2_meta$pass_strict <= prev2_meta$pass_middle & prev2_meta$pass_middle <= prev2_meta$pass_relaxed)) stop("Prev2 QC tiers are not nested")

run_soupx <- function(raw, metadata, run_name) {
  selected_cells <- rownames(metadata)[metadata$pass_relaxed]
  if (smoke_mode) {
    set.seed(42)
    selected_cells <- unlist(lapply(split(selected_cells, metadata[selected_cells, "sample"]), function(x) sample(x, min(200L, length(x)))))
  }
  toc_all <- raw[, selected_cells, drop = FALSE]
  prefixed_all <- metadata[selected_cells, "cell_id_prefixed"]
  anchored <- strict_labels[prefixed_all]
  anchor_fraction <- mean(!is.na(anchored) & anchored != "")
  if (anchor_fraction < 0.2) {
    msg("Building preliminary SCT clusters for SoupX in ", run_name, " because no prior labels cover this litter")
    quick_mat <- toc_all[!is_mito_feature(rownames(toc_all)), , drop = FALSE]
    quick <- Seurat::CreateSeuratObject(quick_mat, min.cells = 0, min.features = 0)
    quick <- SCTransform(quick, vst.flavor = "v2", variable.features.n = min(1500L, nrow(quick) - 1L), conserve.memory = TRUE, verbose = FALSE)
    npcs_quick <- min(20L, ncol(quick) - 1L)
    quick <- RunPCA(quick, npcs = npcs_quick, verbose = FALSE)
    quick <- FindNeighbors(quick, dims = seq_len(npcs_quick), verbose = FALSE)
    quick <- FindClusters(quick, resolution = 0.5, random.seed = 42, verbose = FALSE)
    cluster_all <- as.character(quick$seurat_clusters); names(cluster_all) <- colnames(quick)
    rm(quick, quick_mat); gc(verbose = FALSE)
  } else {
    cluster_all <- anchored
    cluster_all[is.na(cluster_all) | cluster_all == ""] <- "added_relaxed"
    names(cluster_all) <- selected_cells
  }
  corrected_parts <- list()
  rho_rows <- list()
  metric_rows <- list()
  for (sample_name in levels(droplevels(metadata[selected_cells, "sample"]))) {
    sel <- selected_cells[as.character(metadata[selected_cells, "sample"]) == sample_name]
    raw_cells <- rownames(metadata)[as.character(metadata$sample) == sample_name]
    if (smoke_mode && length(raw_cells) > 5000L) {
      low <- raw_cells[metadata[raw_cells, "nUMI"] <= 100]
      set.seed(42)
      raw_cells <- unique(c(sel, sample(low, min(4500L, length(low)))))
    }
    tod <- raw[, raw_cells, drop = FALSE]
    toc <- raw[, sel, drop = FALSE]
    clusters <- cluster_all[sel]
    msg("SoupX ", run_name, " ", sample_name, ": ", ncol(tod), " background barcodes, ", ncol(toc), " cells")
    sc <- SoupX::SoupChannel(tod = tod, toc = toc, soupRange = c(1, 100), calcSoupProfile = TRUE)
    sc <- SoupX::setClusters(sc, clusters)
    estimation <- tryCatch(
      list(
        sc = SoupX::autoEstCont(sc, doPlot = FALSE, forceAccept = TRUE),
        method = "SoupX autoEstCont default"
      ),
      error = function(e_default) {
        msg("Standard SoupX marker estimation failed for ", run_name, " ", sample_name,
            "; retrying with relaxed marker filters")
        tryCatch(
          list(
            sc = SoupX::autoEstCont(
              sc, tfidfMin = 0.1, soupQuantile = 0.5,
              doPlot = FALSE, forceAccept = TRUE
            ),
            method = "SoupX autoEstCont relaxed marker filters"
          ),
          error = function(e_relaxed) {
            msg("No plausible SoupX markers for ", run_name, " ", sample_name,
                "; applying the prespecified 0.10 contamination fallback")
            list(
              sc = SoupX::setContaminationFraction(sc, contFrac = 0.10, forceAccept = TRUE),
              method = "SoupX fixed rho=0.10 fallback"
            )
          }
        )
      }
    )
    sc <- estimation$sc
    estimation_method <- estimation$method
    estimated_rho <- median(sc$metaData$rho, na.rm = TRUE)
    if (is.finite(estimated_rho) && estimated_rho > 0.30) {
      msg("Capping SoupX contamination at 0.30 for ", run_name, " ", sample_name,
          " because the marker-based estimate was ", sprintf("%.3f", estimated_rho))
      sc <- SoupX::setContaminationFraction(sc, contFrac = 0.30, forceAccept = TRUE)
      estimation_method <- paste0(estimation_method, "; capped at rho=0.30")
    }
    adjusted <- SoupX::adjustCounts(sc, roundToInt = TRUE)
    adjusted <- as(adjusted, "dgCMatrix")
    corrected_parts[[sample_name]] <- adjusted
    rho_rows[[sample_name]] <- data.frame(
      run = run_name,
      sample = sample_name,
      cells = ncol(toc),
      background_barcodes = ncol(tod),
      median_rho = median(sc$metaData$rho, na.rm = TRUE),
      min_rho = min(sc$metaData$rho, na.rm = TRUE),
      max_rho = max(sc$metaData$rho, na.rm = TRUE),
      method = estimation_method,
      stringsAsFactors = FALSE
    )
    metric_rows[[paste0(sample_name, "_before")]] <- ambient_metrics(toc, metadata, "before_SoupX", run_name)
    metric_rows[[paste0(sample_name, "_after")]] <- ambient_metrics(adjusted, metadata, "after_SoupX", run_name)
    rm(sc, tod, toc, adjusted)
    gc(verbose = FALSE)
  }
  list(
    corrected = do.call(cbind, corrected_parts),
    rho = bind_rows(rho_rows),
    metrics = bind_rows(metric_rows),
    selected = selected_cells,
    uncorrected = toc_all
  )
}

run2_soup <- run_soupx(run2_raw, run2_meta, "run2")
prev_soup <- run_soupx(prev_raw, prev_meta, "prev1")
prev2_soup <- run_soupx(prev2_raw, prev2_meta, "prev2")
safe_tsv(bind_rows(run2_soup$rho, prev_soup$rho, prev2_soup$rho), file.path(OUT$tables, "01_soupx_contamination.tsv"))
safe_tsv(bind_rows(run2_soup$metrics, prev_soup$metrics, prev2_soup$metrics), file.path(OUT$tables, "01_ambient_before_after.tsv"))

call_doublets <- function(mat, metadata, run_name) {
  sce <- SingleCellExperiment::SingleCellExperiment(list(counts = mat))
  sample_vec <- as.character(metadata[colnames(mat), "sample"])
  set.seed(42)
  sce <- scDblFinder::scDblFinder(sce, samples = sample_vec, BPPARAM = BiocParallel::SerialParam(), verbose = TRUE)
  data.frame(
    cell_id_original = colnames(mat),
    run = run_name,
    sample = sample_vec,
    scDblFinder_score = as.numeric(SummarizedExperiment::colData(sce)$scDblFinder.score),
    scDblFinder_class = as.character(SummarizedExperiment::colData(sce)$scDblFinder.class),
    stringsAsFactors = FALSE
  )
}

run2_doublets <- call_doublets(run2_soup$corrected, run2_meta, "run2")
prev_doublets <- call_doublets(prev_soup$corrected, prev_meta, "prev1")
prev2_doublets <- call_doublets(prev2_soup$corrected, prev2_meta, "prev2")
doublets <- bind_rows(run2_doublets, prev_doublets, prev2_doublets)
safe_tsv(doublets, file.path(OUT$tables, "01_scDblFinder_calls.tsv.gz"))

attach_doublets <- function(meta, calls) {
  idx <- match(rownames(meta), calls$cell_id_original)
  meta$scDblFinder_score <- calls$scDblFinder_score[idx]
  meta$scDblFinder_class <- calls$scDblFinder_class[idx]
  meta$pass_singlet <- is.na(meta$scDblFinder_class) | meta$scDblFinder_class != "doublet"
  meta
}
run2_meta <- attach_doublets(run2_meta, run2_doublets)
prev_meta <- attach_doublets(prev_meta, prev_doublets)
prev2_meta <- attach_doublets(prev2_meta, prev2_doublets)

prefix_matrix <- function(mat, run_name) {
  if (run_name == "run2") colnames(mat) <- paste0("run2_", normalize_run2_barcode(colnames(mat)))
  else if (run_name == "prev1") colnames(mat) <- paste0("prev1_", normalize_prev_barcode(colnames(mat)))
  else colnames(mat) <- paste0("prev2_", gsub(",", "+", sub(",P1[.]04$", "", colnames(mat)), fixed = TRUE))
  mat
}
run2_corrected <- prefix_matrix(run2_soup$corrected, "run2")
prev_corrected <- prefix_matrix(prev_soup$corrected, "prev1")
run2_uncorrected <- prefix_matrix(run2_soup$uncorrected, "run2")
prev_uncorrected <- prefix_matrix(prev_soup$uncorrected, "prev1")
prev2_corrected <- prefix_matrix(prev2_soup$corrected, "prev2")
prev2_uncorrected <- prefix_matrix(prev2_soup$uncorrected, "prev2")
saveRDS(run2_uncorrected, object_path("01_run2_uncorrected_relaxed_counts"), compress = TRUE)
saveRDS(prev_uncorrected, object_path("01_prev1_uncorrected_relaxed_counts"), compress = TRUE)
saveRDS(prev2_uncorrected, object_path("01_prev2_uncorrected_relaxed_counts"), compress = TRUE)

build_tier_object <- function(mat, meta, run_name, tier) {
  pass <- meta[[paste0("pass_", tier)]] & meta$pass_singlet
  original <- rownames(meta)[pass]
  prefixed <- meta[original, "cell_id_prefixed"]
  keep <- prefixed[prefixed %in% colnames(mat)]
  m <- mat[, keep, drop = FALSE]
  m <- m[!is_mito_feature(rownames(m)), , drop = FALSE]
  md <- meta[match(keep, meta$cell_id_prefixed), , drop = FALSE]
  rownames(md) <- keep
  md$qc_tier <- tier
  md$celltype <- NA_character_
  md$broad_celltype <- NA_character_
  md$region <- NA_character_
  md$compartment <- NA_character_
  obj <- Seurat::CreateSeuratObject(m, meta.data = md, project = paste(run_name, tier, sep = "_"), min.cells = 0, min.features = 0)
  obj$nUMI <- md$nUMI
  obj$nGene <- md$nGene
  saveRDS(obj, object_path(paste0("01_", run_name, "_raw"), tier), compress = TRUE)
  data.frame(run = run_name, tier = tier, cells = ncol(obj), genes = nrow(obj), doublets_removed = sum(meta[[paste0("pass_", tier)]] & !meta$pass_singlet, na.rm = TRUE))
}

tier_rows <- list()
for (tier in c("relaxed", "middle", "strict")) {
  tier_rows[[paste0("run2_", tier)]] <- build_tier_object(run2_corrected, run2_meta, "run2", tier)
  tier_rows[[paste0("prev1_", tier)]] <- build_tier_object(prev_corrected, prev_meta, "prev1", tier)
  tier_rows[[paste0("prev2_", tier)]] <- build_tier_object(prev2_corrected, prev2_meta, "prev2", tier)
}
tier_summary <- bind_rows(tier_rows)
safe_tsv(tier_summary, file.path(OUT$tables, "01_final_tier_counts.tsv"))
safe_tsv(as_tibble(run2_meta, rownames = "barcode"), file.path(OUT$tables, "01_run2_barcode_manifest_with_doublets.tsv.gz"))
safe_tsv(as_tibble(prev_meta, rownames = "barcode"), file.path(OUT$tables, "01_prev1_barcode_manifest_with_doublets.tsv.gz"))
safe_tsv(as_tibble(prev2_meta, rownames = "barcode"), file.path(OUT$tables, "01_prev2_barcode_manifest_with_doublets.tsv.gz"))

pkg <- installed.packages()
needed <- c("Seurat", "sctransform", "harmony", "SoupX", "scDblFinder", "DropletUtils", "edgeR", "speckle", "Signac", "chromVAR", "JASPAR2020", "FNN")
safe_tsv(data.frame(package = needed, version = pkg[match(needed, rownames(pkg)), "Version"]), file.path(OUT$tables, "01_package_versions.tsv"))
capture_session("01_qc_ambient_doublets")

append_results_log(
  "01 RNA QC, ambient correction, and doublets",
  "complete",
  paste0("Built nested relaxed, middle, and strict objects after sample-specific SoupX and scDblFinder. Final counts are recorded in 01_final_tier_counts.tsv. SoupX used low-count barcode backgrounds from both runs."),
  "The same emptyDrops and gene thresholds are applied to Run2, previous Replicate 1, and previous Replicate 2, removing run-specific cell-calling asymmetry while retaining explicit ambient and doublet control.",
  "Added relaxed cells may improve discovery power if their results remain directionally stable in the strict tier.",
  "SoupX contamination estimates and emptyDrops probabilities are model-based. Both previous RNA replicates use the same lower=100 and 20,000-iteration emptyDrops procedure used for Run2. Previous Replicate 2 remains shallow and contributes no ATAC data.",
  c("results/tables/01_final_tier_counts.tsv", "results/tables/01_soupx_contamination.tsv", "results/tables/01_scDblFinder_calls.tsv.gz")
)
msg("01 complete")
