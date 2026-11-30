#!/usr/bin/env Rscript

# Normalization: chromVAR uses GC-corrected deviation z scores. DA uses raw
# pseudobulk peak counts. Footprints use aggregate Tn5 insertions.

suppressPackageStartupMessages({
  library(Seurat)
  library(Signac)
  library(chromVAR)
  library(motifmatchr)
  library(JASPAR2020)
  library(TFBSTools)
  library(BSgenome.Mmusculus.UCSC.mm10)
  library(Matrix)
  library(edgeR)
  library(dplyr)
  library(tidyr)
  library(ggplot2)
  library(patchwork)
})

script_arg <- grep("^--file=", commandArgs(trailingOnly = FALSE), value = TRUE)[1]
script_dir <- if (length(script_arg) && !is.na(script_arg)) {
  dirname(normalizePath(sub("^--file=", "", script_arg), mustWork = TRUE))
} else {
  "study/downstream/scripts"
}
source(file.path(script_dir, "00_setup.R"))
set.seed(42)
script_name <- "10_chromvar_da_footprints.R"

all_obj <- readRDS(object_path("09_run2_multiomic_all_rna"))
stopifnot(all(as.character(all_obj$litter) == "A_Run2"))
cv_obj <- all_obj   # alias: chromVAR/motif analysis runs on ALL RNA-passing Run2 cells (no fragment threshold)
DefaultAssay(all_obj) <- "ATAC"; DefaultAssay(cv_obj) <- "ATAC"

# lineage cell-type scope labels (new umap_label scheme; matches cortical / LGE-CGE / MGE)
cortical_lab <- c("RG1", "RG2", "Dorsal IPC", "Cortical ExN", "Cajal-Retzius")
lge_cge_lab  <- c("Ventral IPC", "SPN")
mge_lab      <- c("MGE-CIN (Lhx6+)")
gaba_lab     <- c(lge_cge_lab, mge_lab, "MGE-pallidal (Lhx8+)", "Diencephalic GABA (Sox14)")

pfm <- TFBSTools::getMatrixSet(JASPAR2020, opts = list(tax_group = "vertebrates", all_versions = FALSE, collection = "CORE"))
all_obj <- RegionStats(all_obj, genome = BSgenome.Mmusculus.UCSC.mm10, verbose = FALSE)
all_obj <- AddMotifs(all_obj, genome = BSgenome.Mmusculus.UCSC.mm10, pfm = pfm)
cv_obj <- RegionStats(cv_obj, genome = BSgenome.Mmusculus.UCSC.mm10, verbose = FALSE)
cv_obj <- AddMotifs(cv_obj, genome = BSgenome.Mmusculus.UCSC.mm10, pfm = pfm)
motif_names <- tryCatch(Motifs(cv_obj[["ATAC"]])@motif.names, error = function(e) setNames(names(pfm), names(pfm)))
motif_map <- data.frame(motif_id = names(motif_names), motif_name = as.character(motif_names), stringsAsFactors = FALSE)
safe_tsv(motif_map, file.path(OUT$tables, "10_motif_catalog.tsv"))
if (nrow(motif_map) < 700 || !any(grepl("CTCF", motif_map$motif_name, ignore.case = TRUE))) stop("Full JASPAR vertebrate CORE motif catalog was not retained")

run_chromvar_direct <- function(object) {
  motif_matches <- Signac::GetMotifData(object[["ATAC"]], slot = "data")
  counts <- GetAssayData(object, assay = "ATAC", layer = "counts")
  keep_peaks <- Matrix::rowSums(counts) > 0
  counts <- counts[keep_peaks, , drop = FALSE]
  motif_matches <- motif_matches[keep_peaks, , drop = FALSE]
  input <- SummarizedExperiment::SummarizedExperiment(
    assays = list(counts = counts),
    rowRanges = Signac::granges(object[["ATAC"]])[keep_peaks]
  )
  input <- chromVAR::addGCBias(input, genome = BSgenome.Mmusculus.UCSC.mm10)
  deviations <- chromVAR::computeDeviations(object = input, annotations = motif_matches)
  assay_name <- if ("z" %in% SummarizedExperiment::assayNames(deviations)) "z" else "deviations"
  object[["chromvar"]] <- CreateAssayObject(data = SummarizedExperiment::assay(deviations, assay_name))
  object
}
cv_obj <- run_chromvar_direct(cv_obj)
saveRDS(cv_obj, object_path("10_run2_chromvar"), compress = TRUE)

cv <- as.matrix(GetAssayData(cv_obj, assay = "chromvar", layer = "data"))
cv[!is.finite(cv)] <- NA_real_
md <- cv_obj[[]]
tier_cells <- list(
  all = colnames(cv_obj),
  ge500_sensitivity = colnames(cv_obj)[cv_obj$atac_nfrag >= 500]
)
scopes <- list(
  global = colnames(cv_obj),
  telencephalon = colnames(cv_obj)[cv_obj$include_telencephalon %in% TRUE],
  cortical = colnames(cv_obj)[cv_obj$umap_label %in% cortical_lab],
  LGE_CGE = colnames(cv_obj)[cv_obj$umap_label %in% lge_cge_lab],
  MGE = colnames(cv_obj)[cv_obj$umap_label %in% mge_lab],
  GABA = colnames(cv_obj)[cv_obj$umap_label %in% gaba_lab]
)

test_motif <- function(cells, contrast_name, tier, scope) {
  d <- md[cells, , drop = FALSE]
  X <- cv[, cells, drop = FALSE]
  if (contrast_name == "Male_Het_vs_Control") cells_keep <- rownames(d)[d$sex == "Male"] else if (contrast_name == "Female_Het_vs_Control") cells_keep <- rownames(d)[d$sex == "Female"] else cells_keep <- rownames(d)
  d <- d[cells_keep, , drop = FALSE]; X <- X[, cells_keep, drop = FALSE]
  if (ncol(X) < 40 || length(unique(d$zygosity)) < 2) return(data.frame())
  het <- d$zygosity == "Het"; ctl <- d$zygosity == "Control"
  effect <- rowMeans(X[, het, drop = FALSE], na.rm = TRUE) - rowMeans(X[, ctl, drop = FALSE], na.rm = TRUE)
  p <- rep(NA_real_, nrow(X))
  if (contrast_name != "Sex_by_genotype") {
    p <- vapply(seq_len(nrow(X)), function(i) {
      a <- X[i, het]; b <- X[i, ctl]; a <- a[is.finite(a)]; b <- b[is.finite(b)]
      if (length(a) < 20 || length(b) < 20) NA_real_ else tryCatch(wilcox.test(a, b)$p.value, error = function(e) NA_real_)
    }, numeric(1))
  } else {
    effect <- p <- rep(NA_real_, nrow(X))
    for (i in seq_len(nrow(X))) {
      z <- data.frame(value = X[i, ], sex = factor(d$sex, levels = c("Male", "Female")), zygosity = factor(d$zygosity, levels = c("Control", "Het")), depth = log10(d$atac_nfrag + 1))
      z <- z[is.finite(z$value), ]
      fit <- if (nrow(z) >= 40) tryCatch(lm(value ~ depth + sex * zygosity, z), error = function(e) NULL) else NULL
      if (!is.null(fit) && "sexFemale:zygosityHet" %in% rownames(summary(fit)$coefficients)) {
        effect[i] <- coef(fit)["sexFemale:zygosityHet"]
        p[i] <- summary(fit)$coefficients["sexFemale:zygosityHet", "Pr(>|t|)"]
      }
    }
  }
  data.frame(tier = tier, scope = scope, contrast = contrast_name, motif_id = rownames(X), effect = effect, p_value = p, finite_control = rowSums(is.finite(X[, ctl, drop = FALSE])), finite_het = rowSums(is.finite(X[, het, drop = FALSE])), inference = "cell-level exploratory; one Run2 litter") %>% mutate(FDR = p.adjust(p_value, "BH")) %>% left_join(motif_map, by = "motif_id")
}

cv_rows <- list(); k <- 0L
for (tier in names(tier_cells)) for (scope in names(scopes)) {
  cells <- intersect(tier_cells[[tier]], scopes[[scope]])
  for (contrast in contrast_registry$contrast) { k <- k + 1L; cv_rows[[k]] <- test_motif(cells, contrast, tier, scope) }
}
cv_res <- bind_rows(cv_rows)
safe_tsv(cv_res, file.path(OUT$tables, "10_chromvar_all_motifs_all_contrasts.tsv.gz"))

aggregate_peak_effects <- function(cells, tier, scope) {
  d <- all_obj[[]][cells, , drop = FALSE]
  counts <- GetAssayData(all_obj, assay = "ATAC", layer = "counts")[, cells, drop = FALSE]
  groups <- unique(as.character(d$sample))
  mapper <- Matrix::sparseMatrix(i = match(d$sample, groups), j = seq_along(cells), x = 1, dims = c(length(groups), length(cells)), dimnames = list(groups, cells))
  pb <- counts %*% Matrix::t(mapper)
  logcpm <- edgeR::cpm(pb, log = TRUE, prior.count = 2)
  sample_meta <- d[match(groups, d$sample), c("sample", "sex", "zygosity"), drop = FALSE]
  rownames(sample_meta) <- groups
  effect_one <- function(sex_value = NULL) {
    z <- sample_meta
    if (!is.null(sex_value)) z <- z[z$sex == sex_value, , drop = FALSE]
    h <- rownames(z)[z$zygosity == "Het"]; c <- rownames(z)[z$zygosity == "Control"]
    if (!length(h) || !length(c)) return(rep(NA_real_, nrow(logcpm)))
    rowMeans(logcpm[, h, drop = FALSE]) - rowMeans(logcpm[, c, drop = FALSE])
  }
  male <- effect_one("Male"); female <- effect_one("Female")
  bind_rows(
    data.frame(peak = rownames(logcpm), contrast = "Male_Het_vs_Control", logFC = male),
    data.frame(peak = rownames(logcpm), contrast = "Female_Het_vs_Control", logFC = female),
    data.frame(peak = rownames(logcpm), contrast = "All_Het_vs_Control", logFC = rowMeans(cbind(male, female), na.rm = TRUE)),
    data.frame(peak = rownames(logcpm), contrast = "Sex_by_genotype", logFC = female - male)
  ) %>% mutate(tier = tier, scope = scope, p_value = NA_real_, FDR = NA_real_, inference = "pseudobulk effect ranking only; one Run2 litter")
}

all_cells <- colnames(all_obj)
da_tiers <- list(all = all_cells, ge500_sensitivity = intersect(all_cells, tier_cells$ge500_sensitivity))
scope_cells_all <- list(global = all_cells, telencephalon = all_cells[all_obj$include_telencephalon %in% TRUE], cortical = all_cells[all_obj$umap_label %in% cortical_lab], LGE_CGE = all_cells[all_obj$umap_label %in% lge_cge_lab], MGE = all_cells[all_obj$umap_label %in% mge_lab], GABA = all_cells[all_obj$umap_label %in% gaba_lab])
da_rows <- list(); j <- 0L
for (tier in names(da_tiers)) for (scope in names(scope_cells_all)) {
  cells <- intersect(da_tiers[[tier]], scope_cells_all[[scope]])
  if (length(cells) < 40) next
  j <- j + 1L; da_rows[[j]] <- aggregate_peak_effects(cells, tier, scope)
}
da <- bind_rows(da_rows)
safe_tsv(da, file.path(OUT$tables, "10_pseudobulk_DA_effects.tsv.gz"))

pooled_da <- da %>% dplyr::filter(tier == "all", scope == "global", contrast == "All_Het_vs_Control") %>% arrange(desc(abs(logFC)))
motif_enrichment <- list(); mi <- 0L
if (nrow(pooled_da)) for (direction in c("Het_higher", "Control_higher")) {
  feats <- if (direction == "Het_higher") head(pooled_da$peak[pooled_da$logFC > 0], 200) else head(pooled_da$peak[pooled_da$logFC < 0], 200)
  if (length(feats) >= 20) {
    fm <- tryCatch(FindMotifs(all_obj, features = feats, assay = "ATAC"), error = function(e) NULL)
    if (!is.null(fm)) { mi <- mi + 1L; motif_enrichment[[mi]] <- fm %>% mutate(direction = direction) }
  }
}
motif_enrichment <- bind_rows(motif_enrichment)
safe_tsv(motif_enrichment, file.path(OUT$tables, "10_DA_peak_motif_enrichment.tsv"))

target_patterns <- list(CTCF = "CTCF", DLX1_2 = "DLX1|DLX2", LHX6 = "LHX6", ASCL1 = "ASCL1", MEF2C = "MEF2C", NEUROD2 = "NEUROD2")
target_map <- bind_rows(lapply(names(target_patterns), function(target) {
  hit <- motif_map %>% dplyr::filter(grepl(target_patterns[[target]], motif_name, ignore.case = TRUE)) %>% slice_head(n = 1)
  if (!nrow(hit)) return(data.frame())
  hit %>% mutate(target = target)
}))
safe_tsv(target_map, file.path(OUT$tables, "10_footprint_target_motifs.tsv"))

extract_footprints <- function(object, tier, target_use) {
  object$sex_zygosity <- paste(object$sex, object$zygosity, sep = "|")
  footprint_error <- NULL
  object <- tryCatch(
    Footprint(object, motif.name = target_use$motif_id, genome = BSgenome.Mmusculus.UCSC.mm10, assay = "ATAC", upstream = 250, downstream = 250, in.peaks = FALSE, verbose = TRUE),
    error = function(e) {
      footprint_error <<- conditionMessage(e)
      object
    }
  )
  if (!is.null(footprint_error)) {
    return(list(object = object, metrics = data.frame(), profiles = data.frame(), status = "unsupported", message = footprint_error))
  }
  rows <- list(); profiles <- list(); n <- 0L
  for (grouping in c("zygosity", "sex_zygosity")) {
    dat <- Signac:::GetFootprintData(object = object, features = target_use$motif_id, assay = "ATAC", group.by = grouping)
    observed <- dat %>% dplyr::filter(class == "Observed")
    expected <- dat %>% dplyr::filter(class == "Expected") %>% dplyr::select(feature, position, expected_norm = norm.value)
    observed <- observed %>% left_join(expected, by = c("feature", "position")) %>% mutate(corrected = norm.value - expected_norm) %>% left_join(target_use, by = c("feature" = "motif_id"))
    sizes <- Signac:::GetMotifSize(object, features = target_use$motif_id, assay = "ATAC")
    observed$motif_size <- as.numeric(sizes[observed$feature])
    metrics <- observed %>% mutate(half = ceiling(motif_size / 2), zone = case_when(abs(position) <= half ~ "core", abs(position) > half + 20 & abs(position) <= half + 100 ~ "flank", TRUE ~ "other")) %>% dplyr::filter(zone %in% c("core", "flank")) %>% group_by(target, motif_name, feature, group, zone) %>% summarise(value = mean(corrected, na.rm = TRUE), .groups = "drop") %>% pivot_wider(names_from = zone, values_from = value) %>% mutate(protection_depth = flank - core, tier = tier, grouping = grouping)
    n <- n + 1L; rows[[n]] <- metrics; profiles[[n]] <- observed %>% mutate(tier = tier, grouping = grouping)
    if (tier == "all" || target_use$target[1] == "CTCF") {
      for (m in seq_len(nrow(target_use))) {
        target <- target_use$target[m]
        if (tier != "all" && target != "CTCF") next
        pp <- PlotFootprint(object, features = target_use$motif_id[m], assay = "ATAC", group.by = grouping, show.expected = TRUE, label = FALSE) + plot_annotation(title = paste("Exploratory aggregate", target, "footprint:", tier, grouping))
        save_plot(pp, paste0("10_footprint_", tier, "_", grouping, "_", target), script_name, paste("Aggregate", target, "footprint effect"), "exploratory", 8, 6)
      }
    }
  }
  list(object = object, metrics = bind_rows(rows), profiles = bind_rows(profiles), status = "complete", message = NA_character_)
}

footprint_sets <- list(all = colnames(all_obj), ge500_sensitivity = da_tiers$ge500_sensitivity)
fp_metrics <- list(); fp_status <- list(); fi <- 0L
for (tier in names(footprint_sets)) {
  cells <- footprint_sets[[tier]]
  if (length(cells) < 100) next
  fo <- subset(all_obj, cells = cells); DefaultAssay(fo) <- "ATAC"
  ans <- extract_footprints(fo, tier, target_map)
  fp_status[[tier]] <- data.frame(tier = tier, cells = length(cells), status = ans$status, message = ans$message)
  if (nrow(ans$metrics)) { fi <- fi + 1L; fp_metrics[[fi]] <- ans$metrics }
  saveRDS(ans$object, object_path(paste0("10_footprints_", tier)), compress = TRUE)
  if (nrow(ans$profiles)) safe_tsv(ans$profiles, file.path(OUT$tables, paste0("10_footprint_profiles_", tier, ".tsv.gz")))
  rm(fo, ans); gc(verbose = FALSE)
}
fp_metrics <- bind_rows(fp_metrics)
fp_deltas <- if (nrow(fp_metrics)) {
  fp_metrics %>% separate(group, into = c("sex_part", "zyg_part"), sep = "[|]", fill = "right", remove = FALSE) %>% mutate(sex = ifelse(grouping == "zygosity", "All", sex_part), zygosity = ifelse(grouping == "zygosity", group, zyg_part)) %>% dplyr::select(tier, target, motif_name, sex, zygosity, protection_depth) %>% pivot_wider(names_from = zygosity, values_from = protection_depth) %>% mutate(Het_minus_Control = Het - Control, inference = "exploratory aggregate footprint; one Run2 litter")
} else {
  data.frame(tier = character(), target = character(), motif_name = character(), sex = character(), Control = numeric(), Het = numeric(), Het_minus_Control = numeric(), inference = character())
}
safe_tsv(bind_rows(fp_status), file.path(OUT$tables, "10_footprint_status.tsv"))
safe_tsv(fp_metrics, file.path(OUT$tables, "10_footprint_metrics.tsv"))
safe_tsv(fp_deltas, file.path(OUT$tables, "10_footprint_deltas.tsv"))

dev_tfs <- c("CTCF", "ASCL1", "EBF1", "NEUROD2", "NR2F2", "DLX5", "DLX6", "ISL1", "MEIS2", "SOX6", "FOXP1", "TBR1")
cv_plot <- cv_res %>% dplyr::filter(tier == "all", contrast == "All_Het_vs_Control", grepl(paste(dev_tfs, collapse = "|"), motif_name, ignore.case = TRUE)) %>% group_by(scope, motif_name) %>% slice_min(FDR, n = 1, with_ties = FALSE) %>% ungroup()
if (nrow(cv_plot)) {
  p <- ggplot(cv_plot, aes(scope, reorder(motif_name, effect), fill = effect)) + geom_tile(color = "white") + scale_fill_gradient2(low = "#1f77b4", mid = "white", high = "#d95f02", midpoint = 0) + theme_share(12) + theme(axis.text.x = element_text(angle = 35, hjust = 1)) + labs(title = "Developmental TF motif activity", subtitle = "All RNA-passing Run2 cells, exploratory Het minus Control", x = NULL, y = NULL, fill = "chromVAR\neffect")
  save_plot(p, "10_developmental_tf_chromvar", script_name, "Ventral differentiation TF activity is tested by lineage", "exploratory", 9, 8)
}

capture_session("10_chromvar_da_footprints")
append_results_log(
  "10 Motif activity, DA, motif enrichment, and footprints",
  "complete",
  paste0("Retained ", nrow(motif_map), " JASPAR vertebrate CORE motifs and tested all motifs with finite-cell handling. DA effect rankings and aggregate CTCF/lineage-TF footprints were generated across the all-cell and >=500-fragment sensitivity sets."),
  "chromVAR, DA-peak motif enrichment, and footprint protection form an exploratory chromatin triad; none alone is a replicated occupancy result.",
  "A tier-stable ventral TF pattern that also agrees with RNA could support altered differentiation state downstream of CTCF.",
  "Run2 ATAC has one litter. Male and female contrasts have one sample per genotype; p-values from cell-level chromVAR are discovery rankings only.",
  c("results/tables/10_chromvar_all_motifs_all_contrasts.tsv.gz", "results/tables/10_pseudobulk_DA_effects.tsv.gz", "results/tables/10_footprint_deltas.tsv")
)
msg("10 complete")
