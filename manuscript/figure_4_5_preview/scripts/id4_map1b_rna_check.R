# Compare Figure 3 RNA effects with the effects after balancing reference pseudotime.
# The primary gene filter and FDRs are taken from Figure 3. Stage-matched effects
# are descriptive. Positive AUC minus 0.5 means higher RNA in Het.
suppressPackageStartupMessages({
  library(data.table)
  library(SeuratObject)
})
script <- normalizePath(sub("^--file=", "", grep("^--file=", commandArgs(), value = TRUE)))
figure <- dirname(dirname(script))
figure_root <- dirname(figure)
project <- dirname(figure_root)
atlas <- file.path(project, "study/figure_inputs/figure_3/all_cell_types")
objects <- file.path(project, "study/downstream/results/objects")
genes <- c("Id4", "Map1b")
cells <- fread(file.path(atlas, "data/atlas_weights.tsv.gz"))
files <- c(A_Run2 = "01_run2_raw_relaxed.rds", B_prevRep1 = "01_prev1_raw_relaxed.rds")
stopifnot(setequal(cells$litter, names(files)), !anyDuplicated(cells$barcode))
profiles <- rbindlist(lapply(names(files), function(lit) {
  ids <- cells[litter == lit, barcode]
  counts <- LayerData(readRDS(file.path(objects, files[[lit]])), assay = "RNA", layer = "counts")[, ids]
  totals <- Matrix::colSums(counts)
  stopifnot(all(totals > 0))
  expr <- as.data.table(t(sweep(as.matrix(counts[genes, , drop = FALSE]), 2, 1e4 / totals, "*")))
  expr[, barcode := ids]
  expr
}))
cells <- merge(cells, profiles, by = "barcode")
projection <- fread(file.path(figure_root, "figure_2/data/AB_projection.tsv.gz"))
stopifnot(!anyDuplicated(projection$cell))
cells[projection, on = .(barcode = cell, umap_label = telen_label, litter, sex, zygosity), pt := i.pt_raw]
stopifnot(cells[is.finite(pt), .N] == nrow(projection), nrow(cells) == 8593)

quantile_bin <- function(x, n) {
  cutpoints <- unique(as.numeric(quantile(x, (0:n) / n, names = FALSE)))
  findInterval(x, cutpoints[seq_along(cutpoints) > 1L & seq_along(cutpoints) < length(cutpoints)],
               left.open = TRUE)
}
pair_keys <- c("umap_label", "litter", "sex")
cells[, depth_bin := quantile_bin(umi, 5L), by = pair_keys]
cells[is.finite(pt), stage := quantile_bin(pt, 3L), by = pair_keys]
long <- melt(cells, measure.vars = genes, variable.name = "gene", value.name = "rna")

# Average within-bin rank contrasts with the same matched genotype mass as Figure 3.
contrasts <- function(data, bin_columns) {
  data[, {
    het <- zygosity == "Het"
    nh <- sum(het)
    nc <- sum(!het)
    mass <- min(nh, nc)
    auc <- if (mass > 0L) (sum(rank(rna)[het]) - nh * (nh + 1) / 2) / (nh * nc) else 0.5
    list(mass = mass, numerator = mass * (auc - 0.5))
  }, by = c(pair_keys, "gene", bin_columns)][, .(mass = sum(mass), numerator = sum(numerator)),
                                             by = c(pair_keys, "gene")]
}
depth <- contrasts(long, "depth_bin")[, .(depth_mass = sum(mass), depth_auc = sum(numerator)/sum(mass)),
                                      by = .(population = umap_label, gene)]
stage <- contrasts(long[is.finite(pt)], c("depth_bin", "stage"))[mass > 0L,
  .(stage_mass = sum(mass), stage_auc = sum(numerator)/sum(mass),
    pairs_lower_after_stage_match = sum(numerator < 0), pairs_with_support = .N),
  by = .(population = umap_label, gene)]
original <- fread(file.path(atlas, "nucleus_sensitivity/two_litter/data/nucleus_gene_ranks.tsv.gz")
                  )[arm == "Combined" & gene %chin% genes,
                    .(population, gene, original_auc = auc_minus_half, RNA_FDR = nucleus_gene_BH,
                      original_mass = matched_mass)]
result <- merge(depth, original, by = c("population", "gene"), all.x = TRUE)
stopifnot(result[!is.na(RNA_FDR), all(abs(depth_auc - original_auc) < 1e-10 & depth_mass == original_mass)])
result <- merge(result, stage, by = c("population", "gene"), all.x = TRUE)
# Withhold exploratory contrasts where the gene did not pass the primary expression filter.
result[is.na(RNA_FDR), c("depth_auc", "stage_auc", "pairs_lower_after_stage_match") := NA_real_]
result[, c("original_auc", "original_mass") := NULL]
setnames(result, c("depth_auc", "RNA_FDR", "stage_auc"),
         c("depth_AUC_minus_0.5", "primary_RNA_FDR", "depth_and_stage_AUC_minus_0.5"))
setorder(result, gene, population)
fwrite(result, file.path(figure, "tables/proposal/Id4_Map1b_RNA_by_population.tsv"), sep = "\t", na = "NA")
