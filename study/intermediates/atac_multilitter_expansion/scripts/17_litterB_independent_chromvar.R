#!/usr/bin/env Rscript
# 17 -- Litter-B-INDEPENDENT chromVAR, to settle whether the 92-hit set genuinely fails to replicate.
#
# THE PROBLEM. Testing the 92 (defined on run2/litter A, female, depth-matched) against held-out litter B
# using the JOINT multi-run deviation matrix (_mm_dev.rds) gave 33.7% directional concordance, i.e. BELOW
# the 50% chance level (binom p = 0.002), with effect correlations negative in 5 of 6 cell types
# (MGE -0.61, IPC -0.49). A control confirmed the machinery is sound: the same joint matrix reproduces
# the 92's own discovery signs in litter A at 94-100% agreement (Spearman +0.55 to +0.86).
#
# THE CONFOUND. chromVAR deviationScores are z-scores standardised across the cells in the object, and
# the joint matrix is 80% litter A (10,386 of 12,974 cells). A normalisation dominated by litter A can
# mechanically push litter B's residuals in the OPPOSITE direction, which would manufacture exactly this
# pattern: below-chance in the selected extremes, 50% in the unselected background. Below-chance is not
# what noise produces (noise gives 50%), so this artifact must be excluded before concluding reversal.
#
# THE TEST. Recompute chromVAR on litter B (prev1) ALONE: its own GC bias, its own peak filtering, its
# own background peak set, its own standardisation. Then repeat the concordance test. Reading:
#   ~50%  -> the 92 are litter-A-specific: unreplicated but NOT reversed
#   >50%  -> the 92 largely hold; the anti-correlation was the joint-normalisation artifact
#   ~34%  -> genuine reversal; the 92 cannot carry a manuscript claim
suppressMessages({library(data.table); library(Matrix); library(GenomeInfoDb)
  library(BSgenome.Mmusculus.UCSC.mm10); library(JASPAR2020); library(TFBSTools); library(motifmatchr)
  library(chromVAR); library(SummarizedExperiment); library(BiocParallel)})
set.seed(1); register(SerialParam())
say <- function(...) cat(sprintf("[%s] ", format(Sys.time(), "%H:%M:%S")), ..., "\n")
DIR <- "study/intermediates/atac_multilitter_expansion"
PIPE <- "study/downstream"

L <- readRDS(file.path(DIR, "objects/multirun_peakmat.rds"))
comb <- L$comb; meta <- L$meta; peaks_gr <- L$peaks_gr
say("checkpoint:", paste(dim(comb), collapse = " x "))

run_chromvar <- function(cells, tag) {
  m <- comb[, cells, drop = FALSE]
  se <- SummarizedExperiment(assays = list(counts = m), rowRanges = peaks_gr)
  se <- addGCBias(se, genome = BSgenome.Mmusculus.UCSC.mm10)
  ok <- !is.na(rowData(se)$bias) & Matrix::rowSums(m) > 0
  se <- se[ok, ]
  say(tag, ": cells", ncol(se), "| peaks after GC/nonzero filter", nrow(se))
  se <- filterPeaks(se, non_overlapping = TRUE)
  say(tag, ": peaks after filterPeaks", nrow(se))
  pfm <- getMatrixSet(JASPAR2020, list(collection = "CORE", tax_group = "vertebrates"))
  mix <- matchMotifs(pfm, se, genome = BSgenome.Mmusculus.UCSC.mm10)
  dv <- computeDeviations(object = se, annotations = mix)   # background computed from THIS object only
  deviationScores(dv)
}

cells_B <- rownames(meta)[meta$run == "prev1"]
devB <- run_chromvar(cells_B, "litterB")
saveRDS(devB, file.path(DIR, "objects/_devB_independent.rds"))
say("litter-B independent deviations:", paste(dim(devB), collapse = " x "))

# ---- concordance of the 92 against the INDEPENDENTLY normalised litter B ----
mp <- unique(fread(file.path(PIPE, "results/tables/10_chromvar_all_motifs_all_contrasts.tsv.gz"),
                   select = c("motif_id", "motif_name")))
h  <- as.data.frame(fread("study/intermediates/data/chromvar_percelltype_FDR_hits.tsv"))
name2id <- setNames(mp$motif_id, mp$motif_name)
mdB <- meta[cells_B, ]

effB <- function(ct) {
  k <- which(mdB$umap_label == ct & mdB$sex == "Female")
  if (!length(k)) return(NULL)
  cn <- rownames(mdB)[k]; cn <- intersect(cn, colnames(devB))
  z <- mdB[cn, ]; hh <- z$zygosity == "Het"
  if (sum(hh) < 10 || sum(!hh) < 10) return(NULL)
  X <- devB[, cn, drop = FALSE]
  rowMeans(X[, hh, drop = FALSE], na.rm = TRUE) - rowMeans(X[, !hh, drop = FALSE], na.rm = TRUE)
}
res <- list()
for (CT in unique(h$ct)) {
  hs <- h[h$ct == CT, , drop = FALSE]; e <- effB(CT); if (is.null(e)) next
  ids <- name2id[hs$feature]; ok <- !is.na(ids) & ids %in% names(e)
  a <- e[ids[ok]]; d <- hs$effect_median[ok]; g <- is.finite(a) & is.finite(d)
  bg <- setdiff(names(e), ids[ok])
  res[[length(res) + 1L]] <- data.table(
    celltype = CT, n = sum(g),
    concordance = round(mean(sign(a[g]) == sign(d[g])), 3),
    r_effect = round(cor(a[g], d[g], method = "spearman"), 3),
    binom_p = signif(binom.test(sum(sign(a[g]) == sign(d[g])), sum(g), 0.5)$p.value, 3))
}
R <- rbindlist(res)
fwrite(R, file.path(DIR, "tables/17_litterB_independent_replication.csv"))
cat("\n=== 92-hit replication vs INDEPENDENTLY NORMALISED litter B (female) ===\n"); print(R)
n <- sum(R$n); k <- round(sum(R$n * R$concordance))
cat(sprintf("\nPOOLED: %d/%d = %.1f%%  (binom p vs 50%% = %.3g)\n", k, n, 100 * k / n,
            binom.test(k, n, 0.5)$p.value))
cat("\nCompare: joint-normalised litter B gave 33.7%; background (unselected motifs) 50.4%.\n")
say("DONE_17")
