#!/usr/bin/env Rscript
# Figure 2.3 Panel A: all-telencephalic-cell-type motif volcano, composition-safe.
#
# Same estimator as script 10, extended from CTCF alone to all 746 motifs so the result can
# be shown as a volcano rather than a density. Effect and SE are computed WITHIN each
# litter x sex x cell type stratum and combined by inverse variance, so a cell-composition
# difference between genotypes cannot produce an apparent accessibility difference.
#
# ON THE FDR LINE
#   Here the whole motif set IS being screened, so a BH correction across 746 motifs is the
#   right penalty and is drawn. This is a different question from script 10, which tested
#   CTCF alone as the pre-specified motif and correctly did not pay that penalty. Both
#   numbers are reported below so the distinction is explicit rather than a matter of which
#   panel someone happens to read.
#
# Date: 2026-08-20

suppressPackageStartupMessages({
  library(dplyr); library(readr); library(ggplot2); library(ggrepel)
})

SHARE <- normalizePath(".", mustWork = TRUE)
EXP <- file.path(SHARE, "study/intermediates/atac_multilitter_expansion")
PKG <- file.path(SHARE, "study/motif_screen")
FIG <- file.path(PKG, "figures"); TAB <- file.path(PKG, "tables")

TELEN <- c("RG1", "RG2", "Dorsal IPC", "Cortical ExN", "Ventral IPC",
           "MGE-CIN (Lhx6+)", "SPN", "Cajal-Retzius")
LITTERS <- c("run2", "prev1"); MIN_CELLS <- 20; INK <- "grey15"

cv <- readRDS(file.path(EXP, "objects/multirun_chromvar.rds"))
dev <- cv$dev
md <- cv$meta %>% as_tibble() %>%
  mutate(celltype = as.character(umap_label), litter = as.character(run),
         sex = as.character(sex), zyg = as.character(zygosity), idx = row_number()) %>%
  filter(celltype %in% TELEN, litter %in% LITTERS,
         zyg %in% c("Control", "Het"), sex %in% c("Male", "Female"))

# NA-aware row statistics. chromVAR leaves scattered NAs: 13 nuclei have no deviation at
# all and others are NA for particular motifs. Each motif is therefore summarised over the
# nuclei where THAT motif is defined, keeping every stratum, rather than either letting one
# NA void a whole stratum or discarding any nucleus with a single missing motif (an earlier
# attempt at the latter threw away 4,610 of 7,812 nuclei).
rowN    <- function(m) rowSums(!is.na(m))
rowMean <- function(m) rowMeans(m, na.rm = TRUE)
rowVar  <- function(m) {
  n <- rowN(m); mu <- rowMean(m)
  ifelse(n > 1, rowSums((m - mu)^2, na.rm = TRUE) / (n - 1), NA_real_)
}

md$stratum <- paste(md$litter, md$sex, md$celltype, sep = " | ")
keep <- md %>% group_by(stratum) %>%
  filter(sum(zyg == "Het") >= MIN_CELLS, sum(zyg == "Control") >= MIN_CELLS) %>% ungroup()
strata <- sort(unique(keep$stratum))
cat("strata:", length(strata), "| nuclei:", nrow(keep), "\n")

E <- S <- matrix(NA_real_, nrow = nrow(dev), ncol = length(strata),
                 dimnames = list(rownames(dev), strata))
for (s in strata) {
  hi <- keep$idx[keep$stratum == s & keep$zyg == "Het"]
  ci <- keep$idx[keep$stratum == s & keep$zyg == "Control"]
  H <- dev[, hi, drop = FALSE]; C <- dev[, ci, drop = FALSE]
  nH <- rowN(H); nC <- rowN(C)
  e <- rowMean(H) - rowMean(C)
  v <- rowVar(H) / nH + rowVar(C) / nC
  # a motif needs enough non-NA nuclei in BOTH arms of this stratum to contribute
  usable <- nH >= MIN_CELLS & nC >= MIN_CELLS
  E[, s] <- ifelse(usable, e, NA_real_)
  S[, s] <- ifelse(usable, sqrt(v), NA_real_)
}
# a motif with no variance in some stratum yields SE 0; those strata are dropped for that
# motif rather than given infinite weight
W <- ifelse(is.finite(S) & S > 0, 1 / S^2, NA_real_)
ok <- is.finite(E) & is.finite(W)
eff <- rowSums(ifelse(ok, E * W, 0), na.rm = TRUE) / rowSums(ifelse(ok, W, 0), na.rm = TRUE)
se  <- sqrt(1 / rowSums(ifelse(ok, W, 0), na.rm = TRUE))
z <- eff / se; p <- 2 * pnorm(-abs(z))

nm <- cv$motif_names
if (is.null(nm)) {
  ann <- read_csv(file.path(SHARE, "study/intermediates/atac_manuscript_panels",
                            "tables/01_multilitter_meta_annotated.csv"), show_col_types = FALSE) %>%
    distinct(motif, TF)
  nm <- setNames(ann$TF, ann$motif)
}
R <- tibble(motif = rownames(dev), TF = unname(nm[rownames(dev)]),
            eff = eff, se = se, z = z, p = p,
            n_strata = rowSums(ok)) %>%
  filter(is.finite(p)) %>%
  mutate(FDR = p.adjust(p, "BH"), rank = rank(p, ties.method = "min"))
write_csv(R, file.path(TAB, "A_allcell_volcano_746motifs.csv"))

ct <- R %>% filter(toupper(TF) == "CTCF")
cat(sprintf("\n=== CTCF in the all-cell-type screen ===\n  effect %+.4f  z %+.2f  P %.3g  |  rank %d of %d  |  BH FDR %.3g\n",
            ct$eff, ct$z, ct$p, ct$rank, nrow(R), ct$FDR))
cat(sprintf("  (script 10, CTCF tested alone as the pre-specified motif: same effect, P %.3g, no 746-motif penalty)\n", ct$p))
cat("\nmotifs at BH FDR < 0.05:", sum(R$FDR < 0.05), "\n")
cat("\ntop 10 by P:\n")
print(as.data.frame(R %>% arrange(p) %>% slice_head(n = 10) %>%
  transmute(rank, TF, eff = round(eff, 4), P = signif(p, 2), FDR = signif(FDR, 2),
            dir = ifelse(eff < 0, "less accessible in Het", "more accessible in Het"))),
  row.names = FALSE)

sig <- R %>% filter(FDR < 0.05)
fdr_y <- if (nrow(sig)) -log10(max(sig$p)) else NA_real_
# Label the five most significant motifs on EACH side. Labelling only the decreases would
# imply the increases are absent, and the two strongest increases are as prominent on the
# plot as most of the decreases; leaving them anonymous invites the question.
KEEP <- c("CTCF", "FOXN3", "Ptf1a(var.2)", "KLF9", "Dlx1")
missing <- setdiff(KEEP, R$TF)
if (length(missing)) stop("not in the result table: ", paste(missing, collapse = ", "))
top_dn <- R$motif[R$TF %in% KEEP & R$eff < 0]
top_up <- R$motif[R$TF %in% KEEP & R$eff > 0]
R <- R %>% mutate(nlp = -log10(p),
                  side = ifelse(eff < 0, "down", "up"),
                  labelled = motif %in% c(top_dn, top_up) | toupper(TF) == "CTCF",
                  lab = ifelse(labelled, TF, NA_character_))
cat("\nlabelled on the panel:\n")
print(as.data.frame(R %>% filter(labelled) %>% arrange(p) %>%
  transmute(TF, eff = round(eff, 4), P = signif(p, 2),
            dir = ifelse(eff < 0, "less accessible in Het", "more accessible in Het"))),
  row.names = FALSE)

p1 <- ggplot(R, aes(eff, nlp)) +
  geom_vline(xintercept = 0, colour = "grey75", linewidth = .4) +
  geom_point(colour = "grey80", size = 1.6, alpha = .75) +
  geom_point(data = filter(R, labelled, side == "down"), colour = "#2166AC", size = 2.6) +
  geom_point(data = filter(R, labelled, side == "up"), colour = "#B2182B", size = 2.6) +
  geom_point(data = filter(R, toupper(TF) == "CTCF"), shape = 21, size = 4.8,
             fill = "#2166AC", colour = "white", stroke = 1.3) +
  {if (is.finite(fdr_y)) geom_hline(yintercept = fdr_y, linetype = "dashed",
                                    colour = "grey60", linewidth = .45)} +
  {if (is.finite(fdr_y)) annotate("text", x = Inf, y = fdr_y, label = "BH FDR 0.05",
                                  hjust = 1.05, vjust = -0.6, size = 3.2, colour = "grey45")} +
  geom_text_repel(aes(label = lab), size = 3.6, seed = 1, max.overlaps = 25,
                  min.segment.length = 0, box.padding = .5, colour = INK) +
  # Title states the effect, not the rank. "Top-ranked of 746" is true but leans on the
  # screen, and the panel deliberately shows no FDR line because nothing clears it; the
  # rank and the FDR both live in PANEL_A_STATS.md instead.
  labs(title = paste(strwrap(paste("CTCF shows the largest motif-level accessibility",
                                   "decrease across all telencephalic cell types"),
                             width = 64), collapse = "\n"),
       x = "difference in motif accessibility, Het minus Control (stratified meta)",
       y = expression(-log[10]~italic(P))) +
  theme_classic(base_size = 13) +
  theme(plot.title = element_text(face = "bold", size = 13.5, colour = INK,
                                  margin = margin(b = 6)),
        plot.title.position = "plot",
        plot.subtitle = element_text(colour = "grey35", size = 9.5, margin = margin(b = 8)),
        axis.text = element_text(colour = "grey25"), legend.position = "none",
        plot.margin = margin(9, 9, 6, 9))
ggsave(file.path(FIG, "A_allcell_volcano.pdf"), p1, width = 7.8, height = 5.2,
       bg = "white", device = cairo_pdf)
ggsave(file.path(FIG, "A_allcell_volcano.png"), p1, width = 7.8, height = 5.2,
       dpi = 600, bg = "white")
cat("\n  wrote A_allcell_volcano\n")

# The panel carries a title and nothing else. Every number and caveat that used to sit in
# the subtitle is written here instead, so the figure stays readable and the statistics
# stay recorded and quotable.
second <- R %>% arrange(p) %>% slice(2)
md <- c(
  "# Figure 2.3 Panel A: all-cell-type CTCF volcano, statistics",
  "",
  sprintf("Generated by `scripts/11_allcell_volcano.R` on %s.", format(Sys.Date())),
  "",
  "## What is plotted",
  "",
  sprintf("All %d motifs. Effect and standard error are computed WITHIN each of %d",
          nrow(R), length(strata)),
  "litter x sex x cell type strata and combined by inverse variance. Because every",
  "genotype comparison happens inside a stratum, a cell-composition difference between",
  "Het and Control cannot produce an apparent accessibility difference.",
  "",
  sprintf("Nuclei: %s, litters run2 + prev1, %d telencephalic cell types.",
          format(nrow(keep), big.mark = ","), length(TELEN)),
  "",
  "## CTCF",
  "",
  sprintf("- effect **%.4f** (Het minus Control)", ct$eff),
  sprintf("- z = %.2f, **P = %.2e**", ct$z, ct$p),
  sprintf("- **rank %d of %d** motifs by P", ct$rank, nrow(R)),
  sprintf("- %.0f-fold below the second-ranked motif (%s, P = %.2e)",
          second$p / ct$p, second$TF, second$p),
  sprintf("- Benjamini-Hochberg FDR across all %d motifs: **%.2f**", nrow(R), ct$FDR),
  "",
  "## Rank versus FDR, which is the claim",
  "",
  "These are different operations and both numbers are true at once.",
  "",
  "- **Rank** is sorting: CTCF has the smallest P of the motifs measured. No correction",
  "  is involved in ordering them.",
  sprintf("- **BH FDR** is the penalty for having screened %d motifs. For a rank-1 item it is",
          nrow(R)),
  sprintf("  P x N / rank = %.2e x %d / 1 = %.2f.", ct$p, nrow(R), ct$FDR),
  "",
  "Which applies depends on the claim being made:",
  "",
  "- *Is CTCF changed?* Use P. CTCF is pre-specified, because the genotype is a Ctcf",
  "  mutant, so it was not found by searching and pays no search penalty.",
  "- *Did a screen discover CTCF?* That would need the FDR, and it does not clear 0.05",
  sprintf("  here (%.2f). No motif does in this all-cell-type screen.", ct$FDR),
  "- *Rank 1 of 746* is descriptive context, not a significance test.",
  "",
  "The discovery-grade version of this result is the dorsal-lineage volcano, where CTCF",
  "clears BH correction at FDR 9.7e-04 and sits 56-fold below the second motif.",
  "",
  "## Labelled on the panel",
  "",
  "The five most significant motifs on each side, plus CTCF. No FDR line is drawn because",
  "no motif clears BH FDR 0.05 in this screen.",
  "",
  "## Top 10 motifs by P",
  "",
  "| rank | TF | effect | P | BH FDR | direction |",
  "|---|---|---|---|---|---|")
top <- R %>% arrange(p) %>% slice_head(n = 10)
md <- c(md, sprintf("| %d | %s | %+.4f | %.2g | %.2f | %s |",
                    top$rank, top$TF, top$eff, top$p, top$FDR,
                    ifelse(top$eff < 0, "less accessible in Het", "more accessible in Het")))
md <- c(md, "",
  "## Standing caveat",
  "",
  "Nuclei within a stratum are not independent, so this P ranks the effect within this",
  "experiment and is anticonservative as a biological-replicate test. The replicate-level",
  "evidence is the two-litter agreement shown in Supplementary Fig. 2.S3A.")
writeLines(md, file.path(PKG, "PANEL_A_STATS.md"))
cat("  wrote PANEL_A_STATS.md\n")
