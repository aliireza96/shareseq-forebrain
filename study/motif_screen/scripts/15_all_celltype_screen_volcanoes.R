#!/usr/bin/env Rscript
# Volcanoes on the screen statistic for ALL SEVEN cell types that contributed to the 99
# candidates, with every candidate labelled.
#
# WHY EVERY CANDIDATE, AND NOT "FDR < 0.01"
#   A stricter FDR cut was requested. It cannot be applied, for a reason that is arithmetic
#   rather than biological.
#
#   The screen's p is empirical over 200 resamples and floored at 1/200 = 0.005. Within a
#   cell type, BH then gives the tied-at-floor motifs FDR = 0.005 x n_gated / n_tied. So the
#   smallest FDR any cell type can reach is fixed by how many of its motifs tie at the
#   floor:
#     MGE-CIN     0.005 x 121 / 13 = 0.0465     Cortical ExN  0.005 x 120 / 12 = 0.0500
#     Ventral IPC 0.005 x 125 / 11 = 0.0568     Dorsal IPC    0.005 x 131 / 11 = 0.0595
#     RG1         0.005 x 135 / 10 = 0.0675     RG2           0.005 x 127 /  8 = 0.0794
#     MGE-pallidal 0.005 x 136 /  7 = 0.0971
#
#   Consequences:
#     - FDR < 0.01 selects 0 of 99. Reaching it would need ~67 motifs tied at the floor in
#       one cell type, or many more resampling iterations.
#     - FDR < 0.05 selects 13 of 99 and ALL 13 are MGE-CIN, purely because MGE-CIN happens
#       to have the most tied motifs. Six of the seven panels would carry no labels.
#     - FDR is therefore not comparable ACROSS cell types on this screen, and thresholding
#       on it would make MGE-CIN look uniquely strong for an arithmetic reason.
#
#   The defensible label set is the screen's own selection: every candidate, that is
#   FDR < 0.10 within its own cell type. That is 7 to 19 motifs per panel.
#
# Y AXIS: -log10 of the screen's BH FDR, computed within cell type
#   Two earlier versions were wrong for the same reason, that the axis did not carry the
#   quantity candidacy is defined on:
#     - raw sign consistency: linear in a saturating quantity. Candidates occupy 0.995 to
#       1.000, the top 1.0% of a 0.5-to-1.0 axis, while 60% of motifs sit below 0.90. Every
#       label was crushed into a 1%-tall band above an empty funnel.
#     - -log10 p_emp: 13x more room, but no threshold line is possible, because BH runs
#       WITHIN cell type. RG2 and MGE-pallidal both contain motifs at p_emp 0.01 that are
#       not candidates, so any horizontal line would have mislabelled them.
#
#   FDR fixes both. Candidacy is defined as FDR < 0.10, so a single line at -log10(0.10) = 1
#   separates candidates from the rest in EVERY panel, exactly, by definition. Candidates
#   then span 1.00 to 1.33 of a 0-to-1.33 axis, the top quarter.
#
#   Reproducing the screen's FDR: p_emp = max(2 x (1 - sign_consistency), 1/200), then BH
#   within cell type over the gated motifs that have resampling statistics. Verified against
#   the published 99 to 6e-17. Including the 104 gated rows that lack statistics as p = 1
#   does NOT reproduce it, so they are excluded from the BH basis, as the screen did.
#
#   The p floor at 1/200 caps the achievable FDR per cell type at 0.005 x n_gated / n_tied,
#   which is why the top of each panel is a flat row and why the cap differs between
#   panels (0.0465 in MGE-CIN to 0.0971 in MGE-pallidal). That limit is shown, not hidden.
#
#   Candidates sit high BY CONSTRUCTION: this axis is the criterion they were selected on.
#   The panel shows WHY a motif was selected. It is not independent confirmation. The direct
#   Mann-Whitney P is carried in the source table for every candidate so the two can be
#   compared.
#
# Date: 2026-08-20

suppressPackageStartupMessages({
  library(dplyr); library(readr); library(ggplot2); library(ggrepel); library(patchwork)
})

SHARE <- normalizePath(".", mustWork = TRUE)
SCRN  <- file.path(SHARE, "study/intermediates/chromvar_99hit_mechanistic_synthesis/tables")
EFF   <- file.path(SHARE, "study/downstream",
                   "telencephalon_ATAC_analysis/motifs/depth_matched_chromVAR_effects.tsv.gz")
PKG   <- file.path(SHARE, "study/motif_screen")
FIG   <- file.path(PKG, "figures"); TAB <- file.path(PKG, "tables")
DOWN <- "#2166AC"; UP <- "#B2182B"; INK <- "grey15"

CT_ORDER <- c("RG1", "RG2", "Dorsal IPC", "Cortical ExN",
              "Ventral IPC", "MGE-CIN (Lhx6+)", "MGE-pallidal (Lhx8+)")

GATE <- read_tsv(file.path(SCRN, "11_direct_fdr_no_resampling.tsv"), show_col_types = FALSE) %>%
  select(cell_type, motif, gene, p_direct = p_raw, effect_direct = effect_median_diff)
HITS <- read_tsv(file.path(SCRN, "05_annotated_99_hits.tsv"), show_col_types = FALSE) %>%
  select(cell_type, motif, FDR_screen = FDR, zero_width_ci) %>% mutate(candidate = TRUE)
stopifnot(nrow(GATE) == 999, nrow(HITS) == 99)

E <- read_tsv(EFF, show_col_types = FALSE) %>%
  filter(tier == "primary", contrast == "Female_Het_vs_Control",
         feature_type == "chromVAR_deviation") %>%
  select(cell_type = scope, motif = feature, effect = effect_median,
         ci_low, ci_high, sc = sign_consistency)
stopifnot(!any(duplicated(paste(E$cell_type, E$motif))))

D <- GATE %>% left_join(E, by = c("cell_type", "motif")) %>%
  left_join(HITS, by = c("cell_type", "motif")) %>%
  mutate(candidate = !is.na(candidate)) %>%
  filter(cell_type %in% CT_ORDER) %>%
  # the screen's BH basis is the gated motifs WITH resampling statistics, within cell type
  filter(!is.na(sc)) %>%
  mutate(p_emp = pmax(2 * (1 - sc), 1/200)) %>%
  group_by(cell_type) %>% mutate(FDR = p.adjust(p_emp, method = "BH")) %>% ungroup()
stopifnot(sum(D$candidate) == 99)
# the recomputed FDR must equal the published one for all 99, or the axis is not the screen's
chk <- D %>% filter(candidate) %>% mutate(d = abs(FDR - FDR_screen))
stopifnot(max(chk$d) < 1e-9)
cat("recomputed FDR matches the published 99 to", signif(max(chk$d), 3), "\n")
# and it must reproduce candidacy exactly, which is what lets a threshold line be drawn
stopifnot(all((D$FDR < 0.10) == D$candidate))
cat("FDR < 0.10 reproduces candidate status for all", nrow(D), "plotted motifs\n")

# report the achievable FDR floor per cell type, so the note above stays verifiable
FLOOR <- D %>% group_by(cell_type) %>%
  summarise(gated = n(), plotted = sum(!is.na(sc)), candidates = sum(candidate),
            tied_at_p_floor = sum(candidate & abs(FDR_screen - min(FDR_screen, na.rm = TRUE)) < 1e-9,
                                  na.rm = TRUE),
            min_FDR = min(FDR_screen[candidate]), .groups = "drop") %>%
  arrange(match(cell_type, CT_ORDER))
cat("=== per cell type ===\n"); print(as.data.frame(FLOOR %>%
  mutate(min_FDR = round(min_FDR, 4))), row.names = FALSE)
cat("\nFDR < 0.01 selects", sum(D$candidate & D$FDR_screen < 0.01), "of 99\n")
cat("FDR < 0.05 selects", sum(D$candidate & D$FDR_screen < 0.05), "of 99, in",
    n_distinct(D$cell_type[D$candidate & D$FDR_screen < 0.05]), "cell type\n\n")

theme_v <- function(b = 11) theme_classic(base_size = b) +
  theme(plot.title = element_text(face = "bold", size = b + .5, colour = INK,
                                  margin = margin(b = 2)),
        plot.title.position = "plot",
        plot.subtitle = element_text(colour = "grey40", size = b - 3, margin = margin(b = 5)),
        axis.text = element_text(colour = "grey25", size = b - 2),
        axis.title = element_text(colour = "grey10", size = b - 2),
        legend.position = "none", plot.margin = margin(7, 7, 5, 7))

make_volcano <- function(ct, lab_size = 2.6) {
  x <- D %>% filter(cell_type == ct) %>%
    mutate(nlq = -log10(FDR),
           lab = ifelse(candidate, motif, NA_character_),
           side = ifelse(effect < 0, "down", "up"))
  cat(sprintf("  %-22s plotted %3d | candidates %2d (%2d down, %2d up)\n", ct, nrow(x),
              sum(x$candidate), sum(x$candidate & x$side == "down"),
              sum(x$candidate & x$side == "up")))
  # widen x so repel has margin to place labels sideways instead of stacking them
  lim <- max(abs(x$effect)) * 1.30
  ggplot(x, aes(effect, nlq)) +
    geom_vline(xintercept = 0, colour = "grey78", linewidth = .35) +
    # on an FDR axis the selection threshold IS a line, and it is exact in every panel
    geom_hline(yintercept = -log10(0.10), linetype = "22", colour = "grey55",
               linewidth = .4) +
    geom_point(colour = "grey85", size = 1.15, alpha = .75) +
    geom_point(data = filter(x, candidate, side == "down"), colour = DOWN, size = 2.2) +
    geom_point(data = filter(x, candidate, side == "up"), colour = UP, size = 2.2) +
    geom_text_repel(aes(label = lab), size = lab_size, seed = 1, max.overlaps = Inf,
                    min.segment.length = 0, box.padding = .30, point.padding = .12,
                    colour = INK, segment.colour = "grey65", segment.size = .28,
                    force = 1.6, max.time = 1.5) +
    scale_x_continuous(limits = c(-lim, lim)) +
    scale_y_continuous(limits = c(0, 1.55), breaks = seq(0, 1.5, 0.5),
                       labels = sprintf("%.1f", seq(0, 1.5, 0.5))) +
    labs(title = ct,
         subtitle = sprintf("%d candidates of %d motifs tested; dashed line = FDR 0.10",
                        sum(x$candidate), nrow(x)),
         x = "lower in Het  <--  0  -->  higher in Het",
         y = expression(-log[10]~"FDR (BH, within cell type)")) +
    theme_v()
}

cat("building volcanoes for all seven cell types:\n")
PL <- lapply(CT_ORDER, make_volcano)
names(PL) <- CT_ORDER

save_p <- function(p, id, w, h) {
  ggsave(file.path(FIG, paste0(id, ".pdf")), p, width = w, height = h, bg = "white",
         device = cairo_pdf, limitsize = FALSE)
  ggsave(file.path(FIG, paste0(id, ".png")), p, width = w, height = h, dpi = 600, bg = "white")
  message("  wrote ", id)
}
SLUG <- c("RG1" = "RG1", "RG2" = "RG2", "Dorsal IPC" = "DorsalIPC",
          "Cortical ExN" = "CorticalExN", "Ventral IPC" = "VentralIPC",
          "MGE-CIN (Lhx6+)" = "MGECIN", "MGE-pallidal (Lhx8+)" = "MGEpallidal")
for (ct in CT_ORDER) save_p(PL[[ct]], paste0("V_", SLUG[[ct]]), w = 6.4, h = 4.1)

# composite: 4 across x 2 down, the eighth cell empty
grid <- (PL[[1]] | PL[[2]] | PL[[3]] | PL[[4]]) /
        (PL[[5]] | PL[[6]] | PL[[7]] | plot_spacer())
save_p(grid, "V_all_celltypes_grid", w = 22.0, h = 8.6)

src <- D %>% filter(candidate) %>%
  transmute(cell_type = factor(cell_type, levels = CT_ORDER), motif, gene,
            effect_screen = effect, ci_low, ci_high, sign_consistency = sc,
            p_emp, FDR, FDR_screen, zero_width_ci,
            effect_direct, p_direct,
            direct_p_below_0.05 = p_direct < 0.05) %>%
  arrange(cell_type, desc(abs(effect_screen)))
write_tsv(src, file.path(TAB, "V_all_celltype_candidates.tsv"))
write_tsv(FLOOR, file.path(TAB, "V_fdr_floor_by_celltype.tsv"))
cat(sprintf("\nsource table: %d candidates; %d of them also reach direct P < 0.05\n",
            nrow(src), sum(src$direct_p_below_0.05)))
cat("\nDONE\n")
