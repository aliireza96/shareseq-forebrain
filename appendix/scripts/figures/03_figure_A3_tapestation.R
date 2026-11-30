# Figure A3: Run 2 library TapeStation (facility D1000 report, 4 May 2026; thesis Appendix A).
# Panels are crops of the instrument report, not redrawn traces. Crops were made with pdftoppm from
# data/tapestation_run2/2026-05-04_D1000_Run2.pdf:
#   pdftoppm -r 200 -f 1 -l 1 -x 100 -y 260 -W 460 -H 700 -png <report> gel
#   pdftoppm -r 200 -f <3|4|5> -l <3|4|5> -x 60 -y 250 -W 1540 -H 640 -png <report> trace_p<n>
# Run from the project root:
#   Rscript appendix/scripts/figures/03_figure_A3_tapestation.R

source("appendix/scripts/figures/00_figure_theme.R")
suppressPackageStartupMessages({ library(cowplot); library(png); library(grid) })
D <- file.path(PKG, "data/tapestation_run2")
img <- function(f, label = NULL) {
  g <- ggdraw() + draw_grob(rasterGrob(readPNG(file.path(D, f)), interpolate = TRUE), y = if (is.null(label)) 0 else -0.04)
  if (!is.null(label)) g <- g + draw_label(label, x = 0.045, y = 0.97, hjust = 0, vjust = 1, size = 7, fontfamily = "Arial")
  g
}
tr <- list(img("trace_p3-3.png", "RNA library, 3 min tagmentation"),
           img("trace_p4-4.png", "RNA library, 5 min tagmentation (sequenced)"),
           img("trace_p5-5.png", "ATAC library"))
lab <- function(p, l) p + draw_label(l, x = 0, y = 1, hjust = 0, vjust = 1, size = 9, fontface = "bold", fontfamily = "Arial")
traces <- plot_grid(lab(tr[[1]], "B"), lab(tr[[2]], "C"), lab(tr[[3]], "D"), ncol = 1)
gel <- lab(img("gel-1.png"), "A")
fig <- plot_grid(gel, traces, ncol = 2, rel_widths = c(0.42, 1))
save_appendix_fig(fig, file.path(FIG_DIR, "Figure_A3"), 126)
ggsave(file.path(PANEL_DIR, "A3A.png"), img("gel-1.png"), width = 54, height = 82, units = "mm", dpi = 600, bg = "white")
for (i in 1:3) ggsave(file.path(PANEL_DIR, paste0("A3", LETTERS[i + 1], ".png")), tr[[i]], width = 129, height = 42,
                      units = "mm", dpi = 600, bg = "white")
