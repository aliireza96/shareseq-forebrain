# Figure A1: SHARE-seq workflow (A) and library molecule structure (B), thesis Appendix A.
# Workflow steps follow sections A.3.2 to A.3.4. Molecule structure follows the oligonucleotide sheet
# (protocol_run/SHARE-seq_oligo_sequences_all.xlsx) and the verified Run 2 read structure
# (share_seq_run2_pipeline/01_preprocessing_pipeline/DELIVERY_INVESTIGATION.md, section 3):
#   Read 1 51 cycles (insert), Index 1 99 cycles (15 nt fixed + BC1 + 30 nt linker + BC2 + 30 nt linker + BC3),
#   Index 2 8 cycles (i5 library index on the Ad1 primer), Read 2 31 cycles (ATAC insert; RNA UMI in the first 10).
# Run from the project root:
#   Rscript appendix/scripts/figures/01_figure_A1_schematic.R

source("appendix/scripts/figures/00_figure_theme.R")
OUT <- "appendix/figures"
arr <- arrow(length = unit(1.2, "mm"), type = "closed")
canvas <- function(w, h) list(coord_fixed(xlim = c(0, w), ylim = c(0, h), expand = FALSE, clip = "off"), theme_void(),
                              theme(plot.tag = element_text(size = 9, face = "bold", family = "Arial"),
                                    plot.tag.position = "topleft", plot.margin = margin(4, 2, 2, 2, "mm")))
box <- function(x, y, w, h, label, fill = "grey92")
  list(annotate("rect", xmin = x, xmax = x + w, ymin = y, ymax = y + h, fill = fill, colour = "grey30", linewidth = LW_AXIS),
       annotate("text", x = x + w / 2, y = y + h / 2, label = label, lineheight = 0.9))
day <- function(x1, x2, y, label)
  list(annotate("segment", x = x1, xend = x2, y = y, yend = y, linewidth = LW_AXIS),
       annotate("segment", x = c(x1, x2), xend = c(x1, x2), y = y, yend = y + 1, linewidth = LW_AXIS),
       annotate("text", x = (x1 + x2) / 2, y = y - 2, label = label, fontface = "bold"))

# ---- A. workflow ----
W <- 175; bw <- 25.5; gap <- 4; bh <- 9; y1 <- 34
d1 <- c("Nuclei isolation", "Fixation and\npermeabilization", "Tn5 transposition", "In situ reverse\ntranscription",
        "Three rounds of\nbarcode ligation", "Count, sub-pools\nand lysis")
x1 <- 1 + (seq_along(d1) - 1) * (bw + gap)
pA <- ggplot() + canvas(W, 48)
for (i in seq_along(d1)) pA <- pA + box(x1[i], y1, bw, bh, d1[i])
pA <- pA + annotate("segment", x = x1[-6] + bw, xend = x1[-1], y = y1 + bh / 2, yend = y1 + bh / 2, arrow = arr, linewidth = LW_AXIS) +
  annotate("text", x = x1[5] + bw / 2, y = y1 + bh + 2, label = "96 × 96 × 96 barcode combinations") +
  day(x1[1], x1[6] + bw, y1 - 3, "Day 1")
# row 2: pull-down splits chromatin (supernatant) from cDNA (beads)
y_up <- 16; y_lo <- 5; xp <- 1; xs <- 40; xr <- 80
pA <- pA + annotate("path", x = c(x1[6] + bw / 2, x1[6] + bw / 2, xp + bw / 2, xp + bw / 2),
                    y = c(y1 - 7, y1 - 7.5, y1 - 7.5, y_up + bh / 2 + 0.6), linewidth = LW_AXIS, linetype = 2, colour = "grey45", arrow = arr) +
  box(xp, (y_up + y_lo) / 2, bw, bh, "Streptavidin\npull-down") +
  box(xs, y_up, 30, bh, "Supernatant:\nATAC library PCR") +
  box(xs, y_lo - 3, 30, bh, "Beads: template\nswitching, cDNA PCR") +
  box(xr, y_lo - 3, 30, bh, "cDNA tagmentation,\nRNA library PCR") +
  annotate("segment", x = xp + bw, xend = xs, y = (y_up + y_lo) / 2 + bh / 2, yend = c(y_up + bh / 2, y_lo - 3 + bh / 2),
           arrow = arr, linewidth = LW_AXIS) +
  annotate("segment", x = xs + 30, xend = xr, y = y_lo - 3 + bh / 2, yend = y_lo - 3 + bh / 2, arrow = arr, linewidth = LW_AXIS) +
  annotate("segment", x = xs + 30, xend = xs + 36, y = y_up + bh / 2, yend = y_up + bh / 2, arrow = arr, linewidth = LW_AXIS) +
  annotate("text", x = xs + 37, y = y_up + bh / 2, label = "ATAC library", hjust = 0, fontface = "bold") +
  annotate("segment", x = xr + 30, xend = xr + 36, y = y_lo - 3 + bh / 2, yend = y_lo - 3 + bh / 2, arrow = arr, linewidth = LW_AXIS) +
  annotate("text", x = xr + 37, y = y_lo - 3 + bh / 2, label = "RNA library", hjust = 0, fontface = "bold") +
  day(xp, xs + 30, -0.5, "Day 2") + day(xr, xr + 30, -0.5, "Day 3")
pA <- pA + coord_fixed(xlim = c(0, W), ylim = c(-4, 48), expand = FALSE, clip = "off")

# ---- B. library molecules ----
SEG <- function(insert) {
  s <- rbind(
    data.frame(lab = "P5", w = 7, fill = "grey60"),
    data.frame(lab = "i5", w = 6, fill = "grey35"),
    data.frame(lab = "Read 1\nadapter", w = 13, fill = "grey85"),
    insert,
    data.frame(lab = "Read 2\nadapter", w = 13, fill = "grey85"),
    data.frame(lab = "", w = 3, fill = "grey85"),
    data.frame(lab = "BC1", w = 7, fill = "grey15"),
    data.frame(lab = "Linker", w = 11, fill = "grey85"),
    data.frame(lab = "BC2", w = 7, fill = "grey15"),
    data.frame(lab = "Linker", w = 11, fill = "grey85"),
    data.frame(lab = "BC3", w = 7, fill = "grey15"),
    data.frame(lab = "P7", w = 7, fill = "grey60"))
  s$x0 <- 18 + c(0, cumsum(s$w)[-nrow(s)]); s$x1 <- s$x0 + s$w; s
}
atac <- SEG(data.frame(lab = "Genomic DNA", w = 44, fill = "white"))
rna  <- SEG(data.frame(lab = c("cDNA", "Poly(A)", "UMI"), w = c(28, 9, 7), fill = c("white", "grey92", "grey50")))
mol <- function(p, s, y, name) {
  txtcol <- ifelse(s$fill %in% c("grey15", "grey35", "grey50"), "white", "black")
  p + annotate("rect", xmin = s$x0, xmax = s$x1, ymin = y, ymax = y + 5, fill = s$fill, colour = "grey30", linewidth = LW_AXIS) +
    annotate("text", x = (s$x0 + s$x1) / 2, y = y + 2.5, label = s$lab, colour = txtcol, lineheight = 0.85, size = TXT_SMALL) +
    annotate("text", x = 0, y = y + 2.5, label = name, hjust = 0, fontface = "bold")
}
read <- function(p, x, xend, y, label)
  p + annotate("segment", x = x, xend = xend, y = y, yend = y, linewidth = 0.35, arrow = arr) +
    annotate("text", x = x, y = y + 1.7, label = label, hjust = if (xend > x) 0 else 1)
seg <- function(s, lab) s[s$lab == lab, ][1, ]
pB <- ggplot() + canvas(W, 58)
yA <- 27; yR <- 4
for (spec in list(list(s = atac, y = yA, name = "ATAC", r1 = "Read 1 (51 nt): genomic DNA", r2 = "Read 2 (31 nt): genomic DNA"),
                  list(s = rna, y = yR, name = "RNA", r1 = "Read 1 (51 nt): cDNA", r2 = "Read 2 (31 nt): UMI, then poly(T)"))) {
  s <- spec$s; y <- spec$y
  pB <- mol(pB, s, y, spec$name)
  r1a <- seg(s, "Read 1\nadapter"); r2a <- seg(s, "Read 2\nadapter"); i5 <- seg(s, "i5")
  bc1 <- seg(s, "BC1"); bc3 <- seg(s, "BC3")
  pB <- read(pB, r1a$x1 - 2, r1a$x1 + 26, y + 7, spec$r1)
  pB <- read(pB, r2a$x0 + 2, r2a$x0 - 16, y + 11.5, spec$r2)
  pB <- read(pB, r2a$x1 - 2, bc3$x1, y + 7, "Index 1 (99 nt): BC1, BC2 and BC3 with linkers (cell barcode)")
  pB <- pB + annotate("segment", x = i5$x0, xend = i5$x1, y = y - 1.2, yend = y - 1.2, linewidth = 0.35) +
    annotate("segment", x = c(i5$x0, i5$x1), xend = c(i5$x0, i5$x1), y = y - 1.2, yend = y - 0.4, linewidth = 0.35) +
    annotate("text", x = i5$x0, y = y - 3, label = "Index 2 (8 nt): library index", hjust = 0)
}
pB <- pB + coord_fixed(xlim = c(0, W), ylim = c(-4, 46), expand = FALSE, clip = "off")

save_appendix_fig(pA / pB + plot_layout(heights = c(52, 50)) + tags_upper(), file.path(OUT, "Figure_A1"), 118)
save_panel(pA, "A1A", 183, 62); save_panel(pB, "A1B", 183, 60)
