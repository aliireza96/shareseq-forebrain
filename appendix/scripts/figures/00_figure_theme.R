# Shared figure theme for thesis Appendix A (manuscript/LAYOUT_STANDARD.md and
#   183 mm page width, Arial, 6 to 7 pt text (5 pt minimum), bold 9 pt upper-case panel letters,
#   no panel titles, black/grey for data, blue and pink for sex only.
# Source this file from a figure script; save with save_appendix_fig().

suppressPackageStartupMessages({ library(ggplot2); library(patchwork) })

PKG <- "appendix"   # package root, relative to the project root
FIG_DIR <- file.path(PKG, "figures"); PANEL_DIR <- file.path(PKG, "panels"); TAB_DIR <- file.path(PKG, "tables")
PAGE_W_MM <- 183
PT <- ggplot2::.pt                         # converts pt to ggplot text size (mm)
TXT <- 6 / PT                              # 6 pt in-plot labels
TXT_SMALL <- 5.5 / PT
# ggplot linewidth L draws L * 2.845 lwd units of 0.75 pt, so 0.25 is about 0.53 pt and 0.45 about 1 pt
LW_AXIS <- 0.25
LW_DATA <- 0.45

# Colours. Sex: blue male, pink female. Genotype: lighter tint for control, full colour for het.
COL_SEX <- c(male = "#278ab6", female = "#d72c78")
COL_SAMPLE <- c(Male_Control = "#9dc8dc", Male_Het = "#278ab6",
                Female_Control = "#eda1c3", Female_Het = "#d72c78")
SAMPLE_LAB <- c(Male_Control = "Male control", Male_Het = "Male Ctcf het",
                Female_Control = "Female control", Female_Het = "Female Ctcf het")
COL_DATA <- "grey15"                       # data lines and highlighted points
COL_BG <- "grey78"                         # background points
COL_ACCENT <- "#E69F00"                    # single accent (not used for sex or genotype)

theme_appendix <- function() {
  theme_classic(base_size = 7, base_family = "Arial") +
    theme(
      text = element_text(colour = "black"),
      axis.text = element_text(size = 6, colour = "black"),
      axis.title = element_text(size = 7),
      axis.line = element_line(linewidth = LW_AXIS, colour = "black"),
      axis.ticks = element_line(linewidth = LW_AXIS, colour = "black"),
      strip.background = element_blank(),
      strip.text = element_text(size = 7, face = "plain"),
      legend.text = element_text(size = 6),
      legend.title = element_text(size = 6),
      legend.key.size = unit(2.6, "mm"),
      legend.background = element_blank(),
      plot.title = element_blank(), plot.subtitle = element_blank(),
      plot.tag = element_text(size = 9, face = "bold", family = "Arial"),
      plot.tag.position = "topleft",
      plot.margin = margin(4, 4, 2, 4, "mm"))
}
theme_set(theme_appendix())
update_geom_defaults("text", list(family = "Arial", size = TXT))

# Panel letters A, B, C ... in the thesis style
tags_upper <- function() plot_annotation(tag_levels = "A")

# Save at final size: width in mm (default full page), PNG at 600 dpi via ragg, PDF via cairo
save_appendix_fig <- function(p, path_noext, height_mm, width_mm = PAGE_W_MM) {
  ggsave(paste0(path_noext, ".png"), p, width = width_mm, height = height_mm, units = "mm",
         dpi = 600, device = ragg::agg_png, bg = "white")
  ggsave(paste0(path_noext, ".pdf"), p, width = width_mm, height = height_mm, units = "mm",
         device = cairo_pdf, bg = "white")
}

# Single panel for re-assembly (editable vector PDF plus PNG preview), without its panel letter
save_panel <- function(p, id, w_mm, h_mm) {
  p <- p + theme(plot.tag = element_blank())
  ggsave(file.path(PANEL_DIR, paste0(id, ".pdf")), p, width = w_mm, height = h_mm, units = "mm", device = cairo_pdf, bg = "white")
  ggsave(file.path(PANEL_DIR, paste0(id, ".png")), p, width = w_mm, height = h_mm, units = "mm", dpi = 600,
         device = ragg::agg_png, bg = "white")
}
