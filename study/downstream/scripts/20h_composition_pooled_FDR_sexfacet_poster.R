#!/usr/bin/env Rscript

# Poster-scale rendering of composition_pooled_FDR_sexfacet.pdf.
# This script reads the finalized statistics table and changes typography/layout only.

suppressPackageStartupMessages({
  library(dplyr)
  library(ggplot2)
  library(readr)
})

ROOT <- "study/downstream"
INPUT <- file.path(ROOT, "results", "telencephalic_only", "tables",
                   "composition_pooled_FDR.tsv")
OUTPUT <- file.path(ROOT, "results", "telencephalic_only", "figures", "composition",
                    "composition_pooled_FDR_sexfacet_poster.pdf")

SECTION <- c(
  "RG1" = "Dorsal", "Dorsal IPC" = "Dorsal", "Cortical ExN" = "Dorsal",
  "Cajal-Retzius" = "Dorsal", "RG2" = "Ventral", "Ventral IPC" = "Ventral",
  "SPN" = "Ventral", "MGE-CIN (Lhx6+)" = "Ventral",
  "MGE-pallidal (Lhx8+)" = "Ventral"
)
CT_TOP <- c(
  "RG1", "Dorsal IPC", "Cortical ExN", "Cajal-Retzius", "RG2",
  "Ventral IPC", "SPN", "MGE-CIN (Lhx6+)", "MGE-pallidal (Lhx8+)"
)
SEXPAL <- c(Female = "#de2d7f", Male = "#2b8cbe")

P <- read_tsv(INPUT, show_col_types = FALSE) %>%
  mutate(
    sex = factor(sex, levels = c("Female", "Male")),
    section = factor(unname(SECTION[label]), levels = c("Dorsal", "Ventral")),
    label = factor(label, levels = rev(CT_TOP)),
    lab = coalesce(lab, "")
  )

stopifnot(nrow(P) == 18L, !anyNA(P$section), !anyNA(P$label))

p <- ggplot(P, aes(delta_pp, label)) +
  geom_vline(xintercept = 0, colour = "grey45", linewidth = 0.55) +
  geom_col(aes(fill = sex), width = 0.68, colour = NA) +
  geom_text(
    aes(
      x = delta_pp + ifelse(delta_pp >= 0, 0.18, -0.18),
      label = lab, colour = sex,
      hjust = ifelse(delta_pp >= 0, 0, 1)
    ),
    size = 7.2, fontface = "bold", vjust = 0.76, show.legend = FALSE
  ) +
  scale_fill_manual(values = SEXPAL, name = NULL) +
  scale_colour_manual(values = SEXPAL, name = NULL) +
  scale_x_continuous(
    limits = c(-6.8, 6.8), breaks = seq(-6, 6, 3), expand = c(0, 0)
  ) +
  facet_grid(section ~ sex, scales = "free_y", space = "free_y", switch = "y") +
  guides(fill = "none", colour = "none") +
  labs(
    title = paste(
      "Cortical excitatory neurons are reduced,",
      "while progenitor populations shift",
      sep = "\n"
    ),
    subtitle = paste(
      "Pooled across litters A_Run2 and B_prevRep1.",
      "Right column: BH-corrected FDR (* FDR < 0.05)."
    ),
    x = "difference in fraction (percentage points, Het minus Control)",
    y = NULL
  ) +
  theme_classic(base_size = 18) +
  theme(
    plot.title = element_text(face = "bold", size = 23, hjust = 0, lineheight = 0.98),
    plot.subtitle = element_text(colour = "grey30", size = 16.5, margin = margin(t = 8, b = 8)),
    axis.text = element_text(colour = "grey20", size = 16.5),
    axis.title.x = element_text(colour = "grey10", size = 18.5, margin = margin(t = 10)),
    axis.ticks = element_line(linewidth = 0.55),
    axis.ticks.length = unit(5, "pt"),
    axis.line = element_line(linewidth = 0.65),
    strip.background = element_blank(),
    strip.placement = "outside",
    strip.text.x = element_text(face = "bold", colour = "grey15", size = 19,
                                margin = margin(b = 7)),
    strip.text.y.left = element_text(face = "bold", colour = "grey15", size = 18,
                                     angle = 90, margin = margin(r = 8)),
    panel.spacing.y = unit(0.9, "lines"),
    panel.spacing.x = unit(1.25, "lines"),
    plot.title.position = "plot",
    plot.margin = margin(14, 18, 12, 14)
  )

ggsave(
  OUTPUT, p, width = 12, height = 7.6, units = "in",
  bg = "white", device = cairo_pdf, limitsize = FALSE
)

message("wrote ", OUTPUT)
