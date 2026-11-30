# Figure A2: timeline of SHARE-seq development (thesis Appendix A).
# Dates and changes from SHARESEQ_WETLAB_RECORD_AND_V3_AUDIT_2026-10-21.md (sections 1, 3 to 7).
# Run from the project root:
#   Rscript appendix/scripts/figures/02_figure_A2_timeline.R

suppressPackageStartupMessages({ library(ggplot2) })
source("appendix/scripts/figures/00_figure_theme.R")
OUT <- "appendix/figures"
dir.create(OUT, FALSE, TRUE)

stages <- data.frame(
  stage = c("Optimization experiments 1 to 10", "Two full-scale runs", "Local v2 run", "Run 2"),
  protocol = c("Ma et al. protocol, local modifications", "local v1", "Hall et al. v2.2 elements", "v3"),
  start = as.Date(c("2022-06-09", "2024-02-20", "2026-03-30", "2026-04-27")),
  end   = as.Date(c("2023-09-28", "2024-09-30", "2026-04-21", "2026-06-17")),
  change = c("0.1% fixation; NEBNext Ultra II Q5 polymerase; trypan blue counts",
             "double 0.7x RNA cleanup; larger sub-libraries; fewer ATAC cycles",
             "post-RT recovery redesigned (BSA-coated LoBind tubes, larger volume, 1,500 RCF)",
             "libraries sequenced June 2026; v3.1 written from its lessons"),
  y = 4:1)
# Late, short stages are labelled leftward from their end so the text stays on the page
stages$lab_x <- ifelse(stages$start > as.Date("2025-01-01"), stages$end, stages$start)
stages$hj <- ifelse(stages$start > as.Date("2025-01-01"), 1, 0)
stages$stage <- factor(stages$stage, rev(stages$stage))

p <- ggplot(stages) +
  geom_segment(aes(x = start, xend = end, y = y, yend = y), linewidth = 2.2, colour = "grey30", lineend = "butt") +
  geom_text(aes(x = lab_x, y = y + 0.3, label = paste0(stage, " (", protocol, ")"), hjust = hj), fontface = "bold") +
  geom_text(aes(x = lab_x, y = y - 0.3, label = change, hjust = hj), colour = "grey25") +
  scale_x_date(date_breaks = "1 year", date_labels = "%Y", limits = as.Date(c("2022-01-01", "2026-12-31")),
               expand = expansion(mult = c(0, 0))) +
  scale_y_continuous(limits = c(0.5, 4.5)) +
  labs(x = NULL, y = NULL) +
  theme(axis.line.y = element_blank(), axis.ticks.y = element_blank(), axis.text.y = element_blank())
save_appendix_fig(p, file.path(OUT, "Figure_A2"), 62)
save_panel(p, "A2", 183, 62)
