# Per-cycle base quality and read-level Q30 for the Run 2 FASTQs, parsed from FastQC 0.12.1 zips.
# Usage (from the project root), TAG raw for Figure A4 and Table A12 raw columns, assigned for the Table A12 assigned columns:
#   Rscript library_qc/scripts/figures/06_fastqc_read_quality_A4.R library_qc/data/fastqc_full_raw raw
#   Rscript library_qc/scripts/figures/06_fastqc_read_quality_A4.R library_qc/data/fastqc_full_demux assigned
# fastqc_dir holds *_fastqc.zip named <LIB>_..._<R1|R2|I1|I2>_fastqc.zip.
# Outputs tables/Table_A12_read_quality_<tag>.tsv; for raw, also figures/Figure_A4 and panels/A4A, A4B.

suppressPackageStartupMessages({ library(ggplot2); library(data.table); library(patchwork) })
args <- commandArgs(TRUE)
FQ <- args[1]; TAG <- args[2]; SUB <- if (length(args) > 2) args[3] else ""
OUT <- "library_qc"
`%s%` <- function(a, b) paste0(a, b)
source("library_qc/scripts/figures/00_figure_theme.R")

read_module <- function(lines, name) {
  s <- grep(paste0("^>>", name), lines); e <- grep("^>>END_MODULE", lines); e <- e[e > s][1]
  fread(text = sub("^#", "", lines[(s + 1):(e - 1)]), sep = "\t")
}
read_role <- c(R1 = "Read 1", I1 = "Index 1 (cell barcode)", I2 = "Index 2", R2 = "Read 2")

zips <- list.files(FQ, "_fastqc\\.zip$", full.names = TRUE)
pb <- list(); stats <- list()
for (z in zips) {
  base <- sub("_fastqc\\.zip$", "", basename(z))
  lib  <- if (grepl("^RNA", base)) "RNA" else "ATAC"
  rd   <- regmatches(base, regexpr("(R1|R2|I1|I2)(?=(_001)?$)", base, perl = TRUE))
  txt  <- readLines(unz(z, file.path(base %s% "_fastqc", "fastqc_data.txt")))
  q    <- read_module(txt, "Per base sequence quality")
  pb[[base]] <- q[, .(library = lib, read = rd, cycle = as.integer(sub("-.*", "", Base)),
                      mean = Mean, median = Median, lq = `Lower Quartile`, uq = `Upper Quartile`,
                      p10 = `10th Percentile`, p90 = `90th Percentile`)]
  sq   <- read_module(txt, "Per sequence quality scores")
  bs   <- read_module(txt, "Basic Statistics"); bsv <- setNames(bs[[2]], bs[[1]])
  stats[[base]] <- data.table(library = lib, read = rd, file = base,
    reads = as.numeric(bsv[["Total Sequences"]]), length = bsv[["Sequence length"]],
    pct_GC = as.numeric(bsv[["%GC"]]),
    pct_reads_meanQ_ge30 = round(100 * sum(sq$Count[sq$Quality >= 30]) / sum(sq$Count), 1),
    mean_of_cycle_means = round(mean(q$Mean), 1))
}

pb <- rbindlist(pb); stats <- rbindlist(stats)
fwrite(stats[order(library, read)], file.path(OUT, "tables", paste0("Table_A12_read_quality_", TAG, ".tsv")), sep = "\t")

pb[, `:=`(library = factor(library, c("RNA", "ATAC")), read = factor(read_role[read], read_role))]
qplot_lib <- function(lib) {
  ggplot(pb[library == lib], aes(cycle)) +
    geom_ribbon(aes(ymin = p10, ymax = p90), fill = "grey82") +
    geom_hline(yintercept = 30, linetype = 2, linewidth = LW_AXIS, colour = "grey30") +
    geom_line(aes(y = mean), colour = COL_DATA, linewidth = LW_DATA) +
    facet_grid(. ~ read, scales = "free_x", space = "free_x") +
    scale_y_continuous(limits = c(0, 42), breaks = c(0, 10, 20, 30, 40)) +
    scale_x_continuous(breaks = function(l) if (diff(l) < 15) c(1, 8) else pretty(l, 4)[pretty(l, 4) >= 1]) +
    labs(x = "Cycle", y = paste(lib, "Phred quality")) +
    theme(panel.spacing.x = unit(4, "mm"), strip.clip = "off")
}
p <- qplot_lib("RNA") / qplot_lib("ATAC") + tags_upper()
if (TAG == "raw") {
  save_qc_figure(p, file.path(OUT, "figures", "Figure_A4"), 95)
  save_panel(qplot_lib("RNA"), "A4A", 183, 47); save_panel(qplot_lib("ATAC"), "A4B", 183, 47)
}
print(stats[order(library, read)])
