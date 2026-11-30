# Run 2 SHARE-seq sequencing and preprocessing QC figures (thesis Appendix A).
# Inputs: preprocessing outputs in preprocessing/results
#         and the nuclei passing QC (emptyDrops FDR <= 0.10, singlet, >= 1,000 raw UMIs; 10,650 nuclei),
#         exported from 03_downstream_analysis/results/objects/02b_atlas_multires.rds to data/qc_pass_nuclei_02b_metadata.tsv.
# Outputs: figures/*.png|pdf, tables/*.tsv
# Run from the project root:  Rscript appendix/scripts/figures/05_qc_figures_A5_to_A11.R

suppressPackageStartupMessages({
  library(ggplot2); library(patchwork); library(data.table); library(scales); library(jsonlite)
})

PRE <- "appendix/data/processing_qc"
OUT <- "appendix"
FIG <- file.path(OUT, "figures"); TAB <- file.path(OUT, "tables")
dir.create(FIG, FALSE, TRUE); dir.create(TAB, FALSE, TRUE)

# Thesis figure standard: 183 mm, Arial, no panel titles, black/grey data, blue/pink for sex only
source("appendix/scripts/figures/00_figure_theme.R")
SAMPLE_EXPR <- c(Male_Control = expression("Male control"), Male_Het = expression("Male" ~ italic(Ctcf) ~ "het"),
                 Female_Control = expression("Female control"), Female_Het = expression("Female" ~ italic(Ctcf) ~ "het"))
save_fig <- function(p, name, h_mm, w_mm = PAGE_W_MM) save_appendix_fig(p, file.path(FIG, name), h_mm, w_mm)

# ---- sample assignment by Round-1 barcode (SAMPLE_QC_AND_VALIDATION.md section 1) ----
r1_to_sample <- function(bc) {
  n <- as.integer(sub("^R1\\.(\\d+)\\+.*$", "\\1", bc))
  c("Male_Control", "Male_Het", "Female_Control", "Female_Het")[((n - 1) %% 12) %/% 3 + 1]
}

# ---- inputs ----
dmx_rna  <- fromJSON(file.path(PRE, "demux/RNA_demux_accounting.json"))
dmx_atac <- fromJSON(file.path(PRE, "demux/ATAC_demux_accounting.json"))
read_kv  <- function(f) { d <- fread(f); setNames(as.numeric(d[[2]]), d[[1]]) }
atac_qc  <- read_kv(file.path(PRE, "atac/ATAC/qc/ATAC.atac_qc.tsv"))
fc       <- read_kv(file.path(PRE, "rna/RNA/counts/RNA.featureCounts.txt.summary"))
star_log <- readLines(file.path(PRE, "rna/RNA/qc/RNA.Log.final.out"))
star_val <- function(key) as.numeric(sub("%", "", trimws(sub(".*\\|", "", grep(key, star_log, value = TRUE, fixed = TRUE)[1]))))
bt2      <- readLines(file.path(PRE, "atac/ATAC/aligned/ATAC.bowtie2.log"))
bt2_val  <- function(pat) as.numeric(sub("^\\s*(\\d+).*", "\\1", grep(pat, bt2, value = TRUE)[1]))

rna_bc  <- fread(file.path(PRE, "rna/RNA/qc/RNA_bc_umis.tsv.gz"), header = FALSE, col.names = c("bc", "umis"))
atac_bc <- fread(file.path(PRE, "atac/ATAC/qc/ATAC_bc_nfrags.tsv.gz"), header = FALSE, col.names = c("bc", "nfrags"))
meta    <- fread(file.path(OUT, "data/qc_pass_nuclei_02b_metadata.tsv"))
cells   <- meta[litter == "A_Run2"]
stopifnot(nrow(cells) == 10650)
cells[, sample := factor(sample, names(COL_SAMPLE))]

# umi_tools dedup summary (full_run log)
umilog   <- readLines(file.path(PRE, "full_run_44719733.out"))
umi_out  <- as.numeric(sub(".*Number of reads out: (\\d+).*", "\\1", grep("Number of reads out:", umilog, value = TRUE)[1]))
umi_in   <- as.numeric(sub(".*Input Reads: (\\d+),.*", "\\1", grep("Input Reads:", umilog, value = TRUE)[1]))
umi_skip <- as.numeric(sub(".*no tag: (\\d+).*", "\\1", grep("Input Reads:", umilog, value = TRUE)[1]))

# ---- 1. read funnel ----
in_cells_rna  <- sum(rna_bc[bc %in% cells$cell_id_original]$umis)
in_cells_atac <- sum(atac_bc[bc %in% cells$cell_id_original]$nfrags)
funnel <- rbind(
  data.table(library = "RNA", step = 1:6,
    label = c("Raw read pairs", "Valid barcode (3 rounds + i5)", "Uniquely aligned (STAR)",
              "Assigned to a gene", "Unique UMIs in count matrix", "UMIs in nuclei passing QC"),
    unit = c("read pairs", "read pairs", "reads", "reads", "UMIs", "UMIs"),
    n = c(dmx_rna$total_reads, dmx_rna$assigned_reads, star_val("Uniquely mapped reads number"),
          fc[["Assigned"]], sum(rna_bc$umis), in_cells_rna)),
  data.table(library = "ATAC", step = 1:6,
    label = c("Raw read pairs", "Valid barcode (3 rounds + i5)", "Concordantly aligned (bowtie2)",
              "Proper pair, MAPQ \u2265 5", "Unique fragments (duplicates removed)", "Fragments in nuclei passing QC"),
    unit = c("read pairs", "read pairs", "read pairs", "fragments", "fragments", "fragments"),
    n = c(dmx_atac$total_reads, dmx_atac$assigned_reads,
          bt2_val("aligned concordantly exactly 1 time") + bt2_val("aligned concordantly >1 times"),
          atac_qc[["total_fragment_instances"]], atac_qc[["unique_fragments"]], in_cells_atac)))
funnel[, pct_of_raw := 100 * n / n[1], by = library]
funnel[, pct_of_prev := 100 * n / shift(n), by = library]
fwrite(funnel, file.path(TAB, "Figure_A7_Table_A11_read_funnel.tsv"), sep = "\t")

funnel_plot <- function(lib) {
  d <- funnel[library == lib]
  ggplot(d, aes(x = n / 1e6, y = reorder(label, -step))) + facet_wrap(~library) +
    geom_col(width = 0.7, fill = "grey55") +
    geom_text(aes(label = sprintf("%s M (%.1f%%)", comma(round(n / 1e6, 1)), pct_of_raw)), hjust = -0.06) +
    scale_x_continuous(limits = c(0, 1050), breaks = c(0, 250, 500, 750, 1000), expand = expansion(mult = c(0, 0))) +
    labs(x = "Millions", y = NULL)
}
save_fig(funnel_plot("RNA") / funnel_plot("ATAC") + tags_upper(), "Figure_A7", 78)
save_panel(funnel_plot("RNA"), "A7A", 183, 38); save_panel(funnel_plot("ATAC"), "A7B", 183, 38)

# ---- 2. barcode demultiplexing by round ----
bc_status <- function(js, lib) {
  b <- js$barcode_status
  rbindlist(lapply(c("r1", "r2", "r3"), function(r) data.table(
    library = lib, round = sub("r", "Round ", r),
    status = c("Exact match", "Corrected (1 mismatch)", "Invalid"),
    n = c(b[[paste0(r, "_exact")]], b[[paste0(r, "_corrected")]], b[[paste0(r, "_invalid")]]))))
}
demux <- rbind(bc_status(dmx_rna, "RNA"), bc_status(dmx_atac, "ATAC"))
demux[, total := sum(n), by = .(library, round)]
demux[, pct := 100 * n / total]
fwrite(demux, file.path(TAB, "Figure_A5_Table_A13_barcode_status_by_round.tsv"), sep = "\t")
# Rounds are scored in order R1, R2, R3: a read failing one round is not scored for the next,
# so each round's percentage is of the reads that reached that round.
demux[, status := factor(status, c("Invalid", "Corrected (1 mismatch)", "Exact match"))]
demux[, library := factor(library, c("RNA", "ATAC"))]
p_demux <- ggplot(demux, aes(x = round, y = pct, fill = status)) +
  geom_col(width = 0.7) + facet_wrap(~library) +
  geom_text(data = demux[status == "Invalid"], aes(label = sprintf("%.1f%%", pct)), y = 100, vjust = -0.5) +
  scale_fill_manual(values = c("Exact match" = "grey30", "Corrected (1 mismatch)" = "grey65",
                               "Invalid" = COL_ACCENT), breaks = c("Exact match", "Corrected (1 mismatch)", "Invalid"),
                    name = NULL) +
  scale_y_continuous(limits = c(0, 108), breaks = seq(0, 100, 25), expand = expansion(mult = c(0, 0))) +
  labs(x = NULL, y = "Read pairs reaching the round (%)") +
  theme(legend.position = "bottom", legend.margin = margin(0, 0, 0, 0))

assign_dt <- data.table(library = factor(c("RNA", "ATAC"), c("RNA", "ATAC")),
  assigned = c(dmx_rna$assigned_reads, dmx_atac$assigned_reads),
  total = c(dmx_rna$total_reads, dmx_atac$total_reads))
p_assign <- ggplot(assign_dt, aes(library, 100 * assigned / total)) +
  geom_col(width = 0.6, fill = "grey55") +
  geom_text(aes(label = sprintf("%.1f%%", 100 * assigned / total)), vjust = -0.5) +
  scale_y_continuous(limits = c(0, 100), expand = expansion(mult = c(0, 0.02))) +
  labs(x = NULL, y = "Raw read pairs assigned to a\nbarcode combination (%)")
save_fig(p_demux + p_assign + plot_layout(widths = c(2.6, 1)) + tags_upper(), "Figure_A5", 70)
save_panel(p_demux, "A5A", 130, 70); save_panel(p_assign, "A5B", 53, 70)

# ---- 3. alignment and gene assignment ----
star_dt <- data.table(category = c("Unique", "Multi-mapped", "Too many loci", "Unmapped: too short", "Unmapped: other"),
  n = c(star_val("Uniquely mapped reads number"), star_val("Number of reads mapped to multiple loci"),
        star_val("Number of reads mapped to too many loci"), star_val("Number of reads unmapped: too short"),
        star_val("Number of reads unmapped: other")))
star_dt[, `:=`(library = "RNA (STAR)", pct = 100 * n / star_val("Number of input reads"))]
bt_dt <- data.table(category = c("Unique", "Multi-mapped", "Discordant pair", "No paired alignment"),
  n = c(bt2_val("aligned concordantly exactly 1 time"), bt2_val("aligned concordantly >1 times"),
        bt2_val("aligned discordantly 1 time") + 0, NA))
bt_dt[category == "No paired alignment", n := bt2_val("pairs aligned 0 times concordantly or discordantly")]
bt_dt[category == "Discordant pair", n := bt2_val("aligned discordantly 1 time")]
bt_dt[, `:=`(library = "ATAC (bowtie2, pairs)", pct = 100 * n / bt2_val("reads; of these"))]
aln <- rbind(star_dt, bt_dt)
fwrite(aln, file.path(TAB, "Figure_A6A_alignment.tsv"), sep = "\t")
aln[, category := factor(category, rev(c("Unique", "Multi-mapped", "Too many loci", "Discordant pair",
                                         "Unmapped: too short", "Unmapped: other", "No paired alignment")))]
aln[, library := factor(library, c("RNA (STAR)", "ATAC (bowtie2, pairs)"), c("RNA\n(STAR, reads)", "ATAC\n(bowtie2, read pairs)"))]
side_labels <- function(d, x) {
  d <- copy(d)[order(-as.integer(category))]
  d[, ymid := cumsum(pct) - pct / 2, by = x]
  d[pct >= 4]
}
aln_lab <- side_labels(aln, "library")
p_aln <- ggplot(aln, aes(library, pct, fill = category)) + geom_col(width = 0.45, colour = "white", linewidth = 0.2) +
  geom_text(data = aln_lab, aes(x = as.integer(library) + 0.26, y = ymid, label = sprintf("%s %.1f%%", category, pct)), hjust = 0) +
  scale_x_discrete(expand = expansion(add = c(0.4, 1.1))) +
  scale_fill_manual(values = c("Unique" = "grey25", "Multi-mapped" = "grey55", "Too many loci" = "grey75",
    "Discordant pair" = "grey75", "Unmapped: too short" = "grey88",
    "Unmapped: other" = "grey80", "No paired alignment" = "grey88"), guide = "none") +
  scale_y_continuous(expand = expansion(mult = c(0, 0.02))) +
  labs(x = NULL, y = "Barcode-assigned reads or read pairs (%)")

fc_dt <- data.table(category = c("Assigned to a gene", "Not unique (MAPQ < 10)", "No feature", "Ambiguous"),
  n = c(fc[["Assigned"]], fc[["Unassigned_MappingQuality"]], fc[["Unassigned_NoFeatures"]], fc[["Unassigned_Ambiguity"]]))
fc_dt[, pct := 100 * n / sum(n)]
fwrite(fc_dt, file.path(TAB, "Figure_A6B_gene_assignment.tsv"), sep = "\t")
fc_dt[, `:=`(category = factor(category, rev(category)), lib = "RNA\n(featureCounts)")]
fc_lab <- side_labels(fc_dt, "lib")
p_fc <- ggplot(fc_dt, aes(x = lib, y = pct, fill = category)) +
  geom_col(width = 0.45, colour = "white", linewidth = 0.2) +
  geom_text(data = fc_lab, aes(x = 1.26, y = ymid, label = sprintf("%s %.1f%%", category, pct)), hjust = 0) +
  scale_x_discrete(expand = expansion(add = c(0.4, 1.6))) +
  scale_fill_manual(values = c("Assigned to a gene" = "grey25", "Not unique (MAPQ < 10)" = "grey70",
    "No feature" = "grey85", "Ambiguous" = "grey55"), guide = "none") +
  scale_y_continuous(expand = expansion(mult = c(0, 0.02))) +
  labs(x = NULL, y = "Alignment records (%)")
save_fig(p_aln + p_fc + plot_layout(widths = c(2.2, 1.3)) + tags_upper(), "Figure_A6", 75)
save_panel(p_aln, "A6A", 115, 75); save_panel(p_fc, "A6B", 68, 75)

# ---- 4. barcode rank plots with atlas cells marked ----
rank_dt <- function(dt, val, lib) {
  d <- copy(dt); setnames(d, val, "count"); setorder(d, -count)
  d[, `:=`(rank = .I, library = lib, in_atlas = bc %in% cells$cell_id_original)]
  # thin the long tail for plotting; keep every atlas cell
  d[in_atlas | rank <= 20000 | rank %% 50 == 0]
}
rank_plot <- function(d, ylab) {
  ggplot(d[order(in_atlas)], aes(rank, count, colour = in_atlas)) + geom_point(size = 0.15, stroke = 0) +
    scale_x_log10(labels = label_comma()) + scale_y_log10(labels = label_comma()) +
    scale_colour_manual(values = c(`FALSE` = COL_BG, `TRUE` = COL_DATA),
                        labels = c("Other barcodes", "Nuclei passing QC"), name = NULL) +
    labs(x = "Barcode rank", y = ylab) +
    guides(colour = guide_legend(override.aes = list(size = 1.5))) +
    theme(legend.position = c(0.02, 0.02), legend.justification = c(0, 0))
}
p_rank <- rank_plot(rank_dt(rna_bc, "umis", "RNA"), "RNA UMIs per barcode") +
  (rank_plot(rank_dt(atac_bc, "nfrags", "ATAC"), "ATAC unique fragments per barcode") + theme(legend.position = "none")) +
  tags_upper()
save_fig(p_rank, "Figure_A9", 72)
save_panel(p_rank[[1]], "A9A", 91, 72); save_panel(p_rank[[2]], "A9B", 91, 72)

# ---- 5. ATAC fragment length and TSS enrichment ----
fl  <- fread(file.path(PRE, "atac/ATAC/qc/ATAC.atac_qc.fraglen.tsv"))
tss <- fread(file.path(PRE, "atac/ATAC/qc/ATAC.atac_qc.tss_profile.tsv"))
tss[, smooth := frollmean(normalized_insertions, 51, align = "center")]
cat(sprintf("Fragment length: sub-nucleosomal %.1f%%, mono-nucleosomal %.1f%%; TSS enrichment %.2f\n",
            100 * atac_qc[["nucleosome_subMono_frac"]], 100 * atac_qc[["nucleosome_mono_frac"]], atac_qc[["tss_enrichment"]]))
p_fl <- ggplot(fl[length <= 1000], aes(length, 100 * count / sum(fl$count))) +
  geom_vline(xintercept = c(147, 294), linetype = 3, linewidth = LW_AXIS, colour = "grey40") +
  geom_line(colour = COL_DATA, linewidth = LW_DATA) +
  scale_x_continuous(breaks = c(0, 147, 294, 500, 750, 1000)) +
  labs(x = "Fragment length (bp)", y = "Fragments (%)")
p_tss <- ggplot(tss, aes(position, normalized_insertions)) + geom_line(colour = COL_BG, linewidth = 0.15) +
  geom_line(aes(y = smooth), colour = COL_DATA, linewidth = LW_DATA) +
  annotate("text", x = 2000, y = max(tss$normalized_insertions), hjust = 1, vjust = 1,
           label = sprintf("TSS enrichment %.2f", atac_qc[["tss_enrichment"]])) +
  scale_x_continuous(labels = label_comma()) +
  labs(x = "Distance to TSS (bp)", y = "Normalised Tn5 insertions")
save_fig(p_fl + p_tss + tags_upper(), "Figure_A8", 60)
save_panel(p_fl, "A8A", 91, 60); save_panel(p_tss, "A8B", 91, 60)

# ---- 6. RNA vs ATAC per barcode ----
joint <- merge(rna_bc, atac_bc, by = "bc")
joint[, in_atlas := bc %in% cells$cell_id_original]
jp <- joint[umis >= 50 | nfrags >= 50]
rho <- cor(log10(joint$umis + 1), log10(joint$nfrags + 1))
cat(sprintf("Shared barcodes %s; r = %.3f\n", comma(nrow(joint)), rho))
p_joint <- ggplot(jp[order(in_atlas)], aes(umis, nfrags, colour = in_atlas)) + geom_point(size = 0.12, stroke = 0, alpha = 0.6) +
  annotate("text", x = min(jp$umis), y = max(jp$nfrags), hjust = 0, vjust = 1, label = sprintf("r = %.2f", rho)) +
  scale_x_log10(labels = label_comma()) + scale_y_log10(labels = label_comma()) +
  scale_colour_manual(values = c(`FALSE` = COL_BG, `TRUE` = COL_DATA),
                      labels = c("Other barcodes", "Nuclei passing QC"), name = NULL) +
  labs(x = "RNA UMIs per barcode", y = "ATAC unique fragments per barcode") +
  guides(colour = guide_legend(override.aes = list(size = 1.5, alpha = 1))) +
  theme(legend.position = c(0.98, 0.02), legend.justification = c(1, 0))
save_fig(p_joint, "Figure_A10", 85, 89)
save_panel(p_joint, "A10", 89, 85)

# ---- 7. per-sample read share and cell QC ----
rna_bc[, sample := r1_to_sample(bc)]; atac_bc[, sample := r1_to_sample(bc)]
share <- rbind(rna_bc[, .(n = sum(umis)), by = sample][, library := "RNA UMIs"],
               atac_bc[, .(n = sum(nfrags)), by = sample][, library := "ATAC fragments"],
               cells[, .(n = .N), by = sample][, library := "Nuclei passing QC"])
share[, pct := 100 * n / sum(n), by = library]
share[, `:=`(sample = factor(sample, names(COL_SAMPLE)), library = factor(library, c("RNA UMIs", "ATAC fragments", "Nuclei passing QC")))]
fwrite(share, file.path(TAB, "Figure_A11A_per_sample_share.tsv"), sep = "\t")
levels(share$library) <- c("RNA\nUMIs", "ATAC\nfragments", "Nuclei\npassing\nQC")
p_share <- ggplot(share, aes(library, pct, fill = sample)) + geom_col(width = 0.65, colour = "white", linewidth = 0.2) +
  geom_text(aes(label = sprintf("%.0f%%", pct)), position = position_stack(vjust = 0.5)) +
  scale_fill_manual(values = COL_SAMPLE, labels = SAMPLE_EXPR, name = NULL, drop = FALSE) +
  scale_y_continuous(expand = expansion(mult = c(0, 0.02))) +
  labs(x = NULL, y = "Share of total (%)")

violin <- function(var, ylab) {
  d <- cells[cells[[var]] > 0]
  ggplot(d, aes(sample, .data[[var]], fill = sample)) +
    geom_violin(scale = "width", linewidth = 0.2, colour = "grey30") +
    geom_boxplot(width = 0.14, outlier.shape = NA, fill = "white", linewidth = 0.2) +
    scale_y_log10(labels = label_comma()) +
    scale_fill_manual(values = COL_SAMPLE, guide = "none") +
    labs(x = NULL, y = ylab) +
    theme(axis.text.x = element_blank(), axis.ticks.x = element_blank())
}
p_ps <- p_share + violin("nUMI", "RNA UMIs per nucleus") + violin("nGene", "Genes detected per nucleus") +
  violin("atac_nfrag", "ATAC unique fragments per nucleus") +
  plot_layout(nrow = 1, widths = c(1.6, 1, 1, 1), guides = "collect") + tags_upper() &
  theme(legend.position = "bottom", legend.margin = margin(0, 0, 0, 0))
save_fig(p_ps, "Figure_A11", 72)
save_panel(p_share + guides(fill = guide_legend(nrow = 2)) + theme(legend.position = "bottom"), "A11A", 55, 80)
for (i in 2:4) save_panel(p_ps[[i]], paste0("A11", LETTERS[i]), 43, 72)

per_sample <- cells[, .(cells = .N, median_UMIs = as.numeric(median(nUMI)), median_genes = as.numeric(median(nGene)),
                        median_ATAC_fragments = as.numeric(median(atac_nfrag)),
                        cells_ATAC_ge_500 = sum(atac_nfrag >= 500)), by = sample][order(sample)]
fwrite(per_sample, file.path(TAB, "Table_A14_per_sample_nuclei.tsv"), sep = "\t")

# ---- 8. summary table ----
summary_tab <- data.table(
  metric = c("Sequencer, flow cell", "Read lengths (R1/I1/I2/R2)",
    "RNA raw read pairs", "RNA read pairs with valid barcodes", "RNA uniquely aligned (STAR, % of valid)",
    "RNA reads assigned to a gene", "RNA duplication (1 - UMIs / gene-assigned reads)", "RNA UMIs in matrix",
    "ATAC raw read pairs", "ATAC read pairs with valid barcodes", "ATAC overall alignment (bowtie2)",
    "ATAC fragments after filtering", "ATAC duplication rate", "ATAC unique fragments",
    "ATAC mitochondrial fraction", "ATAC TSS enrichment (all barcodes)", "ATAC blacklist fraction",
    "Barcodes shared RNA and ATAC (Jaccard)", "Nuclei passing QC", "Median UMIs per nucleus",
    "Median genes per nucleus", "Median ATAC fragments per nucleus",
    "Fraction of RNA UMIs in nuclei passing QC", "Fraction of ATAC fragments in nuclei passing QC"),
  value = c("NovaSeq X (LH00244), 22CG7JLT1; ATAC lane 1, RNA lane 2", "51 / 99 / 8 / 31",
    comma(dmx_rna$total_reads), sprintf("%s (%.1f%%)", comma(dmx_rna$assigned_reads), 100 * dmx_rna$assigned_reads / dmx_rna$total_reads),
    sprintf("%s (%.1f%%)", comma(star_val("Uniquely mapped reads number")), star_val("Uniquely mapped reads %")),
    sprintf("%s (%.1f%% of valid)", comma(fc[["Assigned"]]), 100 * fc[["Assigned"]] / dmx_rna$assigned_reads),
    sprintf("%.1f%%", 100 * (1 - umi_out / fc[["Assigned"]])), comma(sum(rna_bc$umis)),
    comma(dmx_atac$total_reads), sprintf("%s (%.1f%%)", comma(dmx_atac$assigned_reads), 100 * dmx_atac$assigned_reads / dmx_atac$total_reads),
    grep("overall alignment rate", bt2, value = TRUE),
    comma(atac_qc[["total_fragment_instances"]]), sprintf("%.1f%%", 100 * atac_qc[["duplicate_rate"]]),
    comma(atac_qc[["unique_fragments"]]), sprintf("%.1f%%", 100 * atac_qc[["mito_fraction_unique"]]),
    sprintf("%.2f", atac_qc[["tss_enrichment"]]), sprintf("%.2f%%", 100 * atac_qc[["blacklist_fraction"]]),
    sprintf("%s (%.3f)", comma(nrow(joint)), nrow(joint) / length(union(rna_bc$bc, atac_bc$bc))),
    comma(nrow(cells)), comma(median(cells$nUMI)), comma(median(cells$nGene)), comma(median(cells$atac_nfrag)),
    sprintf("%.1f%%", 100 * in_cells_rna / sum(rna_bc$umis)), sprintf("%.1f%%", 100 * in_cells_atac / sum(atac_bc$nfrags))))
fwrite(summary_tab, file.path(TAB, "A5_qc_summary.tsv"), sep = "\t")
cat(sprintf("umi_tools: input %s, skipped (no gene tag) %s, out %s\n", comma(umi_in), comma(umi_skip), comma(umi_out)))
print(summary_tab); print(funnel); print(per_sample)
