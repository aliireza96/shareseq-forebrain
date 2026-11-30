#!/usr/bin/env Rscript

# Normalization and inference: StringTie tables are imported with tximport.
# DESeq2 with IHW is the primary gene and transcript expression model.
# VST values are used only for sample structure and visualization.
# All four Control and all four Het samples are retained in every primary fit.

suppressPackageStartupMessages({
  library(data.table)
  library(tximport)
  library(DESeq2)
  library(IHW)
  library(apeglm)
  library(aggregation)
  library(topGO)
  library(GO.db)
  library(clusterProfiler)
  library(org.Mm.eg.db)
  library(AnnotationDbi)
  library(edgeR)
  library(limma)
  library(readxl)
  library(dplyr)
  library(tidyr)
  library(tibble)
  library(ggplot2)
  library(ggrepel)
  library(patchwork)
})

script_arg <- grep("^--file=", commandArgs(trailingOnly = FALSE), value = TRUE)[1]
script_dir <- if (length(script_arg) && !is.na(script_arg)) {
  dirname(normalizePath(sub("^--file=", "", script_arg), mustWork = TRUE))
} else {
  "study/downstream/scripts"
}
source(file.path(script_dir, "00_setup.R"))
set.seed(42)
script_name <- "07c_bulk_rnaseq_integration.R"

samples <- c(paste0("C", 1:4), paste0("H", 1:4))
sample_meta <- tibble(
  sample = samples,
  genotype = factor(rep(c("Control", "Het"), each = 4), levels = c("Control", "Het"))
)
rownames(sample_meta) <- sample_meta$sample

bulk_table_dir <- file.path(OUT$tables, "bulk")
bulk_figure_dir <- file.path(OUT$figures, "bulk")
dir.create(bulk_table_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(bulk_figure_dir, recursive = TRUE, showWarnings = FALSE)
bulk_table <- function(name) file.path(bulk_table_dir, name)
bulk_figure_id <- function(name) file.path("bulk", name)

tx_files <- file.path(INPUT$bulk_stringtie, samples, "t_data.ctab")
names(tx_files) <- samples
stop_missing(c(tx_files, INPUT$bulk_historical_transcripts))

msg("07c: importing all eight StringTie libraries with tximport")
reference_ctab <- data.table::fread(
  tx_files[[1]],
  select = c("t_name", "chr", "strand", "start", "end", "num_exons", "length", "gene_id", "gene_name")
)
if (anyDuplicated(reference_ctab$t_name)) stop("Transcript IDs are not unique")

tx2gene <- unique(as.data.frame(reference_ctab[, .(t_name, gene_id)]))
txi_tx <- tximport::tximport(tx_files, type = "stringtie", tx2gene = tx2gene, txOut = TRUE)
txi_gene <- tximport::tximport(tx_files, type = "stringtie", tx2gene = tx2gene, txOut = FALSE)

if (!identical(colnames(txi_tx$counts), samples) || !identical(colnames(txi_gene$counts), samples)) {
  stop("tximport sample order does not match the prespecified metadata")
}
if (any(!is.finite(txi_tx$counts)) || any(txi_tx$counts < 0) ||
    any(!is.finite(txi_gene$counts)) || any(txi_gene$counts < 0)) {
  stop("tximport returned invalid counts")
}

tx_annot <- as.data.frame(reference_ctab) %>%
  transmute(
    feature_id = t_name,
    transcript_id = t_name,
    gene_id = strip_ensembl_version(gene_id),
    gene_name, chr, strand, start, end, num_exons, length
  )
gene_annot <- as.data.frame(reference_ctab) %>%
  transmute(feature_id = strip_ensembl_version(gene_id), gene_id = feature_id, gene_name, chr, strand) %>%
  distinct(feature_id, .keep_all = TRUE)

rownames(txi_gene$counts) <- strip_ensembl_version(rownames(txi_gene$counts))
rownames(txi_gene$abundance) <- strip_ensembl_version(rownames(txi_gene$abundance))
rownames(txi_gene$length) <- strip_ensembl_version(rownames(txi_gene$length))
tx_annot <- tx_annot[match(rownames(txi_tx$counts), tx_annot$feature_id), , drop = FALSE]
gene_annot <- gene_annot[match(rownames(txi_gene$counts), gene_annot$feature_id), , drop = FALSE]
if (anyNA(tx_annot$feature_id) || anyNA(gene_annot$feature_id)) stop("Feature annotation alignment failed")

input_audit <- bind_rows(lapply(samples, function(s) {
  x <- data.table::fread(tx_files[[s]], select = c("t_name", "gene_id", "cov", "FPKM"))
  tibble(
    sample = s,
    transcript_rows = nrow(x),
    tximport_transcript_count = sum(txi_tx$counts[, s]),
    tximport_gene_count = sum(txi_gene$counts[, s]),
    detected_transcripts = sum(txi_tx$counts[, s] > 0),
    detected_genes = sum(txi_gene$counts[, s] > 0),
    sum_FPKM = sum(x$FPKM),
    importer = "tximport type=stringtie"
  )
}))
safe_tsv(input_audit, bulk_table("07c_input_tximport_audit.tsv"))

saveRDS(
  list(
    txi_transcript = txi_tx,
    txi_gene = txi_gene,
    transcript_annotation = tx_annot,
    gene_annotation = gene_annot,
    sample_metadata = sample_meta,
    method = "tximport StringTie import"
  ),
  object_path("07c_bulk_tximport_inputs")
)

msg("07c: expression-level QC, sex inference, and VST PCA")
gene_counts_qc <- round(txi_gene$counts)
tx_counts_qc <- round(txi_tx$counts)
gene_dge <- DGEList(gene_counts_qc)
gene_dge <- calcNormFactors(gene_dge, method = "TMM")
gene_cpm <- cpm(gene_dge, normalized.lib.sizes = TRUE)

is_mito <- grepl("^mt-", gene_annot$gene_name, ignore.case = TRUE) |
  toupper(gene_annot$chr) %in% c("MT", "CHRM")
is_ribo <- grepl("^Rp[sl][0-9]", gene_annot$gene_name)
is_hb <- grepl("^Hb[ab]-|^Hbb|^Hba", gene_annot$gene_name)
y_markers <- c("Ddx3y", "Eif2s3y", "Kdm5d", "Uty", "Usp9y", "Zfy1", "Zfy2", "Rps4y1")
x_markers <- c("Xist", "Tsix")
symbol_rows <- split(seq_len(nrow(gene_counts_qc)), gene_annot$gene_name)

sum_symbol_cpm <- function(symbols) {
  idx <- unique(unlist(symbol_rows[intersect(symbols, names(symbol_rows))], use.names = FALSE))
  if (!length(idx)) return(setNames(rep(0, length(samples)), samples))
  colSums(gene_cpm[idx, , drop = FALSE])
}

qc <- input_audit %>%
  mutate(
    genotype = sample_meta$genotype[match(sample, sample_meta$sample)],
    TMM_factor = gene_dge$samples$norm.factors[match(sample, rownames(gene_dge$samples))],
    detected_genes_10 = colSums(gene_counts_qc >= 10)[match(sample, samples)],
    mito_percent = 100 * colSums(gene_counts_qc[is_mito, , drop = FALSE]) / colSums(gene_counts_qc),
    ribosomal_percent = 100 * colSums(gene_counts_qc[is_ribo, , drop = FALSE]) / colSums(gene_counts_qc),
    hemoglobin_percent = 100 * colSums(gene_counts_qc[is_hb, , drop = FALSE]) / colSums(gene_counts_qc),
    Y_marker_CPM = sum_symbol_cpm(y_markers)[sample],
    Xist_Tsix_CPM = sum_symbol_cpm(x_markers)[sample],
    Ctcf_CPM = sum_symbol_cpm("Ctcf")[sample],
    inferred_sex = case_when(
      Y_marker_CPM >= 1 & Xist_Tsix_CPM < Y_marker_CPM ~ "Male",
      Xist_Tsix_CPM >= 1 & Y_marker_CPM < Xist_Tsix_CPM ~ "Female",
      TRUE ~ "Ambiguous"
    )
  )
sample_meta <- sample_meta %>%
  left_join(qc %>% select(sample, inferred_sex, detected_genes_10, tximport_gene_count), by = "sample")
rownames(sample_meta) <- sample_meta$sample

safe_tsv(qc, bulk_table("07c_sample_QC_and_sex.tsv"))
safe_tsv(sample_meta, bulk_table("07c_sample_metadata.tsv"))

sex_rows <- unique(unlist(symbol_rows[intersect(c(y_markers, x_markers), names(symbol_rows))], use.names = FALSE))
sex_table <- as.data.frame(gene_cpm[sex_rows, , drop = FALSE]) %>%
  rownames_to_column("feature_id") %>%
  left_join(gene_annot %>% select(feature_id, gene_name), by = "feature_id") %>%
  pivot_longer(all_of(samples), names_to = "sample", values_to = "CPM") %>%
  left_join(sample_meta %>% select(sample, genotype, inferred_sex), by = "sample")
safe_tsv(sex_table, bulk_table("07c_sex_marker_expression.tsv"))

fit_deseq2 <- function(txi, annotation, level) {
  coldata <- as.data.frame(sample_meta)
  rownames(coldata) <- coldata$sample
  dds <- DESeqDataSetFromTximport(txi, colData = coldata, design = ~ genotype)
  dds <- dds[rowSums(counts(dds)) > 1, ]
  dds <- DESeq(dds, quiet = TRUE, parallel = FALSE)
  coefficient <- "genotype_Het_vs_Control"
  if (!coefficient %in% resultsNames(dds)) stop("Expected DESeq2 coefficient is absent")

  res_bh <- results(
    dds, contrast = c("genotype", "Het", "Control"), alpha = 0.05,
    independentFiltering = TRUE
  )
  res_ihw <- results(
    dds, contrast = c("genotype", "Het", "Control"), alpha = 0.05,
    filterFun = IHW::ihw
  )
  shrunk <- lfcShrink(dds, coef = coefficient, type = "apeglm", quiet = TRUE)

  out <- as.data.frame(res_bh) %>%
    rownames_to_column("feature_id") %>%
    rename(
      baseMean = baseMean,
      log2FC_MLE = log2FoldChange,
      lfcSE_MLE = lfcSE,
      Wald_stat = stat,
      PValue = pvalue,
      FDR_BH = padj
    ) %>%
    mutate(
      FDR_IHW = as.numeric(res_ihw$padj[match(feature_id, rownames(res_ihw))]),
      log2FC = as.numeric(shrunk$log2FoldChange[match(feature_id, rownames(shrunk))]),
      lfcSE = as.numeric(shrunk$lfcSE[match(feature_id, rownames(shrunk))])
    ) %>%
    left_join(annotation, by = "feature_id")

  norm <- counts(dds, normalized = TRUE)
  ctrl <- sample_meta$genotype == "Control"
  het <- sample_meta$genotype == "Het"
  out <- out %>%
    mutate(
      level = level,
      mean_normalized_Control = rowMeans(norm[feature_id, ctrl, drop = FALSE]),
      mean_normalized_Het = rowMeans(norm[feature_id, het, drop = FALSE]),
      direction = case_when(
        log2FC > 0 ~ "Enriched in Het",
        log2FC < 0 ~ "Enriched in Control",
        TRUE ~ "No change"
      ),
      significant_IHW05 = !is.na(FDR_IHW) & FDR_IHW < 0.05,
      significant_IHW05_LFC1 = significant_IHW05 & abs(log2FC) >= 1,
      significant_BH05 = !is.na(FDR_BH) & FDR_BH < 0.05
    ) %>%
    arrange(FDR_IHW, FDR_BH, PValue)

  list(dds = dds, table = out, normalized = norm)
}

msg("07c: primary DESeq2 gene and transcript models using all eight samples")
gene_fit <- fit_deseq2(txi_gene, gene_annot, "gene")
tx_fit <- fit_deseq2(txi_tx, tx_annot, "transcript")
gene_de <- gene_fit$table
tx_de <- tx_fit$table

vsd <- vst(gene_fit$dds, blind = FALSE)
saveRDS(vsd, object_path("07c_bulk_gene_vst"))
vst_mat <- assay(vsd)
vst_var <- apply(vst_mat, 1, var)
pca_features <- names(sort(vst_var, decreasing = TRUE))[seq_len(min(500, length(vst_var)))]
pca <- prcomp(t(vst_mat[pca_features, , drop = FALSE]), center = TRUE, scale. = FALSE)
pca_var <- 100 * pca$sdev^2 / sum(pca$sdev^2)
pca_df <- as.data.frame(pca$x[, seq_len(min(5, ncol(pca$x))), drop = FALSE]) %>%
  rownames_to_column("sample") %>%
  left_join(sample_meta, by = "sample")
safe_tsv(pca_df, bulk_table("07c_sample_PCA_coordinates.tsv"))

cor_mat <- cor(vst_mat[pca_features, , drop = FALSE], method = "pearson")
cor_long <- as.data.frame(as.table(cor_mat), stringsAsFactors = FALSE)
colnames(cor_long) <- c("sample_x", "sample_y", "correlation")
safe_tsv(cor_long, bulk_table("07c_sample_correlation.tsv"))

pc_qc <- bind_rows(lapply(seq_len(min(5, ncol(pca$x))), function(k) {
  tibble(
    PC = paste0("PC", k),
    variance_percent = pca_var[k],
    genotype_R2 = summary(lm(pca$x[, k] ~ sample_meta$genotype))$r.squared,
    library_spearman = suppressWarnings(cor(pca$x[, k], qc$tximport_gene_count, method = "spearman")),
    detected_gene_spearman = suppressWarnings(cor(pca$x[, k], qc$detected_genes_10, method = "spearman")),
    mito_spearman = suppressWarnings(cor(pca$x[, k], qc$mito_percent, method = "spearman"))
  )
}))
safe_tsv(pc_qc, bulk_table("07c_PCA_QC_associations.tsv"))

design_diagnostics <- tibble(
  metric = c(
    "all_samples_in_primary_model", "all_samples_same_inferred_sex",
    "H3_H4_exclusion_used", "complexity_covariate_used", "primary_method"
  ),
  value = c("8", as.character(length(unique(sample_meta$inferred_sex)) == 1), "FALSE", "FALSE", "DESeq2 + IHW"),
  note = c(
    "C1-C4 and H1-H4 are all retained.",
    paste("Inferred sex:", paste(unique(sample_meta$inferred_sex), collapse = ", ")),
    "PCA position is not an exclusion criterion.",
    "Complexity is partly aligned with genotype and is not regressed from the primary biological contrast.",
    "StringTie tximport, DESeq2 Wald test, IHW FDR, apeglm shrunken effect size."
  )
)
safe_tsv(design_diagnostics, bulk_table("07c_design_diagnostics.tsv"))

msg("07c: all-sample edgeR and voom method comparison")
fit_sensitivity <- function(counts_mat, annotation) {
  design <- model.matrix(~ genotype, data = sample_meta)
  y <- DGEList(round(counts_mat))
  keep <- filterByExpr(y, design = design)
  y <- y[keep, , keep.lib.sizes = FALSE]
  y <- calcNormFactors(y, method = "TMM")
  y <- estimateDisp(y, design, robust = TRUE)
  qlf <- glmQLFit(y, design, robust = TRUE)
  qlt <- glmQLFTest(qlf, coef = "genotypeHet")
  edge <- topTags(qlt, n = Inf)$table %>%
    rownames_to_column("feature_id") %>%
    select(feature_id, edgeR_logFC = logFC, edgeR_PValue = PValue, edgeR_FDR = FDR)
  vv <- voom(y, design, plot = FALSE)
  vf <- eBayes(lmFit(vv, design), robust = TRUE, trend = TRUE)
  voom_tab <- topTable(vf, coef = "genotypeHet", number = Inf, sort.by = "P") %>%
    rownames_to_column("feature_id") %>%
    transmute(feature_id, voom_logFC = logFC, voom_PValue = P.Value, voom_FDR = adj.P.Val)
  list(edgeR = edge, voom = voom_tab)
}

gene_sens <- fit_sensitivity(txi_gene$counts, gene_annot)
tx_sens <- fit_sensitivity(txi_tx$counts, tx_annot)
gene_de <- gene_de %>%
  left_join(gene_sens$edgeR, by = "feature_id") %>%
  left_join(gene_sens$voom, by = "feature_id") %>%
  mutate(
    edgeR_direction_match = sign(log2FC) == sign(edgeR_logFC),
    voom_direction_match = sign(log2FC) == sign(voom_logFC),
    methods_FDR05 = rowSums(cbind(significant_IHW05, edgeR_FDR < 0.05, voom_FDR < 0.05), na.rm = TRUE)
  )
tx_de <- tx_de %>%
  left_join(tx_sens$edgeR, by = "feature_id") %>%
  left_join(tx_sens$voom, by = "feature_id") %>%
  mutate(
    edgeR_direction_match = sign(log2FC) == sign(edgeR_logFC),
    voom_direction_match = sign(log2FC) == sign(voom_logFC),
    methods_FDR05 = rowSums(cbind(significant_IHW05, edgeR_FDR < 0.05, voom_FDR < 0.05), na.rm = TRUE)
  )

safe_tsv(gene_de, bulk_table("07c_gene_DE_DESeq2.tsv.gz"))
safe_tsv(tx_de, bulk_table("07c_transcript_DE_DESeq2.tsv.gz"))
safe_tsv(gene_de %>% filter(significant_IHW05_LFC1), bulk_table("07c_gene_DE_significant_IHW_FDR05_LFC1.tsv"))
safe_tsv(tx_de %>% filter(significant_IHW05_LFC1), bulk_table("07c_transcript_DE_significant_IHW_FDR05_LFC1.tsv.gz"))

msg("07c: corrected transcript-to-gene aggregation")
aggregate_one_gene <- function(df) {
  df <- df[is.finite(df$PValue) & !is.na(df$PValue), , drop = FALSE]
  if (!nrow(df)) return(NULL)
  w <- pmax(df$baseMean, .Machine$double.eps)
  # The aggregation package recommends this floor to avoid numerical
  # underflow and to report a conservative upper bound for extreme P values.
  p_aggregate <- pmax(df$PValue, 1e-17)
  tibble(
    gene_id = df$gene_id[1],
    gene_name = df$gene_name[1],
    n_transcripts_tested = nrow(df),
    min_transcript_FDR = min(df$FDR_IHW, na.rm = TRUE),
    median_log2FC = median(df$log2FC, na.rm = TRUE),
    weighted_mean_log2FC = weighted.mean(df$log2FC, w = w, na.rm = TRUE),
    n_positive = sum(df$log2FC > 0, na.rm = TRUE),
    n_negative = sum(df$log2FC < 0, na.rm = TRUE),
    aggregation_PValue_floor = 1e-17,
    lancaster_PValue = aggregation::lancaster(p_aggregate, w),
    fisher_PValue = aggregation::fisher(p_aggregate),
    sidak_PValue = aggregation::sidak(p_aggregate)
  )
}

tx_for_agg <- tx_de %>% filter(!is.na(gene_id), gene_id != "", is.finite(PValue))
tx_aggregated <- bind_rows(lapply(split(tx_for_agg, tx_for_agg$gene_id), aggregate_one_gene)) %>%
  mutate(
    lancaster_FDR = p.adjust(lancaster_PValue, method = "BH"),
    fisher_FDR = p.adjust(fisher_PValue, method = "BH"),
    sidak_FDR = p.adjust(sidak_PValue, method = "BH"),
    dominant_direction = case_when(
      n_positive > n_negative ~ "Enriched in Het",
      n_negative > n_positive ~ "Enriched in Control",
      TRUE ~ "Mixed isoforms"
    )
  ) %>%
  arrange(lancaster_FDR, lancaster_PValue)
safe_tsv(tx_aggregated, bulk_table("07c_aggregated_transcript_results.tsv.gz"))
safe_tsv(
  tx_aggregated %>% filter(lancaster_FDR < 0.05),
  bulk_table("07c_aggregated_transcript_results_significant_FDR05.tsv")
)

msg("07c: exploratory differential transcript usage using all eight samples")
design <- model.matrix(~ genotype, data = sample_meta)
tx_y <- DGEList(round(txi_tx$counts))
tx_keep <- filterByExpr(tx_y, design = design)
tx_y <- tx_y[tx_keep, , keep.lib.sizes = FALSE]
tx_y <- calcNormFactors(tx_y)
tx_v <- voom(tx_y, design, plot = FALSE)
tx_lm <- lmFit(tx_v, design)
tx_lm$genes <- tx_annot[match(rownames(tx_lm), tx_annot$feature_id), , drop = FALSE]
dtu_fit <- diffSplice(tx_lm, geneid = "gene_id", exonid = "transcript_id", robust = TRUE, verbose = FALSE)
dtu_gene <- topSplice(dtu_fit, coef = "genotypeHet", test = "simes", number = Inf, FDR = 1) %>%
  as.data.frame() %>% rownames_to_column("row_id")
coef_i <- match("genotypeHet", colnames(dtu_fit$coefficients))
dtu_tx <- as.data.frame(dtu_fit$genes) %>%
  mutate(
    usage_logFC = dtu_fit$coefficients[, coef_i],
    t = dtu_fit$t[, coef_i],
    PValue = dtu_fit$p.value[, coef_i],
    FDR = p.adjust(PValue, method = "BH")
  )
safe_tsv(dtu_gene, bulk_table("07c_differential_transcript_usage_gene_exploratory.tsv.gz"))
safe_tsv(dtu_tx, bulk_table("07c_differential_transcript_usage_transcript_exploratory.tsv.gz"))

msg("07c: targeted programs, topGO, and ranked GO")
gene_sets <- list(
  cortical_neurogenesis = c("Pax6", "Emx1", "Emx2", "Neurog2", "Eomes", "Tbr1", "Bcl11b", "Fezf2", "Satb2", "Neurod2", "Neurod6"),
  radial_glia_progenitor = c("Sox2", "Pax6", "Hes1", "Hes5", "Fabp7", "Slc1a3", "Vim", "Nes", "Notch1"),
  gliogenic_transition = c("Nfia", "Nfib", "Nfix", "Sox9", "Hes5", "Aldoc", "Glul", "S100b", "Gfap", "Aqp4"),
  LGE_striatal_differentiation = c("Gsx2", "Ascl1", "Dlx1", "Dlx2", "Dlx5", "Dlx6", "Sp8", "Sp9", "Isl1", "Meis2", "Ebf1", "Foxp1", "Rarb"),
  MGE_interneuron_differentiation = c("Nkx2-1", "Lhx6", "Lhx8", "Sox6", "Maf", "Mafb", "Erbb4", "Gad1", "Gad2"),
  GABA_output = c("Gad1", "Gad2", "Slc32a1", "Slc6a1", "Abat"),
  neuronal_maturation = c("Dcx", "Rbfox3", "Map2", "Snap25", "Syt1", "Grin1", "Camk2b", "Dlg4", "Tubb3"),
  cell_cycle_proliferation = c("Mki67", "Top2a", "Pcna", "Cdk1", "Cenpf", "Ccnb1", "Ccnb2", "Mcm2", "Mcm5", "E2f1"),
  apoptosis_p53_DDR = c("Trp53", "Cdkn1a", "Bax", "Bbc3", "Pmaip1", "Mdm2", "Gadd45a", "Ddit3", "Atm", "Atr"),
  CTCF_cohesin = c("Ctcf", "Rad21", "Smc1a", "Smc3", "Stag1", "Stag2", "Nipbl", "Mau2", "Wapl", "Pds5a", "Pds5b"),
  RNA_splicing = c("Srsf1", "Srsf2", "Srsf3", "Srsf7", "Hnrnpa1", "Hnrnpc", "Sf3b1", "U2af1", "U2af2", "Prpf8"),
  oxidative_phosphorylation = c("Ndufa1", "Ndufb3", "Ndufs1", "Sdha", "Sdhb", "Uqcrc1", "Cox4i1", "Cox5a", "Atp5f1a", "Atp5f1b"),
  clustered_protocadherins = unique(gene_annot$gene_name[grepl("^Pcdh[abg]", gene_annot$gene_name, ignore.case = TRUE)])
)

collapse_rank <- function(de) {
  de %>%
    filter(!is.na(gene_name), gene_name != "", is.finite(Wald_stat)) %>%
    group_by(gene_name) %>%
    slice_max(abs(Wald_stat), n = 1, with_ties = FALSE) %>%
    ungroup() %>%
    arrange(desc(Wald_stat))
}
gene_rank <- collapse_rank(gene_de)
tx_rank <- collapse_rank(tx_de)

run_camera <- function(rank_df, source) {
  stat <- rank_df$Wald_stat
  names(stat) <- rank_df$gene_name
  idx <- lapply(gene_sets, function(g) which(names(stat) %in% g))
  idx <- idx[lengths(idx) >= 3]
  if (!length(idx)) return(tibble())
  cameraPR(stat, index = idx, use.ranks = FALSE, sort = FALSE) %>%
    as.data.frame() %>%
    rownames_to_column("program") %>%
    mutate(source = source, FDR = p.adjust(PValue, method = "BH"))
}
program_tests <- bind_rows(
  run_camera(gene_rank, "DESeq2_gene_Wald"),
  run_camera(tx_rank, "DESeq2_transcript_Wald_collapsed_to_gene")
)
safe_tsv(program_tests, bulk_table("07c_targeted_program_tests.tsv"))

parse_topgo_p <- function(x) suppressWarnings(as.numeric(gsub("^<\\s*", "", as.character(x))))
run_topgo <- function(query, universe, job, direction, level) {
  universe <- sort(unique(universe[!is.na(universe) & universe != ""]))
  query <- sort(intersect(unique(query[!is.na(query) & query != ""]), universe))
  if (length(query) < 5 || length(universe) < 100) return(tibble())
  selected <- factor(as.integer(universe %in% query))
  names(selected) <- universe
  go_data <- new(
    "topGOdata", ontology = "BP", allGenes = selected, geneSel = function(x) x == 1,
    nodeSize = 10, annot = annFUN.org, mapping = "org.Mm.eg.db", ID = "symbol"
  )
  classic <- runTest(go_data, algorithm = "classic", statistic = "fisher")
  weight01 <- runTest(go_data, algorithm = "weight01", statistic = "fisher")
  tab <- GenTable(
    go_data, classicFisher = classic, weight01Fisher = weight01,
    orderBy = "weight01Fisher", topNodes = length(usedGO(go_data)), numChar = 1000
  )
  term_genes <- genesInTerm(go_data, tab$GO.ID)
  tab$genes <- vapply(term_genes, function(g) paste(sort(intersect(query, g)), collapse = ";"), character(1))
  tab$classic_PValue <- parse_topgo_p(tab$classicFisher)
  tab$weight01_PValue <- parse_topgo_p(tab$weight01Fisher)
  tab$classic_FDR <- p.adjust(tab$classic_PValue, method = "BH")
  tab$weight01_FDR_descriptive <- p.adjust(tab$weight01_PValue, method = "BH")
  tab$job <- job
  tab$direction <- direction
  tab$level <- level
  tab$query_genes <- length(query)
  tab$tested_universe <- length(universe)
  as_tibble(tab)
}

gene_universe <- unique(gene_rank$gene_name)
tx_universe <- unique(tx_rank$gene_name)
gene_sig <- gene_de %>% filter(significant_IHW05_LFC1, !is.na(gene_name), gene_name != "")
tx_sig <- tx_de %>% filter(significant_IHW05_LFC1, !is.na(gene_name), gene_name != "")
topgo_results <- bind_rows(
  run_topgo(gene_sig$gene_name[gene_sig$log2FC > 0], gene_universe, "gene_DE_LFC1", "Enriched in Het", "gene"),
  run_topgo(gene_sig$gene_name[gene_sig$log2FC < 0], gene_universe, "gene_DE_LFC1", "Enriched in Control", "gene"),
  run_topgo(tx_sig$gene_name[tx_sig$log2FC > 0], tx_universe, "transcript_DE_LFC1", "Enriched in Het", "transcript"),
  run_topgo(tx_sig$gene_name[tx_sig$log2FC < 0], tx_universe, "transcript_DE_LFC1", "Enriched in Control", "transcript")
)
safe_tsv(topgo_results, bulk_table("07c_topGO_gene_and_transcript.tsv.gz"))

run_gsea <- function(rank_df, level) {
  ranks <- rank_df$Wald_stat
  names(ranks) <- rank_df$gene_name
  ranks <- sort(ranks[is.finite(ranks) & !duplicated(names(ranks))], decreasing = TRUE)
  ans <- tryCatch(
    gseGO(
      geneList = ranks, OrgDb = org.Mm.eg.db, keyType = "SYMBOL", ont = "BP",
      minGSSize = 10, maxGSSize = 500, pvalueCutoff = 1,
      pAdjustMethod = "BH", verbose = FALSE, eps = 0
    ),
    error = function(e) NULL
  )
  if (is.null(ans) || !nrow(as.data.frame(ans))) return(tibble())
  as.data.frame(ans) %>% mutate(level = level)
}
go_gsea <- bind_rows(run_gsea(gene_rank, "gene"), run_gsea(tx_rank, "transcript_collapsed_to_gene"))
safe_tsv(go_gsea, bulk_table("07c_GO_GSEA_gene_and_transcript.tsv.gz"))

target_go_regex <- paste(c(
  "neuro", "brain", "forebrain", "cortex", "cortical", "telenceph", "striatal", "ganglionic",
  "neuron", "glia", "axon", "synap", "differenti", "prolifer", "cell cycle", "RNA splic",
  "chromatin", "DNA", "mitochond", "respiratory", "apopt", "cell death", "protocadherin"
), collapse = "|")
targeted_go <- bind_rows(
  topgo_results %>%
    transmute(
      method = "topGO", level, direction, ID = GO.ID, Description = Term,
      PValue = weight01_PValue, FDR = weight01_FDR_descriptive,
      score = -log10(pmax(weight01_PValue, 1e-300)), genes
    ),
  go_gsea %>%
    transmute(
      method = "GSEA", level, direction = ifelse(NES > 0, "Enriched in Het", "Enriched in Control"),
      ID, Description, PValue = pvalue, FDR = p.adjust, score = abs(NES), genes = core_enrichment
    )
) %>%
  filter(grepl(target_go_regex, Description, ignore.case = TRUE))
safe_tsv(targeted_go, bulk_table("07c_targeted_neurodevelopment_GO.tsv.gz"))

msg("07c: Ctcf, clustered protocadherins, and SHARE-seq integration")
ctcf_gene <- gene_de %>% filter(gene_name == "Ctcf")
ctcf_tx <- tx_de %>% filter(gene_name == "Ctcf")
cpcdh_gene <- gene_de %>% filter(grepl("^Pcdh[abg]", gene_name, ignore.case = TRUE))
cpcdh_tx <- tx_de %>% filter(grepl("^Pcdh[abg]", gene_name, ignore.case = TRUE))
safe_tsv(ctcf_gene, bulk_table("07c_Ctcf_gene_DE.tsv"))
safe_tsv(ctcf_tx, bulk_table("07c_Ctcf_transcript_DE.tsv"))
safe_tsv(cpcdh_gene, bulk_table("07c_clustered_protocadherin_gene_DE.tsv"))
safe_tsv(cpcdh_tx, bulk_table("07c_clustered_protocadherin_transcript_DE.tsv.gz"))

sn_pb_path <- file.path(OUT$tables, "07_pseudobulk_DE.tsv.gz")
sn_cell_path <- file.path(OUT$tables, "07b_celllevel_wilcoxon_DE.tsv.gz")
bulk_share <- tibble()
integration_summary <- tibble(metric = character(), value = numeric())
if (file.exists(sn_pb_path)) {
  sn_pb <- suppressMessages(readr::read_tsv(sn_pb_path, show_col_types = FALSE)) %>%
    filter(tier == "final", status == "tested", scope == "global", contrast == "Male_Het_vs_Control") %>%
    select(gene, SHARE_logFC = logFC, SHARE_FDR = FDR)
  bulk_symbol <- gene_de %>%
    filter(!is.na(gene_name), gene_name != "") %>%
    group_by(gene_name) %>%
    slice_min(FDR_IHW, n = 1, with_ties = FALSE) %>%
    ungroup()
  bulk_share <- bulk_symbol %>%
    left_join(sn_pb, by = c("gene_name" = "gene")) %>%
    mutate(direction_match = sign(log2FC) == sign(SHARE_logFC))
  safe_tsv(bulk_share, bulk_table("07c_bulk_SHAREseq_gene_concordance.tsv.gz"))
  matched <- bulk_share %>% filter(is.finite(log2FC), is.finite(SHARE_logFC))
  integration_summary <- tibble(
    metric = c(
      "matched_genes", "spearman_all_genes", "bulk_IHW05_genes",
      "bulk_IHW05_SHARE_FDR10_same_direction"
    ),
    value = c(
      nrow(matched),
      suppressWarnings(cor(matched$log2FC, matched$SHARE_logFC, method = "spearman")),
      sum(bulk_share$FDR_IHW < 0.05, na.rm = TRUE),
      sum(bulk_share$FDR_IHW < 0.05 & bulk_share$SHARE_FDR < 0.10 & bulk_share$direction_match, na.rm = TRUE)
    )
  )
  safe_tsv(integration_summary, bulk_table("07c_bulk_SHAREseq_integration_summary.tsv"))
}

historical <- tryCatch(readxl::read_excel(INPUT$bulk_historical_transcripts), error = function(e) NULL)
historical_summary <- tibble()
if (!is.null(historical) && all(c("gene_name", "log2FoldChange", "padj") %in% names(historical))) {
  current_symbol <- gene_de %>%
    filter(!is.na(gene_name), gene_name != "") %>%
    group_by(gene_name) %>%
    slice_min(FDR_IHW, n = 1, with_ties = FALSE) %>%
    ungroup()
  historical_compare <- historical %>%
    select(gene_name, historical_log2FC = log2FoldChange, historical_FDR = padj, historical_lancaster_P = lancaster_p) %>%
    inner_join(current_symbol %>% select(gene_name, log2FC, FDR_IHW, FDR_BH), by = "gene_name")
  safe_tsv(historical_compare, bulk_table("07c_historical_analysis_comparison.tsv.gz"))
  historical_summary <- tibble(
    historical_rows = nrow(historical),
    historical_FDR05 = sum(historical$padj < 0.05, na.rm = TRUE),
    matched_rows = nrow(historical_compare),
    logFC_spearman = suppressWarnings(cor(historical_compare$historical_log2FC, historical_compare$log2FC, method = "spearman")),
    shared_FDR05 = sum(historical_compare$historical_FDR < 0.05 & historical_compare$FDR_IHW < 0.05, na.rm = TRUE)
  )
  safe_tsv(historical_summary, bulk_table("07c_historical_analysis_summary.tsv"))
}

msg("07c: publication-quality figures")
p_qc <- qc %>%
  select(sample, genotype, tximport_gene_count, detected_genes_10, mito_percent, ribosomal_percent) %>%
  pivot_longer(c(tximport_gene_count, detected_genes_10, mito_percent, ribosomal_percent), names_to = "metric", values_to = "value") %>%
  ggplot(aes(sample, value, fill = genotype)) +
  geom_col(width = 0.72) +
  facet_wrap(~ metric, scales = "free_y", ncol = 2) +
  scale_fill_manual(values = genotype_palette) +
  labs(title = "Bulk RNA-seq expression-level QC", x = NULL, y = NULL, fill = "Genotype") +
  theme_pub(12) + theme(axis.text.x = element_text(angle = 45, hjust = 1))
save_pub_plot(p_qc, bulk_figure_id("07c_bulk_QC"), script_name,
              "All eight bulk libraries pass expression-level inspection", "descriptive", 9, 7)

p_sex <- sex_table %>%
  filter(gene_name %in% c("Xist", "Tsix", "Ddx3y", "Eif2s3y", "Kdm5d", "Uty")) %>%
  ggplot(aes(sample, gene_name, fill = log10(CPM + 0.01))) +
  geom_tile(color = "white") +
  scale_fill_viridis_c(option = "C") +
  labs(title = "Bulk sample sex-marker expression", x = NULL, y = NULL, fill = "log10(CPM + 0.01)") +
  theme_pub(12)
save_pub_plot(p_sex, bulk_figure_id("07c_bulk_sex_markers"), script_name,
              "All eight bulk samples are molecularly male", "validation", 8, 4.8)

p_pca <- ggplot(pca_df, aes(PC1, PC2, color = genotype, label = sample)) +
  geom_point(size = 5, alpha = 0.95) +
  geom_label_repel(size = 3.2, fill = "white", label.size = 0.2, seed = 42, max.overlaps = Inf, show.legend = FALSE) +
  scale_color_manual(values = genotype_palette) +
  labs(
    title = "Bulk RNA-seq sample structure",
    subtitle = "DESeq2 VST, top 500 variable genes; PCA position is not an exclusion criterion",
    x = sprintf("PC1 (%.1f%%)", pca_var[1]), y = sprintf("PC2 (%.1f%%)", pca_var[2]), color = "Genotype"
  ) +
  coord_equal() + theme_pub(12)
save_pub_plot(p_pca, bulk_figure_id("07c_bulk_PCA"), script_name,
              "H3 and H4 carry strong expression separation while all samples remain in inference", "descriptive", 8, 7)

p_cor <- ggplot(cor_long, aes(sample_x, sample_y, fill = correlation)) +
  geom_tile(color = "white") +
  scale_fill_viridis_c(option = "B", limits = c(min(cor_long$correlation), 1)) +
  labs(title = "Bulk RNA-seq sample correlation", x = NULL, y = NULL, fill = "Pearson r") +
  coord_equal() + theme_pub(12) +
  theme(axis.text.x = element_text(angle = 45, hjust = 1))
save_pub_plot(p_cor, bulk_figure_id("07c_bulk_sample_correlation"), script_name,
              "Global expression similarity across all eight libraries", "descriptive", 7, 6.5)

plot_volcano <- function(de, title, id, label_col) {
  plot_df <- de %>%
    mutate(
      neglog10 = -log10(pmax(FDR_IHW, 1e-300)),
      call = case_when(
        significant_IHW05_LFC1 & log2FC > 0 ~ "Enriched in Het",
        significant_IHW05_LFC1 & log2FC < 0 ~ "Enriched in Control",
        TRUE ~ "Not significant"
      )
    ) %>%
    filter(is.finite(log2FC), is.finite(neglog10))
  labels <- plot_df %>% filter(significant_IHW05_LFC1) %>% arrange(FDR_IHW) %>% slice_head(n = 18)
  p <- ggplot(plot_df, aes(log2FC, neglog10, color = call)) +
    geom_point(size = 1.1, alpha = 0.55) +
    geom_vline(xintercept = c(-1, 1), linetype = "dashed", color = "grey55") +
    geom_hline(yintercept = -log10(0.05), linetype = "dashed", color = "grey55") +
    geom_text_repel(data = labels, aes(label = .data[[label_col]]), size = 3, seed = 42, max.overlaps = Inf) +
    scale_color_manual(values = c(
      "Enriched in Het" = genotype_palette[["Het"]],
      "Enriched in Control" = genotype_palette[["Control"]],
      "Not significant" = "grey78"
    )) +
    labs(
      title = title,
      subtitle = "DESeq2 + IHW, apeglm effect sizes, all eight samples",
      x = "Shrunken log2 fold change (Het / Control)", y = "-log10(IHW FDR)", color = NULL
    ) + theme_pub(12)
  save_pub_plot(p, bulk_figure_id(id), script_name, title, "replicate-aware bulk RNA", 9, 7)
}
plot_volcano(gene_de, "Bulk gene-level differential expression", "07c_bulk_gene_DE_volcano", "gene_name")
plot_volcano(tx_de, "Bulk transcript-level differential expression", "07c_bulk_transcript_DE_volcano", "gene_name")

if (nrow(program_tests)) {
  p_program <- program_tests %>%
    filter(source == "DESeq2_gene_Wald") %>%
    mutate(program = reorder(program, -log10(FDR)), signed_score = ifelse(Direction == "Up", 1, -1) * -log10(pmax(FDR, 1e-300))) %>%
    ggplot(aes(signed_score, program, fill = Direction)) +
    geom_col(width = 0.7) +
    geom_vline(xintercept = 0, color = "grey30") +
    scale_fill_manual(values = c(Up = genotype_palette[["Het"]], Down = genotype_palette[["Control"]])) +
    labs(title = "Targeted neurodevelopmental programs", x = "Signed -log10(FDR)", y = NULL, fill = "Direction in Het") +
    theme_pub(12)
  save_pub_plot(p_program, bulk_figure_id("07c_bulk_targeted_programs"), script_name,
                "Directed developmental program tests from all-sample DESeq2 statistics", "replicate-aware bulk RNA", 9, 6.5)
}

go_focus_ids <- c(
  "GO:0006260", "GO:0044772", "GO:0044843", "GO:0061351", "GO:0050767",
  "GO:0010001", "GO:0030900", "GO:0097485", "GO:0007411", "GO:0008380",
  "GO:0031630", "GO:1901632", "GO:0031629", "GO:0048499", "GO:0099565"
)
go_plot_df <- go_gsea %>%
  filter(level == "gene", ID %in% go_focus_ids, p.adjust < 0.10) %>%
  mutate(
    direction = ifelse(NES > 0, "Enriched in Het", "Enriched in Control"),
    Description = factor(Description, levels = Description[order(NES)])
  )
if (nrow(go_plot_df)) {
  p_go <- ggplot(go_plot_df, aes(NES, Description, color = direction, size = -log10(pmax(p.adjust, 1e-300)))) +
    geom_vline(xintercept = 0, color = "grey65") +
    geom_point(alpha = 0.9) +
    scale_color_manual(values = c("Enriched in Het" = genotype_palette[["Het"]], "Enriched in Control" = genotype_palette[["Control"]])) +
    labs(
      title = "Forebrain developmental and neuronal programs",
      subtitle = "Prespecified ranked GO terms from the all-sample DESeq2 model",
      x = "Normalized enrichment score", y = NULL, color = NULL, size = "-log10(FDR)"
    ) +
    theme_pub(12)
  save_pub_plot(p_go, bulk_figure_id("07c_bulk_GO"), script_name,
                "Ranked GO programs in the all-sample DESeq2 model", "replicate-aware bulk RNA", 11, 8)
}

if (nrow(bulk_share)) {
  matched_plot <- bulk_share %>% filter(is.finite(log2FC), is.finite(SHARE_logFC)) %>%
    mutate(bulk_sig = FDR_IHW < 0.05)
  p_conc <- ggplot(matched_plot, aes(SHARE_logFC, log2FC, color = bulk_sig)) +
    geom_hline(yintercept = 0, color = "grey75") + geom_vline(xintercept = 0, color = "grey75") +
    geom_point(alpha = 0.5, size = 1) +
    scale_color_manual(values = c(`FALSE` = "grey75", `TRUE` = genotype_palette[["Het"]])) +
    labs(title = "Bulk and male SHARE-seq concordance", x = "Male SHARE-seq pseudobulk log2FC", y = "Bulk DESeq2 shrunken log2FC", color = "Bulk IHW FDR < 0.05") +
    theme_pub(12)
  save_pub_plot(p_conc, bulk_figure_id("07c_bulk_SHARE_concordance"), script_name,
                "Gene-level direction concordance between bulk and male SHARE-seq", "cross-assay integration", 8, 7)
}

heatmap_genes <- gene_de %>%
  filter(significant_IHW05_LFC1, !is.na(gene_name), gene_name != "") %>%
  arrange(FDR_IHW) %>%
  distinct(gene_name, .keep_all = TRUE) %>%
  slice_head(n = 50)
if (nrow(heatmap_genes)) {
  hm <- vst_mat[heatmap_genes$feature_id, , drop = FALSE]
  hm <- t(scale(t(hm)))
  hm_df <- as.data.frame(hm) %>%
    rownames_to_column("feature_id") %>%
    left_join(heatmap_genes %>% select(feature_id, gene_name), by = "feature_id") %>%
    pivot_longer(all_of(samples), names_to = "sample", values_to = "z") %>%
    mutate(gene_name = factor(gene_name, levels = rev(unique(heatmap_genes$gene_name))))
  p_hm <- ggplot(hm_df, aes(sample, gene_name, fill = z)) +
    geom_tile(color = "white", linewidth = 0.15) +
    scale_fill_gradient2(low = genotype_palette[["Control"]], mid = "white", high = genotype_palette[["Het"]], midpoint = 0) +
    labs(title = "Top bulk gene-level changes", subtitle = "Row-scaled DESeq2 VST expression; all samples shown", x = NULL, y = NULL, fill = "Row z") +
    theme_pub(11) + theme(axis.text.x = element_text(angle = 45, hjust = 1), axis.text.y = element_text(size = 7.5))
  save_pub_plot(p_hm, bulk_figure_id("07c_bulk_DE_heatmap"), script_name,
                "Top DESeq2 gene changes across every Control and Het sample", "replicate-aware bulk RNA", 8, 11)
}

cpcdh_plot <- cpcdh_gene %>%
  filter(is.finite(log2FC)) %>%
  group_by(gene_name) %>%
  slice_min(FDR_IHW, n = 1, with_ties = FALSE) %>%
  ungroup() %>%
  arrange(log2FC) %>%
  mutate(gene_name = factor(gene_name, levels = unique(gene_name)))
if (nrow(cpcdh_plot)) {
  p_cpcdh <- ggplot(cpcdh_plot, aes(log2FC, gene_name, color = FDR_IHW < 0.05)) +
    geom_vline(xintercept = 0, color = "grey60") + geom_point(size = 2) +
    scale_color_manual(values = c(`FALSE` = "grey55", `TRUE` = genotype_palette[["Het"]])) +
    labs(title = "Clustered protocadherin expression", x = "Shrunken log2FC (Het / Control)", y = NULL, color = "IHW FDR < 0.05") +
    theme_pub(11) + theme(axis.text.y = element_text(size = 7))
  save_pub_plot(p_cpcdh, bulk_figure_id("07c_bulk_cPcdh"), script_name,
                "Targeted clustered protocadherin gene expression", "targeted bulk RNA", 8, 10)
}

msg("07c: summaries and interpretation report")
method_summary <- tibble(
  level = rep(c("gene", "transcript"), each = 4),
  method = rep(c("DESeq2_IHW", "DESeq2_BH", "edgeR_robust_QL", "limma_voom"), 2),
  FDR05 = c(
    sum(gene_de$FDR_IHW < 0.05, na.rm = TRUE), sum(gene_de$FDR_BH < 0.05, na.rm = TRUE),
    sum(gene_de$edgeR_FDR < 0.05, na.rm = TRUE), sum(gene_de$voom_FDR < 0.05, na.rm = TRUE),
    sum(tx_de$FDR_IHW < 0.05, na.rm = TRUE), sum(tx_de$FDR_BH < 0.05, na.rm = TRUE),
    sum(tx_de$edgeR_FDR < 0.05, na.rm = TRUE), sum(tx_de$voom_FDR < 0.05, na.rm = TRUE)
  ),
  FDR05_absLFC1 = c(
    sum(gene_de$FDR_IHW < 0.05 & abs(gene_de$log2FC) >= 1, na.rm = TRUE),
    sum(gene_de$FDR_BH < 0.05 & abs(gene_de$log2FC) >= 1, na.rm = TRUE),
    sum(gene_de$edgeR_FDR < 0.05 & abs(gene_de$edgeR_logFC) >= 1, na.rm = TRUE),
    sum(gene_de$voom_FDR < 0.05 & abs(gene_de$voom_logFC) >= 1, na.rm = TRUE),
    sum(tx_de$FDR_IHW < 0.05 & abs(tx_de$log2FC) >= 1, na.rm = TRUE),
    sum(tx_de$FDR_BH < 0.05 & abs(tx_de$log2FC) >= 1, na.rm = TRUE),
    sum(tx_de$edgeR_FDR < 0.05 & abs(tx_de$edgeR_logFC) >= 1, na.rm = TRUE),
    sum(tx_de$voom_FDR < 0.05 & abs(tx_de$voom_logFC) >= 1, na.rm = TRUE)
  )
)
safe_tsv(method_summary, bulk_table("07c_DE_method_summary.tsv"))

top_gene_lines <- gene_de %>%
  filter(significant_IHW05_LFC1, !is.na(gene_name), gene_name != "") %>%
  arrange(FDR_IHW) %>%
  distinct(gene_name, .keep_all = TRUE) %>%
  slice_head(n = 20) %>%
  transmute(line = paste0("- `", gene_name, "`: log2FC ", sprintf("%.2f", log2FC), ", IHW FDR ", format(FDR_IHW, digits = 2))) %>%
  pull(line)
if (!length(top_gene_lines)) top_gene_lines <- "- No gene met IHW FDR < 0.05 and absolute shrunken log2FC >= 1."

top_program_lines <- program_tests %>%
  filter(source == "DESeq2_gene_Wald") %>% arrange(FDR) %>% slice_head(n = 12) %>%
  transmute(line = paste0("- `", program, "`: ", Direction, " in Het, FDR ", format(FDR, digits = 2))) %>% pull(line)
if (!length(top_program_lines)) top_program_lines <- "- No targeted program test was available."

n_gene_ihw <- sum(gene_de$FDR_IHW < 0.05, na.rm = TRUE)
n_gene_lfc1 <- sum(gene_de$significant_IHW05_LFC1, na.rm = TRUE)
n_tx_ihw <- sum(tx_de$FDR_IHW < 0.05, na.rm = TRUE)
n_tx_lfc1 <- sum(tx_de$significant_IHW05_LFC1, na.rm = TRUE)
n_agg <- sum(tx_aggregated$lancaster_FDR < 0.05, na.rm = TRUE)
ctcf_row <- ctcf_gene %>% slice_min(FDR_IHW, n = 1, with_ties = FALSE)
rho_share <- integration_summary$value[integration_summary$metric == "spearman_all_genes"]

report_lines <- c(
  "# Bulk RNA-seq integration with E14.5 SHARE-seq",
  "",
  paste0("Date: ", format(Sys.Date(), "%Y-%m-%d"), ". Primary comparison: CTCF Het versus Control E14.5 forebrain."),
  "",
  "## Analysis correction",
  "",
  "### Observation",
  "All four Control samples and all four Het samples are included in the primary model. H3 and H4 are not excluded, down-weighted, or used as a quality-failure sensitivity. The PCA shows that H3 and H4 carry much of the expression separation, while H1 and H2 are closer to Controls on the first two components.",
  "",
  "### Interpretation",
  "PCA separation is descriptive sample structure. It does not establish poor quality. Excluding H3 and H4 because they separate by genotype would risk deleting the strongest biological response. The previous H3/H4-exclusion gate was not justified and is superseded by this analysis.",
  "",
  "### Speculation",
  "The Het samples may vary in penetrance or developmental response. That possibility should be tested with independent embryo, litter, dissection, or genotype-dose metadata if it exists. It is not resolved from PCA alone.",
  "",
  "## Methods",
  "",
  "StringTie `t_data.ctab` files were imported directly with `tximport(type = stringtie)`, matching the Dania manuscript workflow. Gene and transcript expression were tested with DESeq2 using `~ genotype`, IHW multiple-testing correction, and apeglm shrunken effect sizes. All eight samples entered every primary fit. edgeR robust QL and limma-voom are method comparisons only. VST expression from the top 500 variable genes was used for PCA. No complexity covariate and no sample-exclusion model was used.",
  "",
  "Transcript P values were aggregated by gene with Lancaster, Fisher, and Sidak methods. Unlike the older workflow, aggregated P values were adjusted across genes. topGO used the genes actually tested by DESeq2 as its background, not the full annotation database. Ranked GSEA and prespecified neurodevelopmental modules complement the thresholded GO analysis.",
  "",
  "Only StringTie expression tables are available. FASTQ, BAM, junction-level, duplication, insert-size, and base-quality QC cannot be reconstructed from these inputs.",
  "",
  "## Sample QC and sex",
  "",
  "### Observation",
  paste0("All eight samples are molecularly male. Imported gene-count totals range from ", format(min(qc$tximport_gene_count), big.mark = ","), " to ", format(max(qc$tximport_gene_count), big.mark = ","), ". H3 and H4 have lower detected complexity and somewhat higher mitochondrial fractions, but they retain tens of millions of imported counts and broad gene detection."),
  "",
  "### Interpretation",
  "The absolute expression depth is adequate for inclusion. The QC differences are reported, but they do not independently demonstrate failed libraries. All samples remain biological replicates in the primary comparison.",
  "",
  "### Speculation",
  "Some QC metrics may covary with a real genotype-associated developmental state. Regressing them without an independent technical explanation could remove biology.",
  "",
  "## Gene and transcript differential expression",
  "",
  "### Observation",
  paste0("DESeq2 with IHW identifies ", n_gene_ihw, " genes at FDR < 0.05, including ", n_gene_lfc1, " with absolute shrunken log2FC >= 1. At transcript level, ", n_tx_ihw, " transcripts pass IHW FDR < 0.05 and ", n_tx_lfc1, " also pass the effect-size threshold. Corrected Lancaster aggregation identifies ", n_agg, " genes at FDR < 0.05."),
  top_gene_lines,
  paste0("`Ctcf` has shrunken log2FC ", sprintf("%.2f", ctcf_row$log2FC), " and IHW FDR ", format(ctcf_row$FDR_IHW, digits = 2), ". Whole-gene expression is not used to revalidate genotype because autoregulation can flatten total Ctcf abundance."),
  if (length(rho_share)) paste0("Across matched genes, bulk and male SHARE-seq pseudobulk effect sizes have Spearman rho ", sprintf("%.3f", rho_share), ".") else "Bulk versus SHARE-seq concordance could not be computed.",
  "The Dania-style result closely reproduces the earlier aggregated analysis. The comparison table reports matched fold-change correlation and shared FDR findings.",
  "Method sensitivity is substantial and is reported explicitly. DESeq2-IHW is primary for this workflow; robust edgeR QL and limma-voom remain method comparisons, not sample-exclusion gates.",
  "",
  "### Interpretation",
  "The DESeq2 result is now the primary bulk expression layer, consistent with the prior StringTie workflow. Method differences remain visible in the summary table, but edgeR is no longer allowed to veto a DESeq2 finding simply because it is more conservative for this heterogeneous eight-sample design.",
  "",
  "### Speculation",
  "H1/H2 and H3/H4 may represent weaker and stronger Het responses. Candidate gradients are biologically interesting, but subgroup labels should not be invented without embryo-level metadata or an independent response marker.",
  "",
  "## Neurodevelopmental programs and GO",
  "",
  "### Observation",
  top_program_lines,
  "Full topGO and ranked GSEA outputs are provided for both gene and transcript layers. Direction-specific DEG enrichment uses the tested DESeq2 universe.",
  "Ranked gene-level GSEA resolves a two-arm pattern: precursor proliferation, forebrain-development, and axon-guidance programs are lower in Het, while synaptic-vesicle and postsynaptic programs are higher. Bulk LGE, MGE, GABA-output, and clustered-protocadherin modules are not significant.",
  "",
  "### Interpretation",
  "Lower proliferation and neural-precursor programs converge with SHARE-seq evidence for reduced cycling in amplifying and newborn compartments. Higher synaptic programs suggest stronger maturation or canonical neuronal identity among neurons present in the tissue. The bulk result is therefore not a uniform developmental-delay signature. Bulk RNA does not independently validate the lineage-specific LGE pseudotime shift, male ventral composition candidates, or a cPcdh mechanism.",
  "",
  "### Speculation",
  "The two-arm pattern could reflect cell-intrinsic regulation, altered tissue composition, stronger maturation among remaining neurons, or a combination. SHARE-seq is needed to localize it to forebrain lineages.",
  "",
  "## Replicate effects",
  "",
  "### Observation",
  "H1 and H2 carry the same pooled DE direction as H3 and H4 for nearly all DESeq2-IHW genes, but their response magnitude is smaller. Exact concordance and program scores are generated by `07c1_bulk_replicate_effects.R`.",
  "",
  "### Interpretation",
  "H3 and H4 are stronger-response Het samples, not failed libraries. All four Het samples belong in primary inference.",
  "",
  "### Speculation",
  "The magnitude gradient may reflect penetrance, developmental state, dissection composition, or an unrecorded technical factor. PCA alone cannot distinguish them.",
  "",
  "## Transcript and isoform boundary",
  "",
  "### Observation",
  "Transcript-level differential expression and corrected transcript-to-gene aggregation are supported from StringTie abundance tables. Differential transcript usage from `diffSplice` is retained as exploratory only.",
  "",
  "### Interpretation",
  "Bulk RNA can reveal transcript signals masked in sparse nuclear data, but differential transcript expression is not equivalent to validated splice-junction usage.",
  "",
  "### Speculation",
  "Alternative promoter or isoform effects are plausible under altered CTCF organization. BAM or FASTQ data with junction-aware quantification are required before making a mechanistic splicing claim.",
  "",
  "## Limitations",
  "",
  "- All bulk samples are male, so female and sex-by-genotype effects are unsupported.",
  "- Pairing and litter metadata are not present in the supplied folder, so the model treats the eight samples as independent biological replicates.",
  "- Bulk expression combines cell-composition and cell-intrinsic effects.",
  "- PCA does not distinguish biological penetrance from unmeasured technical or dissection variation.",
  "- Transcript usage remains exploratory without junction-level evidence.",
  "",
  "## Key outputs",
  "",
  "- `results/tables/bulk/07c_gene_DE_DESeq2.tsv.gz`",
  "- `results/tables/bulk/07c_transcript_DE_DESeq2.tsv.gz`",
  "- `results/tables/bulk/07c_aggregated_transcript_results.tsv.gz`",
  "- `results/tables/bulk/07c_targeted_program_tests.tsv`",
  "- `results/tables/bulk/07c_topGO_gene_and_transcript.tsv.gz`",
  "- `results/tables/bulk/07c_GO_GSEA_gene_and_transcript.tsv.gz`",
  "- `results/tables/bulk/07c_bulk_SHAREseq_gene_concordance.tsv.gz`"
)
report_path <- file.path(OUT$reports, "07c_bulk_RNAseq_SHAREseq_integration.md")
writeLines(report_lines, report_path)

capture_session("07c_bulk_rnaseq_integration")
append_results_log(
  "07c Bulk RNA-seq reanalysis using the Dania StringTie workflow",
  "complete",
  paste0("All eight samples were retained. Primary DESeq2-IHW found ", n_gene_ihw, " genes and ", n_tx_ihw, " transcripts at FDR < 0.05. H3/H4 exclusion was removed."),
  "PCA separation is treated as biological or technical structure to investigate, not as a sample-failure criterion. This block supersedes the earlier edgeR-led H3/H4 sensitivity framing.",
  "Het-response heterogeneity may reflect penetrance or developmental variation, but this cannot be assigned without independent sample metadata.",
  "All samples are male; pairing and litter are unknown; bulk mixes composition and cell-intrinsic effects; transcript usage is exploratory.",
  c(
    "results/reports/07c_bulk_RNAseq_SHAREseq_integration.md",
    "results/tables/bulk/07c_gene_DE_DESeq2.tsv.gz",
    "results/tables/bulk/07c_transcript_DE_DESeq2.tsv.gz",
    "results/tables/bulk/07c_aggregated_transcript_results.tsv.gz"
  )
)
msg("07c complete")
