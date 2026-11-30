#!/usr/bin/env Rscript
# Two-litter sample-unit analysis of proliferation and death/stress RNA programs.
#
# This script corrects the older proliferation analysis by restricting RNA to
# A_Run2 and B_prevRep1 and by restricting the biological question to the four
# proliferating populations. It retains the original curated scores and the
# original sample-unit linear-model framework.
#
# Primary inference:
#   sample-unit endpoint ~ litter + sex + zygosity
# The zygosityHet coefficient is the common Het versus Control effect adjusted
# for litter and sex. There are eight sample units for each displayed endpoint.
#
# Sensitivity analyses:
#   sample-unit endpoint ~ litter + zygosity, separately by sex
#   sample-unit endpoint ~ litter + sex * zygosity, interaction model
# Sex-specific models have only four sample units and one residual degree of
# freedom, so they are saved for transparency and are not the primary figure.

suppressPackageStartupMessages({
  library(Seurat)
  library(dplyr)
  library(tidyr)
  library(tibble)
  library(readr)
  library(ggplot2)
  library(forcats)
  library(patchwork)
  library(scales)
  library(stringr)
})

SCRIPT_PATH <- "study/downstream/scripts/reanalyze_AB_two_litter_proliferation_stress.R"
ROOT <- "study/downstream"
source(file.path(ROOT, "scripts", "00_setup.R"))
source(file.path(ROOT, "scripts", "00_telencephalic_display_labels.R"))

OUTROOT <- file.path(
  ROOT, "results", "telencephalic_only", "supporting_analyses",
  "proliferation_stress_two_litter"
)
FIGDIR <- file.path(OUTROOT, "figures")
TABDIR <- file.path(OUTROOT, "tables")
dir.create(FIGDIR, recursive = TRUE, showWarnings = FALSE)
dir.create(TABDIR, recursive = TRUE, showWarnings = FALSE)

set.seed(42)

USE_LITTERS <- c("A_Run2", "B_prevRep1")
MIN_CELLS_PER_SAMPLE_UNIT <- 10L
PROLIFERATING_TYPES <- c(
  "RG1",
  "RG2",
  "Dorsal IPC",
  "Ventral IPC"
)

METRIC_KEY <- tribble(
  ~metric,           ~metric_label,                         ~category,              ~metric_order,
  "cycling_fraction", "Cycling fraction",                  "Proliferation state",             1,
  "G2M_score",        "G2M module score",                  "Proliferation state",             2,
  "S_score",          "S-phase module score",              "Proliferation state",             3,
  "apoptosis",        "Apoptosis program",                 "Death/stress programs",           4,
  "p53_ddr",          "p53 / DNA-damage program",          "Death/stress programs",           5
)

message("Loading final annotated atlas")
obj <- readRDS(object_path("03_final_annotated", NULL))
md0 <- obj[[]] %>% as.data.frame()
keep_cells <- rownames(md0)[
  md0$include_primary %in% TRUE &
    md0$litter %in% USE_LITTERS &
    md0$sex %in% c("Male", "Female") &
    md0$zygosity %in% c("Control", "Het")
]
obj <- subset(obj, cells = keep_cells)
DefaultAssay(obj) <- "SCT"
present <- rownames(obj)
message("A+B primary atlas cells: ", ncol(obj))

# Curated gene panels copied unchanged from the original proliferation script.
s_genes_declared <- c(
  "Mcm2", "Mcm3", "Mcm4", "Mcm5", "Mcm6", "Mcm7", "Pcna", "Rrm1",
  "Rrm2", "Tyms", "Cdc6", "Cdc45", "Gins2", "Slbp", "Cdca7", "Hells",
  "Uhrf1", "Dhfr", "Fen1", "Gmnn", "Clspn", "Chaf1b", "Wdr76", "Ung",
  "E2f1"
)
g2m_genes_declared <- c(
  "Mki67", "Top2a", "Ccnb1", "Ccnb2", "Cdk1", "Cks2", "Bub1", "Bub1b",
  "Aurka", "Aurkb", "Birc5", "Cenpa", "Cenpe", "Cenpf", "Plk1", "Cdc20",
  "Ttk", "Kif11", "Kif23", "Kif2c", "Hmgb2", "Tpx2", "Ube2c", "Nusap1",
  "Anln", "Cdca3", "Cdca8", "Ndc80", "Ckap2", "Tacc3", "Gtse1", "Ect2",
  "Hmmr"
)
programs <- list(
  apoptosis = c(
    "Casp3", "Casp8", "Casp9", "Casp7", "Bax", "Bak1", "Bbc3", "Pmaip1",
    "Apaf1", "Bcl2l11", "Bid", "Bok", "Diablo", "Cycs", "Aifm1", "Bnip3",
    "Bnip3l"
  ),
  p53_ddr = c(
    "Trp53", "Cdkn1a", "Mdm2", "Gadd45a", "Gadd45b", "Gadd45g", "Bax",
    "Bbc3", "Pmaip1", "Ccng1", "Sesn1", "Sesn2", "Phlda3", "Eda2r",
    "Zmat3", "Ei24", "Aen", "Trp53inp1", "Btg2"
  )
)

s_genes <- intersect(s_genes_declared, present)
g2m_genes <- intersect(g2m_genes_declared, present)
if (length(s_genes) < 3 || length(g2m_genes) < 3) {
  stop("Insufficient S-phase or G2M genes for CellCycleScoring.")
}

message("Scoring cell-cycle state")
obj <- CellCycleScoring(
  obj,
  s.features = s_genes,
  g2m.features = g2m_genes,
  set.ident = FALSE
)
obj$cycling <- as.integer(obj$Phase != "G1")

coverage_rows <- list(
  tibble(
    program = "S phase",
    genes_used = length(s_genes),
    genes_declared = length(s_genes_declared),
    missing_genes = paste(setdiff(s_genes_declared, present), collapse = ",")
  ),
  tibble(
    program = "G2M",
    genes_used = length(g2m_genes),
    genes_declared = length(g2m_genes_declared),
    missing_genes = paste(setdiff(g2m_genes_declared, present), collapse = ",")
  )
)

message("Scoring apoptosis and p53/DDR programs")
for (nm in names(programs)) {
  genes_used <- intersect(programs[[nm]], present)
  if (length(genes_used) < 3) stop("Insufficient genes for program: ", nm)
  score <- AddModuleScore(
    obj,
    features = list(genes_used),
    name = paste0("score_", nm, "_"),
    nbin = 20,
    ctrl = 50,
    seed = 42,
    assay = "SCT"
  )[[paste0("score_", nm, "_1"), drop = TRUE]]
  obj[[nm]] <- score
  coverage_rows[[length(coverage_rows) + 1L]] <- tibble(
    program = nm,
    genes_used = length(genes_used),
    genes_declared = length(programs[[nm]]),
    missing_genes = paste(setdiff(programs[[nm]], present), collapse = ",")
  )
}

program_coverage <- bind_rows(coverage_rows)
write_tsv(
  program_coverage,
  file.path(TABDIR, "two_litter_program_gene_coverage.tsv")
)

md <- obj[[]] %>% as.data.frame() %>% rownames_to_column("cell")
rm(obj)
gc(verbose = FALSE)

analysis_cells <- md %>%
  filter(umap_label %in% PROLIFERATING_TYPES) %>%
  mutate(
    litter = factor(litter, levels = USE_LITTERS),
    sex = factor(sex, levels = c("Male", "Female")),
    zygosity = factor(zygosity, levels = c("Control", "Het"))
  )

sample_units <- analysis_cells %>%
  group_by(umap_label, litter, sex, zygosity, sample_unit) %>%
  summarise(
    cells = n(),
    cycling_fraction = mean(cycling, na.rm = TRUE),
    G2M_score = mean(G2M.Score, na.rm = TRUE),
    S_score = mean(S.Score, na.rm = TRUE),
    apoptosis = mean(apoptosis, na.rm = TRUE),
    p53_ddr = mean(p53_ddr, na.rm = TRUE),
    .groups = "drop"
  ) %>%
  filter(cells >= MIN_CELLS_PER_SAMPLE_UNIT)

unit_check <- sample_units %>% count(umap_label, name = "n_units")
if (nrow(unit_check) != length(PROLIFERATING_TYPES) ||
    any(unit_check$n_units != 8L)) {
  print(unit_check)
  stop("Each proliferating population must have exactly eight A+B sample units.")
}

write_tsv(
  sample_units,
  file.path(TABDIR, "two_litter_sample_unit_endpoint_values.tsv")
)

sample_long <- sample_units %>%
  pivot_longer(
    cols = all_of(METRIC_KEY$metric),
    names_to = "metric",
    values_to = "value"
  ) %>%
  left_join(METRIC_KEY, by = "metric")

fit_one <- function(dat, formula_text, coefficient) {
  dat <- dat %>%
    mutate(
      litter = factor(litter, levels = USE_LITTERS),
      sex = factor(sex, levels = c("Male", "Female")),
      zygosity = factor(zygosity, levels = c("Control", "Het"))
    )
  design <- model.matrix(as.formula(formula_text), data = dat)
  if (!coefficient %in% colnames(design)) {
    return(tibble(
      estimate = NA_real_, se = NA_real_, ci_lo = NA_real_, ci_hi = NA_real_,
      p_value = NA_real_, residual_sigma = NA_real_, residual_df = NA_integer_,
      status = "coefficient_missing"
    ))
  }
  fit <- lm.fit(design, dat$value)
  residual_df <- nrow(design) - fit$rank
  if (residual_df <= 0L) {
    return(tibble(
      estimate = NA_real_, se = NA_real_, ci_lo = NA_real_, ci_hi = NA_real_,
      p_value = NA_real_, residual_sigma = NA_real_, residual_df = residual_df,
      status = "no_residual_df"
    ))
  }
  sigma2 <- sum(fit$residuals^2) / residual_df
  vcov_beta <- chol2inv(qr.R(fit$qr)) * sigma2
  idx <- match(coefficient, colnames(design))
  estimate <- unname(fit$coefficients[idx])
  se <- sqrt(vcov_beta[idx, idx])
  t_value <- estimate / se
  critical <- qt(0.975, residual_df)
  tibble(
    estimate = estimate,
    se = se,
    ci_lo = estimate - critical * se,
    ci_hi = estimate + critical * se,
    p_value = 2 * pt(abs(t_value), df = residual_df, lower.tail = FALSE),
    residual_sigma = sqrt(sigma2),
    residual_df = residual_df,
    status = "tested"
  )
}

fit_grid <- function(dat, model_id, model_label, formula_text, coefficient) {
  dat %>%
    group_by(umap_label, metric, metric_label, category, metric_order) %>%
    group_modify(~ fit_one(.x, formula_text, coefficient)) %>%
    ungroup() %>%
    mutate(
      model_id = model_id,
      model_label = model_label,
      formula = formula_text,
      coefficient = coefficient,
      n_units = if_else(
        model_id %in% c("female", "male"), 4L, 8L
      ),
      n_litters = 2L
    )
}

message("Fitting A+B sample-unit models")
common_effect <- fit_grid(
  sample_long,
  "common_effect",
  "All sexes, common genotype effect",
  "value ~ litter + sex + zygosity",
  "zygosityHet"
)

interaction <- fit_grid(
  sample_long,
  "sex_by_genotype",
  "Sex by genotype interaction",
  "value ~ litter + sex * zygosity",
  "sexFemale:zygosityHet"
)

female <- fit_grid(
  sample_long %>% filter(sex == "Female"),
  "female",
  "Female",
  "value ~ litter + zygosity",
  "zygosityHet"
)

male <- fit_grid(
  sample_long %>% filter(sex == "Male"),
  "male",
  "Male",
  "value ~ litter + zygosity",
  "zygosityHet"
)

model_results <- bind_rows(common_effect, interaction, female, male) %>%
  group_by(model_id) %>%
  mutate(BH_FDR_global20 = p.adjust(p_value, method = "BH")) %>%
  ungroup() %>%
  group_by(model_id, metric) %>%
  mutate(BH_FDR_within_metric4 = p.adjust(p_value, method = "BH")) %>%
  ungroup() %>%
  mutate(
    primary_FDR_significant = !is.na(BH_FDR_global20) & BH_FDR_global20 < 0.05,
    standardized_effect = estimate / residual_sigma,
    celltype_order = match(umap_label, PROLIFERATING_TYPES)
  ) %>%
  arrange(model_id, metric_order, celltype_order)

write_tsv(
  model_results,
  file.path(TABDIR, "two_litter_sample_unit_model_results.tsv")
)

# Literal within-litter and within-sex Control centering. Control sample units
# become zero and the corresponding Het value becomes the paired genotype
# difference for that litter and sex. In this complete balanced design, the mean
# of the four centered Het effects equals the zygosity coefficient from the
# additive litter- and sex-adjusted model.
centered_sample_units <- sample_long %>%
  group_by(umap_label, metric, metric_label, category, metric_order, litter, sex) %>%
  mutate(
    control_baseline = value[zygosity == "Control"][1],
    within_litter_sex_centered = value - control_baseline
  ) %>%
  ungroup() %>%
  arrange(metric_order, umap_label, litter, sex, zygosity)

write_tsv(
  centered_sample_units,
  file.path(TABDIR, "two_litter_control_centered_sample_unit_values.tsv")
)

litter_sex_deltas <- centered_sample_units %>%
  filter(zygosity == "Het") %>%
  transmute(
    umap_label, metric, metric_label, category, metric_order,
    litter, sex,
    control_sample_unit = NA_character_,
    het_sample_unit = as.character(sample_unit),
    control_baseline,
    het_value = value,
    delta_Het_minus_Control = within_litter_sex_centered,
    het_cells = cells
  ) %>%
  left_join(
    centered_sample_units %>%
      filter(zygosity == "Control") %>%
      transmute(
        umap_label, metric, litter, sex,
        control_sample_unit_join = as.character(sample_unit),
        control_cells = cells
      ),
    by = c("umap_label", "metric", "litter", "sex")
  ) %>%
  mutate(control_sample_unit = control_sample_unit_join) %>%
  select(-control_sample_unit_join) %>%
  arrange(metric_order, umap_label, litter, sex)

write_tsv(
  litter_sex_deltas,
  file.path(TABDIR, "two_litter_per_litter_sex_deltas.tsv")
)

centering_equivalence <- litter_sex_deltas %>%
  group_by(umap_label, metric, metric_label, category, metric_order) %>%
  summarise(
    mean_centered_delta = mean(delta_Het_minus_Control),
    .groups = "drop"
  ) %>%
  left_join(
    model_results %>%
      filter(model_id == "common_effect") %>%
      select(umap_label, metric, model_coefficient = estimate),
    by = c("umap_label", "metric")
  ) %>%
  mutate(absolute_difference = abs(mean_centered_delta - model_coefficient))

if (max(centering_equivalence$absolute_difference, na.rm = TRUE) > 1e-10) {
  stop("Within-litter centered means do not match the adjusted common-effect coefficients.")
}

write_tsv(
  centering_equivalence,
  file.path(TABDIR, "two_litter_centering_model_equivalence.tsv")
)

# Targeted cell-cycle GO sensitivity from the existing A+B litter-covariate
# cell-level GSEA. This is not rerun here and is not the primary inference.
GSEA_INPUT <- file.path(
  ROOT, "results", "telencephalic_only", "tables",
  "25_litter_covariate_GSEA.tsv"
)
if (!file.exists(GSEA_INPUT)) stop("Missing GSEA input: ", GSEA_INPUT)
gsea <- suppressMessages(read_tsv(GSEA_INPUT, show_col_types = FALSE)) %>%
  mutate(scope = relabel_telencephalic_exact(scope))

go_programs <- tribble(
  ~pathway,    ~program_label,             ~program_order,
  "GO:0006260", "DNA replication",                    1,
  "GO:0000082", "G1/S transition",                    2,
  "GO:0000086", "G2/M transition",                    3,
  "GO:0007059", "Chromosome segregation",             4,
  "GO:0140014", "Mitotic nuclear division",            5
)

scope_key <- tribble(
  ~scope,                              ~celltype_label,             ~celltype_order,
  "RG1",                              "RG1",                                     1,
  "RG2",                              "RG2",                                     2,
  "Dorsal IPC",                       "Dorsal IPC",                              3,
  "Ventral IPC",                      "Ventral IPC",                             4
)

lens_key <- tribble(
  ~lens,     ~lens_label,                         ~lens_order,
  "Female", "Female",                                     1,
  "Male",   "Male",                                       2,
  "All",    "All cells, sex-adjusted",                    3
)

gsea_values <- crossing(
  pathway = go_programs$pathway,
  scope = scope_key$scope,
  lens = lens_key$lens
) %>%
  left_join(
    gsea %>%
      filter(
        pathway %in% go_programs$pathway,
        scope %in% scope_key$scope,
        lens %in% lens_key$lens
      ) %>%
      select(pathway, scope, lens, source_name = name, NES, pval, padj, size),
    by = c("pathway", "scope", "lens")
  ) %>%
  left_join(go_programs, by = "pathway") %>%
  left_join(scope_key, by = "scope") %>%
  left_join(lens_key, by = "lens") %>%
  mutate(significant = !is.na(padj) & padj < 0.05) %>%
  arrange(lens_order, program_order, celltype_order)

if (nrow(gsea_values) != 60L || any(is.na(gsea_values$NES))) {
  stop("Expected 60 complete targeted GSEA values.")
}

write_tsv(
  gsea_values,
  file.path(TABDIR, "canonical_cell_cycle_GO_GSEA_sensitivity_values.tsv")
)

# ------------------------------- Plots -------------------------------

primary_min_fdr <- min(
  model_results$BH_FDR_global20[model_results$model_id == "common_effect"],
  na.rm = TRUE
)
primary_n_sig <- sum(
  model_results$primary_FDR_significant[model_results$model_id == "common_effect"],
  na.rm = TRUE
)

main_title <- if (primary_n_sig == 0L) {
  "No FDR-supported proliferation or stress-program shift in four proliferating populations"
} else {
  "Two-litter sample-unit effects across proliferation and stress-associated RNA programs"
}

save_both <- function(plot, stem, width, height) {
  ggsave(
    file.path(FIGDIR, paste0(stem, ".png")), plot,
    width = width, height = height, dpi = 300, bg = "white", limitsize = FALSE
  )
  ggsave(
    file.path(FIGDIR, paste0(stem, ".pdf")), plot,
    width = width, height = height, bg = "white", device = cairo_pdf,
    limitsize = FALSE
  )
}

category_levels <- c("Proliferation state", "Death/stress programs")
heatmap_values <- model_results %>%
  filter(model_id == "common_effect") %>%
  mutate(
    umap_label = factor(umap_label, levels = rev(PROLIFERATING_TYPES)),
    metric_label = factor(metric_label, levels = METRIC_KEY$metric_label),
    category = factor(category, levels = category_levels),
    effect_label = sprintf("%+.2f", standardized_effect),
    label_color = if_else(abs(standardized_effect) >= 1.15, "white", "#111827")
  )

effect_heatmap <- ggplot(
  heatmap_values,
  aes(metric_label, umap_label, fill = standardized_effect)
) +
  geom_tile(color = "white", linewidth = 1.25) +
  geom_text(aes(label = effect_label, color = label_color), size = 4.0) +
  facet_grid(cols = vars(category), scales = "free_x", space = "free_x") +
  scale_fill_gradient2(
    low = "#2166AC", mid = "#F7F7F7", high = "#B2182B",
    midpoint = 0, limits = c(-2.5, 2.5), oob = squish,
    name = "Adjusted standardized effect\nHet vs Control"
  ) +
  scale_color_identity() +
  guides(
    fill = guide_colorbar(
      order = 1, title.position = "top",
      barwidth = grid::unit(4.3, "cm"),
      barheight = grid::unit(0.36, "cm")
    )
  ) +
  labs(
    title = main_title,
    subtitle = paste0(
      "A_Run2 + B_prevRep1 sample units. Control-centered within each litter and sex; ",
      "equivalent common-effect model adjusts litter and sex."
    ),
    x = NULL,
    y = NULL,
    caption = paste0(
      "Tile color and number = adjusted effect divided by model residual SD. ",
      "BH correction across 20 pre-specified cell-type by endpoint tests; minimum q = ",
      formatC(primary_min_fdr, digits = 2, format = "f"), ".\n",
      "Eight sample units per endpoint, but only two litter blocks. The null is informative and does not establish biological equivalence."
    )
  ) +
  theme_minimal(base_size = 12, base_family = "sans") +
  theme(
    plot.title = element_text(
      face = "bold", size = 18, color = "#102A56", margin = margin(b = 7)
    ),
    plot.subtitle = element_text(
      size = 10.2, color = "#374151", margin = margin(b = 12)
    ),
    plot.caption = element_text(
      size = 8.4, color = "#4B5563", hjust = 0, lineheight = 1.05,
      margin = margin(t = 10)
    ),
    axis.text.x = element_text(
      size = 10, color = "#111827", angle = 18, hjust = 1
    ),
    axis.text.y = element_text(size = 10.8, color = "#111827"),
    axis.ticks = element_blank(),
    panel.grid = element_blank(),
    panel.spacing.x = grid::unit(0.8, "lines"),
    strip.background = element_rect(fill = "#E8EEF7", color = NA),
    strip.text = element_text(
      face = "bold", size = 11, color = "#102A56",
      margin = margin(t = 6, b = 6)
    ),
    legend.position = "bottom",
    legend.title = element_text(face = "bold", size = 9.2),
    legend.text = element_text(size = 9),
    plot.margin = margin(15, 18, 10, 16)
  )

if (primary_n_sig > 0L) {
  effect_heatmap <- effect_heatmap +
    geom_point(
      data = heatmap_values %>% filter(primary_FDR_significant),
      aes(shape = "BH FDR < 0.05"),
      size = 3.3, stroke = 0.6, fill = "white", color = "#111827"
    ) +
    scale_shape_manual(values = c("BH FDR < 0.05" = 21), name = NULL) +
    guides(shape = guide_legend(order = 2, override.aes = list(size = 3.4)))
}

save_both(
  effect_heatmap,
  "A_B_two_litter_adjusted_effect_heatmap",
  13.333, 7.5
)

# Raw centered sample-unit differences. Every point is one within-litter,
# within-sex Het minus Control contrast. This provides the transparent biological
# replicate view behind the compact heatmap.
raw_delta_values <- litter_sex_deltas %>%
  mutate(
    umap_label = factor(umap_label, levels = PROLIFERATING_TYPES),
    metric_label = factor(metric_label, levels = METRIC_KEY$metric_label),
    delta_plot = if_else(
      metric == "cycling_fraction",
      delta_Het_minus_Control * 100,
      delta_Het_minus_Control
    ),
    litter_label = recode(
      as.character(litter),
      A_Run2 = "Run2 (A)",
      B_prevRep1 = "prevRep1 (B)"
    )
  )

raw_delta_plot <- ggplot(
  raw_delta_values,
  aes(umap_label, delta_plot, color = sex, shape = litter_label)
) +
  geom_hline(yintercept = 0, linetype = "dashed", color = "#9CA3AF") +
  stat_summary(
    aes(group = umap_label),
    fun = mean, fun.min = mean, fun.max = mean,
    geom = "crossbar", width = 0.55, linewidth = 0.65,
    color = "#111827"
  ) +
  geom_point(
    size = 3.1, stroke = 0.75, fill = "white",
    position = position_jitter(width = 0.06, height = 0, seed = 42)
  ) +
  facet_wrap(~ metric_label, ncol = 3, scales = "free_y") +
  scale_color_manual(values = c(Male = "#2B8CBE", Female = "#DE2D7F"), name = NULL) +
  scale_shape_manual(values = c("Run2 (A)" = 21, "prevRep1 (B)" = 24), name = NULL) +
  labs(
    title = "Within-litter centered effects expose the four matched contrasts per endpoint",
    subtitle = paste0(
      "Each point is one Het minus Control difference within a litter and sex. ",
      "Black bars are the four-contrast means used by the balanced common-effect model."
    ),
    x = NULL,
    y = "Within-litter Het minus Control difference",
    caption = paste0(
      "Cycling fraction is shown in percentage points; module scores use their original relative units. ",
      "This panel displays raw sample-unit contrasts without cell-level p-values."
    )
  ) +
  theme_minimal(base_size = 11, base_family = "sans") +
  theme(
    plot.title = element_text(
      face = "bold", size = 17, color = "#102A56", margin = margin(b = 6)
    ),
    plot.subtitle = element_text(
      size = 9.8, color = "#374151", margin = margin(b = 10)
    ),
    plot.caption = element_text(
      size = 8.2, color = "#4B5563", hjust = 0, lineheight = 1.05,
      margin = margin(t = 9)
    ),
    axis.title.y = element_text(size = 9.5, color = "#111827"),
    axis.text.x = element_text(
      size = 8.0, color = "#111827", angle = 25, hjust = 1
    ),
    axis.text.y = element_text(size = 8.5, color = "#111827"),
    panel.grid.major.x = element_blank(),
    panel.grid.minor = element_blank(),
    strip.background = element_rect(fill = "#E8EEF7", color = NA),
    strip.text = element_text(face = "bold", size = 9.6, color = "#102A56"),
    legend.position = "bottom",
    legend.box = "horizontal",
    legend.text = element_text(size = 9),
    plot.margin = margin(14, 16, 10, 14)
  )

save_both(
  raw_delta_plot,
  "A_B_within_litter_centered_raw_differences",
  13.333, 8.0
)

gsea_plot_values <- gsea_values %>%
  mutate(
    program_label = factor(program_label, levels = rev(go_programs$program_label)),
    celltype_label = factor(celltype_label, levels = scope_key$celltype_label),
    lens_label = factor(lens_label, levels = lens_key$lens_label)
  )

gsea_plot <- ggplot(
  gsea_plot_values,
  aes(celltype_label, program_label, fill = NES)
) +
  geom_tile(color = "white", linewidth = 1.0) +
  geom_point(
    data = gsea_plot_values %>% filter(significant),
    aes(shape = "BH FDR < 0.05"),
    size = 2.8, stroke = 0.55, fill = "white", color = "#111827"
  ) +
  facet_wrap(~ lens_label, nrow = 1) +
  scale_fill_gradient2(
    low = "#2166AC", mid = "#F7F7F7", high = "#B2182B",
    midpoint = 0, limits = c(-2.6, 2.6), oob = squish,
    name = "GSEA NES\nHet vs Control"
  ) +
  scale_shape_manual(values = c("BH FDR < 0.05" = 21), name = NULL) +
  guides(
    fill = guide_colorbar(
      order = 1, title.position = "top",
      barwidth = grid::unit(4.0, "cm"),
      barheight = grid::unit(0.35, "cm")
    ),
    shape = guide_legend(order = 2, override.aes = list(size = 3.2))
  ) +
  labs(
    title = "Canonical cell-cycle GSEA is mostly null, with localized female-positive signals",
    subtitle = paste0(
      "Fixed GO:BP programs from the existing A+B litter-covariate GSEA. ",
      "This is a cell-level sensitivity layer, not direct cycling-state inference."
    ),
    x = NULL,
    y = NULL,
    caption = paste0(
      "Circles use the existing fgsea BH FDR within each cell type and lens across the full tested GO:BP collection. ",
      "The cell-level gene-ranking model is pseudoreplicated despite litter adjustment."
    )
  ) +
  theme_minimal(base_size = 11, base_family = "sans") +
  theme(
    plot.title = element_text(
      face = "bold", size = 17, color = "#102A56", margin = margin(b = 6)
    ),
    plot.subtitle = element_text(
      size = 9.8, color = "#374151", margin = margin(b = 10)
    ),
    plot.caption = element_text(
      size = 8.2, color = "#4B5563", hjust = 0, lineheight = 1.05,
      margin = margin(t = 9)
    ),
    axis.text.x = element_text(
      size = 8.5, color = "#111827", angle = 20, hjust = 1
    ),
    axis.text.y = element_text(size = 9.5, color = "#111827"),
    axis.ticks = element_blank(),
    panel.grid = element_blank(),
    strip.background = element_rect(fill = "#E8EEF7", color = NA),
    strip.text = element_text(face = "bold", size = 10.5, color = "#102A56"),
    legend.position = "bottom",
    legend.title = element_text(face = "bold", size = 9),
    legend.text = element_text(size = 9),
    plot.margin = margin(14, 16, 10, 14)
  )

save_both(
  gsea_plot,
  "A_B_canonical_cell_cycle_GO_GSEA_sensitivity",
  13.333, 7.5
)

# ---------------------------- Methods note ----------------------------

common_summary <- model_results %>%
  filter(model_id == "common_effect") %>%
  summarise(
    n_tests = n(),
    n_FDR05_global20 = sum(BH_FDR_global20 < 0.05, na.rm = TRUE),
    minimum_BH_FDR_global20 = min(BH_FDR_global20, na.rm = TRUE),
    n_nominal_p05 = sum(p_value < 0.05, na.rm = TRUE),
    n_CI_excludes_zero = sum(ci_lo > 0 | ci_hi < 0, na.rm = TRUE)
  )

interaction_summary <- model_results %>%
  filter(model_id == "sex_by_genotype") %>%
  summarise(
    n_tests = n(),
    n_FDR05_global20 = sum(BH_FDR_global20 < 0.05, na.rm = TRUE),
    minimum_BH_FDR_global20 = min(BH_FDR_global20, na.rm = TRUE)
  )

gsea_summary <- gsea_values %>%
  group_by(lens_label) %>%
  summarise(
    n_displayed = n(),
    n_positive = sum(NES > 0),
    n_negative = sum(NES < 0),
    n_FDR05 = sum(significant),
    .groups = "drop"
  ) %>%
  arrange(match(lens_label, lens_key$lens_label))

methods_lines <- c(
  "# Two-litter proliferation and death/stress RNA analysis",
  "",
  "## Biological question",
  "",
  "This analysis asks whether the increased representation and earlier developmental position of E14.5 Ctcf Het progenitors is accompanied by altered cycling state or by apoptosis and p53/DNA-damage-associated transcription. The analysis is restricted to the four annotated populations with substantial proliferative capacity: RG1, RG2, Dorsal IPC, and Ventral IPC.",
  "",
  "## Input and litter restriction",
  "",
  "The input was the locked `03_final_annotated.rds` atlas. Only primary cells from A_Run2 and B_prevRep1 were retained. The shallow C_prevRep2 litter used by the older proliferation script was excluded. Male and female Control and Het sample units were required in both retained litters.",
  "",
  "## RNA scores",
  "",
  "The SCT assay was used, matching the original proliferation analysis. Seurat CellCycleScoring generated S and G2M scores from the original curated mouse panels, and cells assigned to S or G2M were classified as cycling. Apoptosis and p53/DNA-damage-response scores were calculated with Seurat AddModuleScore using the original gene lists, nbin of 20, 50 control genes per bin, and random seed 42.",
  "",
  paste0("- S-phase coverage: ", program_coverage$genes_used[program_coverage$program == "S phase"], "/", program_coverage$genes_declared[program_coverage$program == "S phase"]),
  paste0("- G2M coverage: ", program_coverage$genes_used[program_coverage$program == "G2M"], "/", program_coverage$genes_declared[program_coverage$program == "G2M"]),
  paste0("- Apoptosis coverage: ", program_coverage$genes_used[program_coverage$program == "apoptosis"], "/", program_coverage$genes_declared[program_coverage$program == "apoptosis"]),
  paste0("- p53/DDR coverage: ", program_coverage$genes_used[program_coverage$program == "p53_ddr"], "/", program_coverage$genes_declared[program_coverage$program == "p53_ddr"]),
  "",
  "## Sample-unit aggregation and primary model",
  "",
  "For each cell type, litter, sex, genotype, and sample unit, the cycling fraction and mean S, G2M, apoptosis, and p53/DDR scores were calculated. Sample units with fewer than 10 cells would have been excluded; all four displayed populations retained all eight A+B sample units.",
  "",
  "The primary all-sex model was endpoint modeled as litter plus sex plus zygosity. The Ctcf Het coefficient estimates a common genotype effect adjusted for additive litter and sex differences. The model used eight sample-unit observations and four residual degrees of freedom for every endpoint. It does not treat cells as independent observations.",
  "",
  "For transparent within-litter correction, each endpoint was also centered on its matched Control sample unit within every litter and sex. This sets each Control value to zero and expresses the paired Het value as the direct within-litter, within-sex Het minus Control difference. Because the A+B design is complete and balanced, the mean of these four centered differences is numerically identical to the zygosity coefficient from the additive litter- and sex-adjusted model. The equivalence is checked by the script and saved to a dedicated audit table.",
  "",
  "The primary multiple-testing family contained 20 pre-specified tests: four cell populations by five endpoints. Benjamini-Hochberg correction was applied across all 20 tests. For comparability with the older analysis, BH FDR within each four-cell-type endpoint family was also saved but is not used for the figure symbols.",
  "",
  "## Sensitivity models",
  "",
  "Female-only and male-only models used endpoint modeled as litter plus zygosity. Each had four sample units and one residual degree of freedom, so these estimates are descriptive and underpowered. A sex-by-genotype interaction model used endpoint modeled as litter plus sex multiplied by zygosity and was corrected across the same 20 endpoints. Per-litter and per-sex Het minus Control differences are also saved without cell-level p-values.",
  "",
  "## Primary result",
  "",
  paste0("- Tests: ", common_summary$n_tests),
  paste0("- BH FDR below 0.05 across the 20-test family: ", common_summary$n_FDR05_global20),
  paste0("- Minimum BH FDR: ", formatC(common_summary$minimum_BH_FDR_global20, digits = 4, format = "f")),
  paste0("- Nominal p below 0.05: ", common_summary$n_nominal_p05),
  paste0("- Model confidence intervals excluding zero: ", common_summary$n_CI_excludes_zero),
  paste0("- Sex-by-genotype interactions at BH FDR below 0.05: ", interaction_summary$n_FDR05_global20),
  paste0("- Minimum interaction BH FDR: ", formatC(interaction_summary$minimum_BH_FDR_global20, digits = 4, format = "f")),
  "",
  "The correct interpretation is absence of FDR-supported shifts in these five direct or targeted endpoints under the two-litter sample-unit model. This is an informative null, not evidence of equivalence. With only two litters, moderate effects remain compatible with some confidence intervals.",
  "",
  "## Canonical cell-cycle GSEA sensitivity",
  "",
  "Five fixed GO:BP programs were extracted from the existing A+B litter-covariate cell-level GSEA: DNA replication, G1/S transition, G2/M transition, chromosome segregation, and mitotic nuclear division. No GSEA was rerun. Existing fgsea BH FDR values were retained; each was corrected across the full GO:BP collection within its cell type and lens.",
  "",
  apply(gsea_summary, 1, function(x) paste0("- ", x[["lens_label"]], ": ", x[["n_FDR05"]], "/", x[["n_displayed"]], " displayed terms reach BH FDR below 0.05")),
  "",
  "This GSEA layer is cell-level and pseudoreplicated. Local positive enrichment can reflect within-phase transcription, developmental state, or cell-level sensitivity and is not evidence that a larger fraction of cells is cycling. It should be used as a backup sensitivity panel, not as the primary proliferation inference.",
  "",
  "## Interpretation boundary",
  "",
  "The data support the statement that increased progenitor representation is not accompanied by an FDR-supported increase in cycling fraction or by broad activation of apoptosis or p53/DDR RNA programs. They do not prove unchanged proliferation rate, cell-cycle duration, or survival, and snRNA-seq can under-detect dying cells.",
  "",
  "## Reproducibility",
  "",
  paste0("- Script: `", SCRIPT_PATH, "`"),
  paste0("- Atlas: `", object_path("03_final_annotated", NULL), "`"),
  paste0("- Existing GSEA input: `", GSEA_INPUT, "`"),
  paste0("- Atlas MD5: `", unname(tools::md5sum(object_path("03_final_annotated", NULL))), "`"),
  paste0("- GSEA MD5: `", unname(tools::md5sum(GSEA_INPUT)), "`"),
  "",
  "## Outputs",
  "",
  paste0("- Primary adjusted-effect heatmap: `", file.path(FIGDIR, "A_B_two_litter_adjusted_effect_heatmap.png"), "`"),
  paste0("- Raw within-litter centered differences: `", file.path(FIGDIR, "A_B_within_litter_centered_raw_differences.png"), "`"),
  paste0("- GSEA sensitivity figure: `", file.path(FIGDIR, "A_B_canonical_cell_cycle_GO_GSEA_sensitivity.png"), "`"),
  paste0("- Model results: `", file.path(TABDIR, "two_litter_sample_unit_model_results.tsv"), "`"),
  paste0("- Sample-unit values: `", file.path(TABDIR, "two_litter_sample_unit_endpoint_values.tsv"), "`"),
  paste0("- Control-centered sample-unit values: `", file.path(TABDIR, "two_litter_control_centered_sample_unit_values.tsv"), "`"),
  paste0("- Per-litter sex deltas: `", file.path(TABDIR, "two_litter_per_litter_sex_deltas.tsv"), "`"),
  paste0("- Centering versus model equivalence audit: `", file.path(TABDIR, "two_litter_centering_model_equivalence.tsv"), "`"),
  paste0("- GSEA values: `", file.path(TABDIR, "canonical_cell_cycle_GO_GSEA_sensitivity_values.tsv"), "`")
)

writeLines(
  methods_lines,
  file.path(TABDIR, "two_litter_proliferation_stress_METHODS.md")
)
capture.output(
  sessionInfo(),
  file = file.path(TABDIR, "two_litter_proliferation_stress_sessionInfo.txt")
)

message("Two-litter proliferation/stress analysis complete")
message("Primary tests with global BH FDR below 0.05: ", primary_n_sig)
message("Minimum primary BH FDR: ", formatC(primary_min_fdr, digits = 4, format = "f"))
message("Output directory: ", OUTROOT)
