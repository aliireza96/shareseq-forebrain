#!/usr/bin/env Rscript

# ============================================================
# 09_config_reference_bank.R
#
# Shared Chapter 1 reference-bank configuration.
#
# This file does not run pseudotime. It defines the reference
# assets and lineage strategy that future 08/09 scripts should
# use for Chapter 1.
# ============================================================

query_profile <- trimws(tolower(Sys.getenv("E14_QUERY_PROFILE", "res07_inputa")))

default_query_mapping <- list(
  dorsal_broad = c("RG-progenitor", "IPC", "ExN"),
  dorsal_priority_labels = c(
    "Cycling pallial RG",
    "Satb2+ Eomes+ excitatory neuroblast",
    "Tbr1+ corticofugal excitatory neuron",
    "Reln+ Car10+ excitatory neuron-like"
  ),
  ventral_mge_labels = c("Lhx6+ MGE interneuron"),
  ventral_lge_labels = c("LGE/SPN-like neuron"),
  ventral_prog_labels = c("Cycling ventral inhibitory neuroblast"),
  ventral_cge_labels = c(),
  ambiguous_target_labels = c(
    "Reln+ Car10+ excitatory neuron-like",
    "Tafa1+ immature neuronal cluster",
    "Trp73+ Reln+ CR-like",
    "Agmo+ Pde4c+ ambiguous neuronal cluster"
  ),
  exclude_broad = c("Low-QC", "Non-neural"),
  exclude_fine = c(
    "Possible non-telencephalic neuronal contaminant",
    "Cycling stress-associated neuroblast-like"
  )
)

res07_inputa_query_mapping <- list(
  dorsal_broad = c("Radial Glial", "Intermediate Progenitors", "Upper-layer EN", "Deep-layer EN", "Cajal-Retzius"),
  dorsal_priority_labels = c(
    "Pallial RG",
    "Upper-layer CPN",
    "Deep-layer CPN",
    "Cortical Ips",
    "Subplate / claustrum",
    "Cajal-Retzius"
  ),
  ventral_mge_labels = c("MGE interneurons"),
  ventral_lge_labels = c("Striatal MSNs", "LGE-OB/Amyg GABA"),
  ventral_prog_labels = c("Ventral Cycling progenitors"),
  ventral_cge_labels = c("LGE-CGE border GABA"),
  ambiguous_target_labels = c("LGE-CGE border GABA", "LGE-OB/Amyg GABA", "Subplate / claustrum", "Cajal-Retzius"),
  exclude_broad = c("Meninges"),
  exclude_fine = c("Meninges / vasculature")
)

active_query_mapping <- switch(
  query_profile,
  res07_inputa = res07_inputa_query_mapping,
  default_query_mapping
)

REFBANK <- list(
  paths = list(
    root_dir = "clean_fastq_files/down_stream_analysis/v3_reconciled/results/shared_reference_bank",

    dibella_full_rds = "reference_atlases/E18p5_clean/results/dibella_dorsal_reference/DiBella_dorsal_reference_SCTintegrated.rds",
    mayer_ventral_broad_rds = "reference_atlases/E18p5_clean/results/mayer_ventral_reference/objects/mayer_GSE103983_ventral_reference_clean.rds",
    mayer_mge_rds = "reference_atlases/E18p5_clean/results/mayer_ventral_reference_mge_inspection/objects/07b_mge_only_reclustered.rds",
    mayer_mge_annotation_csv = "reference_atlases/E18p5_clean/results/mayer_ventral_reference_mge_inspection/tables/07b_MGE_cluster_annotation.csv",
    mayer_cge_rds = "reference_atlases/E18p5_clean/results/mayer_ventral_reference_cge_inspection/objects/07c_cge_only_annotated.rds",
    mayer_cge_annotation_csv = "reference_atlases/E18p5_clean/results/mayer_ventral_reference_cge_inspection/tables/07c_CGE_cluster_annotation.csv",
    mayer_lge_rds = "reference_atlases/E18p5_clean/results/mayer_ventral_reference_lge_inspection/objects/07d_lge_only_annotated.rds"
    ,
    mayer_lge_annotation_csv = "reference_atlases/E18p5_clean/results/mayer_ventral_reference_lge_inspection/tables/07d_LGE_cluster_annotation.csv"
  ),

  dorsal = list(
    label_transfer = list(
      source_name = "Di Bella dorsal atlas",
      stage_keep = c("E14.5"),
      broad_label_col = "celltype_broad_dorsal",
      fine_label_col_candidates = c("New_cellType", "Gral_cellType"),
      keep_broad = c("RG", "IPC", "Excitatory"),
      role = "Stage-matched dorsal label-transfer sensitivity reference"
    ),
    pseudotime = list(
      source_name = "Di Bella dorsal atlas",
      stage_keep = c("E13.5", "E14.5"),
      broad_label_col = "celltype_broad_dorsal",
      keep_broad = c("RG", "IPC", "Excitatory"),
      root_label = "RG",
      role = "Early-window dorsal external trajectory for RG to excitatory progression"
    )
  ),

  ventral = list(
    broad = list(
      source_name = "Mayer ventral reference",
      label_col_candidates = c("region", "celltype_broad_ventral"),
      keep_labels = c("MGE", "LGE", "CGE"),
      role = "Broad ventral regional sensitivity reference"
    ),
    lineages = list(
      mge = list(
        source_name = "Mayer MGE-only reference",
        cluster_col = "MGE_cluster",
        label_col_candidates = c("MGE_cluster_label", "MGE_cluster_umap_label", "MGE_cluster"),
        include_col_candidates = c("MGE_include_in_lineage"),
        root_col_candidates = c("MGE_root_role"),
        role = "Fine MGE label transfer and MGE progenitor to interneuron pseudotime"
      ),
      lge = list(
        source_name = "Mayer LGE-only reference",
        cluster_col = "LGE_cluster",
        label_col_candidates = c("LGE_cluster_label", "LGE_cluster_umap_label", "LGE_cluster"),
        include_col_candidates = c("LGE_include_in_lineage"),
        root_col_candidates = c("LGE_root_role"),
        role = "Fine LGE label transfer and LGE progenitor to SPN-like pseudotime"
      ),
      cge = list(
        source_name = "Mayer CGE-only reference",
        cluster_col = "CGE_cluster",
        label_col_candidates = c("CGE_cluster_label", "CGE_cluster_umap_label", "CGE_cluster"),
        include_col_candidates = c("CGE_include_in_lineage"),
        root_col_candidates = c("CGE_root_role"),
        role = "Supplementary CGE validation and optional CGE pseudotime"
      )
    )
  ),

  query_mapping = active_query_mapping
)
