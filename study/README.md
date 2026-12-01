# From cell barcodes to the forebrain figures

Steps 10 and 11 establish which cells and populations enter the study. Steps 12–15 answer separate questions using that atlas. Open any linked table to inspect the study result without running R or loading the sequencing data. To regenerate a panel from those values, use the [figure commands](../docs/study.md#redraw-from-the-plotted-values).

### 10 · Call cells and identify singlets

Which RNA barcodes have evidence for a cell, and which cells pass QC? [Compute Run 2 emptyDrops FDRs per sample](downstream/scripts/00a_run2_emptydrops.R) → [apply cell calls, correct ambient RNA and identify doublets](downstream/scripts/01_qc_ambient_doublets.R) → [refine and integrate the RNA populations](downstream/scripts/02b_refine_integrate.R). The QC script reads saved emptyDrops calls for the newer library.

[RNA QC and cell yield by sample](../library_qc/tables/Table_A14_per_sample_nuclei.tsv).

### 11 · Identify populations and compare their proportions (Fig. 1, S1)

Which populations are present, and how does their representation differ between Het and control? [Assign population labels](downstream/scripts/03b_write_curated_annotation.R) → [export the A/B atlas](../manuscript/figure_1/scripts/export_atlas_ab.R) → [check marker evidence](../manuscript/figure_1/scripts/audit_annotation_markers.R). The independent whole-brain comparison enters here through the [bulk RNA export](../manuscript/figure_1/scripts/export_bulk.R).

[Population markers](../manuscript/figure_1/data/S1D_marker_evidence.tsv) · [sex-specific composition differences, in percentage points](../manuscript/figure_1/data/1D_composition.tsv).

### 12 · Place cells along a developmental reference (Fig. 2, S2)

Within a population, do Het cells occupy earlier or later states? [Prepare the cortical and ganglionic eminence references](trajectories/scripts/09a_build_reference_bank.R) → [project the A/B cells onto the rooted references](../manuscript/figure_2/scripts/refit_projection_AB.R) → [estimate the forest plot contrasts](../manuscript/figure_2/scripts/conference_forest.R). The forest centres cells relative to controls within litter. The [density analysis](../manuscript/figure_2/scripts/depth_matched_figures.py) balances RNA depth within litter.

[Het minus control by population and sex](../manuscript/figure_2/data/2B_conference_method_AB.tsv).

### 13 · Compare RNA programs within cell types (Fig. 3, S3)

Which genes and pathways differ between genotypes in the same population? [Rank genes and test gene sets](enrichment/nucleus_sensitivity/two_litter/scripts/nucleus_gsea_two_litter.R) → [compare enrichment directions across sexes](enrichment/nucleus_sensitivity/two_litter/scripts/02_sex_agreement.py). The ranks use RNA depth strata within each litter and sex before combining the four Het–control contrasts.

[Pathway scores](../manuscript/figure_3/data/3ABC_pathway_scores.tsv) · [gene-level results](../manuscript/figure_3/data/Table_S3_gene_hits.tsv).

### 14 · Locate accessibility changes at CTCF motifs (Fig. 4, S4)

Which regions containing a CTCF motif are more or less accessible in Het, and where do they fall? [Identify motif-containing regions](../manuscript/figure_4_5_preview/scripts/build_motif_regions.R) → [annotate the regions and check wild-type ChIP overlap](../manuscript/figure_4_5_preview/scripts/annotate_motif_regions.R) → [test functions of promoter-associated genes](../manuscript/figure_4_5_preview/scripts/promoter_GO.R). The overall motif comparison uses the four A/B pairs. The locus analysis uses the more deeply sequenced litter A female pair.

[Motif regions by genomic feature](../manuscript/figure_4_5_preview/tables/proposal/motif_regions_by_genomic_feature.tsv) · [promoter GO terms plotted](../manuscript/figure_4_5_preview/tables/proposal/4C_plotted_terms.tsv).

### 15 · Compare TF motifs within each lineage (Fig. 5)

Which motifs differ in accessibility where the corresponding TF is expressed? [Prepare cell and peak QC](downstream/telencephalon_ATAC_analysis/scripts/01_prepare_qc_and_peak_catalog.R) → [compare depth-matched cells](downstream/telencephalon_ATAC_analysis/scripts/02_depth_matched_resampling.R) → [inspect the expression-gated motif screen and MGE populations](downstream/telencephalon_ATAC_analysis/scripts/08_mge_pallidal_and_combined_mge_chromvar.R). This screen uses the litter A female pair.

[Motif candidates by cell population](../manuscript/figure_4/v5/data/Table_S4_candidates.tsv).

The manuscript contrasts use litters A and B. Some earlier scripts load historical atlas or motif-background objects that were fitted across more runs. The [study input notes](../docs/study.md#re-estimation-from-study-data) identify those dependencies. Rebuilding the trajectories requires the rooted reference objects, and the historical forest script uses plotting helpers from the study archive.
