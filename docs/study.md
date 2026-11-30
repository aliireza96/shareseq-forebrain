# Manuscript analyses

For an introduction to the analysis behind each figure, read [steps 10–15](../study/README.md).

Run from the repository root. Install plotting dependencies with `python -m pip install -r requirements-figures.txt`. The manuscript used Arial; Matplotlib can substitute an installed font. The first-round plate map and study labels are specific to these embryos.

| Figure | Analysis code | Input and interpretation |
| --- | --- | --- |
| 1 and S1 | [RNA QC, annotation and bulk expression](../study/downstream/scripts), [marker, RG and composition analyses](../manuscript/figure_1/scripts) | RNA QC precedes annotation. The atlas and composition estimates use litters A and B. Bulk expression uses independent StringTie outputs. Figure 1A is externally authored artwork. |
| 2 and S2 | [Reference construction](../study/trajectories/scripts), [projection and genotype contrasts](../manuscript/figure_2/scripts) | Supply the annotated query and dorsal, LGE and MGE reference objects for projection. The forest centres on controls within litter and population before pooling cells. Density estimates additionally balance RNA depth within litter. |
| 3 and S3 | [Stratified gene ranks and enrichment](../study/enrichment/nucleus_sensitivity/two_litter/scripts), [cell-cycle analysis](../study/downstream/scripts/reanalyze_AB_two_litter_proliferation_stress.R) | The ranking script consumes the two QC-stage RNA count objects and the A/B atlas weight table. Gene effects are combined across the four sex-matched littermate contrasts. |
| 4 and S4 | [Peak and motif processing](../study/downstream/telencephalon_ATAC_analysis/scripts), [CTCF sites, annotations, enrichment and tracks](../manuscript/figure_4_5_preview/scripts) | The overall CTCF estimate uses all four A/B contrasts. Individual loci use the litter A female pair. Track renderers read exported coverage bins; pass `--from-fragments` to recompute coverage from indexed fragments. |
| 5 | [Motif screen](../study/motif_screen/scripts), [candidate table](../manuscript/figure_4/v5/data/Table_S4_candidates.tsv) | The litter A female pair supplies the lineage-specific screen. The BH-adjusted score measures directional stability over resampling within this pair. |

## Redraw from the plotted values

```bash
python manuscript/figure_1/scripts/prepare_main_panels.py
python manuscript/figure_1/scripts/plot_s1.py
python manuscript/figure_1/scripts/assemble.py --supplement-only
python manuscript/figure_2/scripts/assemble_matched.py
python manuscript/figure_3/scripts/plot.py
python manuscript/figure_4_5_preview/scripts/assemble.py
python manuscript/figure_4_5_preview/scripts/plot_ctcf_proposal.py
```

The first command produces 1B–D. To assemble the complete Figure 1, supply the authorised 1A PDF and SVG in `manuscript/figure_1/panels/` and rerun the assembly script without the supplement flag. The final two commands render Figure 5 and then Figure 4/S4. The retained 4A vector is also available as numerical source data in `manuscript/figure_4/v5/data/4A_volcano.tsv`.

## Re-estimation from study data

The commands above start with plotted values. To refit models, stage the original study assets first. The packaged analysis scripts preserve the original input filenames and individual analysis steps. Install the R packages imported at the top of the relevant scripts, including Seurat, Harmony, DropletUtils, SoupX, scDblFinder, edgeR, fgsea, slingshot, Signac and chromVAR.

- `study/downstream/scripts/00_setup.R` lists the matrices, fragment files, cached EmptyDrops calls and curated annotations. The newer library uses `preprocessing/results/`. The earlier library uses its historical unstranded GENCODE M10 gene counts. Never substitute newer-run preprocessing settings when reproducing that library.
- Historical atlas preparation used an additional run. The chapter's A/B cohort is selected downstream. Retain the original atlas and score provenance when re-estimating published values.
- The Figure 2 projection reads three rooted objects under `reference_atlases/E18p5_clean/results/projection_09_rooted_v2/refs/objects/`. The cortical reference is based on Di Bella et al. (GSE153162) and the ganglionic eminence reference on Mayer et al. (GSE103983).
- For Figure 4, the CTCF and contact data are from GSE200114. ENCODE comparisons use ENCSR000CEH (ENCFF756OJJ) and ENCSR810HQR (ENCFF776MOH). Study-specific allele contrasts, intermediate R objects and cell-level fragments must come from the study archive. Peak overlap and promoter GO scripts are in the same directory as the track renderer.

The original R package versions for nucleus QC and the Figure 3 enrichment analysis are recorded in [study/environments](../study/environments). The Figure 1 bulk and atlas export scripts accept input and output paths. The A/B projection enforces the expected litter set and checks the number of study cells. The RNA screen uses an A/B weight table and two count objects. Neither the plate map nor those inclusion checks should be reused unchanged for a different cohort.
