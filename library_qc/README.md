# Library quality control

Run 2 corresponds to litter A in the forebrain study (`A_Run2` in the metadata). To trace the RNA and ATAC counts in Figure A7 back to the processing commands, use the [numbered scripts](../preprocessing/steps/README.md) alongside the [read-funnel table](tables/Figure_A7_Table_A11_read_funnel.tsv).

Run the commands from the repository root. The R figure scripts use `ggplot2`, `patchwork`, `data.table`, `scales`, `jsonlite`, `cowplot`, `png` and `ragg`, plus `grid` (included with R). The shared theme sets panel sizes and sample colours.

```bash
mkdir -p library_qc/figures library_qc/panels
Rscript library_qc/scripts/figures/01_figure_A1_schematic.R
Rscript library_qc/scripts/figures/02_figure_A2_timeline.R
Rscript library_qc/scripts/figures/03_figure_A3_tapestation.R
Rscript library_qc/scripts/figures/06_fastqc_read_quality_A4.R library_qc/data/fastqc_full_raw raw
Rscript library_qc/scripts/figures/06_fastqc_read_quality_A4.R library_qc/data/fastqc_full_demux assigned
```

The assay schematic and timeline describe the study workflow. The fragment traces and FastQC archives in `data/` are the source records for A3 and A4. The numbered QC script `05_qc_figures_A5_to_A11.R` combines production demultiplexing reports, alignment logs, per-barcode counts and nucleus metadata. The required QC records are under `library_qc/data/processing_qc/`, including the UMI accounting excerpt from the production log. Run `Rscript library_qc/scripts/figures/05_qc_figures_A5_to_A11.R` to redraw A5–A11. The table outputs are included in `library_qc/tables/`.

### Which nuclei passed QC?

[Stage 00a](../study/downstream/scripts/00a_run2_emptydrops.R) assigns unfiltered matrix columns to embryos by Round 1 well and runs emptyDrops separately for each sample. Each embryo supplies its own low-count barcodes for estimating ambient RNA. The study used a lower bound of 100 UMIs, 20,000 iterations and serial processing, with seed 1 set once before the four samples. To rebuild the named FDR vector from the repository root:

```bash
Rscript study/downstream/scripts/00a_run2_emptydrops.R preprocessing/results/rna/RNA/matrix \
    preprocessing/config/round1_samples.tsv study/downstream/reference_inputs/emptyDrops_fdr.rds
```

At FDR ≤ 0.10 the archived vector contains 19,433 calls: 1,457 male control, 6,807 male Het, 7,066 female control and 4,103 female Het, in processing order. [Stage 01](../study/downstream/scripts/01_qc_ambient_doublets.R) reads that vector and applies the FDR ≤ 0.10 and RNA quality filters, corrects ambient RNA and identifies doublets. [Stage 02b](../study/downstream/scripts/02b_refine_integrate.R) applies the final Run 2 depth cutoff of ≥1,000 raw RNA UMIs. The [QC metadata](data/qc_pass_nuclei_02b_metadata.tsv) contain 10,650 retained Run 2 barcodes.

### TSS enrichment in pooled barcodes and QC nuclei

Use the uncompressed Ensembl mouse gene annotation `mm10.genes.gtf` (GRCm38.p4). The SHA-256 of the study copy is `0c477f23970ac9e5edbe70e01878122dcf118f19dd45bc3f5a7520e25d60866c`. Supply its path and the full Run 2 fragment file at `preprocessing/results/atac/ATAC/fragments/ATAC.fragments.bed.gz`.

```bash
export SHARESEQ_TSS_GTF="/path/to/mm10.genes.gtf"
python3 -I library_qc/scripts/figures/07_tss_enrichment_qc_nuclei.py
```

The [saved comparison](tables/A5_4_tss_enrichment_qc_nuclei.tsv) counts each unique fragment once and uses the same TSS annotation for both groups. Enrichment was 4.707 for all barcodes pooled and 4.553 for the QC nuclei. Figure A8B shows the original pooled pipeline score (2.79), which used GENCODE vM25 and weighted fragments by read support.
