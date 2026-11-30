# SHARE-seq in the developing mouse forebrain

We used SHARE-seq to measure RNA expression and chromatin accessibility in the same cells of the E14.5 mouse telencephalon. The scripts below follow the data from the sequencing delivery to the figures.

**Start with [the numbered preprocessing scripts](preprocessing/steps/README.md).** Step 01 recovers the cell barcode from a pair of reads. The next steps follow RNA and ATAC separately until the two measurements can be joined by that barcode. Each step explains what goes in, what comes out and where to look in the study data to see the result.

| Order | What happens | Start here |
| --- | --- | --- |
| 01 | Assign reads to cell barcodes | [Demultiplex the pooled libraries](preprocessing/steps/01_demultiplex.py) |
| 02–04 | Align RNA reads, assign them to genes and count distinct molecules per cell | [RNA alignment](preprocessing/steps/02_align_rna.sh) · [Gene assignment and UMI counting](preprocessing/steps/03_count_rna.sh) · [Count matrix](preprocessing/steps/04_build_rna_matrix.py) |
| 05–07 | Align the ATAC mates and recover one record per unique fragment and cell | [ATAC alignment](preprocessing/steps/05_align_atac.sh) · [Pair filtering](preprocessing/steps/06_filter_atac.sh) · [Fragment file](preprocessing/steps/07_make_atac_fragments.sh) |
| 08–09 | Assess library quality and match the two assays to each sample | [RNA QC](preprocessing/steps/08a_rna_qc.py) · [ATAC QC](preprocessing/steps/08b_atac_qc.py) · [Barcode overlap](preprocessing/steps/09a_barcode_overlap.py) · [Per-sample metrics](preprocessing/steps/09b_sample_metrics.sh) |
| 10–15 | Call cells, annotate populations and compare genotypes | [Forebrain analyses in reading order, with scripts and source tables for Figures 1–5](study/README.md) |

For a worked example, the [Appendix A read-funnel table](appendix/tables/Figure_A7_Table_A11_read_funnel.tsv) shows how the counting unit changes from read pairs to RNA molecules or unique ATAC fragments. The [appendix guide](appendix/README.md) links those measurements to the library QC figures.

For a new experiment, begin with the read layout and first-round plate map in the preprocessing guide. To submit the stages to a cluster, use the [Snakemake instructions](preprocessing/README.md). To redraw a chapter figure from its source tables, use the [figure commands](docs/study.md#redraw-from-the-plotted-values). Raw reads, full fragment files and large analysis objects are held separately.
