# Appendix A analyses

To trace the RNA and ATAC counts in Figure A7 back to the processing commands, use the [numbered scripts](../preprocessing/steps/README.md) alongside the [read-funnel table](tables/Figure_A7_Table_A11_read_funnel.tsv).

Run from the repository root with R, ggplot2, patchwork, data.table, scales, jsonlite and the graphics packages imported by each script. The shared theme sets panel sizes and sample colours.

```bash
mkdir -p appendix/figures appendix/panels
Rscript appendix/scripts/figures/01_figure_A1_schematic.R
Rscript appendix/scripts/figures/02_figure_A2_timeline.R
Rscript appendix/scripts/figures/03_figure_A3_tapestation.R
Rscript appendix/scripts/figures/06_fastqc_read_quality_A4.R appendix/data/fastqc_full_raw raw
Rscript appendix/scripts/figures/06_fastqc_read_quality_A4.R appendix/data/fastqc_full_demux assigned
```

The assay schematic and timeline describe the study workflow. The fragment traces and FastQC archives in `data/` are the source records for A3 and A4. The numbered QC script `05_qc_figures_A5_to_A11.R` combines production demultiplexing reports, alignment logs, per-barcode counts and nucleus metadata. The required QC records are under `appendix/data/processing_qc/`, including the UMI accounting excerpt from the production log. Run `Rscript appendix/scripts/figures/05_qc_figures_A5_to_A11.R` to redraw A5–A11. The table outputs are included in `appendix/tables/`.

To recalculate the TSS comparison, set `SHARESEQ_TSS_GTF` to the study's uncompressed mouse gene GTF and run `python appendix/scripts/figures/07_tss_enrichment_qc_nuclei.py`. It scores the filtered and pooled populations against the same annotation and requires the full ATAC fragments.
