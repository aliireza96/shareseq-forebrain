# SHARE-seq in the developing mouse forebrain

RNA and chromatin accessibility from the same nucleus, from sequencing reads to the analyses of the E14.5 *Ctcf* heterozygous telencephalon.

| Starting point | Guide | Output |
| --- | --- | --- |
| Process a new paired RNA/ATAC delivery | [Preprocessing](preprocessing/README.md) | Unfiltered RNA count matrix, indexed ATAC fragments, barcode accounting and QC |
| Follow the assay optimisation and library QC in Appendix A | [Appendix analyses](appendix/README.md) | TapeStation traces, raw and demultiplexed read quality, barcode recovery and nucleus-level QC |
| Reproduce a manuscript panel or inspect its statistical analysis | [Study analyses](docs/study.md) | Figure source tables, estimation scripts and panel renderers for Figures 1–5 and S1–S4 |

The production workflow describes the newer sequencing run (litter A). Each modality was delivered separately. Within a library, three round barcodes identify the nucleus, the first round identifies the sample through its plate map, and RNA read 2 supplies the UMI. Check the layout and plate assignments for each new experiment.

The repository includes plotting inputs and QC summaries. The original FASTQs, indexed alignments, full fragment files and large R objects are separate study inputs. Commands in the study guide run from the repository root; the Snakemake workflow runs from the preprocessing directory.
