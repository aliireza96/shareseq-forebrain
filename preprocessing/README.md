# Running the preprocessing workflow

To follow the analysis one script at a time, start with [steps 01–09](steps/README.md). This page covers installation, configuration and cluster execution.

Use one RNA and one ATAC library per working directory. Preserve R1/R2 header comments when transferring or subsampling FASTQs. For litter A the first index consists of 8 i7 bases followed by a 91-base construct, with the observed i5 after the plus sign. The pipeline reads the construct from the FASTQ comment, checks the i5 for the specified library and rescues only unambiguous one-mismatch barcodes. An unfiltered RNA matrix and a coordinate-sorted, indexed fragment file share the three-round cell barcode.

## Prepare an experiment

1. Copy this directory to a new run directory. Install the Linux environment with `conda env create -f envs/shareseq.yaml` and activate it with `conda activate shareseq`. On the Alliance cluster, edit the account in the Slurm profile and verify the installed module names and tool versions.
2. Edit **config/config.yaml** in the run directory. Set the FASTQ paths for each library, barcode slices (zero-based, end-exclusive), observed i5 sequences, UMI position, strand setting, references and available memory. Set index read paths only for files supplied. Paths used by external aligners should be free of spaces. Replace the round whitelists and **config/round1_samples.tsv** if the plate design differs. Use stable sample IDs. Nuclei from different runs can share the same barcode; retain run identity when merging.
3. Supply a FASTA, matching GTF, chromosome sizes, blacklist BED and Bowtie 2 index prefix. Contig names must agree across references. Supply a STAR index or build it explicitly with `snakemake -s workflow/Snakefile build_star_index --cores 16`.
4. Check the delivery before committing cluster time. Repeat the inspection for ATAC. Compare modal read lengths, round-wise barcode matches and observed index orientations with the facility sample sheet.

```bash
python workflow/scripts/inspect_delivery.py -1 reads/RNA_R1.fastq.gz -2 reads/RNA_R2.fastq.gz -c config/config.yaml --out RNA_layout.json
python -m unittest discover -s tests
snakemake -s workflow/Snakefile -n --cores 8
snakemake -s workflow/Snakefile --cores 8 results/demux/RNA_demux_accounting.json results/demux/ATAC_demux_accounting.json
snakemake -s workflow/Snakefile --profile workflow/profiles/alliance
```

For a pilot, use a separate run directory and paired subsets. The config contains production-scale demultiplexer chunk sizes and in-flight limits. Reduce those settings for a workstation. Snakemake launches both alignment branches after validation and demultiplexing.

## Inspect the outputs

| Output under results/ | Readout |
| --- | --- |
| demux/*_demux_accounting.json | Assigned pairs and reasons for rejection. Total pairs must equal assigned plus rejected. Inspect per-round correction and library-index rejection before alignment. |
| rna/RNA/matrix/ | Matrix Market counts, feature IDs and cell barcodes after STAR, featureCounts and directional UMI processing. |
| atac/ATAC/fragments/ | BGZF-compressed, tabix-indexed fragments. PCR duplicates collapse within each barcode and fragment interval. |
| rna/RNA/qc/, atac/ATAC/qc/ | Barcode abundance, RNA counting sensitivity, fragment-length distribution and TSS enrichment. Peak calling is disabled in the study config. FRiP requires peaks. |
| crossmodality/, provenance/, qc_report/ | Barcode overlap between modalities, run configuration, reference checksums, software versions and summary report. |

To inspect sample assignment before choosing thresholds, run:

```bash
bash steps/09b_sample_metrics.sh results/rna/RNA/matrix results/atac/ATAC/fragments/ATAC.fragments.bed.gz config/round1_samples.tsv barcode_metrics.tsv
```

This joins barcodes observed in either assay. Zero counts indicate absence in the other assay. Unassigned wells remain visible. Cell calling, ambient correction, doublet detection and annotation are subsequent steps. The study-specific analysis uses emptyDrops, SoupX and scDblFinder; its sample labels, annotation inputs and thresholds belong to the forebrain study.
