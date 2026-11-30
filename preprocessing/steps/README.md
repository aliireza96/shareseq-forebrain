# From read pairs to paired RNA and ATAC measurements

These are the processing steps for litter A. The facility delivered one RNA FASTQ pair and one ATAC FASTQ pair. Each library still contained pooled cells from several embryos. The three rounds of barcoding identify the cell within a run, and the first-round well identifies the embryo through the plate map.

The examples below use paths relative to `preprocessing/` and the [litter A settings](../config/config.yaml). For a new experiment, check the library indices, barcode positions and [first-round sample assignments](../config/round1_samples.tsv) against the sequencing delivery. The [delivery inspector](../workflow/scripts/inspect_delivery.py) samples read headers to check these assumptions. The [earlier library](../legacy/README.md) had a different delivery format and RNA counting convention.

### 01 · Demultiplex the reads

[01_demultiplex.py](01_demultiplex.py) reads the barcode construct from the FASTQ header comment, matches each round against its whitelist and checks the library index. An unambiguous one-base mismatch can be corrected. For RNA, it also extracts the UMI from read 2. The assigned FASTQs carry the cell barcode in the read name so it survives alignment.

```bash
python steps/01_demultiplex.py -1 reads/RNA_R1.fastq.gz -2 reads/RNA_R2.fastq.gz \
    -c config/config.yaml --library RNA -o results/demux
python steps/01_demultiplex.py -1 reads/ATAC_R1.fastq.gz -2 reads/ATAC_R2.fastq.gz \
    -c config/config.yaml --library ATAC -o results/demux
```

Open the per-library `*_demux_accounting.json` before aligning. The assigned and rejected pairs should sum to the input. The [counts by barcode round](../../appendix/tables/Figure_A5_Table_A13_barcode_status_by_round.tsv) show where reads were recovered or rejected in this study.

### 02–04 · Turn RNA reads into a gene-by-cell matrix

1. [02_align_rna.sh](02_align_rna.sh) aligns read 1, the cDNA mate, with STAR. Inspect `RNA.Log.final.out` for the uniquely mapped fraction.
2. [03_count_rna.sh](03_count_rna.sh) uses featureCounts to assign aligned reads to genes and UMI-tools to collapse duplicate observations of the same molecule within a gene and cell. The output has three columns: gene, cell barcode and molecule count. The [gene-assignment summary](../../appendix/tables/Figure_A6B_gene_assignment.tsv) shows how many reads could be assigned before UMI counting.
3. [04_build_rna_matrix.py](04_build_rna_matrix.py) reshapes those counts into a sparse matrix with genes in rows and barcodes in columns. Keeping this matrix unfiltered preserves the low-count barcodes used to estimate background RNA.

```bash
rna=results/rna/RNA
bash steps/02_align_rna.sh results/demux/RNA_R1.fastq.gz reference/star_mm10_vM25 "$rna" RNA
bash steps/03_count_rna.sh "$rna/star/RNA.RNA.bam" reference/gencode.vM25.annotation.gtf "$rna" RNA
python steps/04_build_rna_matrix.py "$rna/counts/RNA.counts.tsv" "$rna/matrix"
```

### 05–07 · Turn ATAC read pairs into fragments

This branch starts from the ATAC FASTQs produced in step 01. [05_align_atac.sh](05_align_atac.sh) aligns both mates with Bowtie 2. [06_filter_atac.sh](06_filter_atac.sh) retains primary alignments from proper pairs passing the mapping-quality cutoff. [07_make_atac_fragments.sh](07_make_atac_fragments.sh) recovers the genomic interval spanned by each pair, then collapses identical intervals within each barcode.

```bash
atac=results/atac/ATAC
fragments="$atac/fragments/ATAC.fragments.bed.gz"
bash steps/05_align_atac.sh results/demux/ATAC_R1.fastq.gz results/demux/ATAC_R2.fastq.gz reference/mm10 "$atac" ATAC
bash steps/06_filter_atac.sh "$atac/aligned/ATAC.sorted.bam" "$atac/bam/ATAC.permissive.bam"
bash steps/07_make_atac_fragments.sh "$atac/bam/ATAC.permissive.bam" "$fragments"
```

In the indexed fragment file, columns 1–3 give the genomic interval, column 4 the cell barcode, and column 5 the number of read pairs supporting that record. Counting rows gives unique fragments. Summing column 5 includes duplicate read support. This distinction accounts for the drop from 360 million filtered pairs to 67 million unique fragments in the [appendix read funnel](../../appendix/tables/Figure_A7_Table_A11_read_funnel.tsv).

### 08 · Check each assay

[08a_rna_qc.py](08a_rna_qc.py) summarizes genes and UMIs per barcode. [08b_atac_qc.py](08b_atac_qc.py) reports fragment lengths, duplicate support and mitochondrial signal. Provide the GTF to measure enrichment around transcription start sites. A peak file is required for the fraction of fragments in peaks (FRiP). The study computed peak-based cell QC downstream. The RNA and ATAC QC summaries at this step describe the libraries before cell calling.

```bash
python steps/08a_rna_qc.py --counts "$rna/counts/RNA.counts.tsv" --star-log "$rna/qc/RNA.Log.final.out" \
    --out "$rna/qc/RNA.rna_qc.tsv" --plots-dir "$rna/qc"
python steps/08b_atac_qc.py --fragments "$fragments" --gtf reference/gencode.vM25.annotation.gtf \
    --blacklist reference/mm10_blacklist.JDB.bed --out "$atac/qc/ATAC.atac_qc.tsv" --plots-dir "$atac/qc"
```

### 09 · Join the assays and recover sample identity

[09a_barcode_overlap.py](09a_barcode_overlap.py) counts barcodes observed in RNA, ATAC or both. [09b_sample_metrics.sh](09b_sample_metrics.sh) uses the plate map to attach the sample label and writes one row per barcode with RNA UMIs, genes detected and unique ATAC fragments. Barcodes observed in only one assay stay in this table. Run the join within each sequencing run because the same barcode combination can recur in another run.

```bash
python steps/09a_barcode_overlap.py --rna-counts "$rna/counts/RNA.counts.tsv" --atac-fragments "$fragments" \
    --out results/crossmodality/barcode_overlap.tsv
bash steps/09b_sample_metrics.sh "$rna/matrix" "$fragments" config/round1_samples.tsv results/crossmodality/sample_metrics.tsv
```

The [sample-level appendix table](../../appendix/tables/Table_A14_per_sample_nuclei.tsv) reports the later cell yields. Continue to [step 10, cell calling and annotation](../../study/README.md), to see how the unfiltered barcodes became the manuscript atlas.

The shell scripts take explicit input and output paths. Their standalone defaults follow litter A. The [workflow](../README.md) supplies run-specific settings from YAML, including RNA strandedness, mapping-quality thresholds and the ATAC chromosome filter.
