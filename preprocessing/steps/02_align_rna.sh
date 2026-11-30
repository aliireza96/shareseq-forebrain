#!/usr/bin/env bash
# Align the cDNA mate. The cell barcode and UMI are already in its read name.
set -euo pipefail
if [[ $# != 4 ]]; then echo "Usage: $0 RNA_R1.fastq.gz STAR_index RNA_output_dir library" >&2; exit 2; fi
reads=$1
index=$2
rna=$3
library=$4
prefix="$rna/star/$library.STAR."
bam="$rna/star/$library.RNA.bam"
mkdir -p "$rna/star" "$rna/qc"
STAR --runThreadN "${THREADS:-4}" --genomeDir "$index" \
    --readFilesIn "$reads" --readFilesCommand zcat --outFileNamePrefix "$prefix" \
    --outSAMtype BAM SortedByCoordinate --outFilterMultimapNmax 20 \
    --outFilterScoreMinOverLread 0.3 --outFilterMatchNminOverLread 0.3 \
    --outSAMattributes NH HI AS nM MD --quantMode GeneCounts --twopassMode Basic \
    --outReadsUnmapped None
mv "${prefix}Aligned.sortedByCoord.out.bam" "$bam"
samtools index "$bam"
mv "${prefix}ReadsPerGene.out.tab" "$rna/star/$library.ReadsPerGene.out.tab"
mv "${prefix}Log.final.out" "$rna/qc/$library.Log.final.out"
