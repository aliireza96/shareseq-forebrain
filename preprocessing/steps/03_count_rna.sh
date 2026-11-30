#!/usr/bin/env bash
# Assign aligned reads to genes, then collapse UMIs within each cell and gene.
set -euo pipefail
if [[ $# != 4 ]]; then echo "Usage: $0 RNA.bam annotation.gtf RNA_output_dir library" >&2; exit 2; fi
bam=$1
gtf=$2
rna=$3
library=$4
threads=${THREADS:-4}
mkdir -p "$rna/counts" "$rna/umi" "$rna/star"
# featureCounts strand 1 and gene-level features were used for the newer library.
assignment=(-T "$threads" -a "$gtf" -t "${FEATURE_TYPE:-gene}" -g "${GENE_ATTR:-gene_id}"
            -Q "${MIN_MAPQ:-10}" -s "${STRAND:-1}")
featureCounts "${assignment[@]}" -o "$rna/counts/$library.featureCounts.txt" "$bam"
featureCounts "${assignment[@]}" -R BAM --Rpath "$rna/star" -o "$rna/star/$library.fc.annot.txt" "$bam"
annotated="$rna/star/$(basename "$bam").featureCounts.bam"
sorted="$rna/star/$library.XT.bam"
samtools sort -@ "$threads" -o "$sorted" "$annotated"
samtools index "$sorted"
rm "$annotated"

# The demultiplexer writes read names ending in _cellbarcode_UMI. Keep the
# featureCounts gene assignment (XT) and add the cell (CB) and UMI (UB) tags.
tagged="$rna/umi/$library.cbub.bam"
samtools view -h "$sorted" | awk -F '\t' 'BEGIN {OFS="\t"}
    /^@/ {print; next}
    {n=split($1,a,"_"); if (n>=3) print $0,"CB:Z:"a[n-1],"UB:Z:"a[n]}' |
    samtools view -b -@ "$threads" -o "$tagged"
samtools index "$tagged"
dedup="$rna/umi/$library.dedup.bam"
umi_tools dedup --extract-umi-method=tag --umi-tag=UB --cell-tag=CB \
    --gene-tag=XT --per-gene --per-cell --method="${UMI_METHOD:-directional}" -I "$tagged" -S "$dedup"
samtools index "$dedup"
umi_tools count --per-gene --gene-tag=XT --per-cell -I "$dedup" -S "$rna/counts/$library.counts.tsv"
