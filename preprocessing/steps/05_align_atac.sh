#!/usr/bin/env bash
# Both ATAC mates contain genomic DNA. Their positions delimit a fragment.
set -euo pipefail
if [[ $# != 5 ]]; then echo "Usage: $0 ATAC_R1.fastq.gz ATAC_R2.fastq.gz bowtie2_index ATAC_output_dir library" >&2; exit 2; fi
r1=$1
r2=$2
index=$3
atac=$4
library=$5
threads=${THREADS:-4}
mkdir -p "$atac/aligned"
prefix="$atac/aligned/$library"
bowtie2 -X 2000 -p "$threads" --rg-id "$library" -x "$index" -1 "$r1" -2 "$r2" \
    2>"$prefix.bowtie2.log" | samtools sort -@ "$threads" -m 2G -o "$prefix.sorted.bam"
samtools index "$prefix.sorted.bam"
