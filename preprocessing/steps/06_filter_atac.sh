#!/usr/bin/env bash
# Keep mapped primary alignments from proper pairs at the chosen mapping quality.
set -euo pipefail
if [[ $# != 2 ]]; then echo "Usage: $0 sorted.bam permissive.bam" >&2; exit 2; fi
bam=$1
filtered=$2
threads=${THREADS:-4}
mkdir -p "$(dirname "$filtered")"
samtools view -@ "$threads" -b -f 0x2 -F 0x904 -q "${MIN_MAPQ:-5}" "$bam" |
    samtools sort -@ "$threads" -m 2G -o "$filtered"
samtools index "$filtered"
