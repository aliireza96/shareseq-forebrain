#!/usr/bin/env bash
# One row per genomic interval and cell barcode. Column 5 retains read support.
set -euo pipefail
if [[ $# -lt 2 ]]; then echo "Usage: $0 permissive.bam fragments.bed.gz [--tn5-shift]" >&2; exit 2; fi
bam=$1
fragments=$2
shift 2
threads=${THREADS:-4}
helpers="$(cd "$(dirname "$0")/../workflow/scripts" && pwd)"
outdir="$(dirname "$fragments")"
mkdir -p "$outdir"
scratch="$(mktemp -d "$outdir/fragment-sort.XXXXXX")"
trap 'rm -rf "$scratch"' EXIT
# Pair mates by name, recover their interval and barcode, then bring identical
# intervals from the same cell together before collapsing duplicate fragments.
samtools sort -n -@ "$threads" -m 2G -o "$scratch/pairs.bam" "$bam"
bedtools bamtobed -bedpe -i "$scratch/pairs.bam" |
    python "$helpers/frag_from_bedpe.py" --max-len "${MAX_FRAGMENT_LENGTH:-5000}" \
        --chr-regex "${ALLOWED_CHR_REGEX:-^chr([1-9]|1[0-9]|[XYM])$}" "$@" |
    LC_ALL=C sort -k1,1 -k2,2n -k3,3n -k4,4 -S "${SORT_MEMORY:-1G}" -T "$scratch" |
    python "$helpers/frag_dedup.py" | bgzip -@ "$threads" > "$scratch/fragments.bed.gz"
tabix -p bed "$scratch/fragments.bed.gz"
mv "$scratch/fragments.bed.gz" "$fragments"
mv "$scratch/fragments.bed.gz.tbi" "$fragments.tbi"
