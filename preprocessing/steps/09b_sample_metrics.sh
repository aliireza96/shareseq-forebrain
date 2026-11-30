#!/usr/bin/env bash
# For each barcode, join RNA complexity, unique ATAC fragments and sample ID.
set -euo pipefail
if [[ $# != 4 ]]; then echo "Usage: $0 RNA_matrix_dir fragments.bed.gz round1_samples.tsv output.tsv" >&2; exit 2; fi
matrix=$1
fragments=$2
plate=$3
output=$4
join_script="$(dirname "$0")/../qc/barcode_metrics.R"
scratch="$(mktemp -d)"
trap 'rm -rf "$scratch"' EXIT
# Column 4 is the barcode. Each row is one unique fragment after step 07.
gzip -dc "$fragments" | awk -F '\t' 'BEGIN {OFS="\t"} {n[$4]++} END {for (bc in n) print bc,n[bc]}' > "$scratch/unique_fragments.tsv"
mkdir -p "$(dirname "$output")"
Rscript "$join_script" "$matrix" "$scratch/unique_fragments.tsv" "$plate" "$output"
