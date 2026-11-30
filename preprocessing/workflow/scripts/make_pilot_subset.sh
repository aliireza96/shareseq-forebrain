#!/bin/bash
# Make a paired pilot subset (first N read pairs) from a delivery, keeping all
# reads synchronized. Run on a compute node (it streams gzip).
#   make_pilot_subset.sh <N_pairs> <out_dir> <R1> <R2> [I1] [I2]
set -euo pipefail
N="${1:?N read pairs}"; OUT="${2:?out dir}"; R1="${3:?R1}"; R2="${4:?R2}"
I1="${5:-}"; I2="${6:-}"
mkdir -p "$OUT"
LINES=$((N * 4))
subset() {  # src dest
  [ -z "$1" ] && return 0
  # head closes the pipe early -> gzip -cd gets SIGPIPE (exit 141); tolerate it without
  # tripping `set -o pipefail` (the common case: input has more than N reads).
  set +o pipefail
  gzip -cd "$1" | head -n "$LINES" | gzip > "$2"
  set -o pipefail
  echo "  wrote $2 ($(gzip -cd "$2" | wc -l | awk '{print $1/4}') reads)"
}
echo "Subsetting first $N read pairs -> $OUT"
subset "$R1" "$OUT/pilot_R1.fastq.gz"
subset "$R2" "$OUT/pilot_R2.fastq.gz"
[ -n "$I1" ] && subset "$I1" "$OUT/pilot_I1.fastq.gz" || true
[ -n "$I2" ] && subset "$I2" "$OUT/pilot_I2.fastq.gz" || true
echo "Done. Point config.pilot.yaml inputs at $OUT/pilot_*.fastq.gz"
