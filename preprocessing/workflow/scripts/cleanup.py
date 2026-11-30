#!/usr/bin/env python3
"""
Explicit, confirm-before-delete cleanup of regenerable intermediates.

Policy (audit data-retention): NEVER auto-delete. By default this only PRINTS
what would be removed and how much space it frees. Deletion requires --yes.

Classes:
  essential   (KEPT): RNA matrix, ATAC fragments+tbi, QC tables/plots, logs,
              provenance, config, demux accounting
  regenerable (candidate for cleanup): STAR/permissive/XT/cbub/namesorted BAMs,
              demux smallfastqs, featureCounts intermediate BAMs
"""
import argparse
import os
from pathlib import Path

# glob patterns (relative to results/) considered regenerable large intermediates
REGENERABLE = [
    "rna/*/star/*.RNA.bam", "rna/*/star/*.RNA.bam.bai",
    "rna/*/star/*.XT.bam", "rna/*/star/*.XT.bam.bai",
    "rna/*/star/*.featureCounts.bam",
    "rna/*/umi/*.cbub.bam", "rna/*/umi/*.cbub.bam.bai",
    "rna/*/umi/*.dedup.bam", "rna/*/umi/*.dedup.bam.bai",
    "atac/*/aligned/*.sorted.bam", "atac/*/aligned/*.sorted.bam.bai",
    "atac/*/bam/*.permissive.bam", "atac/*/bam/*.permissive.bam.bai",
    "atac/*/fragments/*.namesorted.bam",
    "demux/*.fastq.gz",            # per-library demuxed FASTQs (regenerable from raw)
    "demux/smallfastqs/*",
]


def human(n):
    for unit in ("B", "KB", "MB", "GB", "TB"):
        if n < 1024:
            return f"{n:.1f}{unit}"
        n /= 1024
    return f"{n:.1f}PB"


def main(argv=None):
    p = argparse.ArgumentParser(description="Explicit cleanup of regenerable intermediates")
    p.add_argument("--results", default="results")
    p.add_argument("--yes", action="store_true", help="actually delete (default: dry-run)")
    args = p.parse_args(argv)

    root = Path(args.results)
    targets = []
    for pat in REGENERABLE:
        targets.extend(sorted(root.glob(pat)))
    targets = [t for t in targets if t.is_file()]
    total = sum(t.stat().st_size for t in targets)

    print(f"Cleanup scan under {root}/  ({'DELETE' if args.yes else 'DRY-RUN'})")
    print(f"{'-'*60}")
    for t in targets:
        print(f"  {human(t.stat().st_size):>10}  {t}")
    print(f"{'-'*60}")
    print(f"{len(targets)} files, {human(total)} reclaimable")
    print("KEPT (essential): RNA matrix, ATAC fragments+.tbi, QC, logs, "
          "provenance, config, demux accounting")

    if not args.yes:
        print("\nDry-run only. Re-run with --yes to delete the files listed above.")
        return
    for t in targets:
        t.unlink()
    print(f"\nDeleted {len(targets)} files, freed {human(total)}.")


if __name__ == "__main__":
    main()
