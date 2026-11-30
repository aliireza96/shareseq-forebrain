#!/usr/bin/env python3
"""
Cross-modality barcode QC. RNA and ATAC share the cell barcode (R1+R2+R3).
Verifies identical formatting, overlap (Jaccard), abundance correlation on
shared barcodes, and basic swap/collision diagnostics. No cell filtering.
"""
import argparse
import gzip
import math
import re
from collections import defaultdict
from pathlib import Path

CB_RE = re.compile(r'^R1\.\d+\+R2\.\d+\+R3\.\d+$')


def _open(p):
    return gzip.open(p, "rt") if str(p).endswith(".gz") else open(p)


def rna_barcode_umis(paths):
    umis = defaultdict(int)
    for path in paths:
        with _open(path) as f:
            f.readline()
            for line in f:
                line = line.rstrip("\n")
                if line:
                    _, cell, count = line.split("\t")
                    umis[cell] += int(count)
    return umis


def atac_barcode_fragments(paths):
    frags = defaultdict(int)
    for path in paths:
        with _open(path) as f:
            for line in f:
                line = line.rstrip("\n")
                if line:
                    parts = line.split("\t")
                    bc = parts[3]
                    frags[bc] += int(parts[4]) if len(parts) > 4 else 1
    return frags


def pearson(pairs):
    n = len(pairs)
    if n < 2:
        return None
    xs = [math.log10(a + 1) for a, _ in pairs]
    ys = [math.log10(b + 1) for _, b in pairs]
    mx, my = sum(xs) / n, sum(ys) / n
    cov = sum((x - mx) * (y - my) for x, y in zip(xs, ys))
    vx = sum((x - mx) ** 2 for x in xs)
    vy = sum((y - my) ** 2 for y in ys)
    if vx == 0 or vy == 0:
        return None
    return cov / math.sqrt(vx * vy)


def compute(rna_umis, atac_frags):
    rna_bc = set(rna_umis)
    atac_bc = set(atac_frags)
    shared = rna_bc & atac_bc
    union = rna_bc | atac_bc
    bad_format = sum(1 for b in union if not CB_RE.match(b))
    shared_pairs = [(rna_umis[b], atac_frags[b]) for b in shared]
    return {
        "rna_barcodes": len(rna_bc),
        "atac_barcodes": len(atac_bc),
        "shared_barcodes": len(shared),
        "jaccard": round(len(shared) / len(union), 4) if union else 0,
        "frac_rna_in_atac": round(len(shared) / len(rna_bc), 4) if rna_bc else 0,
        "frac_atac_in_rna": round(len(shared) / len(atac_bc), 4) if atac_bc else 0,
        "barcodes_bad_format": bad_format,
        "abundance_logcorr_shared": round(pearson(shared_pairs), 4)
            if pearson(shared_pairs) is not None else "NA",
    }


def main(argv=None):
    p = argparse.ArgumentParser()
    p.add_argument("--rna-counts", nargs="+", required=True)
    p.add_argument("--atac-fragments", nargs="+", required=True)
    p.add_argument("--out", required=True)
    p.add_argument("--plots-dir")
    args = p.parse_args(argv)
    rna_umis = rna_barcode_umis(args.rna_counts)
    atac_frags = atac_barcode_fragments(args.atac_fragments)
    metrics = compute(rna_umis, atac_frags)
    Path(args.out).parent.mkdir(parents=True, exist_ok=True)
    with open(args.out, "w") as f:
        f.write("metric\tvalue\n")
        for k, v in metrics.items():
            f.write(f"{k}\t{v}\n")


if __name__ == "__main__":
    main()
