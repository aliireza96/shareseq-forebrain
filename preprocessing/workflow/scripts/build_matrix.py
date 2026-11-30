#!/usr/bin/env python3
"""
Convert umi_tools count long output (gene<TAB>cell<TAB>count) into an UNFILTERED
sparse MatrixMarket matrix (features x cells) plus features.tsv and barcodes.tsv,
the standard 10x-style triplet that Seurat/Scanpy load directly.

No cell filtering is applied (audit: retain the unfiltered matrix). Deterministic
ordering (features and barcodes sorted). Pure builder is unit-tested.
"""
import argparse
import gzip
import os
from pathlib import Path


def _open(path, mode):
    return gzip.open(path, mode) if str(path).endswith(".gz") else open(path, mode)


def build_triplet(rows):
    """rows: iterable of (gene, cell, count). Returns (features, barcodes, entries)
    where entries are (feature_idx, barcode_idx, count) 1-based, sorted."""
    genes = {}
    cells = {}
    triplets = []
    for gene, cell, count in rows:
        triplets.append((gene, cell, int(count)))
        genes.setdefault(gene, None)
        cells.setdefault(cell, None)
    features = sorted(genes)
    barcodes = sorted(cells)
    fidx = {g: i + 1 for i, g in enumerate(features)}
    bidx = {c: i + 1 for i, c in enumerate(barcodes)}
    entries = sorted((fidx[g], bidx[c], n) for g, c, n in triplets)
    return features, barcodes, entries


def read_long(path):
    with _open(path, "rt") as f:
        header = f.readline()  # gene cell count
        for line in f:
            line = line.rstrip("\n")
            if not line:
                continue
            gene, cell, count = line.split("\t")
            yield gene, cell, count


def write_triplet(out_dir, features, barcodes, entries):
    os.makedirs(out_dir, exist_ok=True)
    with _open(os.path.join(out_dir, "features.tsv.gz"), "wt") as f:
        for g in features:
            f.write(f"{g}\n")
    with _open(os.path.join(out_dir, "barcodes.tsv.gz"), "wt") as f:
        for b in barcodes:
            f.write(f"{b}\n")
    with _open(os.path.join(out_dir, "matrix.mtx.gz"), "wt") as f:
        f.write("%%MatrixMarket matrix coordinate integer general\n")
        f.write(f"{len(features)} {len(barcodes)} {len(entries)}\n")
        for fi, bi, n in entries:
            f.write(f"{fi} {bi} {n}\n")


def main(argv=None):
    p = argparse.ArgumentParser()
    p.add_argument("counts_tsv")
    p.add_argument("out_dir")
    args = p.parse_args(argv)
    features, barcodes, entries = build_triplet(read_long(args.counts_tsv))
    write_triplet(args.out_dir, features, barcodes, entries)
    Path(os.path.join(args.out_dir, "matrix_dims.txt")).write_text(
        f"features\t{len(features)}\nbarcodes\t{len(barcodes)}\nnonzero\t{len(entries)}\n")


if __name__ == "__main__":
    main()
