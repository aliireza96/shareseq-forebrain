#!/usr/bin/env python3
"""
RNA QC from umi_tools count long output (gene<TAB>cell<TAB>count).
Computes per-barcode genes & UMIs, barcode-rank, and a threshold table
(>=min_genes, >=min_umis) REPORTED only -- never applied to the matrix.
"""
import argparse
import gzip
from collections import defaultdict
from pathlib import Path


def _open(p):
    return gzip.open(p, "rt") if str(p).endswith(".gz") else open(p)


def per_barcode_stats(rows):
    genes = defaultdict(int)
    umis = defaultdict(int)
    for gene, cell, count in rows:
        genes[cell] += 1
        umis[cell] += int(count)
    return genes, umis


def read_counts(path):
    with _open(path) as f:
        f.readline()
        for line in f:
            line = line.rstrip("\n")
            if line:
                g, c, n = line.split("\t")
                yield g, c, n


def threshold_table(genes, umis, min_genes, min_umis):
    bcs = list(genes)
    pass_g = sum(1 for b in bcs if genes[b] >= min_genes)
    pass_u = sum(1 for b in bcs if umis[b] >= min_umis)
    pass_both = sum(1 for b in bcs if genes[b] >= min_genes and umis[b] >= min_umis)
    return {
        "n_barcodes": len(bcs),
        "total_umis": sum(umis.values()),
        "median_genes_per_bc": _median([genes[b] for b in bcs]),
        "median_umis_per_bc": _median([umis[b] for b in bcs]),
        f"barcodes_ge_{min_genes}_genes": pass_g,
        f"barcodes_ge_{min_umis}_umis": pass_u,
        "barcodes_pass_both": pass_both,
    }


def _median(xs):
    if not xs:
        return 0
    xs = sorted(xs)
    n = len(xs)
    return xs[n // 2] if n % 2 else (xs[n // 2 - 1] + xs[n // 2]) / 2


def main(argv=None):
    p = argparse.ArgumentParser()
    p.add_argument("--counts", required=True)
    p.add_argument("--star-log")
    p.add_argument("--min-genes", type=int, default=200)
    p.add_argument("--min-umis", type=int, default=300)
    p.add_argument("--out", required=True)
    p.add_argument("--plots-dir")
    args = p.parse_args(argv)

    genes, umis = per_barcode_stats(read_counts(args.counts))
    tbl = threshold_table(genes, umis, args.min_genes, args.min_umis)

    Path(args.out).parent.mkdir(parents=True, exist_ok=True)
    with open(args.out, "w") as f:
        f.write("metric\tvalue\n")
        for k, v in tbl.items():
            f.write(f"{k}\t{v}\n")

    # barcode-rank table (always) + plot (if matplotlib present)
    ranked = sorted(umis.values(), reverse=True)
    rank_path = Path(args.out).with_suffix(".barcode_rank.tsv")
    with open(rank_path, "w") as f:
        f.write("rank\tumis\n")
        for i, v in enumerate(ranked, 1):
            f.write(f"{i}\t{v}\n")
    if args.plots_dir:
        _try_rank_plot(ranked, Path(args.plots_dir) / "rna_barcode_rank.png")


def _try_rank_plot(ranked, out):
    try:
        import matplotlib
        matplotlib.use("Agg")
        import matplotlib.pyplot as plt
    except Exception:
        return
    out.parent.mkdir(parents=True, exist_ok=True)
    plt.figure(figsize=(4, 4))
    plt.loglog(range(1, len(ranked) + 1), ranked)
    plt.xlabel("barcode rank"); plt.ylabel("UMIs"); plt.title("RNA barcode rank")
    plt.tight_layout(); plt.savefig(out, dpi=120); plt.close()


if __name__ == "__main__":
    main()
