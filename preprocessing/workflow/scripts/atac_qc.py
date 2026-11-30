#!/usr/bin/env python3
"""
ATAC QC from the fragments file (+ optional bam/peaks/blacklist).
Computes (audit S7): fragment-length distribution, nucleosome ratio,
mitochondrial fraction, duplicate rate, fragments-per-barcode, barcode-rank,
TSS enrichment (if GTF given), FRiP (if peaks given), blacklist fraction
(if blacklist+bedtools given).
chrM is read from the fragments file (kept by design) so mito% is computable.
"""
import argparse
import bisect
import gzip
import shutil
import subprocess
from collections import defaultdict
from pathlib import Path


def parse_tss_from_gtf(gtf_path):
    """gene-level TSS per chromosome (strand-aware), 0-based, sorted."""
    tss = defaultdict(list)
    with open(gtf_path) as f:
        for line in f:
            if line.startswith("#"):
                continue
            fields = line.split("\t")
            if len(fields) < 7 or fields[2] != "gene":
                continue
            chrom, start, end, strand = fields[0], int(fields[3]), int(fields[4]), fields[6]
            tss[chrom].append((start - 1) if strand == "+" else (end - 1))
    for c in tss:
        tss[c].sort()
    return tss


def tss_enrichment(fragment_iter, tss_by_chrom, window=2000, flank=100, center=50):
    """ENCODE-style aggregate TSS enrichment from Tn5 insertion sites (fragment
    ends), weighted by fragment count. Returns (score, normalized_profile).
    score = mean of the flank-normalized profile within +/-center of the TSS."""
    size = 2 * window + 1
    profile = [0.0] * size
    for chrom, start, end, bc, count in fragment_iter:
        positions = tss_by_chrom.get(chrom)
        if not positions:
            continue
        for ins in (start, end):                       # two Tn5 insertion sites
            lo = bisect.bisect_left(positions, ins - window)
            hi = bisect.bisect_right(positions, ins + window)
            for j in range(lo, hi):
                profile[ins - positions[j] + window] += count
    flank_vals = profile[:flank] + profile[-flank:]
    flank_mean = sum(flank_vals) / len(flank_vals) if flank_vals else 0.0
    if flank_mean <= 0:
        return 0.0, profile
    norm = [v / flank_mean for v in profile]
    center_vals = norm[window - center: window + center + 1]
    score = sum(center_vals) / len(center_vals)
    return score, norm


def iter_fragments(path):
    with gzip.open(path, "rt") as f:
        for line in f:
            line = line.rstrip("\n")
            if not line:
                continue
            chrom, start, end, bc, count = line.split("\t")
            yield chrom, int(start), int(end), bc, int(count)


def summarize(path, mito_contig="chrM"):
    per_bc = defaultdict(int)
    lengths = []
    n_unique = 0
    n_instances = 0
    n_mito_unique = 0
    n_mito_instances = 0
    nuc = {"sub_mono": 0, "mono": 0, "di": 0, "tri_plus": 0}
    for chrom, start, end, bc, count in iter_fragments(path):
        n_unique += 1
        n_instances += count
        per_bc[bc] += count
        L = end - start
        lengths.append(L)
        if chrom == mito_contig:
            n_mito_unique += 1
            n_mito_instances += count
        if L <= 147:
            nuc["sub_mono"] += 1
        elif L <= 294:
            nuc["mono"] += 1
        elif L <= 441:
            nuc["di"] += 1
        else:
            nuc["tri_plus"] += 1
    dup_rate = 1 - (n_unique / n_instances) if n_instances else 0.0
    metrics = {
        "unique_fragments": n_unique,
        "total_fragment_instances": n_instances,
        "duplicate_rate": round(dup_rate, 4),
        "n_barcodes": len(per_bc),
        "mito_fraction_unique": round(n_mito_unique / n_unique, 4) if n_unique else 0,
        "mito_fraction_instances": round(n_mito_instances / n_instances, 4) if n_instances else 0,
        "nucleosome_subMono_frac": round(nuc["sub_mono"] / n_unique, 4) if n_unique else 0,
        "nucleosome_mono_frac": round(nuc["mono"] / n_unique, 4) if n_unique else 0,
        # nucleosome signal ~ mono / nucleosome-free (Signac-style intuition)
        "nucleosome_ratio_mono_over_subMono":
            round(nuc["mono"] / nuc["sub_mono"], 4) if nuc["sub_mono"] else 0,
    }
    return metrics, lengths, per_bc


def frip(fragments_gz, peaks_bed):
    if not peaks_bed or not Path(peaks_bed).exists() or not shutil.which("bedtools"):
        return None
    total = subprocess.run(f"zcat {fragments_gz} | wc -l", shell=True,
                           capture_output=True, text=True).stdout.strip()
    inpeak = subprocess.run(
        f"bedtools intersect -u -a {fragments_gz} -b {peaks_bed} | wc -l",
        shell=True, capture_output=True, text=True).stdout.strip()
    try:
        return round(int(inpeak) / int(total), 4) if int(total) else 0.0
    except ValueError:
        return None


def blacklist_fraction(fragments_gz, blacklist_bed):
    if not blacklist_bed or not Path(blacklist_bed).exists() or not shutil.which("bedtools"):
        return None
    total = subprocess.run(f"zcat {fragments_gz} | wc -l", shell=True,
                           capture_output=True, text=True).stdout.strip()
    inbl = subprocess.run(
        f"bedtools intersect -u -a {fragments_gz} -b {blacklist_bed} | wc -l",
        shell=True, capture_output=True, text=True).stdout.strip()
    try:
        return round(int(inbl) / int(total), 4) if int(total) else 0.0
    except ValueError:
        return None


def main(argv=None):
    p = argparse.ArgumentParser()
    p.add_argument("--fragments", required=True)
    p.add_argument("--permissive-bam")
    p.add_argument("--sorted-bam")
    p.add_argument("--peaks")
    p.add_argument("--gtf")
    p.add_argument("--blacklist")
    p.add_argument("--out", required=True)
    p.add_argument("--plots-dir")
    args = p.parse_args(argv)

    metrics, lengths, per_bc = summarize(args.fragments)
    fr = frip(args.fragments, args.peaks)
    if fr is not None:
        metrics["FRiP"] = fr
    bl = blacklist_fraction(args.fragments, args.blacklist)
    if bl is not None:
        metrics["blacklist_fraction"] = bl
    if args.gtf and Path(args.gtf).exists():
        tss = parse_tss_from_gtf(args.gtf)
        score, profile = tss_enrichment(iter_fragments(args.fragments), tss)
        metrics["tss_enrichment"] = round(score, 4)
        with open(Path(args.out).with_suffix(".tss_profile.tsv"), "w") as f:
            f.write("position\tnormalized_insertions\n")
            w = (len(profile) - 1) // 2
            for i, v in enumerate(profile):
                f.write(f"{i - w}\t{v:.4f}\n")

    Path(args.out).parent.mkdir(parents=True, exist_ok=True)
    with open(args.out, "w") as f:
        f.write("metric\tvalue\n")
        for k, v in metrics.items():
            f.write(f"{k}\t{v}\n")

    # per-barcode + rank tables (always)
    ranked = sorted(per_bc.values(), reverse=True)
    with open(Path(args.out).with_suffix(".barcode_rank.tsv"), "w") as f:
        f.write("rank\tfragments\n")
        for i, v in enumerate(ranked, 1):
            f.write(f"{i}\t{v}\n")
    # fragment-length histogram
    hist = defaultdict(int)
    for L in lengths:
        hist[L] += 1
    with open(Path(args.out).with_suffix(".fraglen.tsv"), "w") as f:
        f.write("length\tcount\n")
        for L in sorted(hist):
            f.write(f"{L}\t{hist[L]}\n")
    if args.plots_dir:
        _plots(ranked, hist, Path(args.plots_dir))


def _plots(ranked, hist, outdir):
    try:
        import matplotlib
        matplotlib.use("Agg")
        import matplotlib.pyplot as plt
    except Exception:
        return
    outdir.mkdir(parents=True, exist_ok=True)
    plt.figure(figsize=(4, 4))
    plt.loglog(range(1, len(ranked) + 1), ranked)
    plt.xlabel("barcode rank"); plt.ylabel("fragments"); plt.title("ATAC barcode rank")
    plt.tight_layout(); plt.savefig(outdir / "atac_barcode_rank.png", dpi=120); plt.close()
    xs = sorted(hist)
    plt.figure(figsize=(5, 3))
    plt.plot(xs, [hist[x] for x in xs])
    plt.xlim(0, 800); plt.xlabel("fragment length"); plt.ylabel("count")
    plt.title("Fragment length distribution")
    plt.tight_layout(); plt.savefig(outdir / "atac_fraglen.png", dpi=120); plt.close()


if __name__ == "__main__":
    main()
