#!/usr/bin/env python3
"""
Convert `bedtools bamtobed -bedpe` output (from a name-sorted, proper-pair,
MAPQ-filtered BAM) into 4-column fragment records: chrom, start, end, barcode.

Pure transform (unit-tested). Emits one line per valid fragment to stdout.
Downstream: `sort -k1,1 -k2,2n -k3,3n -k4,4 | frag_dedup.py | bgzip ; tabix -p bed`.

This is the S2 fix: fragments are emitted for COORDINATE sorting (not barcode
sorting), so the final bgzip+tabix file is a valid Signac/ArchR fragments file.
"""
import argparse
import re
import sys

# cell barcode = R1.xxx+R2.yyy+R3.zzz  (library index intentionally excluded)
CB_RE = re.compile(r'(R1\.\d+\+R2\.\d+\+R3\.\d+)')


def bedpe_to_fragment(fields, max_len, chr_re, tn5_shift=False):
    """fields: list of BEDPE columns. Returns (chrom,start,end,bc) or None."""
    if len(fields) < 7:
        return None
    chrom1, start1, end1, chrom2, start2, end2, name = fields[:7]
    if chrom1 != chrom2:
        return None
    if not chr_re.match(chrom1):
        return None
    try:
        s = min(int(start1), int(start2))
        e = max(int(end1), int(end2))
    except ValueError:
        return None
    if tn5_shift:
        s += 4
        e -= 5
    frag_len = e - s
    if frag_len <= 0 or frag_len > max_len:
        return None
    m = CB_RE.search(name)
    if not m:
        return None
    return chrom1, s, e, m.group(1)


def main(argv=None):
    p = argparse.ArgumentParser()
    p.add_argument("--max-len", type=int, default=5000)
    p.add_argument("--chr-regex", default=r'^chr([1-9]|1[0-9]|[XYM])$')
    p.add_argument("--tn5-shift", action="store_true")
    args = p.parse_args(argv)
    chr_re = re.compile(args.chr_regex)
    out = sys.stdout
    for line in sys.stdin:
        fields = line.rstrip("\n").split("\t")
        frag = bedpe_to_fragment(fields, args.max_len, chr_re, args.tn5_shift)
        if frag is not None:
            out.write(f"{frag[0]}\t{frag[1]}\t{frag[2]}\t{frag[3]}\n")


if __name__ == "__main__":
    main()
