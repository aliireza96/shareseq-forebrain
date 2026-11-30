#!/usr/bin/env python3
"""
Collapse duplicate fragments. Input: lines `chrom start end barcode` sorted by
-k1,1 -k2,2n -k3,3n -k4,4. Output: `chrom start end barcode count` with adjacent
identical (chrom,start,end,barcode) collapsed and counted. Because the input is
coordinate-sorted, the output is a coordinate-sorted (Signac/ArchR) fragments
stream ready for bgzip + tabix.

Streaming, O(1) memory. Pure key/transition logic is unit-tested.
"""
import sys


def dedup_stream(lines):
    """Generator: yields (chrom,start,end,bc,count) tuples."""
    prev = None
    count = 0
    for line in lines:
        line = line.rstrip("\n")
        if not line:
            continue
        chrom, start, end, bc = line.split("\t")
        key = (chrom, start, end, bc)
        if key == prev:
            count += 1
        else:
            if prev is not None:
                yield (*prev, count)
            prev = key
            count = 1
    if prev is not None:
        yield (*prev, count)


def main():
    out = sys.stdout
    for chrom, start, end, bc, count in dedup_stream(sys.stdin):
        out.write(f"{chrom}\t{start}\t{end}\t{bc}\t{count}\n")


if __name__ == "__main__":
    main()
