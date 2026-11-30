#!/usr/bin/env python3
"""Summarize featureCounts *.summary files from the RNA sensitivity scan into
one TSV: each row a setting (strandedness s0/s1/s2 unique, multimapper-incl)."""
import argparse
import glob
import os
from pathlib import Path

KEYS = ["Assigned", "Unassigned_MappingQuality", "Unassigned_MultiMapping",
        "Unassigned_Ambiguity", "Unassigned_NoFeatures"]


def read_summary(path):
    d = {}
    for line in Path(path).read_text().splitlines():
        if "\t" in line and not line.startswith("Status"):
            k, v = line.split("\t", 1)
            d[k.strip()] = v.strip()
    return d


def main(argv=None):
    p = argparse.ArgumentParser()
    p.add_argument("--sens-dir", required=True)
    p.add_argument("--out", required=True)
    args = p.parse_args(argv)
    rows = []
    for summ in sorted(glob.glob(os.path.join(args.sens_dir, "*.summary"))):
        label = os.path.basename(summ).replace(".txt.summary", "")
        d = read_summary(summ)
        rows.append([label] + [d.get(k, "0") for k in KEYS])
    Path(args.out).parent.mkdir(parents=True, exist_ok=True)
    with open(args.out, "w") as f:
        f.write("setting\t" + "\t".join(KEYS) + "\n")
        for r in rows:
            f.write("\t".join(r) + "\n")


if __name__ == "__main__":
    main()
