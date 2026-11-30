"""Prepare the postfilter QC table and extract atlas markers for Figure S1."""

import csv
import gzip
import subprocess
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parents[1]
TABLES = (
    HERE.parents[1] / "study/downstream/results/tables"
)


def rows(f):
    return csv.DictReader(f, delimiter="\t")


for script in ("audit_annotation_markers.R", "export_markers.R"):
    subprocess.run(["Rscript", script], cwd=HERE / "scripts", check=True)

subprocess.run(
    [sys.executable, str(HERE / "scripts/export_rg_comparison.py")], check=True
)

with gzip.open(HERE / "data/S1BC_nuclei.tsv.gz", "wt") as f:
    writer = csv.writer(f, delimiter="\t", lineterminator="\n")
    writer.writerow(["barcode", "litter", "sex", "genotype", "umi", "genes"])
    for run, litter, floor, expected in [
        ("run2", "A", 1000, 10650),
        ("prev1", "B", 300, 2668),
    ]:
        n = 0
        with gzip.open(
            TABLES / f"01_{run}_barcode_manifest_with_doublets.tsv.gz", "rt"
        ) as src:
            for r in rows(src):
                if (
                    r["pass_relaxed"] == "TRUE"
                    and r["scDblFinder_class"] == "singlet"
                    and int(r["nUMI"]) >= floor
                ):
                    writer.writerow(
                        [
                            r["cell_id_prefixed"],
                            litter,
                            r["sex"],
                            r["zygosity"],
                            r["nUMI"],
                            r["nGene"],
                        ]
                    )
                    n += 1
        assert n == expected
