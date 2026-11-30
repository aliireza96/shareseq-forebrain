"""Read and write the A/B panel tables."""
import csv
import gzip

from pathlib import Path




FIG = Path(__file__).resolve().parents[1]
DATA = FIG / "data"
TYPES = ["RG1","Dorsal IPC","Cortical ExN","RG2","Ventral IPC","SPN","MGE-CIN (Lhx6+)"]
SEXES = ["Female","Male"]
LITTERS = ["A_Run2","B_prevRep1"]

def read(path):
    with (gzip.open if path.suffix == ".gz" else open)(path, "rt") as f:
        return list(csv.DictReader(f, delimiter="\t"))

def write(name, rows):
    with (DATA/name).open("w") as f:
        w=csv.DictWriter(f,fieldnames=list(rows[0]),delimiter="\t",lineterminator="\n")
        w.writeheader()
        w.writerows(rows)
