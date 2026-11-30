#!/usr/bin/env python3
"""
Generate barcodes.json (R1/R2/R3 round-barcode whitelists) by extracting the
dict literals from the audited Oct-2024 demux script via AST. This guarantees
byte-faithful transcription of the 96 ligation barcodes (no manual copy).

Usage:
  python make_barcodes_json.py <old_shareseq_demux.py> <out_barcodes.json>
"""
import ast
import json
import sys
from pathlib import Path


def extract_dicts(src_path: str, names):
    tree = ast.parse(Path(src_path).read_text())
    found = {}
    for node in tree.body:
        if isinstance(node, ast.Assign) and len(node.targets) == 1:
            tgt = node.targets[0]
            if isinstance(tgt, ast.Name) and tgt.id in names:
                found[tgt.id] = ast.literal_eval(node.value)
    missing = set(names) - set(found)
    if missing:
        raise SystemExit(f"missing dicts in {src_path}: {missing}")
    return found


def main():
    src = sys.argv[1] if len(sys.argv) > 1 else \
        "../audit/old_scripts_20260321/shareseq_demux.py"
    out = sys.argv[2] if len(sys.argv) > 2 else "barcodes.json"
    d = extract_dicts(src, ["R1", "R2", "R3", "P5revcomp"])
    payload = {
        "R1": d["R1"], "R2": d["R2"], "R3": d["R3"],
        "_P5revcomp_reference": d["P5revcomp"],  # old i5 names (P1.xx); reference only
        "_note": "R1/R2/R3 are the 96 SHARE-seq round-ligation barcodes (8nt). "
                 "Library i5 indexes (Ad1.5/Ad1.6) live in config libraries:, NOT here.",
    }
    Path(out).write_text(json.dumps(payload, indent=1) + "\n")
    print(f"wrote {out}: R1={len(d['R1'])} R2={len(d['R2'])} R3={len(d['R3'])} "
          f"P5ref={len(d['P5revcomp'])}")


if __name__ == "__main__":
    main()
