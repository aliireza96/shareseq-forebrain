#!/usr/bin/env python3
"""Aggregate per-stage QC tables/JSON into one Markdown report."""
import argparse
import json
from pathlib import Path


def read_tsv(path):
    rows = []
    for line in Path(path).read_text().splitlines():
        if line.strip():
            rows.append(line.split("\t"))
    return rows


def tsv_to_md(path):
    rows = read_tsv(path)
    if not rows:
        return "_(empty)_\n"
    out = ["| " + " | ".join(rows[0]) + " |",
           "| " + " | ".join("---" for _ in rows[0]) + " |"]
    for r in rows[1:]:
        out.append("| " + " | ".join(r) + " |")
    return "\n".join(out) + "\n"


def main(argv=None):
    p = argparse.ArgumentParser()
    p.add_argument("--results", required=True)
    p.add_argument("--out", required=True)
    args = p.parse_args(argv)
    R = Path(args.results)
    md = ["# SHARE-seq Run2 preprocessing QC report\n"]

    accs = sorted(R.glob("demux/*_demux_accounting.json"))
    if accs:
        md.append("## Demultiplexing accounting (per library)\n")
        for acc in accs:
            d = json.loads(acc.read_text())
            lib = acc.name.replace("_demux_accounting.json", "")
            total = d.get("total_reads")
            md.append(f"### {lib}")
            md.append(f"- total reads: **{total:,}**" if isinstance(total, int) else f"- total reads: {total}")
            md.append(f"- assigned: **{d.get('assigned_reads')}**, accounting closes: **{d.get('accounting_closes')}**")
            for k, v in (d.get("assigned_per_library") or {}).items():
                md.append(f"  - assigned {k}: {v}")
            md.append("- rejected: " + ", ".join(f"{k}={v}" for k, v in (d.get("rejected") or {}).items()))
            md.append("")

    for label, pattern in [("RNA QC", "rna/*/qc/*.rna_qc.tsv"),
                           ("RNA sensitivity", "rna/*/sensitivity/*.sensitivity.tsv"),
                           ("ATAC QC", "atac/*/qc/*.atac_qc.tsv"),
                           ("Cross-modality", "crossmodality/crossmodality_qc.tsv")]:
        files = sorted(R.glob(pattern))
        if files:
            md.append(f"## {label}\n")
            for fp in files:
                md.append(f"**{fp.relative_to(R)}**\n")
                md.append(tsv_to_md(fp))

    prov = R / "provenance" / "provenance.json"
    if prov.exists():
        d = json.loads(prov.read_text())
        md.append("## Provenance\n")
        md.append(f"- timestamp: {d.get('timestamp')}  git: {d.get('git_commit')}\n")
        md.append("Software versions:\n")
        for k, v in (d.get("software_versions") or {}).items():
            md.append(f"  - {k}: {v}")
        md.append("\nChecksums:\n")
        for k, v in (d.get("checksums") or {}).items():
            md.append(f"  - {k}: {v}")

    Path(args.out).parent.mkdir(parents=True, exist_ok=True)
    Path(args.out).write_text("\n".join(md) + "\n")


if __name__ == "__main__":
    main()
