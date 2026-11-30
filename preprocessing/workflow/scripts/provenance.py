#!/usr/bin/env python3
"""
Provenance capture: software versions, reference + barcode checksums, config
snapshot, git commit, timestamp, SLURM job id. Failures to probe a tool are
recorded rather than fatal.
"""
import argparse
import hashlib
import json
import os
import subprocess
import time
from pathlib import Path

TOOLS = {
    "python": ["python", "--version"],
    "STAR": ["STAR", "--version"],
    "samtools": ["samtools", "--version"],
    "featureCounts": ["featureCounts", "-v"],
    "bowtie2": ["bowtie2", "--version"],
    "bedtools": ["bedtools", "--version"],
    "umi_tools": ["umi_tools", "--version"],
    "macs2": ["macs2", "--version"],
    "bgzip": ["bgzip", "--version"],
    "tabix": ["tabix", "--version"],
    "snakemake": ["snakemake", "--version"],
}


def probe(cmd):
    try:
        out = subprocess.run(cmd, capture_output=True, text=True, timeout=30)
        return (out.stdout + out.stderr).strip().splitlines()[0] if (out.stdout or out.stderr) else ""
    except Exception as e:  # noqa: BLE001
        return f"<unavailable: {e}>"


def sha256(path):
    if not path or not os.path.exists(path):
        return None
    if os.path.isdir(path):
        # checksum the sorted listing + sizes (index dirs are large; identity only)
        h = hashlib.sha256()
        for root, _, files in os.walk(path):
            for fn in sorted(files):
                fp = os.path.join(root, fn)
                h.update(fn.encode())
                h.update(str(os.path.getsize(fp)).encode())
        return "dirhash:" + h.hexdigest()
    h = hashlib.sha256()
    with open(path, "rb") as f:
        for b in iter(lambda: f.read(1 << 20), b""):
            h.update(b)
    return h.hexdigest()


def git_commit():
    try:
        return subprocess.run(["git", "rev-parse", "HEAD"], capture_output=True,
                              text=True).stdout.strip() or None
    except Exception:
        return None


def main(argv=None):
    p = argparse.ArgumentParser()
    p.add_argument("--config", required=True)
    p.add_argument("--barcodes", required=True)
    p.add_argument("--gtf")
    p.add_argument("--star-index")
    p.add_argument("--bowtie2-index")
    p.add_argument("--out", required=True)
    args = p.parse_args(argv)

    prov = {
        "timestamp": time.strftime("%Y-%m-%dT%H:%M:%S%z"),
        "slurm_job_id": os.environ.get("SLURM_JOB_ID"),
        "git_commit": git_commit(),
        "software_versions": {name: probe(cmd) for name, cmd in TOOLS.items()},
        "checksums": {
            "config": sha256(args.config),
            "barcodes_json": sha256(args.barcodes),
            "gtf": sha256(args.gtf),
            "star_index": sha256(args.star_index),
            "bowtie2_index": sha256(args.bowtie2_index),
        },
        "config_snapshot": Path(args.config).read_text(),
    }
    Path(args.out).parent.mkdir(parents=True, exist_ok=True)
    Path(args.out).write_text(json.dumps(prov, indent=2) + "\n")


if __name__ == "__main__":
    main()
