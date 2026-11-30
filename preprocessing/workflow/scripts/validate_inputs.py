#!/usr/bin/env python3
"""
Input validation for a SHARE-seq Run2 delivery (audit acceptance: inputs are
verified before the pilot). Checks: existence, gzip integrity, R1/R2 read-count
sync, read lengths vs expected cycles, and (optional) index-read presence.

Writes results/validation/validation.json. Pure helpers are unit-testable.
Read counting streams the file (no full load); on full data this runs as a
compute-node rule, never on the login node.
"""
import argparse
import gzip
import hashlib
import json
import os
from pathlib import Path


def gzip_ok(path):
    """Stream-decompress to detect truncation/CRC errors. Returns (ok, error)."""
    try:
        with gzip.open(path, "rb") as f:
            while f.read(1 << 22):
                pass
        return True, None
    except Exception as e:  # noqa: BLE001
        return False, str(e)


def count_reads_and_len(path):
    """Return (n_reads, first_read_len). Streams; counts 4-line records."""
    n_lines = 0
    first_len = None
    with gzip.open(path, "rt") as f:
        for i, line in enumerate(f):
            if i == 1:
                first_len = len(line.rstrip("\n"))
            n_lines += 1
    return n_lines // 4, first_len


def mate_id(header):
    """Cluster id token (before first whitespace). R1 and R2 of a true pair share
    this identically (the barcode construct is in both), so equality verifies the
    two records are mates - not just that the files have equal length."""
    return header.split(maxsplit=1)[0] if header else ""


def stream_pair_sync(r1_path, r2_path):
    """Lockstep pass over R1/R2 (one read of each, same I/O as two separate counts).
    Counts pairs, captures read lengths, and verifies EVERY mate id matches, catching
    reordered/shifted files that equal-count checks miss."""
    n_pairs = 0
    r1_len = r2_len = None
    mate_mismatches = 0
    first_mismatch = None
    length_mismatch = False
    with gzip.open(r1_path, "rt") as f1, gzip.open(r2_path, "rt") as f2:
        while True:
            h1 = f1.readline(); s1 = f1.readline(); f1.readline(); f1.readline()
            h2 = f2.readline(); s2 = f2.readline(); f2.readline(); f2.readline()
            e1, e2 = (h1 == ""), (h2 == "")
            if e1 and e2:
                break
            if e1 != e2:                      # one mate ended before the other
                length_mismatch = True
                break
            if n_pairs == 0:
                r1_len = len(s1.rstrip("\n")); r2_len = len(s2.rstrip("\n"))
            if mate_id(h1) != mate_id(h2):
                mate_mismatches += 1
                if first_mismatch is None:
                    first_mismatch = {"pair": n_pairs, "r1": mate_id(h1), "r2": mate_id(h2)}
            n_pairs += 1
    return {"n_pairs": n_pairs, "r1_len": r1_len, "r2_len": r2_len,
            "length_mismatch": length_mismatch, "mate_mismatches": mate_mismatches,
            "first_mismatch": first_mismatch}


def sha256(path, limit=None):
    h = hashlib.sha256()
    read = 0
    with open(path, "rb") as f:
        for block in iter(lambda: f.read(1 << 20), b""):
            if limit is not None and read + len(block) > limit:
                h.update(block[: limit - read])
                break
            h.update(block)
            read += len(block)
    return h.hexdigest()


def validate(r1, r2, expected=None, i1=None, i2=None, do_count=True):
    expected = expected or {}
    result = {"files": {}, "checks": {}, "ok": True}
    for label, path in [("R1", r1), ("R2", r2), ("I1", i1), ("I2", i2)]:
        if path is None:
            continue
        exists = os.path.exists(path)
        entry = {"path": path, "exists": exists}
        if exists:
            ok, err = gzip_ok(path)
            entry["gzip_ok"] = ok
            if not ok:
                entry["gzip_error"] = err
                result["ok"] = False
            # R1/R2 counts+lengths come from the lockstep mate-id pass below;
            # here count only the index reads (I1/I2).
            if do_count and ok and label in ("I1", "I2"):
                n, ln = count_reads_and_len(path)
                entry["n_reads"] = n
                entry["read_length"] = ln
        else:
            result["ok"] = False
        result["files"][label] = entry

    r1e, r2e = result["files"].get("R1", {}), result["files"].get("R2", {})
    if do_count and r1e.get("gzip_ok") and r2e.get("gzip_ok"):
        ps = stream_pair_sync(r1, r2)
        r1e["n_reads"] = r2e["n_reads"] = ps["n_pairs"]
        r1e["read_length"], r2e["read_length"] = ps["r1_len"], ps["r2_len"]
        synced = (not ps["length_mismatch"]) and ps["mate_mismatches"] == 0
        result["checks"]["r1_r2_sync"] = synced
        result["checks"]["r1_r2_mate_ids_match"] = ps["mate_mismatches"] == 0
        result["checks"]["r1_r2_length_mismatch"] = ps["length_mismatch"]
        if ps["first_mismatch"]:
            result["checks"]["first_mate_mismatch"] = ps["first_mismatch"]
        result["ok"] = result["ok"] and synced
    for label, key in [("R1", "r1_cycles"), ("R2", "r2_cycles"),
                       ("I1", "i1_cycles"), ("I2", "i2_cycles")]:
        exp = expected.get(key)
        got = result["files"].get(label, {}).get("read_length")
        if exp is not None and got is not None:
            ok = (got == exp)
            result["checks"][f"{label}_length_matches_expected"] = ok
            result["ok"] = result["ok"] and ok
    return result


def main(argv=None):
    p = argparse.ArgumentParser()
    p.add_argument("-1", "--r1", required=True)
    p.add_argument("-2", "--r2", required=True)
    p.add_argument("--i1")
    p.add_argument("--i2")
    p.add_argument("--out", required=True)
    p.add_argument("--no-count", action="store_true")
    p.add_argument("--r1-cycles", type=int)
    p.add_argument("--r2-cycles", type=int)
    p.add_argument("--i1-cycles", type=int)
    p.add_argument("--i2-cycles", type=int)
    args = p.parse_args(argv)
    expected = {k: getattr(args, k.replace("-", "_"))
                for k in ("r1_cycles", "r2_cycles", "i1_cycles", "i2_cycles")}
    res = validate(args.r1, args.r2, expected, args.i1, args.i2,
                   do_count=not args.no_count)
    Path(args.out).parent.mkdir(parents=True, exist_ok=True)
    Path(args.out).write_text(json.dumps(res, indent=2) + "\n")
    raise SystemExit(0 if res["ok"] else 3)


if __name__ == "__main__":
    main()
