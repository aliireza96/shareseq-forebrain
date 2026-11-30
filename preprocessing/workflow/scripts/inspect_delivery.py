#!/usr/bin/env python3
"""
Empirical FASTQ-format check for a new SHARE-seq delivery (run BEFORE the pilot).

Samples the first N read pairs and reports, without trusting any assumption:
  - R1/R2 (and optional I1/I2) read lengths
  - read-name structure: # colon fields, presence + length of the barcode construct
  - at the configured offsets, the exact+1mm match rate of R1/R2/R3 round barcodes
    against the whitelist (confirms the construct offsets are right)
  - the i5 distribution at the configured position
  - for each candidate index (Ad1.5/Ad1.6 from config), exact+1mm matches at the
    i5 position in BOTH orientations (fwd and reverse-complement), so the correct
    orientation and the RNA-vs-ATAC assignment are chosen from evidence

Writes a JSON + prints a human verdict. Resolves audit uncertainties U1-U6.
"""
import argparse
import gzip
import json
import os
import sys
from collections import Counter
from pathlib import Path

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import shareseq_demux as D  # noqa: E402


def head_reads(path, n):
    out = []
    with gzip.open(path, "rt") as f:
        for _ in range(n):
            rec = [f.readline() for _ in range(4)]
            if rec[0] == "":
                break
            out.append(rec)
    return out


def match_rate(raw_list, whitelist, corr):
    c = Counter()
    for q in raw_list:
        _, status = D.match_barcode(q, whitelist, corr)
        c[status] += 1
    total = sum(c.values()) or 1
    return {k: round(v / total, 4) for k, v in c.items()}, dict(c)


def main(argv=None):
    p = argparse.ArgumentParser()
    p.add_argument("-1", "--r1", required=True)
    p.add_argument("-2", "--r2")
    p.add_argument("--i1")
    p.add_argument("--i2")
    p.add_argument("-c", "--config", required=True)
    p.add_argument("-n", "--n-reads", type=int, default=200000)
    p.add_argument("--out", required=True)
    args = p.parse_args(argv)

    cfg = D.load_config(args.config)
    layout = D.Layout.from_config(cfg.get("read_layout", {}))
    wl = D.load_whitelists(cfg["barcodes_json"])
    maxmm = int(cfg.get("mismatch", {}).get("max_mismatch", 1))
    corr = {k: D.build_correction_map(wl[k], maxmm) for k in ("R1", "R2", "R3")}

    r1 = head_reads(args.r1, args.n_reads)
    r2 = head_reads(args.r2, args.n_reads) if args.r2 else [["", "\n", "", ""]] * len(r1)

    report = {"n_sampled": len(r1), "files": {}}
    report["files"]["R1_len"] = len(r1[0][1].rstrip("\n")) if r1 else None
    if args.r2:
        report["files"]["R2_len"] = len(r2[0][1].rstrip("\n")) if r2 else None
    for lab, path in [("I1", args.i1), ("I2", args.i2)]:
        if path:
            h = head_reads(path, 5)
            report["files"][f"{lab}_len"] = len(h[0][1].rstrip("\n")) if h else None
            report["files"][f"{lab}_example_seq"] = h[0][1].rstrip("\n") if h else None

    # read-name structure (construct length measured from the configured source)
    hparts = r1[0][0].rstrip("\n").split(maxsplit=1)
    id_token = hparts[0]
    comment = hparts[1] if len(hparts) > 1 else ""
    if layout.construct_source == "comment_i1":
        idx1 = comment.split(":")[-1].split("+")[0]
        construct_len = len(idx1) - layout.i7_prefix_len
    else:
        fields = id_token.split(":")
        construct_len = len(fields[layout.construct_colon_index]) if len(fields) > layout.core_id_colon_fields else 0
    report["read_name"] = {
        "example": r1[0][0].rstrip("\n"),
        "construct_source": layout.construct_source,
        "n_colon_fields": len(id_token.split(":")),
        "construct_len": construct_len,
    }

    # parse + barcode/i5 tallies
    r1_raw, r2_raw, r3_raw, i5_raw = [], [], [], []
    malformed = 0
    for rec1, rec2 in zip(r1, r2):
        raw, reason = D.parse_raw(rec1[0], rec1[1], rec2[1], layout)
        if raw is None:
            malformed += 1
            continue
        r1_raw.append(raw.r1); r2_raw.append(raw.r2)
        r3_raw.append(raw.r3); i5_raw.append(raw.i5)
    report["malformed_fraction"] = round(malformed / max(len(r1), 1), 4)

    report["barcode_match_rates"] = {}
    for name, raws, key in [("R1", r1_raw, "R1"), ("R2", r2_raw, "R2"), ("R3", r3_raw, "R3")]:
        rates, counts = match_rate(raws, wl[key], corr[key])
        report["barcode_match_rates"][name] = rates

    i5_counter = Counter(i5_raw)
    report["i5_top"] = i5_counter.most_common(10)

    # candidate index assignment in both orientations
    cand = []
    for lib in cfg.get("libraries", []):
        seq = lib.get("sequence", "")
        cand.append((lib["name"], lib["type"], lib["primer"], seq))
    report["index_assignment"] = []
    n = len(i5_raw) or 1
    for name, typ, primer, seq in cand:
        if not seq or seq.startswith("<<"):
            report["index_assignment"].append(
                {"library": name, "primer": primer, "note": "sequence not set in config"})
            continue
        fwd = sum(i5_counter.get(seq, 0) for _ in [0])
        rc = revcomp = D.revcomp(seq)
        rc_count = i5_counter.get(revcomp, 0)
        report["index_assignment"].append({
            "library": name, "type": typ, "primer": primer, "sequence": seq,
            "fwd_exact_frac": round(fwd / n, 4),
            "revcomp_seq": revcomp, "revcomp_exact_frac": round(rc_count / n, 4),
            "recommended_orientation": "fwd" if fwd >= rc_count else "rc",
        })

    Path(args.out).parent.mkdir(parents=True, exist_ok=True)
    Path(args.out).write_text(json.dumps(report, indent=2) + "\n")

    # human verdict
    print("=== SHARE-seq delivery inspection ===")
    print(f"sampled {report['n_sampled']} reads; R1 len={report['files'].get('R1_len')} "
          f"R2 len={report['files'].get('R2_len')}")
    rn = report["read_name"]
    print(f"read-name: {rn['n_colon_fields']} colon fields, source={rn['construct_source']}, "
          f"construct length={rn['construct_len']} (expect 91)")
    print(f"malformed fraction: {report['malformed_fraction']}")
    for k, v in report["barcode_match_rates"].items():
        ok = (v.get('exact', 0) + v.get('corrected', 0))
        print(f"  {k} match (exact+corrected): {ok:.3f}  detail={v}")
    print("i5 top:", report["i5_top"][:5])
    for a in report["index_assignment"]:
        if "sequence" in a:
            print(f"  {a['library']} ({a['primer']}): fwd={a['fwd_exact_frac']} "
                  f"rc={a['revcomp_exact_frac']} -> use {a['recommended_orientation']}")
    print(f"\nwrote {args.out}")


if __name__ == "__main__":
    main()
