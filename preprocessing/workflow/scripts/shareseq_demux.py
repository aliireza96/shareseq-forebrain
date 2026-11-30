#!/usr/bin/env python3
"""Extract three-round cell barcodes and RNA UMIs from SHARE-seq read pairs.

Reads are written in input order. The per-library report counts each pair once
as assigned or rejected and records barcode corrections by round.
"""

import argparse
import gzip
import hashlib
import json
import logging
import os
import shutil
import sys
import tempfile
import time
from collections import Counter
from concurrent.futures import ProcessPoolExecutor
from dataclasses import dataclass, field
from pathlib import Path
from typing import Dict, List, Optional, Tuple

# --------------------------------------------------------------------------- #
# Barcode matching: exact / corrected / ambiguous / invalid                   #
# --------------------------------------------------------------------------- #

_COMPLEMENT = str.maketrans("ACGTNacgtn", "TGCANtgcan")

AMBIGUOUS = "<AMBIGUOUS>"


def revcomp(seq: str) -> str:
    return seq.translate(_COMPLEMENT)[::-1]


def hamming(a: str, b: str) -> int:
    if len(a) != len(b):
        return 10 ** 9
    return sum(c1 != c2 for c1, c2 in zip(a, b))


def build_correction_map(whitelist: Dict[str, str], max_mismatch: int) -> Dict[str, str]:
    """
    Precompute a 1-mismatch correction map for O(1) lookup.

    Returns a dict mapping every sequence within `max_mismatch` of exactly one
    whitelist barcode to that barcode's NAME, and every sequence within
    `max_mismatch` of >1 whitelist barcodes to AMBIGUOUS. Exact sequences are
    not stored here (they are looked up directly in the whitelist).

    Only max_mismatch in {0, 1} is supported (1 is the SHARE-seq standard).
    """
    if max_mismatch not in (0, 1):
        raise ValueError("max_mismatch must be 0 or 1")
    corr: Dict[str, str] = {}
    if max_mismatch == 0:
        return corr
    bases = "ACGT"
    seq_to_name = whitelist
    for seq, name in seq_to_name.items():
        for i, original in enumerate(seq):
            for b in bases:
                if b == original:
                    continue
                neighbor = seq[:i] + b + seq[i + 1:]
                if neighbor in seq_to_name:
                    continue  # exact for another barcode; handled by direct lookup
                if neighbor in corr:
                    if corr[neighbor] != name:
                        corr[neighbor] = AMBIGUOUS
                else:
                    corr[neighbor] = name
    return corr


def match_barcode(query: str,
                  whitelist: Dict[str, str],
                  correction: Dict[str, str]) -> Tuple[Optional[str], str]:
    """
    Returns (barcode_name_or_None, status) where status is one of:
    'exact', 'corrected', 'ambiguous', 'invalid'.
    """
    name = whitelist.get(query)
    if name is not None:
        return name, "exact"
    corr = correction.get(query)
    if corr is None:
        return None, "invalid"
    if corr == AMBIGUOUS:
        return None, "ambiguous"
    return corr, "corrected"


# --------------------------------------------------------------------------- #
# Read-structure parsing (config-driven, defaults match verified Oct-2024)    #
# --------------------------------------------------------------------------- #

@dataclass
class Layout:
    """Where each element sits in the delivered reads.

    construct_source selects WHERE the ligation-barcode construct is read from:
      "id_colon"   (Oct-2024 / pooled): the construct is a ':'-field of the read-id
                   token (index `construct_colon_index`); i5 is in the comment '+'.
      "comment_i1" (Jun-2026 / facility-demuxed): the read-id is standard 7-field
                   and the comment is `<read#>:N:0:<i7+construct>+<i5>`. The index1
                   string (before '+') is i7(`i7_prefix_len`) + construct; strip the
                   i7 to get the construct. i5 is the part after '+'.
    barcode offsets (r1/r2/r3_slice) are applied to the construct in either mode.
    """
    construct_source: str = "id_colon"   # "id_colon" | "comment_i1"
    construct_colon_index: int = -1      # id_colon: which ':'-field holds the construct
    i7_prefix_len: int = 0               # comment_i1: i7 bp to strip from the front of index1
    core_id_colon_fields: int = 7        # keep first N ':'-fields as the aligner-safe read id
    r1_slice: Tuple[int, int] = (7, 15)
    r2_slice: Tuple[int, int] = (45, 53)
    r3_slice: Tuple[int, int] = (83, 91)
    i5_plus_index: int = 1               # comment.split('+')[i5_plus_index]
    i5_revcomp: bool = False             # apply RC to observed i5 before lookup
    umi_read: str = "R2"                 # which read carries the RNA UMI
    umi_slice: Tuple[int, int] = (0, 10)

    @staticmethod
    def from_config(d: dict) -> "Layout":
        d = d or {}
        def tup(key, default):
            v = d.get(key, default)
            return (int(v[0]), int(v[1]))
        return Layout(
            construct_source=str(d.get("construct_source", "id_colon")),
            construct_colon_index=int(d.get("construct_colon_index", -1)),
            i7_prefix_len=int(d.get("i7_prefix_len", 0)),
            core_id_colon_fields=int(d.get("core_id_colon_fields", 7)),
            r1_slice=tup("r1_slice", (7, 15)),
            r2_slice=tup("r2_slice", (45, 53)),
            r3_slice=tup("r3_slice", (83, 91)),
            i5_plus_index=int(d.get("i5_plus_index", 1)),
            i5_revcomp=bool(d.get("i5_revcomp", False)),
            umi_read=str(d.get("umi_read", "R2")),
            umi_slice=tup("umi_slice", (0, 10)),
        )


@dataclass
class RawFields:
    core_id: str
    r1: str
    r2: str
    r3: str
    i5: str
    umi: str


def parse_raw(r1_header: str, r1_seq: str, r2_seq: str,
              layout: Layout) -> Tuple[Optional[RawFields], Optional[str]]:
    """
    Extract raw barcode/UMI substrings from one read pair.
    Returns (RawFields, None) or (None, reason) where reason is a malformed-*
    rejection category. Pure and side-effect free.
    """
    header = r1_header.rstrip("\n")
    parts = header.split(maxsplit=1)
    id_token = parts[0]
    comment = parts[1] if len(parts) > 1 else ""
    id_fields = id_token.split(":")
    core_id = ":".join(id_fields[:layout.core_id_colon_fields])
    last_comment_field = comment.split(":")[-1] if comment else ""

    if layout.construct_source == "comment_i1":
        # comment = "<read#>:N:0:<i7+construct>+<i5>"; index1 before '+', i5 after.
        if "+" not in last_comment_field:
            return None, "malformed_header_no_index"
        index1 = last_comment_field.split("+")[0]
        construct = index1[layout.i7_prefix_len:]   # strip i7 -> construct
    else:  # "id_colon": construct is a ':'-field of the read-id token
        if len(id_fields) <= layout.core_id_colon_fields:
            return None, "malformed_header_no_construct"
        construct = id_fields[layout.construct_colon_index]

    need = max(layout.r1_slice[1], layout.r2_slice[1], layout.r3_slice[1])
    if len(construct) < need:
        return None, "malformed_construct_too_short"

    r1 = construct[layout.r1_slice[0]:layout.r1_slice[1]]
    r2 = construct[layout.r2_slice[0]:layout.r2_slice[1]]
    r3 = construct[layout.r3_slice[0]:layout.r3_slice[1]]

    if "+" not in last_comment_field:
        return None, "malformed_header_no_index"
    try:
        i5 = last_comment_field.split("+")[layout.i5_plus_index]
    except IndexError:
        return None, "malformed_header_no_index"
    i5 = i5.strip()
    if layout.i5_revcomp:
        i5 = revcomp(i5)

    umi_src = r2_seq if layout.umi_read == "R2" else r1_seq
    umi = umi_src.rstrip("\n")[layout.umi_slice[0]:layout.umi_slice[1]]

    return RawFields(core_id=core_id, r1=r1, r2=r2, r3=r3, i5=i5, umi=umi), None


# --------------------------------------------------------------------------- #
# Classification into a single accounting bucket                              #
# --------------------------------------------------------------------------- #

@dataclass
class BarcodeMaps:
    r1_wl: Dict[str, str]
    r1_corr: Dict[str, str]
    r2_wl: Dict[str, str]
    r2_corr: Dict[str, str]
    r3_wl: Dict[str, str]
    r3_corr: Dict[str, str]
    i5_wl: Dict[str, str]            # i5 seq -> library name
    i5_corr: Dict[str, str]
    lib_type: Dict[str, str]         # library name -> "RNA" | "ATAC"

    @staticmethod
    def build(whitelists: Dict[str, Dict[str, str]],
              library_map: Dict[str, dict],
              max_mismatch: int) -> "BarcodeMaps":
        i5_wl = {seq: info["name"] for seq, info in library_map.items()}
        lib_type = {info["name"]: info["type"] for info in library_map.values()}
        return BarcodeMaps(
            r1_wl=whitelists["R1"],
            r1_corr=build_correction_map(whitelists["R1"], max_mismatch),
            r2_wl=whitelists["R2"],
            r2_corr=build_correction_map(whitelists["R2"], max_mismatch),
            r3_wl=whitelists["R3"],
            r3_corr=build_correction_map(whitelists["R3"], max_mismatch),
            i5_wl=i5_wl,
            i5_corr=build_correction_map(i5_wl, max_mismatch),
            lib_type=lib_type,
        )


@dataclass
class Decision:
    assigned: bool
    library: Optional[str] = None
    lib_type: Optional[str] = None
    cell_barcode: Optional[str] = None   # R1+R2+R3 names (NO library index)
    umi: Optional[str] = None
    reason: Optional[str] = None         # rejection category if not assigned
    # status of each element for exact/corrected stats
    statuses: Dict[str, str] = field(default_factory=dict)


def classify(raw: RawFields, maps: BarcodeMaps, require_umi_for_rna: bool,
             min_umi_len: int) -> Decision:
    """Funnel: R1 -> R2 -> R3 -> i5. Each read lands in exactly one bucket."""
    statuses = {}
    r1_name, s = match_barcode(raw.r1, maps.r1_wl, maps.r1_corr)
    statuses["r1"] = s
    if r1_name is None:
        return Decision(False, reason=f"{s}_r1", statuses=statuses)

    r2_name, s = match_barcode(raw.r2, maps.r2_wl, maps.r2_corr)
    statuses["r2"] = s
    if r2_name is None:
        return Decision(False, reason=f"{s}_r2", statuses=statuses)

    r3_name, s = match_barcode(raw.r3, maps.r3_wl, maps.r3_corr)
    statuses["r3"] = s
    if r3_name is None:
        return Decision(False, reason=f"{s}_r3", statuses=statuses)

    lib_name, s = match_barcode(raw.i5, maps.i5_wl, maps.i5_corr)
    statuses["i5"] = s
    if lib_name is None:
        return Decision(False, reason=f"{s}_i5", statuses=statuses)

    lib_type = maps.lib_type[lib_name]
    cb = f"{r1_name}+{r2_name}+{r3_name}"
    umi = None
    if lib_type == "RNA":
        umi = raw.umi
        if require_umi_for_rna and (umi is None or len(umi) < min_umi_len):
            return Decision(False, reason="short_umi", statuses=statuses)
    return Decision(True, library=lib_name, lib_type=lib_type,
                    cell_barcode=cb, umi=umi, statuses=statuses)


def build_read_name(core_id: str, cell_barcode: str, umi: Optional[str]) -> str:
    """Aligner-safe read id (no whitespace). Downstream CB/UB extraction:
    split on '_' -> ATAC: [core, CB]; RNA: [core, CB, UMI]. CB uses '+' internally."""
    if umi:
        return f"{core_id}_{cell_barcode}_{umi}"
    return f"{core_id}_{cell_barcode}"


# --------------------------------------------------------------------------- #
# Chunked, paired, deterministic driver                                       #
# --------------------------------------------------------------------------- #

def iter_chunks(f1, f2, chunk_size: int):
    """Yield (chunk_index, [(r1_record_lines, r2_record_lines), ...]).
    Raises ValueError on R1/R2 desynchronization (one mate ends early)."""
    chunk_index = 0
    while True:
        records = []
        for _ in range(chunk_size):
            r1 = [f1.readline() for _ in range(4)]
            r2 = [f2.readline() for _ in range(4)]
            r1_empty = (r1[0] == "")
            r2_empty = (r2[0] == "")
            if r1_empty and r2_empty:
                break
            if r1_empty != r2_empty:
                raise ValueError("R1/R2 desynchronized: one mate ended before the other")
            if "" in r1 or "" in r2:
                raise ValueError("Truncated FASTQ record (incomplete 4-line block)")
            records.append((r1, r2))
        if not records:
            break
        yield chunk_index, records
        chunk_index += 1


def process_chunk(chunk_index: int, records, maps: BarcodeMaps, layout: Layout,
                  require_umi_for_rna: bool, min_umi_len: int):
    """Worker: returns (chunk_index, counts(Counter), {lib: {'r1': str, 'r2': str}})."""
    counts = Counter()
    # exact/corrected/ambiguous/invalid per element, among reads that reached it
    status_counts = Counter()
    out: Dict[str, Dict[str, list]] = {}
    for r1_lines, r2_lines in records:
        counts["total"] += 1
        raw, reason = parse_raw(r1_lines[0], r1_lines[1], r2_lines[1], layout)
        if raw is None:
            counts[reason] += 1
            continue
        d = classify(raw, maps, require_umi_for_rna, min_umi_len)
        for elem, st in d.statuses.items():
            status_counts[f"{elem}_{st}"] += 1
        if not d.assigned:
            counts[d.reason] += 1
            continue
        counts["assigned"] += 1
        counts[f"assigned_{d.library}"] += 1
        new_name = build_read_name(raw.core_id, d.cell_barcode, d.umi)
        rec1 = f"{new_name}\n{r1_lines[1].rstrip(chr(10))}\n+\n{r1_lines[3].rstrip(chr(10))}\n"
        rec2 = f"{new_name}\n{r2_lines[1].rstrip(chr(10))}\n+\n{r2_lines[3].rstrip(chr(10))}\n"
        lib = out.setdefault(d.library, {"r1": [], "r2": []})
        lib["r1"].append(rec1)
        lib["r2"].append(rec2)
    out_joined = {lib: {"r1": "".join(v["r1"]), "r2": "".join(v["r2"])}
                  for lib, v in out.items()}
    counts.update(status_counts)
    return chunk_index, counts, out_joined


def _open_text(path, mode):
    return gzip.open(path, mode) if str(path).endswith(".gz") else open(path, mode)


def demux(r1_path: str, r2_path: str, out_dir: str, maps: BarcodeMaps, layout: Layout,
          library_names: List[str], *, chunk_size: int = 2_000_000, workers: int = 1,
          max_inflight: Optional[int] = None, require_umi_for_rna: bool = True,
          min_umi_len: int = 10, compresslevel: int = 1,
          logger: Optional[logging.Logger] = None) -> Counter:
    """
    End-to-end demux. Writes <out_dir>/<lib>_R1.fastq.gz and _R2.fastq.gz
    deterministically (ascending chunk order). Atomic: writes .tmp then renames.
    Returns the aggregate Counter. Asserts total == assigned + Σrejected.

    max_inflight caps the chunks held in memory (running + completed-unflushed).
    When None it is derived as max(8, 2*workers) so every worker stays busy while
    memory stays bounded; peak memory ~ 2 * max_inflight * chunk_size * record_size.
    """
    logger = logger or logging.getLogger("demux")
    if not max_inflight:                       # None or 0 -> derive from workers
        max_inflight = max(8, 2 * max(1, workers))
    max_inflight = max(max_inflight, (workers or 1) + 1)  # never throttle below workers
    logger.info("workers=%d max_inflight=%d chunk_size=%d compresslevel=%d",
                workers, max_inflight, chunk_size, compresslevel)
    os.makedirs(out_dir, exist_ok=True)

    tmp_handles = {}
    tmp_paths = {}
    final_paths = {}
    for lib in library_names:
        for read in ("R1", "R2"):
            final = os.path.join(out_dir, f"{lib}_{read}.fastq.gz")
            tmp = final + ".tmp"
            final_paths[(lib, read)] = final
            tmp_paths[(lib, read)] = tmp
            tmp_handles[(lib, read)] = gzip.open(tmp, "wt", compresslevel=compresslevel)

    counts = Counter()
    next_to_write = 0
    pending: Dict[int, Dict[str, Dict[str, str]]] = {}

    def flush_in_order():
        nonlocal next_to_write
        while next_to_write in pending:
            chunk_out = pending.pop(next_to_write)
            for lib, data in chunk_out.items():
                tmp_handles[(lib, "R1")].write(data["r1"])
                tmp_handles[(lib, "R2")].write(data["r2"])
            next_to_write += 1

    start = time.time()
    try:
        with _open_text(r1_path, "rt") as f1, _open_text(r2_path, "rt") as f2:
            if workers and workers > 1:
                with ProcessPoolExecutor(max_workers=workers) as ex:
                    inflight = {}
                    for ci, records in iter_chunks(f1, f2, chunk_size):
                        # Bound TOTAL chunks held in memory = running (inflight) +
                        # completed-but-not-yet-flushed (pending). A lagging early
                        # chunk cannot make `pending` grow without bound, because we
                        # stop submitting until it completes and is flushed. Progress
                        # is guaranteed: the next-to-write chunk is always within the
                        # submitted window, so it eventually completes and drains.
                        while inflight and len(inflight) + len(pending) >= max_inflight:
                            _collect_one(inflight, counts, pending)
                            flush_in_order()
                        fut = ex.submit(process_chunk, ci, records, maps, layout,
                                        require_umi_for_rna, min_umi_len)
                        inflight[fut] = ci
                    while inflight:
                        _collect_one(inflight, counts, pending)
                        flush_in_order()
            else:
                for ci, records in iter_chunks(f1, f2, chunk_size):
                    _, c, o = process_chunk(ci, records, maps, layout,
                                            require_umi_for_rna, min_umi_len)
                    counts.update(c)
                    pending[ci] = o
                    flush_in_order()
        flush_in_order()
        assert not pending, f"undrained chunks remain: {sorted(pending)}"
    finally:
        for h in tmp_handles.values():
            try:
                h.close()
            except Exception:
                pass

    # Accounting assertion (S1): total == assigned + every rejected category.
    rejected = sum(v for k, v in counts.items()
                   if k not in ("total", "assigned")
                   and not k.startswith("assigned_")
                   and not _is_status_key(k))
    assert counts["total"] == counts["assigned"] + rejected, (
        f"accounting mismatch: total={counts['total']} "
        f"assigned={counts['assigned']} rejected={rejected}")

    # Atomic finalize: rename .tmp -> final.
    for key, tmp in tmp_paths.items():
        os.replace(tmp, final_paths[key])

    counts["runtime_seconds"] = round(time.time() - start, 2)
    return counts


def _is_status_key(k: str) -> bool:
    return any(k.endswith(suf) for suf in ("_exact", "_corrected", "_ambiguous", "_invalid")) \
        and k.split("_")[0] in ("r1", "r2", "r3", "i5")


def _collect_one(inflight: dict, counts: Counter, pending: dict):
    """Block until at least one future finishes; record its result."""
    from concurrent.futures import wait, FIRST_COMPLETED
    done, _ = wait(list(inflight), return_when=FIRST_COMPLETED)
    for fut in done:
        ci = inflight.pop(fut)
        chunk_index, c, o = fut.result()  # re-raises worker exceptions
        counts.update(c)
        pending[chunk_index] = o


# --------------------------------------------------------------------------- #
# Config + CLI                                                                 #
# --------------------------------------------------------------------------- #

def sha256(path: str) -> str:
    h = hashlib.sha256()
    with open(path, "rb") as f:
        for block in iter(lambda: f.read(1 << 20), b""):
            h.update(block)
    return h.hexdigest()


def load_config(path: str) -> dict:
    text = Path(path).read_text()
    if path.endswith((".yaml", ".yml")):
        import yaml  # lazy: only needed when a YAML config is actually used
        return yaml.safe_load(text)
    return json.loads(text)


def load_whitelists(barcodes_json: str) -> Dict[str, Dict[str, str]]:
    data = json.loads(Path(barcodes_json).read_text())
    return {k: data[k] for k in ("R1", "R2", "R3")}


def counts_to_report(counts: Counter, library_names: List[str]) -> dict:
    total = counts.get("total", 0)
    assigned = counts.get("assigned", 0)
    rejected = {k: v for k, v in counts.items()
                if k not in ("total", "assigned", "runtime_seconds")
                and not k.startswith("assigned_") and not _is_status_key(k)}
    return {
        "total_reads": total,
        "assigned_reads": assigned,
        "assigned_per_library": {lib: counts.get(f"assigned_{lib}", 0) for lib in library_names},
        "rejected": rejected,
        "rejected_total": sum(rejected.values()),
        "barcode_status": {k: v for k, v in counts.items() if _is_status_key(k)},
        "accounting_closes": total == assigned + sum(rejected.values()),
        "runtime_seconds": counts.get("runtime_seconds", 0),
    }


def main(argv=None):
    p = argparse.ArgumentParser(description="SHARE-seq Run2 demultiplexer")
    p.add_argument("-1", "--r1", required=True)
    p.add_argument("-2", "--r2", required=True)
    p.add_argument("-c", "--config", required=True, help="YAML/JSON config")
    p.add_argument("-o", "--output", required=True)
    p.add_argument("--workers", type=int, default=int(os.environ.get("SLURM_CPUS_PER_TASK", 1)))
    p.add_argument("--chunk-size", type=int, default=2_000_000)
    p.add_argument("--max-inflight", type=int, default=0,
                   help="chunks held in memory (0 = derive as max(8, 2*workers))")
    p.add_argument("--compress-level", type=int, default=1,
                   help="gzip level for demuxed FASTQs (1=fast; they are regenerable)")
    p.add_argument("--library", default=None,
                   help="restrict to one library by name (for facility pre-split, "
                        "per-library inputs); the i5 then validates against contamination")
    args = p.parse_args(argv)

    logging.basicConfig(level=logging.INFO,
                        format="[%(asctime)s] %(levelname)s %(message)s")
    logger = logging.getLogger("demux")

    cfg = load_config(args.config)
    layout = Layout.from_config(cfg.get("read_layout", {}))
    whitelists = load_whitelists(cfg["barcodes_json"])
    libs = cfg["libraries"]
    if args.library:
        libs = [l for l in libs if l["name"] == args.library]
        if not libs:
            raise SystemExit(f"--library {args.library} not found in config libraries")
    library_map = {lib["sequence"]: {"name": lib["name"], "type": lib["type"]}
                   for lib in libs}
    library_names = [lib["name"] for lib in libs]
    maps = BarcodeMaps.build(whitelists, library_map,
                             int(cfg.get("mismatch", {}).get("max_mismatch", 1)))

    os.makedirs(args.output, exist_ok=True)
    counts = demux(args.r1, args.r2, args.output, maps, layout, library_names,
                   chunk_size=args.chunk_size, workers=args.workers,
                   max_inflight=args.max_inflight, compresslevel=args.compress_level,
                   require_umi_for_rna=bool(cfg.get("rna", {}).get("require_umi", True)),
                   min_umi_len=int(cfg.get("rna", {}).get("min_umi_len", 10)),
                   logger=logger)

    report = counts_to_report(counts, library_names)
    report["barcodes_json_sha256"] = sha256(cfg["barcodes_json"])
    report["config_sha256"] = sha256(args.config)
    acct = f"{args.library}_demux_accounting.json" if args.library else "demux_accounting.json"
    Path(os.path.join(args.output, acct)).write_text(
        json.dumps(report, indent=2) + "\n")
    logger.info("accounting_closes=%s total=%d assigned=%d",
                report["accounting_closes"], report["total_reads"], report["assigned_reads"])
    if not report["accounting_closes"]:
        sys.exit(2)


if __name__ == "__main__":
    main()
