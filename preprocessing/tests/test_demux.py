#!/usr/bin/env python3
"""
Unit + integration tests for the Run2 demultiplexer.
Run:  python3 -m unittest discover -s tests -v   (from share_seq_run2_pipeline/)
Stdlib only (no pytest/yaml needed).
"""
import gzip
import json
import os
import sys
import tempfile
import unittest
from pathlib import Path

HERE = Path(__file__).resolve().parent
ROOT = HERE.parent
sys.path.insert(0, str(ROOT / "workflow" / "scripts"))

import shareseq_demux as D  # noqa: E402

BARCODES_JSON = ROOT / "config" / "barcodes.json"


def load_real_whitelists():
    data = json.loads(BARCODES_JSON.read_text())
    return {k: data[k] for k in ("R1", "R2", "R3")}


# i5 library tags chosen far apart (>=3 mismatches) so no accidental rescue.
ATAC_I5 = "ACGTACGT"
RNA_I5 = "TTTTGGGG"
LIBMAP = {ATAC_I5: {"name": "ATAC", "type": "ATAC"},
          RNA_I5: {"name": "RNA", "type": "RNA"}}


def make_construct(r1, r2, r3):
    """Build a 91nt construct so [7:15],[45:53],[83:91] == r1,r2,r3."""
    lead = "T" * 7
    link = "A" * 30
    c = lead + r1 + link + r2 + link + r3
    assert len(c) == 91, len(c)
    assert c[7:15] == r1 and c[45:53] == r2 and c[83:91] == r3
    return c


def make_record(r1bc, r2bc, r3bc, i5, umi="ACGTACGTAC", x=1000, y=2000,
                r1seq=None, r2_tail="CCCCCCCCCCCCCCCCCCCC", construct=None):
    if construct is None:
        construct = make_construct(r1bc, r2bc, r3bc)
    header = f"@A01345:219:HJWHYDRX5:1:2101:{x}:{y}:{construct} 1:N:0:TCGGACGA+{i5}"
    r1seq = r1seq or ("G" * 50)
    r2seq = umi + r2_tail
    q1 = "F" * len(r1seq)
    q2 = "F" * len(r2seq)
    r1 = [header + "\n", r1seq + "\n", "+\n", q1 + "\n"]
    r2 = [header + "\n", r2seq + "\n", "+\n", q2 + "\n"]
    return r1, r2


class TestBarcodeMatch(unittest.TestCase):
    def setUp(self):
        # tiny whitelist where we can engineer exact/corrected/ambiguous
        self.wl = {"AAAAAAAA": "b1", "AAAAAAAT": "b2", "GGGGCCCC": "b3"}
        self.corr = D.build_correction_map(self.wl, 1)

    def test_exact(self):
        self.assertEqual(D.match_barcode("GGGGCCCC", self.wl, self.corr), ("b3", "exact"))

    def test_corrected_unique(self):
        # GGGGCCCA is 1mm from GGGGCCCC only
        self.assertEqual(D.match_barcode("GGGGCCCA", self.wl, self.corr), ("b3", "corrected"))

    def test_ambiguous(self):
        # AAAAAAAA and AAAAAAAT differ at last base; a query 1mm from both:
        # "AAAAAAAA"->"AAAAAAAC" is 1mm from b1 only... engineer a true ambiguity:
        # b1=AAAAAAAA, b2=AAAAAAAT. Query AAAAAAAG is 1mm from both b1 and b2.
        name, status = D.match_barcode("AAAAAAAG", self.wl, self.corr)
        self.assertIsNone(name)
        self.assertEqual(status, "ambiguous")

    def test_invalid(self):
        name, status = D.match_barcode("TTTTTTTT", self.wl, self.corr)
        self.assertIsNone(name)
        self.assertEqual(status, "invalid")

    def test_real_whitelist_sizes(self):
        wl = load_real_whitelists()
        self.assertEqual(len(wl["R1"]), 96)
        self.assertEqual(len(wl["R2"]), 96)
        self.assertEqual(len(wl["R3"]), 96)


class TestParse(unittest.TestCase):
    def setUp(self):
        self.layout = D.Layout()

    def test_parse_ok(self):
        r1, r2 = make_record("AAAAAAAA", "CCCCCCCC", "GGGGGGGG", ATAC_I5, umi="ACGTACGTAC")
        raw, reason = D.parse_raw(r1[0], r1[1], r2[1], self.layout)
        self.assertIsNone(reason)
        self.assertEqual(raw.r1, "AAAAAAAA")
        self.assertEqual(raw.r2, "CCCCCCCC")
        self.assertEqual(raw.r3, "GGGGGGGG")
        self.assertEqual(raw.i5, ATAC_I5)
        self.assertEqual(raw.umi, "ACGTACGTAC")
        self.assertEqual(raw.core_id, "@A01345:219:HJWHYDRX5:1:2101:1000:2000")

    def test_malformed_no_construct(self):
        # standard 7-field id, no construct field
        hdr = "@A01345:219:HJWHYDRX5:1:2101:1000:2000 1:N:0:TCGGACGA+ACGTACGT\n"
        raw, reason = D.parse_raw(hdr, "G" * 50, "ACGT" * 5, self.layout)
        self.assertIsNone(raw)
        self.assertEqual(reason, "malformed_header_no_construct")

    def test_malformed_no_index(self):
        construct = make_construct("AAAAAAAA", "CCCCCCCC", "GGGGGGGG")
        hdr = f"@A01345:219:HJWHYDRX5:1:2101:1:2:{construct}\n"  # no comment / no '+'
        raw, reason = D.parse_raw(hdr, "G" * 50, "ACGT" * 5, self.layout)
        self.assertIsNone(raw)
        self.assertEqual(reason, "malformed_header_no_index")

    def test_i5_revcomp(self):
        layout = D.Layout(i5_revcomp=True)
        r1, r2 = make_record("AAAAAAAA", "CCCCCCCC", "GGGGGGGG", "ACGTACGT")
        raw, _ = D.parse_raw(r1[0], r1[1], r2[1], layout)
        self.assertEqual(raw.i5, D.revcomp("ACGTACGT"))

    def test_parse_comment_i1(self):
        # 2026-06-15 facility format: standard 7-field id; comment carries
        # `<read#>:N:0:<i7(8)+construct(91)>+<i5>`. Strip 8bp i7 -> construct.
        layout = D.Layout(construct_source="comment_i1", i7_prefix_len=8)
        construct = make_construct("AAAAAAAA", "CCCCCCCC", "GGGGGGGG")
        i7, i5 = "TCGGACGA", ATAC_I5
        hdr = f"@LH00244:520:22CG7JLT1:1:1101:51968:1112 1:N:0:{i7}{construct}+{i5}\n"
        raw, reason = D.parse_raw(hdr, "G" * 51, "ACGTACGTACGT", layout)
        self.assertIsNone(reason)
        self.assertEqual((raw.r1, raw.r2, raw.r3), ("AAAAAAAA", "CCCCCCCC", "GGGGGGGG"))
        self.assertEqual(raw.i5, ATAC_I5)
        self.assertEqual(raw.core_id, "@LH00244:520:22CG7JLT1:1:1101:51968:1112")
        self.assertEqual(raw.umi, "ACGTACGTAC")  # R2[:10]

    def test_parse_comment_i1_no_index(self):
        layout = D.Layout(construct_source="comment_i1", i7_prefix_len=8)
        hdr = "@LH00244:520:FC:1:1101:1:2 1:N:0:TCGGACGA\n"  # no '+i5'
        raw, reason = D.parse_raw(hdr, "G" * 51, "ACGT" * 4, layout)
        self.assertIsNone(raw)
        self.assertEqual(reason, "malformed_header_no_index")


class TestClassify(unittest.TestCase):
    def setUp(self):
        self.wl = load_real_whitelists()
        self.maps = D.BarcodeMaps.build(self.wl, LIBMAP, 1)
        self.r1 = list(self.wl["R1"].keys())[0]
        self.r2 = list(self.wl["R2"].keys())[1]
        self.r3 = list(self.wl["R3"].keys())[2]

    def _raw(self, i5, umi="ACGTACGTAC"):
        return D.RawFields(core_id="@x:1:2:3:4:5:6", r1=self.r1, r2=self.r2,
                           r3=self.r3, i5=i5, umi=umi)

    def test_assigned_atac_and_rna_same_cb(self):
        d_atac = D.classify(self._raw(ATAC_I5), self.maps, True, 10)
        d_rna = D.classify(self._raw(RNA_I5), self.maps, True, 10)
        self.assertTrue(d_atac.assigned and d_rna.assigned)
        self.assertEqual(d_atac.lib_type, "ATAC")
        self.assertEqual(d_rna.lib_type, "RNA")
        # Cross-modality: identical cell barcode (library index excluded) -- S4 fix
        self.assertEqual(d_atac.cell_barcode, d_rna.cell_barcode)
        self.assertNotIn("Ad1", d_atac.cell_barcode)
        self.assertIsNone(d_atac.umi)
        self.assertEqual(d_rna.umi, "ACGTACGTAC")

    def test_invalid_i5(self):
        d = D.classify(self._raw("AAAACCCC"), self.maps, True, 10)
        self.assertFalse(d.assigned)
        self.assertEqual(d.reason, "invalid_i5")

    def test_short_umi(self):
        d = D.classify(self._raw(RNA_I5, umi="ACG"), self.maps, True, 10)
        self.assertFalse(d.assigned)
        self.assertEqual(d.reason, "short_umi")

    def test_invalid_r1(self):
        raw = D.RawFields(core_id="@x:1:2:3:4:5:6", r1="NNNNNNNN", r2=self.r2,
                          r3=self.r3, i5=ATAC_I5, umi="ACGTACGTAC")
        d = D.classify(raw, self.maps, True, 10)
        self.assertFalse(d.assigned)
        self.assertEqual(d.reason, "invalid_r1")


class TestReadName(unittest.TestCase):
    def test_atac_vs_rna(self):
        atac = D.build_read_name("@x:1:2:3:4:5:6", "R1.001+R2.002+R3.003", None)
        rna = D.build_read_name("@x:1:2:3:4:5:6", "R1.001+R2.002+R3.003", "ACGTACGTAC")
        self.assertNotIn(" ", atac)
        self.assertNotIn(" ", rna)
        self.assertTrue(rna.endswith("_ACGTACGTAC"))
        # downstream split('_'): ATAC -> [core, CB]; RNA -> [core, CB, UMI]
        self.assertEqual(atac.split("_")[-1], "R1.001+R2.002+R3.003")
        self.assertEqual(rna.split("_")[-2], "R1.001+R2.002+R3.003")


class TestChunkSync(unittest.TestCase):
    def test_desync_raises(self):
        import io
        r1 = io.StringIO("@a\nACGT\n+\nFFFF\n@b\nACGT\n+\nFFFF\n")
        r2 = io.StringIO("@a\nACGT\n+\nFFFF\n")  # one record short
        with self.assertRaises(ValueError):
            list(D.iter_chunks(r1, r2, 10))

    def test_ordering_and_partial_final_chunk(self):
        import io
        recs = "".join(f"@r{i}\nACGTACGT\n+\nFFFFFFFF\n" for i in range(5))
        chunks = list(D.iter_chunks(io.StringIO(recs), io.StringIO(recs), 2))
        # 5 reads, chunk_size 2 -> chunks of sizes 2,2,1 (final partial chunk)
        self.assertEqual([ci for ci, _ in chunks], [0, 1, 2])
        self.assertEqual([len(r) for _, r in chunks], [2, 2, 1])


def write_fastq(path, records, which):
    with gzip.open(path, "wt") as f:
        for r1, r2 in records:
            rec = r1 if which == "R1" else r2
            f.writelines(rec)


def decompress(path):
    with gzip.open(path, "rt") as f:
        return f.read()


class TestEndToEnd(unittest.TestCase):
    def setUp(self):
        self.wl = load_real_whitelists()
        self.maps = D.BarcodeMaps.build(self.wl, LIBMAP, 1)
        self.layout = D.Layout()
        r1k = list(self.wl["R1"].keys())
        r2k = list(self.wl["R2"].keys())
        r3k = list(self.wl["R3"].keys())
        recs = []
        self.expect = {"assigned_ATAC": 0, "assigned_RNA": 0,
                       "invalid_r1": 0, "invalid_i5": 0,
                       "malformed_header_no_construct": 0, "short_umi": 0}
        # 6 valid ATAC, 4 valid RNA (same cells -> shared CB)
        for i in range(6):
            recs.append(make_record(r1k[i], r2k[i], r3k[i], ATAC_I5, x=i, y=i))
            self.expect["assigned_ATAC"] += 1
        for i in range(4):
            recs.append(make_record(r1k[i], r2k[i], r3k[i], RNA_I5, x=i, y=100 + i))
            self.expect["assigned_RNA"] += 1
        # 2 invalid R1 (random non-whitelist, >1mm)
        for i in range(2):
            recs.append(make_record("NNNNNNNN", r2k[i], r3k[i], ATAC_I5, x=900 + i, y=1))
            self.expect["invalid_r1"] += 1
        # 1 invalid i5
        recs.append(make_record(r1k[0], r2k[0], r3k[0], "AAAACCCC", x=950, y=1))
        self.expect["invalid_i5"] += 1
        # 1 short-UMI RNA: R2 read genuinely shorter than min_umi_len (10)
        recs.append(make_record(r1k[1], r2k[1], r3k[1], RNA_I5, umi="ACG",
                                r2_tail="", x=951, y=1))
        self.expect["short_umi"] += 1
        # 1 malformed header (no construct field -> 7-field id)
        hdr = "@A01345:219:HJWHYDRX5:1:2101:1:2 1:N:0:TCGGACGA+ACGTACGT\n"
        bad = ([hdr, "G" * 50 + "\n", "+\n", "F" * 50 + "\n"],
               [hdr, "ACGTACGTAC" + "\n", "+\n", "F" * 10 + "\n"])
        recs.append(bad)
        self.expect["malformed_header_no_construct"] += 1
        self.records = recs
        self.total = len(recs)

    def _run(self, workers, chunk_size, outdir):
        r1p = os.path.join(outdir, "in_R1.fastq.gz")
        r2p = os.path.join(outdir, "in_R2.fastq.gz")
        write_fastq(r1p, self.records, "R1")
        write_fastq(r2p, self.records, "R2")
        od = os.path.join(outdir, "demux")
        counts = D.demux(r1p, r2p, od, self.maps, self.layout, ["ATAC", "RNA"],
                         chunk_size=chunk_size, workers=workers, max_inflight=3)
        return counts, od

    def test_accounting_and_outputs_serial(self):
        with tempfile.TemporaryDirectory() as td:
            counts, od = self._run(workers=1, chunk_size=3, outdir=td)
            # accounting closes exactly (the S1 property), with a partial final chunk
            self.assertEqual(counts["total"], self.total)
            rejected = self.total - counts["assigned"]
            self.assertEqual(counts["assigned"],
                             self.expect["assigned_ATAC"] + self.expect["assigned_RNA"])
            for k, v in self.expect.items():
                if k.startswith("assigned_"):
                    self.assertEqual(counts[k], v, k)
                else:
                    self.assertEqual(counts[k], v, k)
            self.assertEqual(counts["assigned"] + rejected, counts["total"])
            # atomic: no leftover .tmp
            self.assertFalse(any(p.endswith(".tmp") for p in os.listdir(od)))
            # final files exist
            for f in ("ATAC_R1.fastq.gz", "ATAC_R2.fastq.gz",
                      "RNA_R1.fastq.gz", "RNA_R2.fastq.gz"):
                self.assertTrue(os.path.exists(os.path.join(od, f)), f)
            # aligner-safe names; CB excludes library index; RNA has UMI, ATAC not
            atac = decompress(os.path.join(od, "ATAC_R1.fastq.gz")).splitlines()
            rna = decompress(os.path.join(od, "RNA_R1.fastq.gz")).splitlines()
            for line in atac[0::4]:
                self.assertNotIn(" ", line)
                self.assertEqual(line.count("_"), 1)   # core_CB
            for line in rna[0::4]:
                self.assertNotIn(" ", line)
                self.assertEqual(line.count("_"), 2)   # core_CB_UMI

    def test_max_inflight_zero_derives_and_closes(self):
        # max_inflight=0 -> derived to keep workers busy; accounting must still close
        with tempfile.TemporaryDirectory() as td:
            r1p = os.path.join(td, "in_R1.fastq.gz")
            r2p = os.path.join(td, "in_R2.fastq.gz")
            write_fastq(r1p, self.records, "R1")
            write_fastq(r2p, self.records, "R2")
            counts = D.demux(r1p, r2p, os.path.join(td, "demux"), self.maps, self.layout,
                             ["ATAC", "RNA"], chunk_size=3, workers=2, max_inflight=0)
            self.assertEqual(counts["total"], self.total)
            self.assertEqual(counts["assigned"],
                             self.expect["assigned_ATAC"] + self.expect["assigned_RNA"])

    def test_determinism_and_parallel_equivalence(self):
        with tempfile.TemporaryDirectory() as td1, tempfile.TemporaryDirectory() as td2, \
             tempfile.TemporaryDirectory() as td3:
            _, od1 = self._run(workers=1, chunk_size=3, outdir=td1)
            _, od2 = self._run(workers=1, chunk_size=3, outdir=td2)
            _, od3 = self._run(workers=2, chunk_size=2, outdir=td3)
            for f in ("ATAC_R1.fastq.gz", "RNA_R1.fastq.gz", "RNA_R2.fastq.gz"):
                a = decompress(os.path.join(od1, f))
                b = decompress(os.path.join(od2, f))
                c = decompress(os.path.join(od3, f))
                self.assertEqual(a, b, f"serial non-deterministic: {f}")
                self.assertEqual(a, c, f"parallel != serial (ordering bug): {f}")


if __name__ == "__main__":
    unittest.main(verbosity=2)
