#!/usr/bin/env python3
"""
Integration tests for the ATAC fragment fix (S2) and the RNA matrix builder.
Uses the real samtools/bedtools/bgzip/tabix toolchain when available; the
fragment-chain test is skipped if any binary is missing.
"""
import gzip
import os
import re
import shutil
import subprocess
import sys
import tempfile
import unittest
from pathlib import Path

HERE = Path(__file__).resolve().parent
ROOT = HERE.parent
SCRIPTS = ROOT / "workflow" / "scripts"
sys.path.insert(0, str(SCRIPTS))

import frag_from_bedpe as FF  # noqa: E402
import frag_dedup as FD       # noqa: E402
import build_matrix as BM     # noqa: E402
import validate_inputs as VI  # noqa: E402
import atac_qc as AQ          # noqa: E402

CHR_RE = re.compile(r'^chr([1-9]|1[0-9]|[XYM])$')
HAVE_TOOLS = all(shutil.which(t) for t in ("samtools", "bedtools", "bgzip", "tabix"))


class TestFragPure(unittest.TestCase):
    def test_basic_fragment(self):
        # chrom1 start1 end1 chrom2 start2 end2 name ...
        f = "chr1 100 150 chr1 300 350 @x:1:2:3:4:5:6_R1.001+R2.002+R3.003".split()
        frag = FF.bedpe_to_fragment(f, 5000, CHR_RE)
        self.assertEqual(frag, ("chr1", 100, 350, "R1.001+R2.002+R3.003"))

    def test_diff_chrom_rejected(self):
        f = "chr1 100 150 chr2 300 350 n_R1.1+R2.2+R3.3".split()
        self.assertIsNone(FF.bedpe_to_fragment(f, 5000, CHR_RE))

    def test_too_long_rejected(self):
        f = "chr1 0 10 chr1 9000 9010 n_R1.1+R2.2+R3.3".split()
        self.assertIsNone(FF.bedpe_to_fragment(f, 5000, CHR_RE))

    def test_unanchored_contig_rejected(self):
        f = "chrUn_x 100 150 chrUn_x 300 350 n_R1.1+R2.2+R3.3".split()
        self.assertIsNone(FF.bedpe_to_fragment(f, 5000, CHR_RE))

    def test_dedup_counts(self):
        # sorted by chr,start,end,bc; two identical + one distinct
        lines = [
            "chr1\t100\t200\tBC1",
            "chr1\t100\t200\tBC1",
            "chr1\t100\t200\tBC2",
            "chr2\t5\t9\tBC1",
        ]
        out = list(FD.dedup_stream(lines))
        self.assertEqual(out, [
            ("chr1", "100", "200", "BC1", 2),
            ("chr1", "100", "200", "BC2", 1),
            ("chr2", "5", "9", "BC1", 1),
        ])


@unittest.skipUnless(HAVE_TOOLS, "needs samtools/bedtools/bgzip/tabix")
class TestFragChainRealTools(unittest.TestCase):
    def _make_bam(self, td):
        # name-sorted SAM: 3 proper pairs. Two pairs identical (same cell, same
        # coords) -> duplicate; one different cell. Plus a chrM pair (kept).
        header = (
            "@HD\tVN:1.6\tSO:queryname\n"
            "@SQ\tSN:chr1\tLN:1000000\n"
            "@SQ\tSN:chrM\tLN:16299\n"
        )
        # flags: 99 = read1 proper-pair fwd; 147 = read2 proper-pair rev
        def pair(qname, chrom, p1, p2):
            tlen = (p2 + 30) - p1
            return (
                f"{qname}\t99\t{chrom}\t{p1}\t40\t30M\t=\t{p2}\t{tlen}\t"
                f"{'A'*30}\t{'F'*30}\n"
                f"{qname}\t147\t{chrom}\t{p2}\t40\t30M\t=\t{p1}\t{-tlen}\t"
                f"{'A'*30}\t{'F'*30}\n"
            )
        # QNAME has no leading '@' in SAM/BAM (aligner strips the FASTQ '@')
        sam = header
        sam += pair("r1_R1.001+R2.002+R3.003", "chr1", 1000, 1200)
        sam += pair("r2_R1.001+R2.002+R3.003", "chr1", 1000, 1200)  # dup of r1
        sam += pair("r3_R1.005+R2.006+R3.007", "chr1", 5000, 5200)  # distinct
        sam += pair("r4_R1.001+R2.002+R3.003", "chrM", 100, 250)    # mito, kept
        sam_path = os.path.join(td, "in.sam")
        Path(sam_path).write_text(sam)
        bam = os.path.join(td, "in.namesorted.bam")
        subprocess.run(["samtools", "view", "-b", "-o", bam, sam_path], check=True)
        return bam

    def test_full_chain_produces_tabix_indexed_sorted_fragments(self):
        with tempfile.TemporaryDirectory() as td:
            bam = self._make_bam(td)
            bedpe = subprocess.run(
                ["bedtools", "bamtobed", "-bedpe", "-i", bam],
                check=True, capture_output=True, text=True).stdout
            # frag_from_bedpe
            ff = subprocess.run(
                [sys.executable, str(SCRIPTS / "frag_from_bedpe.py"),
                 "--max-len", "5000", "--chr-regex", r'^chr([1-9]|1[0-9]|[XYM])$'],
                input=bedpe, check=True, capture_output=True, text=True).stdout
            # coordinate sort then dedup
            srt = subprocess.run(
                ["sort", "-k1,1", "-k2,2n", "-k3,3n", "-k4,4"],
                input=ff, check=True, capture_output=True, text=True).stdout
            dd = subprocess.run(
                [sys.executable, str(SCRIPTS / "frag_dedup.py")],
                input=srt, check=True, capture_output=True, text=True).stdout
            frag_txt = os.path.join(td, "frags.bed")
            Path(frag_txt).write_text(dd)
            # bgzip + tabix
            subprocess.run(["bgzip", "-f", frag_txt], check=True)
            gz = frag_txt + ".gz"
            subprocess.run(["tabix", "-p", "bed", gz], check=True)
            self.assertTrue(os.path.exists(gz + ".tbi"), "tabix index missing")

            # Verify BGZF (not plain gzip): htsfile or magic check
            with open(gz, "rb") as fh:
                magic = fh.read(4)
            self.assertEqual(magic[:2], b"\x1f\x8b", "not gzip")
            # BGZF sets FLG.FEXTRA (byte 3 bit 2 == 0x04)
            self.assertTrue(magic[3] & 0x04, "not BGZF (bgzip) - FEXTRA unset")

            # Content: coordinate-sorted, dedup counts correct, chrM retained
            with gzip.open(gz, "rt") as fh:
                rows = [l.rstrip("\n").split("\t") for l in fh if l.strip()]
            # expect: chr1 dup (count 2), chr1 distinct (count 1), chrM (count 1)
            starts = [(r[0], int(r[1])) for r in rows]
            self.assertEqual(starts, sorted(starts), "fragments not coordinate-sorted")
            by_key = {(r[0], r[1], r[3]): int(r[4]) for r in rows}
            self.assertEqual(by_key[("chr1", "999", "R1.001+R2.002+R3.003")], 2)
            self.assertIn("chrM", {r[0] for r in rows}, "chrM dropped (needed for mito QC)")

            # tabix range query works (Signac/ArchR access pattern)
            q = subprocess.run(["tabix", gz, "chr1:1-100000"],
                               check=True, capture_output=True, text=True).stdout
            self.assertIn("R1.001+R2.002+R3.003", q)


class TestMatrixBuilder(unittest.TestCase):
    def test_triplet(self):
        rows = [("geneB", "cell2", "3"), ("geneA", "cell1", "1"),
                ("geneA", "cell2", "2"), ("geneB", "cell1", "5")]
        features, barcodes, entries = BM.build_triplet(rows)
        self.assertEqual(features, ["geneA", "geneB"])
        self.assertEqual(barcodes, ["cell1", "cell2"])
        # MatrixMarket entries 1-based (feature,barcode,count), sorted
        self.assertIn((1, 1, 1), entries)  # geneA/cell1
        self.assertIn((2, 2, 3), entries)  # geneB/cell2
        self.assertEqual(len(entries), 4)

    def test_roundtrip_files(self):
        with tempfile.TemporaryDirectory() as td:
            long_tsv = os.path.join(td, "counts.tsv")
            Path(long_tsv).write_text(
                "gene\tcell\tcount\nG1\tC1\t2\nG1\tC2\t1\nG2\tC1\t4\n")
            out = os.path.join(td, "mtx")
            BM.main([long_tsv, out])
            with gzip.open(os.path.join(out, "matrix.mtx.gz"), "rt") as f:
                head = f.readline()
                dims = f.readline().split()
            self.assertTrue(head.startswith("%%MatrixMarket"))
            self.assertEqual(dims, ["2", "2", "3"])  # 2 genes x 2 cells, 3 nonzero


class TestValidate(unittest.TestCase):
    def test_sync_and_length(self):
        with tempfile.TemporaryDirectory() as td:
            r1 = os.path.join(td, "r1.fastq.gz")
            r2 = os.path.join(td, "r2.fastq.gz")
            with gzip.open(r1, "wt") as f:
                f.write("@a\n" + "A" * 50 + "\n+\n" + "F" * 50 + "\n")
            with gzip.open(r2, "wt") as f:
                f.write("@a\n" + "C" * 50 + "\n+\n" + "F" * 50 + "\n")
            res = VI.validate(r1, r2, expected={"r1_cycles": 50}, do_count=True)
            self.assertTrue(res["ok"])
            self.assertTrue(res["checks"]["r1_r2_sync"])
            self.assertTrue(res["checks"]["R1_length_matches_expected"])

    def test_desync_detected(self):
        with tempfile.TemporaryDirectory() as td:
            r1 = os.path.join(td, "r1.fastq.gz")
            r2 = os.path.join(td, "r2.fastq.gz")
            with gzip.open(r1, "wt") as f:
                f.write("@a\nAA\n+\nFF\n@b\nAA\n+\nFF\n")
            with gzip.open(r2, "wt") as f:
                f.write("@a\nCC\n+\nFF\n")
            res = VI.validate(r1, r2, do_count=True)
            self.assertFalse(res["ok"])
            self.assertFalse(res["checks"]["r1_r2_sync"])
            self.assertTrue(res["checks"]["r1_r2_length_mismatch"])

    def test_equal_count_but_shifted_ids_detected(self):
        with tempfile.TemporaryDirectory() as td:
            r1 = os.path.join(td, "r1.fastq.gz")
            r2 = os.path.join(td, "r2.fastq.gz")
            with gzip.open(r1, "wt") as f:
                f.write("@a:1\nAA\n+\nFF\n@b:1\nAA\n+\nFF\n")
            with gzip.open(r2, "wt") as f:
                f.write("@a:1\nCC\n+\nFF\n@c:1\nCC\n+\nFF\n")  # 2nd id differs
            res = VI.validate(r1, r2, do_count=True)
            self.assertFalse(res["ok"])
            self.assertFalse(res["checks"]["r1_r2_mate_ids_match"])
            self.assertFalse(res["checks"]["r1_r2_sync"])


class TestTSSEnrichment(unittest.TestCase):
    def test_enriched_vs_background(self):
        tss = {"chr1": [100000]}
        frags = [("chr1", pos, pos + 50, "bc", 1) for pos in range(98000, 102001, 4)]
        frags.append(("chr1", 100000, 100050, "bc", 200))  # strong spike at TSS
        score, prof = AQ.tss_enrichment(iter(frags), tss, window=2000, flank=100, center=60)
        self.assertGreater(score, 1.5)
        self.assertEqual(len(prof), 4001)

    def test_no_tss_on_contig_gives_zero(self):
        tss = {"chr1": [100000]}
        score, _ = AQ.tss_enrichment(iter([("chr2", 5, 55, "bc", 10)]), tss)
        self.assertEqual(score, 0.0)

    def test_parse_tss_strand_aware(self):
        with tempfile.TemporaryDirectory() as td:
            gtf = os.path.join(td, "x.gtf")
            with open(gtf, "w") as f:
                f.write("#header\n")
                f.write("chr1\tsrc\tgene\t1001\t2000\t.\t+\t.\tgene_id \"g1\";\n")
                f.write("chr1\tsrc\tgene\t3001\t4000\t.\t-\t.\tgene_id \"g2\";\n")
                f.write("chr1\tsrc\texon\t1001\t1100\t.\t+\t.\tgene_id \"g1\";\n")
            tss = AQ.parse_tss_from_gtf(gtf)
            self.assertEqual(tss["chr1"], [1000, 3999])  # +strand start-1, -strand end-1


if __name__ == "__main__":
    unittest.main(verbosity=2)
