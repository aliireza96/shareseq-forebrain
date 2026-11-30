"""TSS enrichment for the 10,650 Run 2 nuclei passing QC, compared with all barcodes pooled (thesis Appendix A).

Uses the pipeline's own scoring (share_seq_run2_pipeline/01_preprocessing_pipeline/workflow/scripts/atac_qc.py:
Tn5 insertions within 2 kb of gene TSSs, normalised to the mean of the outermost 100 bp on each side,
score = mean of the normalised profile within 50 bp of the TSS). The pipeline's GENCODE vM25 GTF is on Fir only,
so this script uses the local Ensembl mm10 gene GTF for BOTH sets; the pooled score is recomputed with the same
GTF so that the two scores are directly comparable (the pipeline's pooled vM25 score was 2.79).

Run from the project root (about 15 to 30 min):
  python3 -I appendix/scripts/figures/07_tss_enrichment_qc_nuclei.py
Output: tables/A5_4_tss_enrichment_qc_nuclei.tsv and tables/A5_4_tss_profile_qc_nuclei.tsv
"""
import os
import bisect
import csv
import gzip
from collections import defaultdict
from pathlib import Path

FRAG = Path("preprocessing/results/atac/ATAC/fragments/ATAC.fragments.bed.gz")
GTF = Path(os.environ.get("SHARESEQ_TSS_GTF", "reference/mm10.genes.gtf"))
OUT = Path("appendix")
META = OUT / "data/qc_pass_nuclei_02b_metadata.tsv"
WINDOW, FLANK, CENTER = 2000, 100, 50


def gene_tss(gtf):
    """Gene-level, strand-aware TSS (0-based), as in the pipeline; Ensembl contigs renamed to UCSC style."""
    tss = defaultdict(list)
    with open(gtf) as f:
        for line in f:
            if line.startswith("#"):
                continue
            x = line.split("\t", 8)
            if len(x) < 7 or x[2] != "gene":
                continue
            chrom = "chrM" if x[0] == "MT" else ("chr" + x[0] if not x[0].startswith("chr") else x[0])
            start, end = int(x[3]), int(x[4])
            tss[chrom].append(start - 1 if x[6] == "+" else end - 1)
    return {c: sorted(v) for c, v in tss.items()}


def score(profile):
    flank = profile[:FLANK] + profile[-FLANK:]
    m = sum(flank) / len(flank)
    norm = [v / m for v in profile]
    c = norm[WINDOW - CENTER: WINDOW + CENTER + 1]
    return sum(c) / len(c), norm


def main():
    with open(META) as f:
        qc = {r["cell_id_original"] for r in csv.DictReader(f, delimiter="\t") if r["litter"] == "A_Run2"}
    assert len(qc) == 10650, len(qc)
    tss = gene_tss(GTF)
    size = 2 * WINDOW + 1
    prof = {"all": [0.0] * size, "qc": [0.0] * size}
    n = {"all": 0, "qc": 0}
    with gzip.open(FRAG, "rt") as f:
        for line in f:
            chrom, s, e, bc, cnt = line.rstrip("\n").split("\t")
            sets = ("all", "qc") if bc in qc else ("all",)
            for k in sets:
                n[k] += 1
            pos = tss.get(chrom)
            if not pos:
                continue
            for ins in (int(s), int(e)):
                lo = bisect.bisect_left(pos, ins - WINDOW)
                hi = bisect.bisect_right(pos, ins + WINDOW)
                for j in range(lo, hi):
                    for k in sets:
                        prof[k][ins - pos[j] + WINDOW] += 1   # unique fragments, as counted elsewhere in the appendix
    res = {k: score(prof[k]) for k in prof}
    with open(OUT / "tables/A5_4_tss_enrichment_qc_nuclei.tsv", "w") as f:
        f.write("fragment_set\tunique_fragments\ttss_enrichment\tannotation\n")
        for k, lab in (("all", "all barcodes pooled"), ("qc", "10,650 nuclei passing QC")):
            f.write(f"{lab}\t{n[k]}\t{res[k][0]:.3f}\tEnsembl mm10 genes (local GTF)\n")
    with open(OUT / "tables/A5_4_tss_profile_qc_nuclei.tsv", "w") as f:
        f.write("position\tall_barcodes\tqc_nuclei\n")
        for i in range(size):
            f.write(f"{i - WINDOW}\t{res['all'][1][i]:.4f}\t{res['qc'][1][i]:.4f}\n")
    print({k: (n[k], round(res[k][0], 3)) for k in res})


if __name__ == "__main__":
    main()
