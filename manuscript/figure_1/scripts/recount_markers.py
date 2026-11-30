"""Targeted forward-stranded RNA marker audit from the indexed litter B alignment."""
import csv
from collections import Counter, defaultdict
from pathlib import Path
import re
import shutil
import subprocess
from tempfile import TemporaryDirectory


def recount_litter_b(study, markers, atlas, molecules=None):
    results = study / "preprocessing/results/rna/RNA"
    bounds = results / "counts/RNA.featureCounts.txt"
    original = study / "clean_fastq_files/RNA_1"
    bam = original / "STAR/RNA_1.RNA.bam"
    fc = shutil.which("featureCounts") or str(Path.home() / "miniconda3/bin/featureCounts")
    features = {v: k for k, v in markers.items()}
    cells = defaultdict(set)
    with TemporaryDirectory() as temporary:
        work = Path(temporary)
        saf, bed, subset = work / "all_genes.saf", work / "markers.bed", work / "markers.bam"
        intervals = []
        with bounds.open() as source, saf.open("w") as dest:
            header = next(source)
            assert '"-s" "1"' in header and '"-Q" "10"' in header and "vM25" in header
            dest.write("GeneID\tChr\tStart\tEnd\tStrand\n")
            for row in csv.DictReader(source, delimiter="\t"):
                gene = row["Geneid"]
                for ch, a, b, strand in zip(*(row[k].split(";") for k in ("Chr","Start","End","Strand")), strict=True):
                    dest.write(f"{gene}\t{ch}\t{a}\t{b}\t{strand}\n")
                    if gene.split(".")[0] in features:
                        intervals.append((ch,int(a)-1,int(b)))
        assert len(set(intervals)) == len(markers)
        bed.write_text("".join(f"{ch}\t{a}\t{b}\n" for ch,a,b in sorted(set(intervals))))
        subprocess.run(["samtools","view","-b","-M","-L",str(bed),"-o",str(subset),str(bam)],check=True)
        assignments = {}
        for mode in (0,1):
            output = work / f"s{mode}.txt"
            cmd = [fc,"-T","2","-F","SAF","-a",str(saf),"-s",str(mode),"-Q","10","-o",str(output)]
            if mode == 1:
                cmd += ["-R","CORE"]
            result = subprocess.run(cmd+[str(subset)],capture_output=True,text=True)
            if result.returncode:
                raise RuntimeError(result.stderr)
            with output.open() as f:
                next(f)
                assignments[mode] = {features[ident]: int(r[str(subset)]) for r in csv.DictReader(f,delimiter="\t")
                                     if (ident:=r["Geneid"].split(".")[0]) in features}
        counted = Counter()
        barcode_umi = re.compile(r"_(R1\.\d+,R2\.\d+,R3\.\d+),P1\.02_([ACGTN]+)$")
        with (work / "markers.bam.featureCounts").open() as f:
            for line in f:
                fields = line.rstrip().split("\t")
                if fields[1] != "Assigned":
                    continue
                gene = features.get(fields[3].split(".")[0])
                if gene is None:
                    continue
                counted[gene] += 1
                read = barcode_umi.search(fields[0])
                if not read:
                    raise ValueError(f"Unexpected read identifier: {fields[0]}")
                bc = "prev1_" + read[1].replace(",", "+")
                if "N" not in read[2]:
                    if molecules is not None:
                        molecules[bc][gene].add(read[2])
                    if bc in atlas:
                        cells[gene].add(bc)
        assert counted == assignments[1]
    star = original / "STAR/RNA_1.ReadsPerGene.out.tab"
    with star.open() as f:
        star_reads = {features[ident]: int(r[1]) for r in csv.reader(f,delimiter="\t")
                      if (ident:=r[0].split(".")[0]) in features}
    return cells, [dict(gene=g, STAR_unstranded_reads=star_reads[g],
                        whole_gene_unstranded_reads=assignments[0][g],
                        whole_gene_forward_stranded_reads=assignments[1][g]) for g in markers]
