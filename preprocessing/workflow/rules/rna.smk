# RNA branch: STAR (R1 cDNA, 2-pass) -> featureCounts (gene) -> CB/UB tag ->
# umi_tools dedup (directional) -> count -> unfiltered MTX matrix + QC.
# MAPQ note: STAR MAPQ is categorical, so Q5=Q10=Q20; the meaningful sensitivity
# axis (unique vs multimapper) and strandedness are handled in rna_sensitivity.

RNA = config["rna_counting"]
REF = config["reference"]

rule rna_star:
    input:
        r1=f"{RESULTS}/demux/{{lib}}_R1.fastq.gz",
    output:
        bam=f"{RESULTS}/rna/{{lib}}/star/{{lib}}.RNA.bam",
        rpg=f"{RESULTS}/rna/{{lib}}/star/{{lib}}.ReadsPerGene.out.tab",
        final_log=f"{RESULTS}/rna/{{lib}}/qc/{{lib}}.Log.final.out",
    params:
        index=REF["star_index"],
        outdir=lambda wc: f"{RESULTS}/rna/{wc.lib}",
    threads: res("rna_align", "cpus", 32)
    resources:
        mem_mb=res("rna_align", "mem_gb", 96) * 1024,
        runtime=res("rna_align", "runtime_min", 480),
    shell:
        r"""
        module load star samtools 2>/dev/null || true
        THREADS={threads} bash steps/02_align_rna.sh {input.r1:q} {params.index:q} {params.outdir:q} {wildcards.lib:q}
        """

rule rna_count:
    input:
        bam=f"{RESULTS}/rna/{{lib}}/star/{{lib}}.RNA.bam",
    output:
        counts=f"{RESULTS}/rna/{{lib}}/counts/{{lib}}.counts.tsv",
        fc_summary=f"{RESULTS}/rna/{{lib}}/counts/{{lib}}.featureCounts.txt.summary",
        dedup_bam=f"{RESULTS}/rna/{{lib}}/umi/{{lib}}.dedup.bam",
    params:
        gtf=REF["gtf"],
        ftype=RNA["feature_type"], gattr=RNA["gene_attr"],
        mapq=RNA["primary_min_mapq"], strand=RNA["strandedness"],
        method=RNA["umi_dedup_method"],
        outdir=lambda wc: f"{RESULTS}/rna/{wc.lib}",
    threads: res("rna_count", "cpus", 16)
    resources:
        mem_mb=res("rna_count", "mem_gb", 256) * 1024,
        runtime=res("rna_count", "runtime_min", 1440),
    shell:
        r"""
        module load subread samtools python 2>/dev/null || true
        export PATH="$HOME/.local/bin:$PATH"
        THREADS={threads} STRAND={params.strand} MIN_MAPQ={params.mapq} FEATURE_TYPE={params.ftype:q} \
            GENE_ATTR={params.gattr:q} UMI_METHOD={params.method:q} bash steps/03_count_rna.sh \
            {input.bam:q} {params.gtf:q} {params.outdir:q} {wildcards.lib:q}
        """

rule rna_matrix:
    input:
        counts=f"{RESULTS}/rna/{{lib}}/counts/{{lib}}.counts.tsv",
    output:
        mtx=f"{RESULTS}/rna/{{lib}}/matrix/matrix.mtx.gz",
        features=f"{RESULTS}/rna/{{lib}}/matrix/features.tsv.gz",
        barcodes=f"{RESULTS}/rna/{{lib}}/matrix/barcodes.tsv.gz",
    params:
        script="steps/04_build_rna_matrix.py",
        outdir=lambda wc: f"{RESULTS}/rna/{wc.lib}/matrix",
    threads: 1
    resources: mem_mb=res("qc", "mem_gb", 64) * 1024, runtime=res("qc", "runtime_min", 360)
    shell:
        r"""
        module load python 2>/dev/null || true
        python {params.script} {input.counts} {params.outdir}
        """

rule rna_qc:
    input:
        counts=f"{RESULTS}/rna/{{lib}}/counts/{{lib}}.counts.tsv",
        final_log=f"{RESULTS}/rna/{{lib}}/qc/{{lib}}.Log.final.out",
    output:
        qc=f"{RESULTS}/rna/{{lib}}/qc/{{lib}}.rna_qc.tsv",
    params:
        script="steps/08a_rna_qc.py",
        min_genes=config["qc_thresholds"]["rna_min_genes"],
        min_umis=config["qc_thresholds"]["rna_min_umis"],
    threads: 1
    resources: mem_mb=res("qc", "mem_gb", 64) * 1024, runtime=res("qc", "runtime_min", 360)
    shell:
        r"""
        module load python scipy-stack 2>/dev/null || true
        python {params.script} --counts {input.counts} --star-log {input.final_log} \
            --min-genes {params.min_genes} --min-umis {params.min_umis} \
            --out {output.qc} --plots-dir $(dirname {output.qc})
        """

rule rna_sensitivity:
    input:
        bam=f"{RESULTS}/rna/{{lib}}/star/{{lib}}.RNA.bam",
    output:
        tsv=f"{RESULTS}/rna/{{lib}}/sensitivity/{{lib}}.sensitivity.tsv",
    params:
        gtf=REF["gtf"], ftype=RNA["feature_type"], gattr=RNA["gene_attr"],
        mapq=RNA["primary_min_mapq"], strand=RNA["strandedness"],
        sdir=lambda wc: f"{RESULTS}/rna/{wc.lib}/sensitivity",
        summarize=os.path.join(SCRIPTS, "summarize_sensitivity.py"),
    threads: res("rna_align", "cpus", 32)
    resources: mem_mb=res("rna_align", "mem_gb", 96) * 1024, runtime=res("rna_align", "runtime_min", 480)
    shell:
        r"""
        module load subread python 2>/dev/null || true
        mkdir -p {params.sdir}
        # Strandedness scan: s0/s1/s2, unique-only.
        for S in 0 1 2; do
          featureCounts -T {threads} -a {params.gtf} -t {params.ftype} -g {params.gattr} \
            -Q {params.mapq} -s $S -o {params.sdir}/s${{S}}_unique.txt {input.bam} 2>/dev/null
        done
        # Multimapper-inclusive at the chosen strandedness (the real recovery axis).
        featureCounts -T {threads} -a {params.gtf} -t {params.ftype} -g {params.gattr} \
          -Q 0 -s {params.strand} -M -O --fraction \
          -o {params.sdir}/s{params.strand}_multimap_incl.txt {input.bam} 2>/dev/null
        python {params.summarize} --sens-dir {params.sdir} --out {output.tsv}
        """
