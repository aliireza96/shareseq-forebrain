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
        prefix=lambda wc: f"{RESULTS}/rna/{wc.lib}/star/{wc.lib}.STAR.",
    threads: res("rna_align", "cpus", 32)
    resources:
        mem_mb=res("rna_align", "mem_gb", 96) * 1024,
        runtime=res("rna_align", "runtime_min", 480),
    shell:
        r"""
        module load star samtools 2>/dev/null || true
        mkdir -p $(dirname {output.bam}) $(dirname {output.final_log})
        STAR --runThreadN {threads} --genomeDir {params.index} \
             --readFilesIn {input.r1} --readFilesCommand zcat \
             --outFileNamePrefix {params.prefix} \
             --outSAMtype BAM SortedByCoordinate \
             --outFilterMultimapNmax 20 \
             --outFilterScoreMinOverLread 0.3 --outFilterMatchNminOverLread 0.3 \
             --outSAMattributes NH HI AS nM MD \
             --quantMode GeneCounts --twopassMode Basic --outReadsUnmapped None
        mv {params.prefix}Aligned.sortedByCoord.out.bam {output.bam}
        samtools index {output.bam}
        mv {params.prefix}ReadsPerGene.out.tab {output.rpg}
        mv {params.prefix}Log.final.out {output.final_log}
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
        sdir=lambda wc: f"{RESULTS}/rna/{wc.lib}/star",
        cdir=lambda wc: f"{RESULTS}/rna/{wc.lib}/counts",
        udir=lambda wc: f"{RESULTS}/rna/{wc.lib}/umi",
    threads: res("rna_count", "cpus", 16)
    resources:
        mem_mb=res("rna_count", "mem_gb", 256) * 1024,
        runtime=res("rna_count", "runtime_min", 1440),
    shell:
        r"""
        module load subread samtools python 2>/dev/null || true
        export PATH="$HOME/.local/bin:$PATH"
        mkdir -p {params.cdir} {params.udir}
        FC="{params.cdir}/{wildcards.lib}.featureCounts.txt"
        featureCounts -T {threads} -a {params.gtf} -t {params.ftype} -g {params.gattr} \
            -Q {params.mapq} -s {params.strand} -o $FC {input.bam}
        # XT-tagged BAM. --Rpath pins the ".featureCounts.bam" location next to the
        # input (subread otherwise writes it to the CWD), so the sort below finds it.
        featureCounts -T {threads} -a {params.gtf} -t {params.ftype} -g {params.gattr} \
            -Q {params.mapq} -s {params.strand} -R BAM --Rpath {params.sdir} \
            -o {params.sdir}/{wildcards.lib}.fc.annot.txt {input.bam}
        FCBAM="{params.sdir}/$(basename {input.bam}).featureCounts.bam"
        XT="{params.sdir}/{wildcards.lib}.XT.bam"
        samtools sort -@ {threads} -o $XT "$FCBAM"
        samtools index $XT
        rm -f "$FCBAM"
        # CB/UB from QNAME (RNA: core_CB_UMI)
        TAG="{params.udir}/{wildcards.lib}.cbub.bam"
        samtools view -h $XT | awk -F '\t' 'BEGIN{{OFS="\t"}}
            /^@/{{print; next}}
            {{ n=split($1,a,"_"); if(n<3) next; print $0,"CB:Z:"a[n-1],"UB:Z:"a[n] }}' \
          | samtools view -b -@ {threads} -o $TAG
        samtools index $TAG
        umi_tools dedup --extract-umi-method=tag --umi-tag=UB --cell-tag=CB \
            --gene-tag=XT --per-gene --per-cell --method={params.method} \
            -I $TAG -S {output.dedup_bam}
        samtools index {output.dedup_bam}
        umi_tools count --per-gene --gene-tag=XT --per-cell \
            -I {output.dedup_bam} -S {output.counts}
        """

rule rna_matrix:
    input:
        counts=f"{RESULTS}/rna/{{lib}}/counts/{{lib}}.counts.tsv",
    output:
        mtx=f"{RESULTS}/rna/{{lib}}/matrix/matrix.mtx.gz",
        features=f"{RESULTS}/rna/{{lib}}/matrix/features.tsv.gz",
        barcodes=f"{RESULTS}/rna/{{lib}}/matrix/barcodes.tsv.gz",
    params:
        script=os.path.join(SCRIPTS, "build_matrix.py"),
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
        script=os.path.join(SCRIPTS, "rna_qc.py"),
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
