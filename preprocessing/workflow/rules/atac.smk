# ATAC branch: bowtie2 PE -> staged filter (permissive BAM kept) ->
# fragments (coordinate-sorted, bgzip, tabix = S2 fix) -> peaks -> full QC.

ATAC = config["atac_filtering"]

rule atac_align:
    input:
        r1=f"{RESULTS}/demux/{{lib}}_R1.fastq.gz",
        r2=f"{RESULTS}/demux/{{lib}}_R2.fastq.gz",
    output:
        bam=f"{RESULTS}/atac/{{lib}}/aligned/{{lib}}.sorted.bam",
    params:
        index=REF["bowtie2_index"],
        outdir=lambda wc: f"{RESULTS}/atac/{wc.lib}",
    threads: res("atac_process", "cpus", 48)
    resources:
        mem_mb=res("atac_process", "mem_gb", 256) * 1024,
        runtime=res("atac_process", "runtime_min", 720),
    shell:
        r"""
        module load bowtie2 samtools 2>/dev/null || true
        THREADS={threads} bash steps/05_align_atac.sh {input.r1:q} {input.r2:q} {params.index:q} {params.outdir:q} {wildcards.lib:q}
        """

rule atac_filter:
    # Permissive intermediate retained (audit: keep a permissive BAM).
    input:
        bam=f"{RESULTS}/atac/{{lib}}/aligned/{{lib}}.sorted.bam",
    output:
        bam=f"{RESULTS}/atac/{{lib}}/bam/{{lib}}.permissive.bam",
    params:
        mapq=ATAC["min_mapq"],
    threads: res("atac_process", "cpus", 48)
    resources: mem_mb=res("atac_process", "mem_gb", 256) * 1024, runtime=res("atac_process", "runtime_min", 720)
    shell:
        r"""
        module load samtools 2>/dev/null || true
        THREADS={threads} MIN_MAPQ={params.mapq} bash steps/06_filter_atac.sh {input.bam:q} {output.bam:q}
        """

rule atac_fragments:
    # S2 fix: coordinate-sort -> bgzip -> tabix (Signac/ArchR-compatible).
    input:
        bam=f"{RESULTS}/atac/{{lib}}/bam/{{lib}}.permissive.bam",
    output:
        gz=f"{RESULTS}/atac/{{lib}}/fragments/{{lib}}.fragments.bed.gz",
        tbi=f"{RESULTS}/atac/{{lib}}/fragments/{{lib}}.fragments.bed.gz.tbi",
    params:
        maxlen=ATAC["max_fragment_length"],
        regex=ATAC["allowed_chr_regex"],
        shift=lambda wc: "--tn5-shift" if ATAC.get("tn5_shift") else "",
    threads: res("atac_process", "cpus", 48)
    resources: mem_mb=res("atac_process", "mem_gb", 256) * 1024, runtime=res("atac_process", "runtime_min", 720)
    shell:
        r"""
        module load samtools bedtools python 2>/dev/null || true
        THREADS={threads} SORT_MEMORY=48G MAX_FRAGMENT_LENGTH={params.maxlen} ALLOWED_CHR_REGEX={params.regex:q} \
            bash steps/07_make_atac_fragments.sh {input.bam:q} {output.gz:q} {params.shift}
        """

rule atac_peaks:
    input:
        gz=f"{RESULTS}/atac/{{lib}}/fragments/{{lib}}.fragments.bed.gz",
    output:
        peaks=f"{RESULTS}/atac/{{lib}}/peaks/{{lib}}_peaks.narrowPeak",
    params:
        outdir=lambda wc: f"{RESULTS}/atac/{wc.lib}/peaks",
    threads: res("qc", "cpus", 8)
    resources: mem_mb=res("qc", "mem_gb", 64) * 1024, runtime=res("qc", "runtime_min", 360)
    shell:
        r"""
        module load macs2 2>/dev/null || true
        mkdir -p {params.outdir}
        # Treat fragment intervals as the signal (BEDPE-style not needed: BED).
        macs2 callpeak -t {input.gz} -f BED -g mm -n {wildcards.lib} \
            --outdir {params.outdir} --nomodel --shift -100 --extsize 200 --keep-dup all
        """

def _peaks_input(wc):
    if config["atac_filtering"].get("call_peaks", True):
        return [f"{RESULTS}/atac/{wc.lib}/peaks/{wc.lib}_peaks.narrowPeak"]
    return []

rule atac_qc:
    input:
        gz=f"{RESULTS}/atac/{{lib}}/fragments/{{lib}}.fragments.bed.gz",
        permissive=f"{RESULTS}/atac/{{lib}}/bam/{{lib}}.permissive.bam",
        sorted_bam=f"{RESULTS}/atac/{{lib}}/aligned/{{lib}}.sorted.bam",
        peaks=_peaks_input,                      # optional: skipped if call_peaks=false
    output:
        qc=f"{RESULTS}/atac/{{lib}}/qc/{{lib}}.atac_qc.tsv",
    params:
        script="steps/08b_atac_qc.py",
        gtf=REF["gtf"],
        blacklist=REF.get("blacklist_bed", ""),
        plots=lambda wc: f"{RESULTS}/atac/{wc.lib}/qc",
        peaks_arg=lambda wc, input: f"--peaks {input.peaks}" if input.peaks else "",
    threads: res("qc", "cpus", 8)
    resources: mem_mb=res("qc", "mem_gb", 64) * 1024, runtime=res("qc", "runtime_min", 360)
    shell:
        r"""
        module load samtools bedtools python scipy-stack 2>/dev/null || true
        python {params.script} --fragments {input.gz} --permissive-bam {input.permissive} \
            --sorted-bam {input.sorted_bam} {params.peaks_arg} --gtf {params.gtf} \
            --blacklist '{params.blacklist}' --out {output.qc} --plots-dir {params.plots}
        """
