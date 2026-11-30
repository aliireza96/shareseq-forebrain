# Provenance: software versions, reference + barcode checksums, config snapshot,
# git commit, SLURM job ids. Depends on the terminal outputs so it runs last.
rule provenance:
    input:
        demux=expand(f"{RESULTS}/demux/{{lib}}_demux_accounting.json", lib=ALL_LIBS),
        rna=expand(f"{RESULTS}/rna/{{lib}}/matrix/matrix.mtx.gz", lib=RNA_LIBS),
        atac=expand(f"{RESULTS}/atac/{{lib}}/fragments/{{lib}}.fragments.bed.gz.tbi", lib=ATAC_LIBS),
    output:
        json=f"{RESULTS}/provenance/provenance.json",
    params:
        script=os.path.join(SCRIPTS, "provenance.py"),
        cfg="config/config.yaml",
        barcodes=config["barcodes_json"],
        ref_star=REF["star_index"], ref_bt2=REF["bowtie2_index"], ref_gtf=REF["gtf"],
    threads: 1
    resources: mem_mb=8000, runtime=res("qc", "runtime_min", 360)
    shell:
        r"""
        # Load every pipeline tool so provenance.py records real versions, not <unavailable>.
        module load python star subread samtools bowtie2 bedtools htslib 2>/dev/null || true
        export PATH="$HOME/.local/bin:$PATH"   # umi_tools, macs2
        python {params.script} --config {params.cfg} --barcodes {params.barcodes} \
            --gtf {params.ref_gtf} --star-index {params.ref_star} \
            --bowtie2-index {params.ref_bt2} --out {output.json}
        """
