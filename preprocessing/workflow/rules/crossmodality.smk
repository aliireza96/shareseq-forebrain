# Cross-modality QC: RNA and ATAC share cell barcode (R1+R2+R3). Verify format
# match, overlap, abundance correlation, swap/collision diagnostics.
rule crossmodality_qc:
    input:
        rna=expand(f"{RESULTS}/rna/{{lib}}/counts/{{lib}}.counts.tsv", lib=RNA_LIBS),
        atac=expand(f"{RESULTS}/atac/{{lib}}/fragments/{{lib}}.fragments.bed.gz", lib=ATAC_LIBS),
    output:
        tsv=f"{RESULTS}/crossmodality/crossmodality_qc.tsv",
    params:
        script=os.path.join(SCRIPTS, "crossmodality_qc.py"),
        plots=f"{RESULTS}/crossmodality",
    threads: 2
    resources: mem_mb=res("qc", "mem_gb", 64) * 1024, runtime=res("qc", "runtime_min", 360)
    shell:
        r"""
        module load python scipy-stack 2>/dev/null || true
        python {params.script} \
            --rna-counts {input.rna} --atac-fragments {input.atac} \
            --out {output.tsv} --plots-dir {params.plots}
        """
