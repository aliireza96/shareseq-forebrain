# Consolidated QC report (Markdown; HTML optional via pandoc if available).
rule qc_report:
    input:
        demux=expand(f"{RESULTS}/demux/{{lib}}_demux_accounting.json", lib=ALL_LIBS),
        validation=expand(f"{RESULTS}/validation/{{lib}}_validation.json", lib=ALL_LIBS),
        rna_qc=expand(f"{RESULTS}/rna/{{lib}}/qc/{{lib}}.rna_qc.tsv", lib=RNA_LIBS),
        rna_sens=expand(f"{RESULTS}/rna/{{lib}}/sensitivity/{{lib}}.sensitivity.tsv", lib=RNA_LIBS),
        atac_qc=expand(f"{RESULTS}/atac/{{lib}}/qc/{{lib}}.atac_qc.tsv", lib=ATAC_LIBS),
        crossmod=f"{RESULTS}/crossmodality/crossmodality_qc.tsv",
        provenance=f"{RESULTS}/provenance/provenance.json",
    output:
        md=f"{RESULTS}/qc_report/qc_report.md",
    params:
        script=os.path.join(SCRIPTS, "make_qc_report.py"),
        results=RESULTS,
    threads: 1
    resources: mem_mb=8000, runtime=res("qc", "runtime_min", 360)
    shell:
        r"""
        module load python 2>/dev/null || true
        python {params.script} --results {params.results} --out {output.md}
        MD={output.md}; HTML="${{MD%.md}}.html"
        command -v pandoc >/dev/null 2>&1 && pandoc "$MD" -o "$HTML" || true
        """
