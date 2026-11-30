# Per-library input validation: gzip integrity, R1/R2 mate-id sync, cycle lengths.
rule validate_inputs:
    input:
        r1=lib_r1,
        r2=lib_r2,
    output:
        f"{RESULTS}/validation/{{lib}}_validation.json",
    params:
        script=os.path.join(SCRIPTS, "validate_inputs.py"),
        i1=lambda wc: lib_i1(wc),
        i1_arg=lambda wc: f"--i1 {lib_i1(wc)}" if lib_i1(wc) else "",
        i2_arg=lambda wc: f"--i2 {lib_i2(wc)}" if lib_i2(wc) else "",
    threads: 1
    resources:
        mem_mb=res("qc", "mem_gb", 64) * 1024,
        runtime=res("qc", "runtime_min", 360),   # streams full FASTQs; I/O-bound
    shell:
        r"""
        module load python 2>/dev/null || true
        python {params.script} -1 {input.r1} -2 {input.r2} \
            {params.i1_arg} {params.i2_arg} \
            --out {output}
        """
