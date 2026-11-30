# Per-library demultiplex: extract cell barcodes from this library's reads and
# emit aligner-ready per-library FASTQs + accounting. The facility already split
# RNA/ATAC by i5, so --library restricts to one library and the i5 validates
# against cross-contamination (rather than acting as the splitter).
rule demux:
    input:
        r1=lib_r1,
        r2=lib_r2,
        barcodes=config["barcodes_json"],
        cfg="config/config.yaml",
        validation=f"{RESULTS}/validation/{{lib}}_validation.json",
    output:
        r1=f"{RESULTS}/demux/{{lib}}_R1.fastq.gz",
        r2=f"{RESULTS}/demux/{{lib}}_R2.fastq.gz",
        accounting=f"{RESULTS}/demux/{{lib}}_demux_accounting.json",
    params:
        script=os.path.join(SCRIPTS, "shareseq_demux.py"),
        outdir=f"{RESULTS}/demux",
        chunk=res("demux", "chunk_size", 1500000),
        max_inflight=res("demux", "max_inflight", 0),
        compress=res("demux", "compresslevel", 1),
    threads: res("demux", "cpus", 48)
    resources:
        mem_mb=res("demux", "mem_gb", 384) * 1024,
        runtime=res("demux", "runtime_min", 720),
    shell:
        r"""
        module load python scipy-stack 2>/dev/null || true
        python {params.script} \
            -1 {input.r1} -2 {input.r2} \
            -c {input.cfg:q} -o {params.outdir} --library {wildcards.lib} \
            --workers {threads} --chunk-size {params.chunk} \
            --max-inflight {params.max_inflight} --compress-level {params.compress}
        """
