# One-time reference prep. NOT part of `rule all`. Run explicitly:
#   snakemake build_star_index --profile workflow/profiles/alliance
# Rebuilds the STAR index with GENCODE vM25 on the mm10 genome FASTA (decision:
# mm10 build kept, annotation upgraded vM10 -> vM25). bowtie2 mm10 index is
# annotation-independent and can be reused as-is.
rule build_star_index:
    input:
        fasta=config["reference"].get("genome_fasta", "<<PATH_TO_mm10.fa>>"),
        gtf=config["reference"]["gtf"],
    output:
        directory(config["reference"]["star_index"]),
    params:
        overhang=config["reference"].get("sjdb_overhang", 49),  # R1 length(50) - 1
    threads: 16
    resources:
        mem_mb=40000,
        runtime=120,
    shell:
        r"""
        module load star 2>/dev/null || true
        mkdir -p {output}
        STAR --runMode genomeGenerate --runThreadN {threads} \
             --genomeDir {output} \
             --genomeFastaFiles {input.fasta} \
             --sjdbGTFfile {input.gtf} \
             --sjdbOverhang {params.overhang}
        """
