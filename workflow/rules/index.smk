# Index each genome FASTA in place, next to the genome: samtools .fai,
# GATK/Picard .dict, BWA index. Index files are named as each tool expects
# them beside <prefix>_genomic.fna, so downstream pipelines only need the
# genome path.

IDX = config["index"]


rule samtools_faidx:
    input:
        f"{ASM_PREFIX}_genomic.fna",
    output:
        f"{ASM_PREFIX}_genomic.fna.fai",
    log:
        f"{LOGS}/samtools_faidx/{{genus}}/{{species}}/{{asm}}/{{prefix}}.log",
    conda:
        "../envs/index.yaml"
    resources:
        mem_mb=lambda w, attempt: attempt * IDX["samtools_faidx"]["mem_mb"],
        runtime=lambda w, attempt: attempt * IDX["samtools_faidx"]["runtime_min"],
    shell:
        "samtools faidx {input} 2> {log}"


rule gatk_dict:
    input:
        f"{ASM_PREFIX}_genomic.fna",
    output:
        f"{ASM_PREFIX}_genomic.dict",
    log:
        f"{LOGS}/gatk_dict/{{genus}}/{{species}}/{{asm}}/{{prefix}}.log",
    conda:
        "../envs/index.yaml"
    resources:
        mem_mb=lambda w, attempt: attempt * IDX["gatk_dict"]["mem_mb"],
        runtime=lambda w, attempt: attempt * IDX["gatk_dict"]["runtime_min"],
    params:
        xmx=lambda w, resources: int(resources.mem_mb * 0.8),
    shell:
        """
        gatk --java-options "-Xmx{params.xmx}m" CreateSequenceDictionary \
            -R {input} -O {output} &>{log}
        """


rule bwa_index:
    input:
        f"{ASM_PREFIX}_genomic.fna",
    output:
        multiext(
            f"{ASM_PREFIX}_genomic.fna",
            ".amb",
            ".ann",
            ".bwt",
            ".pac",
            ".sa",
        ),
    log:
        f"{LOGS}/bwa_index/{{genus}}/{{species}}/{{asm}}/{{prefix}}.log",
    benchmark:
        f"{BENCH}/bwa_index/{{genus}}/{{species}}/{{asm}}/{{prefix}}.tsv"
    conda:
        "../envs/index.yaml"
    resources:
        mem_mb=lambda w, attempt: attempt * IDX["bwa_index"]["mem_mb"],
        runtime=lambda w, attempt: attempt * IDX["bwa_index"]["runtime_min"],
    params:
        extra=IDX["bwa_index"].get("extra", ""),
    shell:
        "bwa index {params.extra} {input} 2> {log}"
