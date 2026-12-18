# Assembly metadata. Statistics are computed from every genome FASTA the same
# way (NCBI and local alike), then joined to what NCBI reports, so the table
# has comparable numbers for all assemblies and a cross-check of NCBI's.

STATS = config["stats"]


rule assembly_stats:
    """
    Length, GC, scaffold and contig N50/L50 of one genome FASTA. Contigs are
    the runs between gaps of >= min_gap_length Ns.
    """
    input:
        f"{ASM_PREFIX}_genomic.fna",
    output:
        f"{ASM_PREFIX}_assembly_stats.tsv",
    log:
        f"{LOGS}/assembly_stats/{{genus}}/{{species}}/{{asm}}/{{prefix}}.log",
    conda:
        "../envs/metadata.yaml"
    resources:
        mem_mb=lambda w, attempt: attempt * STATS["mem_mb"],
        runtime=lambda w, attempt: attempt * STATS["runtime_min"],
    params:
        min_gap=STATS["min_gap_length"],
        script=f"{workflow.basedir}/scripts/python/assembly_stats.py",
    shell:
        """
        python3 {params.script} --fasta {input} --min-gap {params.min_gap} \
            --out {output} 2>{log}
        """


rule assembly_metadata:
    """
    One row per managed assembly: NCBI metadata (GenBank record), statistics
    computed here, gene counts from the GFF, files present and the genome path.
    Also lists assembly directories on disk the pipeline does not manage.
    """
    input:
        ncbi=ncbi_tables,
        stats=asm_files(["assembly_stats.tsv"]),
        manifests=asm_files(["manifest.tsv"]),
    output:
        table=config["metadata_table"],
        untracked=f"{PIPE}/untracked_assembly_dirs.txt",
    log:
        f"{LOGS}/assembly_metadata/assembly_metadata.log",
    conda:
        "../envs/metadata.yaml"
    params:
        exclude=sorted(EXCLUDE),
        local=list(LOCAL.values()),
        ncbi_dir=NCBI_DIR,
    script:
        "../scripts/python/build_metadata_table.py"
