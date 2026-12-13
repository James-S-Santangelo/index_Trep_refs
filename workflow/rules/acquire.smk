# Getting assemblies into the tree.
#
# 1. query_ncbi (checkpoint) asks NCBI Datasets for every current GenBank
#    assembly under each taxon and writes the raw report plus a table of the
#    selected accessions. It runs once; `--forcerun query_ncbi` (the launcher's
#    --refresh) repeats it. The download rules take no input from it, so a
#    refresh never re-downloads what is already on disk: new accessions just
#    become new targets.
# 2. download_ncbi_assembly fetches one accession's data package, checks the
#    package md5 sums, and moves the files into <genus>/<species>/<accession>/
#    named <accession>_<assembly name>_<file> (annotation files gzipped).
# 3. import_local_assembly copies a non-NCBI assembly into the same layout;
#    fetch_local_source first downloads its files when they are given as a URL
#    or figshare:<article>/<file> (figshare md5 checked). Downloads are temp().
# Both write a manifest of the files they placed.


checkpoint query_ncbi:
    """
    Current GenBank assemblies under one taxon (all descendant species).
    """
    output:
        report=f"{NCBI_DIR}/{{taxon}}_genome_report.jsonl",
        table=f"{NCBI_DIR}/{{taxon}}_assemblies.tsv",
    log:
        f"{LOGS}/query_ncbi/{{taxon}}.log",
    conda:
        "../envs/acquire.yaml"
    params:
        name=lambda w: TAXA[w.taxon],
        datasets=NCBI_CFG.get("datasets_bin", "datasets"),
        levels=(
            f"--assembly-level {','.join(NCBI_CFG['assembly_levels'])}"
            if NCBI_CFG.get("assembly_levels")
            else ""
        ),
        atypical="--exclude-atypical" if NCBI_CFG.get("exclude_atypical") else "",
        script=f"{workflow.basedir}/scripts/python/select_ncbi_assemblies.py",
    shell:
        """
        (
            echo "Query date: $(date -Is)"
            {params.datasets} --version
            {params.datasets} summary genome taxon "{params.name}" \
                --assembly-source genbank --assembly-version current \
                {params.levels} {params.atypical} --as-json-lines \
                ${{NCBI_API_KEY:+--api-key "$NCBI_API_KEY"}} >{output.report}
            python3 {params.script} --report {output.report} --out {output.table}
        ) &>{log}
        """


rule download_ncbi_assembly:
    """
    One GenBank assembly's data package (genome, annotation, sequence report),
    unpacked into its directory. No input: existing downloads are never redone
    after a refresh of the query.
    """
    output:
        genome=f"{ASM_PREFIX}_genomic.fna",
        manifest=f"{ASM_PREFIX}_manifest.tsv",
    log:
        f"{LOGS}/download_ncbi_assembly/{{genus}}/{{species}}/{{asm}}/{{prefix}}.log",
    wildcard_constraints:
        asm=ACCESSION_RE,
        prefix=ACCESSION_RE + r"_[^/]+",
    retries: NCBI_CFG.get("download_retries", 2)
    conda:
        "../envs/acquire.yaml"
    resources:
        downloads=1,
        mem_mb=2000,
        runtime=NCBI_CFG.get("download_runtime_min", 120),
    params:
        datasets=NCBI_CFG.get("datasets_bin", "datasets"),
        include=NCBI_CFG["include"],
        tmp=lambda w: f"{REF_ROOT}/{w.genus}/{w.species}/{w.asm}/.download",
        script=f"{workflow.basedir}/scripts/python/organize_ncbi_package.py",
    shell:
        """
        (
            [[ "{wildcards.prefix}" == "{wildcards.asm}_"* ]] \
                || {{ echo "ERROR: prefix {wildcards.prefix} is not for {wildcards.asm}"; exit 1; }}
            rm -rf {params.tmp} && mkdir -p {params.tmp}
            {params.datasets} download genome accession {wildcards.asm} \
                --include {params.include} --no-progressbar \
                --filename {params.tmp}/package.zip \
                ${{NCBI_API_KEY:+--api-key "$NCBI_API_KEY"}}
            python3 {params.script} --zip {params.tmp}/package.zip \
                --accession {wildcards.asm} --prefix {wildcards.prefix} \
                --outdir $(dirname {output.genome}) --manifest {output.manifest}
            rm -rf {params.tmp}
        ) &>{log}
        """


rule fetch_local_source:
    """
    Download a local assembly's FASTA or GFF given as a URL or figshare file.
    """
    output:
        temp(f"{PIPE}/sources/{{asm}}/{{kind}}"),
    log:
        f"{LOGS}/fetch_local_source/{{asm}}_{{kind}}.log",
    wildcard_constraints:
        asm=never_match_if_empty(LOCAL),
        kind="fasta|gff",
    retries: NCBI_CFG.get("download_retries", 2)
    conda:
        "../envs/acquire.yaml"
    resources:
        downloads=1,
        runtime=NCBI_CFG.get("download_runtime_min", 120),
    params:
        source=lambda w: LOCAL[w.asm][w.kind],
        api=config.get("figshare_api", "https://api.figshare.com/v2"),
        script=f"{workflow.basedir}/scripts/python/fetch_source.py",
    shell:
        """
        python3 {params.script} --source '{params.source}' --out {output} \
            --figshare-api {params.api} &>{log}
        """


rule import_local_assembly:
    """
    Copy a local (non-NCBI) assembly into the tree: genome uncompressed,
    GFF gzipped. Sources may be plain, gzip, bzip2 or single-file zip.
    """
    input:
        fasta=local_source("fasta"),
        gff=local_source("gff"),
    output:
        genome=f"{ASM_PREFIX}_genomic.fna",
        manifest=f"{ASM_PREFIX}_manifest.tsv",
    log:
        f"{LOGS}/import_local_assembly/{{genus}}/{{species}}/{{asm}}/{{prefix}}.log",
    wildcard_constraints:
        asm=never_match_if_empty(LOCAL),
    conda:
        "../envs/acquire.yaml"
    params:
        gff=lambda w, input: f"--gff {input.gff}" if input.gff else "",
        script=f"{workflow.basedir}/scripts/python/import_local_assembly.py",
    shell:
        """
        python3 {params.script} --fasta {input.fasta} {params.gff} \
            --prefix {wildcards.prefix} --outdir $(dirname {output.genome}) \
            --manifest {output.manifest} &>{log}
        """
