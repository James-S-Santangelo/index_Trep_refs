# index_Trep_refs

Downloads every GenBank genome assembly for one or more taxa (e.g. the genus
*Trifolium*) from NCBI and adds assemblies that are not on NCBI. Each assembly
goes in its own directory, and the pipeline writes one metadata table covering
all of them. Each genome is then indexed for samtools, GATK/Picard and BWA. A
rerun downloads only what is not already on disk, and `--refresh` first asks
NCBI for new assemblies. Downstream pipelines (`align_trifolium_reads`,
`clover_popstructure`, `Trep_polarize`, ...) point at the
`*_genomic.fna` paths listed in the metadata table.

## Strategy

1. **Query once, refresh on request.** `query_ncbi` (a checkpoint) runs
   `datasets summary genome taxon <taxon> --assembly-source genbank
   --assembly-version current` for each taxon in `ncbi.taxa`. It saves the raw
   JSON-lines report and a table of the selected accessions. The query is not
   repeated on later runs, so reruns are reproducible and need no network.
   `run_snakemake.sh --refresh` (`--forcerun query_ncbi`) repeats it.
2. **Download only what is missing.** `download_ncbi_assembly` has no input,
   so a refreshed query never re-triggers existing downloads: new accessions
   simply become new targets. NCBI replacing an accession with a new version
   (`GCA_x.1` → `GCA_x.2`) counts as a new assembly. The old directory is kept
   and listed as unmanaged (see Outputs).
3. **GenBank only.** GCA_ records keep the submitters' sequence names (CM…/JA…
   accessions), so they match BAMs made against GenBank assemblies. RefSeq
   copies (GCF_) rename sequences (NC_/NW_), so they are not downloaded. The
   paired GCF accession is still listed in the table.
4. **Verified, self-describing directories.** The package's `md5sum.txt` is
   checked before anything is moved. Files are renamed
   `<accession>_<assembly name>_<file>`, and annotation files are gzipped. The
   sequence report becomes a name↔accession table, replacing the hand-made
   `chr2acc` files. A manifest lists every file placed.
5. **Local assemblies** (not on NCBI) are listed in
   `resources/local_assemblies.tsv`. Their FASTA/GFF can be a path, a URL, or
   `figshare:<article id>/<file name or id>`. Figshare sources are resolved
   through the figshare API and checked against figshare's md5, and a name not
   in the article fails with the article's file list. Downloads are temporary;
   the files are copied into the same layout and get the same indexes and
   statistics. Plain, gzip, bzip2 and single-file zip inputs are accepted.
   Wang et al. 2023 (cv. Super Haifa, BMC Genomics 24:326) is set up this way
   from figshare articles 23266319 (assembly) and 23266532 (annotation).
6. **Statistics computed for every genome.** `assembly_stats.py` computes
   length, GC, and scaffold and contig N50/L50 the same way for NCBI and local
   assemblies. NCBI's own numbers sit beside these as a cross-check. Gene
   counts come from NCBI's annotation report when present, and from counting
   `gene` features in the GFF otherwise.
7. **Index in place.** The `.fai`, `.dict` and BWA index files sit next to the
   genome under the names the tools expect, so downstream configs only need
   the genome path.

## Layout and outputs

```
<ref_root>/
├── assembly_metadata.tsv                     # one row per managed assembly
├── _index_refs/                              # pipeline_dir
│   ├── ncbi/<taxon>_genome_report.jsonl      # raw NCBI query
│   ├── ncbi/<taxon>_assemblies.tsv           # selected accessions + metadata
│   ├── untracked_assembly_dirs.txt           # dirs at <genus>/<species>/<x> not managed, with the reason when known
│   ├── sources/<name>/                       # temporary downloads of remote local-assembly files
│   ├── logs/<rule>/...
│   └── benchmarks/bwa_index/...
└── <genus>/<species>/<assembly>/             # e.g. trifolium/repens/GCA_030914245.1
    ├── <prefix>_genomic.fna                  # genome (uncompressed)
    ├── <prefix>_genomic.fna.fai              # samtools faidx
    ├── <prefix>_genomic.dict                 # GATK CreateSequenceDictionary
    ├── <prefix>_genomic.fna.{amb,ann,bwt,pac,sa}   # bwa index
    ├── <prefix>_genomic.gff.gz / .gtf.gz     # if the submitter annotated it
    ├── <prefix>_protein.faa.gz, _cds_from_genomic.fna.gz, _rna.fna.gz
    ├── <prefix>_sequence_report.jsonl/.tsv   # chrName, GenBank/RefSeq accession, role, length
    ├── <prefix>_assembly_data_report.jsonl   # NCBI metadata for this assembly
    ├── <prefix>_assembly_stats.tsv           # computed statistics
    └── <prefix>_manifest.tsv                 # files placed, md5 checked, GFF gene count
```

`<prefix>` is `<accession>_<assembly name>` for NCBI assemblies (characters
other than letters, digits, `.`, `_` and `-` become `_`), and the `name`
column for local ones. `<genus>/<species>` are the lower-cased words of the
organism name, so `Trifolium repens` gives `trifolium/repens`.

Main columns of `assembly_metadata.tsv`:

| columns | source |
|---|---|
| assembly, source (ncbi/local), organism, accession, assembly_name, cultivar/isolate/strain/ecotype | NCBI / local table |
| assembly_level, assembly_status, diploid_role, release_date, submitter, bioproject, biosample, paired_refseq_accession, sequencing_tech, assembly_method, genome_coverage, atypical | NCBI |
| ncbi_total_length … ncbi_contig_n50, ncbi_gc_percent | NCBI-reported statistics |
| annotation_name/provider/release_date, ncbi_gene_count, ncbi_protein_coding_genes, busco_* | NCBI annotation report (empty when none) |
| n_sequences, total_length, ungapped_length, n_gaps, gc_percent, largest_sequence, scaffold_n50/l50, n_contigs, contig_n50/l50 | computed here |
| gff_gene_count, annotation_files | from the downloaded files |
| genome_fasta | absolute path to give downstream pipelines |

## Running

```bash
conda env create -f environment.yaml -n index_refs
conda activate index_refs
# EDIT config/server.yaml (ref_root, taxa) and resources/local_assemblies.tsv
workflow/run_snakemake.sh -n            # dry run (shows the query; downloads appear after it)
workflow/run_snakemake.sh               # first run: query, download, index, table
workflow/run_snakemake.sh --refresh     # later: check NCBI for new assemblies
```

Run it on Nepenthes, in tmux/screen. It needs outbound HTTPS to
`api.ncbi.nlm.nih.gov` and `ftp.ncbi.nlm.nih.gov` (allowlisted) and, for the
figshare-hosted local assemblies, `api.figshare.com` and `figshare.com`. The
figshare file downloads redirect to Amazon S3 storage, so a firewall error on
`fetch_local_source` means those hosts need allowlisting too (the log shows
the URL). Setting `NCBI_API_KEY` in the environment raises NCBI's rate limit.
`downloads=3` in the profile caps parallel downloads.

What reruns what (profile `rerun-triggers: [mtime, input]`):

| change | effect |
|---|---|
| `--refresh` | query reruns; new accessions are downloaded and indexed; table rebuilt |
| add to `exclude_accessions` | table rebuilt without it; its files stay on disk (listed in `untracked_assembly_dirs.txt`) |
| add a row to `local_assemblies.tsv` | that assembly is imported (downloaded if remote) and indexed; table rebuilt |
| change a local assembly's source | `--forcerun import_local_assembly` (or delete its directory) |
| add a taxon to `taxa` | queried on the next run (no `--refresh` needed); its assemblies are downloaded |
| remove a taxon from `taxa` | its assemblies leave the table and are listed as untracked (files stay); a warning names the taxon. Add it back to manage them again: its stored query and files are reused |
| `assembly_levels`, `exclude_atypical` | take effect on the next `--refresh` |
| `stats.min_gap_length` | `--forcerun assembly_stats` |
| new tool versions in `envs/` | nothing reruns (mtime); `--forcerun bwa_index` etc. to rebuild |

Deleting an assembly directory makes the next run download it again (unless it
is excluded).

## Resources and known limits

- `bwa index` is single-threaded and the slowest step: roughly 1 h and ~5 GB
  RAM per Gb of genome (benchmarks in `_index_refs/benchmarks/bwa_index/`).
  The rest takes minutes. `assembly_stats.py` takes ~10 s per 300 Mb.
- Genomes are stored uncompressed because BWA and GATK read them directly.
  Budget about 2.5× the genome size per assembly once indexes are included.
- Annotation files only exist when the GenBank submitter provided them. NCBI's
  own RefSeq annotation (GCF) is not downloaded, by design (Strategy 3).
- `gff_gene_count` counts features of type `gene` only. NCBI counts
  pseudogenes separately, so the two counts can differ.
- Contig statistics split scaffolds at runs of ≥ `min_gap_length` N. NCBI
  defines contigs from the submitted AGP, so `contig_n50` and
  `ncbi_contig_n50` can differ when gaps are shorter than NCBI's threshold.
- A query that returns no assemblies fails with a message naming the taxon.
  The NCBI query is the only step not covered by the test (see Testing).

## Testing

`.test/` holds a mock `datasets` CLI and small simulated genomes. Of the five
NCBI records, three are current GenBank, one is RefSeq and one is a previous
version (the last two must be skipped); a sixth record appears on refresh.
There are also two local assemblies: a gzipped FASTA with a GFF, and one
served by a mock figshare API (a zip holding a gzipped FASTA, plus a GFF
fetched by name). This needs no network:

```bash
python3 .test/make_test_data.py
cd workflow
snakemake --configfile ../.test/config_test.yaml --workflow-profile profiles/local --cores 2
# simulate a new assembly on NCBI: only that one is downloaded and indexed
MOCK_NCBI_REFRESH=1 snakemake --configfile ../.test/config_test.yaml \
    --workflow-profile profiles/local --cores 2 --forcerun query_ncbi
```

The mock reproduces the package layout and md5 file of `datasets` 18.42.
JSON keys are read in both camelCase (CLI output) and snake_case (API
schema). The first real query and download are still the first test against
NCBI itself.

## Versions

Checked Dec 2026; all at newest:

| package | version |
|---|---|
| snakemake | 9.27.2 |
| ncbi-datasets-cli | 18.42.0 |
| samtools | 1.25 |
| bwa | 0.7.19 (alignments identical to 0.7.17 per its release notes) |
| gatk4 | 4.6.2.0 |
| python (rule envs) | 3.15.2 |
| python (Snakemake env) | 3.14 (Snakemake 9.27.2 needs pandas < 3) |

Pinned explicit environments: `workflow/envs/*.linux-64.pin.txt`.
