# Helper functions only (no rules).

import os
import re
from collections import Counter

# GenBank/RefSeq assembly accession with version, e.g. GCA_030914245.1
ACCESSION_RE = r"GC[AF]_[0-9]{9}\.[0-9]+"
# Local-assembly sources that are downloaded rather than read from disk
REMOTE_RE = r"(figshare:[0-9]+/.+|(https?|ftp|file)://.+)"


def is_remote(source):
    return bool(re.fullmatch(REMOTE_RE, source))


def slugify(text):
    """Lower-case, filesystem/wildcard-safe name: 'T. repens x' -> 't_repens_x'."""
    s = re.sub(r"[^A-Za-z0-9]+", "_", text.strip()).strip("_").lower()
    if not s:
        raise ValueError(f"Cannot make a directory name from {text!r}")
    return s


def taxa_slugs(taxa):
    """Map wildcard-safe slug -> taxon name or taxid as given in the config."""
    if not taxa:
        raise ValueError("config ncbi.taxa is empty: give at least one genus or taxid")
    out = {}
    for t in taxa:
        t = str(t).strip()
        slug = re.sub(r"[^A-Za-z0-9]+", "_", t).strip("_")
        if slug in out:
            raise ValueError(f"Duplicated taxon in ncbi.taxa: {t!r}")
        out[slug] = t
    return out


def organism_dirs(organism):
    """
    Genus and species directory names from an organism name:
    'Trifolium repens' -> ('trifolium', 'repens'),
    'Trifolium sp. XY-1' -> ('trifolium', 'sp_xy_1').
    Must match select_ncbi_assemblies.py, which does the same for NCBI records.
    """
    words = organism.split()
    if len(words) < 2:
        raise ValueError(f"Organism {organism!r} needs a genus and a species name")
    return slugify(words[0]), slugify(" ".join(words[1:]))


def read_local_assemblies(path):
    """
    Local assemblies (not on NCBI), validated at DAG construction:
    name -> dict(genus, species, prefix, fasta, gff, source, organism).
    fasta/gff are paths, URLs or figshare:<article>/<file> (see is_remote).
    """
    if not path:
        return {}
    if not os.path.exists(path):
        raise ValueError(f"local_assemblies_file not found: {path}")
    tab = pd.read_table(path, dtype=str, keep_default_na=False, comment="#")
    required = ["name", "organism", "fasta", "gff", "source"]
    missing = [c for c in required if c not in tab.columns]
    if missing:
        raise ValueError(f"{path} lacks column(s): {missing}")
    dups = tab.loc[tab["name"].duplicated(), "name"].tolist()
    if dups:
        raise ValueError(f"Duplicated names in {path}: {dups}")
    out = {}
    for r in tab.to_dict("records"):
        name = r["name"].strip()
        if not re.fullmatch(r"[A-Za-z0-9][A-Za-z0-9._-]*", name):
            raise ValueError(
                f"{path}: name {name!r} must be letters, digits, '.', '_' or '-'"
            )
        if re.match(r"GC[AF]_", name):
            raise ValueError(
                f"{path}: name {name!r} looks like an NCBI accession; "
                "NCBI assemblies are downloaded automatically"
            )
        for col in ("fasta", "gff"):
            if r[col] and not is_remote(r[col]) and not os.path.exists(r[col]):
                raise ValueError(f"{path}: {col} for {name} not found: {r[col]}")
        if not r["fasta"]:
            raise ValueError(f"{path}: no fasta for {name}")
        genus, species = organism_dirs(r["organism"])
        out[name] = dict(
            genus=genus,
            species=species,
            asm=name,
            prefix=name,
            organism=r["organism"].strip(),
            fasta=r["fasta"],
            gff=r["gff"],
            source=r["source"],
        )
    return out


def ncbi_assemblies():
    """
    NCBI assemblies to manage: the union of the query checkpoint tables, minus
    exclude_accessions. Raises IncompleteCheckpointException (handled by
    Snakemake) until the query has run.
    """
    seen, queried = {}, set()
    for slug in TAXA:
        table = checkpoints.query_ncbi.get(taxon=slug).output.table
        tab = pd.read_table(table, dtype=str, keep_default_na=False)
        for r in tab.to_dict("records"):
            acc = r["accession"]
            queried.add(acc)
            if acc in EXCLUDE or acc in seen:  # overlapping taxa list it twice
                continue
            seen[acc] = dict(
                genus=r["genus_dir"],
                species=r["species_dir"],
                asm=acc,
                prefix=r["prefix"],
            )
    unknown = sorted(EXCLUDE - queried)
    if unknown and not _WARNED:  # input functions call this repeatedly
        print(
            f"WARNING: exclude_accessions not in the NCBI query: {unknown}",
            file=sys.stderr,
        )
        _WARNED.add("exclude")
    return list(seen.values())


_WARNED = set()


def dropped_query_tables():
    """
    Query tables left in NCBI_DIR by taxa that are no longer in ncbi.taxa:
    slug -> number of accessions. Their assemblies stay on disk but are not
    managed (no metadata rows, listed as untracked).
    """
    out = {}
    if not os.path.isdir(NCBI_DIR):
        return out
    for f in sorted(os.listdir(NCBI_DIR)):
        if not f.endswith("_assemblies.tsv"):
            continue
        slug = f[: -len("_assemblies.tsv")]
        if slug in TAXA:
            continue
        with open(os.path.join(NCBI_DIR, f)) as fh:
            out[slug] = max(sum(1 for _ in fh) - 1, 0)
    return out


def warn_dropped_taxa():
    dropped = dropped_query_tables()
    if dropped:
        print(
            "WARNING: earlier NCBI queries exist for taxa not in ncbi.taxa: "
            + ", ".join(f"{s} ({n} assemblies)" for s, n in dropped.items())
            + ". Their assemblies are not in the metadata table and are listed "
            "as untracked. Add them back to ncbi.taxa to manage them (no "
            "download or re-query is needed when their files are on disk).",
            file=sys.stderr,
        )


def ncbi_tables(wildcards):
    """Input function: the query checkpoint table of every taxon."""
    return [checkpoints.query_ncbi.get(taxon=t).output.table for t in TAXA]


def all_assemblies():
    """Every managed assembly (NCBI then local) as dicts of path wildcards."""
    asms = ncbi_assemblies() + list(LOCAL.values())
    n = Counter((a["genus"], a["species"], a["asm"]) for a in asms)
    clash = [k for k, v in n.items() if v > 1]
    if clash:
        raise ValueError(f"Two assemblies map to the same directory: {sorted(clash)}")
    return asms


def asm_files(suffixes):
    """Input function: '<prefix>_<suffix>' for every assembly and suffix."""

    def _files(wildcards):
        return [
            ASM_PREFIX.format(**a) + f"_{s}" for a in all_assemblies() for s in suffixes
        ]

    return _files


INDEX_SUFFIXES = [
    "genomic.fna.fai",
    "genomic.dict",
    "genomic.fna.amb",
    "genomic.fna.ann",
    "genomic.fna.bwt",
    "genomic.fna.pac",
    "genomic.fna.sa",
]
all_index_files = asm_files(INDEX_SUFFIXES)


def local_source(kind):
    """
    Input function for a local assembly's fasta or gff: the path itself, or
    the download made by fetch_local_source for a URL/figshare source.
    """

    def _source(wildcards):
        src = LOCAL[wildcards.asm][kind]
        if not src:
            return []
        if is_remote(src):
            return f"{PIPE}/sources/{wildcards.asm}/{kind}"
        return src

    return _source


def never_match_if_empty(values):
    """Regex alternation of literal values; a never-matching regex if empty."""
    return "|".join(re.escape(v) for v in values) if values else "(?!x)x"
