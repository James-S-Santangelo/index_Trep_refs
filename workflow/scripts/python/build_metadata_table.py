# One row per managed assembly: NCBI metadata (GenBank record) + statistics
# computed by assembly_stats.py + gene counts and file kinds from the manifest
# + the genome path. Run by Snakemake (script: directive).
# Also writes the assembly directories under ref_root (depth 3) that are not
# managed, e.g. old layouts or accessions NCBI has since replaced.
import csv
import os
import sys

sys.stderr = open(snakemake.log[0], "w")

EXCLUDE = set(snakemake.params.exclude)
LOCAL = {a["asm"]: a for a in snakemake.params.local}


def read_tsv(path):
    with open(path, newline="") as f:
        return list(csv.DictReader(f, delimiter="\t"))


ncbi, ncbi_cols = {}, []
for path in snakemake.input.ncbi:
    rows = read_tsv(path)
    if rows and not ncbi_cols:
        ncbi_cols = [c for c in rows[0] if c not in ("genus_dir", "species_dir", "prefix")]
    for r in rows:
        ncbi.setdefault(r["accession"], r)

stats_cols = None
out_rows, managed = [], set()
manifests = {os.path.dirname(m): m for m in snakemake.input.manifests}
# <ref_root>/<genus>/<species>/<assembly>/<prefix>_assembly_stats.tsv
roots = {os.path.dirname(os.path.dirname(os.path.dirname(os.path.dirname(p))))
         for p in snakemake.input.stats}
if len(roots) != 1:
    raise SystemExit(f"ERROR: assemblies under more than one root: {sorted(roots)}")
REF_ROOT = roots.pop()
for stats_path in snakemake.input.stats:
    asm_dir = os.path.dirname(stats_path)
    manifest_path = manifests[asm_dir]
    managed.add(os.path.normpath(asm_dir))
    rel = os.path.relpath(asm_dir, REF_ROOT)
    genus_dir, species_dir, asm = rel.split(os.sep)

    stats = read_tsv(stats_path)[0]
    stats_cols = stats_cols or list(stats)
    manifest = read_tsv(manifest_path)
    genome = next(m["file"] for m in manifest if m["kind"] == "genome")
    gene_counts = [m["n_genes"] for m in manifest if m["kind"] == "gff3" and m["n_genes"]]
    gene_counts = gene_counts or [m["n_genes"] for m in manifest
                                  if m["kind"] == "gtf" and m["n_genes"]]

    row = {
        "assembly": asm,
        "source": "ncbi" if asm in ncbi else "local",
        "genus_dir": genus_dir,
        "species_dir": species_dir,
    }
    if asm in ncbi:
        row.update({c: ncbi[asm][c] for c in ncbi_cols})
    elif asm in LOCAL:
        row.update(accession="", assembly_name=asm, organism=LOCAL[asm]["organism"])
    else:
        raise SystemExit(f"ERROR: {asm_dir} is neither in the NCBI tables nor local")
    row.update({f"{k}": v for k, v in stats.items()})
    row["gff_gene_count"] = gene_counts[0] if gene_counts else ""
    row["annotation_files"] = ",".join(
        sorted({m["kind"] for m in manifest if m["kind"] in
                ("gff3", "gtf", "protein", "cds", "rna", "gbff")}))
    row["genome_fasta"] = os.path.abspath(os.path.join(asm_dir, genome))
    row["local_source"] = LOCAL[asm]["source"] if asm in LOCAL else ""
    out_rows.append(row)

lead = ["assembly", "source", "organism", "genus_dir", "species_dir", "accession",
        "assembly_name"]
cols = (lead + [c for c in ncbi_cols if c not in lead] + (stats_cols or [])
        + ["gff_gene_count", "annotation_files", "genome_fasta", "local_source"])
out_rows.sort(key=lambda r: (r["genus_dir"], r["species_dir"], r["source"] != "ncbi", r["assembly"]))
with open(snakemake.output.table, "w", newline="") as out:
    w = csv.DictWriter(out, cols, delimiter="\t", lineterminator="\n", restval="")
    w.writeheader()
    w.writerows(out_rows)
print(f"{len(out_rows)} assemblies written to {snakemake.output.table}", file=sys.stderr)

# Directories at <ref_root>/<genus>/<species>/<dir> that the pipeline does not
# manage (skipping names starting with '_' or '.', e.g. the pipeline dir).
# Why a directory is untracked, where we can tell: an excluded accession, an
# accession from the stored query of a taxon no longer in ncbi.taxa, or an
# older version of a managed accession.
TABLE_SUFFIX = "_assemblies.tsv"
current = {os.path.basename(p) for p in snakemake.input.ncbi}
dropped = {}
ncbi_dir = snakemake.params.ncbi_dir
if os.path.isdir(ncbi_dir):
    for f in sorted(os.listdir(ncbi_dir)):
        if f.endswith(TABLE_SUFFIX) and f not in current:
            for r in read_tsv(os.path.join(ncbi_dir, f)):
                dropped.setdefault(r["accession"], f[: -len(TABLE_SUFFIX)])
managed_base = {os.path.basename(p).split(".")[0] for p in managed}


def why_untracked(name):
    if name in EXCLUDE:
        return " (excluded accession)"
    if name in dropped:
        return f" (taxon {dropped[name]} no longer in ncbi.taxa)"
    if name.split(".")[0] in managed_base and name.startswith("GC"):
        return " (older version of a managed accession)"
    return ""


untracked, n_dropped = [], 0
for g in sorted(os.scandir(REF_ROOT), key=lambda e: e.name):
    if not g.is_dir() or g.name[0] in "_.":
        continue
    for s in sorted(os.scandir(g.path), key=lambda e: e.name):
        if not s.is_dir() or s.name[0] in "_.":
            continue
        for a in sorted(os.scandir(s.path), key=lambda e: e.name):
            if a.is_dir() and a.name[0] not in "_." and os.path.normpath(a.path) not in managed:
                note = why_untracked(a.name)
                n_dropped += a.name in dropped and a.name not in EXCLUDE
                untracked.append(os.path.abspath(a.path) + note)
with open(snakemake.output.untracked, "w") as out:
    out.write("".join(f"{p}\n" for p in untracked))
if untracked:
    print(f"WARNING: {len(untracked)} unmanaged assembly directories; "
          f"see {snakemake.output.untracked}", file=sys.stderr)
if n_dropped:
    print(f"WARNING: {n_dropped} of them come from taxa no longer in ncbi.taxa "
          f"({', '.join(sorted(set(dropped.values())))}); add those taxa back to "
          "manage them", file=sys.stderr)
