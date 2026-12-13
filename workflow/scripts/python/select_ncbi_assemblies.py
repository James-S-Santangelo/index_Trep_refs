#!/usr/bin/env python3
"""
Turn an NCBI Datasets genome report (`datasets summary genome taxon ...
--as-json-lines`) into one table row per GenBank assembly: the metadata kept
for the final table plus the directory and file names the pipeline uses
(genus_dir, species_dir, prefix). Only current GCA_ records are kept; the
query already asks for those, this re-checks.
"""
import argparse
import csv
import json
import sys

from refutils import file_prefix, jget, slugify

# column -> dotted path in the genome data report
FIELDS = {
    "accession": "accession",
    "organism": "organism.organismName",
    "tax_id": "organism.taxId",
    "cultivar": "organism.infraspecificNames.cultivar",
    "isolate": "organism.infraspecificNames.isolate",
    "strain": "organism.infraspecificNames.strain",
    "ecotype": "organism.infraspecificNames.ecotype",
    "assembly_name": "assemblyInfo.assemblyName",
    "assembly_level": "assemblyInfo.assemblyLevel",
    "assembly_status": "assemblyInfo.assemblyStatus",
    "assembly_type": "assemblyInfo.assemblyType",
    "diploid_role": "assemblyInfo.diploidRole",
    "release_date": "assemblyInfo.releaseDate",
    "submitter": "assemblyInfo.submitter",
    "bioproject": "assemblyInfo.bioprojectAccession",
    "biosample": "assemblyInfo.biosample.accession",
    "paired_refseq_accession": "assemblyInfo.pairedAssembly.accession",
    "refseq_category": "assemblyInfo.refseqCategory",
    "sequencing_tech": "assemblyInfo.sequencingTech",
    "assembly_method": "assemblyInfo.assemblyMethod",
    "atypical": "assemblyInfo.atypical.isAtypical",
    "ncbi_total_length": "assemblyStats.totalSequenceLength",
    "ncbi_ungapped_length": "assemblyStats.totalUngappedLength",
    "ncbi_n_chromosomes": "assemblyStats.totalNumberOfChromosomes",
    "ncbi_n_scaffolds": "assemblyStats.numberOfScaffolds",
    "ncbi_scaffold_n50": "assemblyStats.scaffoldN50",
    "ncbi_n_contigs": "assemblyStats.numberOfContigs",
    "ncbi_contig_n50": "assemblyStats.contigN50",
    "ncbi_gc_percent": "assemblyStats.gcPercent",
    "genome_coverage": "assemblyStats.genomeCoverage",
    "annotation_name": "annotationInfo.name",
    "annotation_provider": "annotationInfo.provider",
    "annotation_release_date": "annotationInfo.releaseDate",
    "ncbi_gene_count": "annotationInfo.stats.geneCounts.total",
    "ncbi_protein_coding_genes": "annotationInfo.stats.geneCounts.proteinCoding",
    "busco_lineage": "annotationInfo.busco.buscoLineage",
    "busco_complete": "annotationInfo.busco.complete",
    "wgs_project": "wgsInfo.wgsProjectAccession",
}
COLUMNS = ["accession", "genus_dir", "species_dir", "prefix"] + [
    c for c in FIELDS if c != "accession"
]


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--report", required=True, help="JSON lines genome report")
    ap.add_argument("--out", required=True, help="output TSV")
    args = ap.parse_args()

    rows, skipped = {}, []
    with open(args.report) as f:
        for n, line in enumerate(f, 1):
            if not line.strip():
                continue
            rec = json.loads(line)
            acc = jget(rec, "accession")
            status = jget(rec, "assemblyInfo.assemblyStatus")
            if not acc.startswith("GCA_") or status not in ("current", ""):
                skipped.append(f"{acc} ({status or 'no status'})")
                continue
            row = {c: jget(rec, p) for c, p in FIELDS.items()}
            if not row["organism"] or not row["assembly_name"]:
                raise SystemExit(f"ERROR: line {n} ({acc}) lacks organism or assembly name")
            words = row["organism"].split()
            if len(words) < 2:
                raise SystemExit(f"ERROR: {acc}: organism {row['organism']!r} has no species")
            row["genus_dir"] = slugify(words[0])
            row["species_dir"] = slugify(" ".join(words[1:]))
            row["prefix"] = file_prefix(acc, row["assembly_name"])
            rows[acc] = row  # a repeated accession keeps the last record

    if skipped:
        print(f"Skipped (not current GenBank): {', '.join(skipped)}", file=sys.stderr)
    if not rows:
        raise SystemExit(
            f"ERROR: no current GenBank assemblies in {args.report}; "
            "check the taxon name in config ncbi.taxa"
        )

    with open(args.out, "w", newline="") as out:
        w = csv.DictWriter(out, COLUMNS, delimiter="\t", lineterminator="\n")
        w.writeheader()
        for acc in sorted(rows):
            w.writerow({c: rows[acc].get(c, "") for c in COLUMNS})

    species = sorted({r["organism"] for r in rows.values()})
    print(f"{len(rows)} assemblies from {len(species)} taxa: {'; '.join(species)}",
          file=sys.stderr)


if __name__ == "__main__":
    main()
