#!/usr/bin/env python3
"""
Copy a local (non-NCBI) assembly into its directory: the genome FASTA
uncompressed as <prefix>_genomic.fna, the GFF (optional) gzipped as
<prefix>_genomic.gff.gz, and a manifest. Inputs may be gzipped.
"""
import argparse
import os
import sys

from refutils import check_fasta, count_gff_genes, decompress_to, gzip_to, write_manifest


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--fasta", required=True)
    ap.add_argument("--gff", default="")
    ap.add_argument("--prefix", required=True)
    ap.add_argument("--outdir", required=True)
    ap.add_argument("--manifest", required=True)
    args = ap.parse_args()

    os.makedirs(args.outdir, exist_ok=True)
    rows = []
    if args.gff:
        dest = f"{args.prefix}_genomic.gff.gz"
        gzip_to(args.gff, os.path.join(args.outdir, dest))
        rows.append(dict(file=dest, kind="gff3", md5_checked="NA",
                         n_genes=count_gff_genes(args.gff)))

    dest = f"{args.prefix}_genomic.fna"
    decompress_to(args.fasta, os.path.join(args.outdir, dest))
    check_fasta(os.path.join(args.outdir, dest))
    rows.insert(0, dict(file=dest, kind="genome", md5_checked="NA"))

    for r in rows:
        r["bytes"] = os.path.getsize(os.path.join(args.outdir, r["file"]))
    write_manifest(args.manifest, rows)
    print(f"Copied {args.fasta} -> {args.outdir}/{dest}", file=sys.stderr)


if __name__ == "__main__":
    main()
