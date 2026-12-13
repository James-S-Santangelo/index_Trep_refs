#!/usr/bin/env python3
"""
Unpack one NCBI Datasets genome package and move its files into the assembly
directory:

  ncbi_dataset/data/<acc>/<acc>_<name>_genomic.fna -> <prefix>_genomic.fna
  ncbi_dataset/data/<acc>/sequence_report.jsonl    -> <prefix>_sequence_report.jsonl
                                                      (+ <prefix>_sequence_report.tsv)
  ncbi_dataset/data/assembly_data_report.jsonl     -> <prefix>_assembly_data_report.jsonl
  any other file in data/<acc>/ (genomic.gff, genomic.gtf, protein.faa,
  cds_from_genomic.fna, rna.fna, ...)               -> <prefix>_<file>.gz

Every file listed in the package's md5sum.txt is checked first. The genome is
written last, so its presence means the rest is in place. A manifest lists
what was placed.
"""
import argparse
import json
import os
import shutil
import sys
import tempfile
import zipfile

from refutils import check_fasta, count_gff_genes, gzip_to, jget, md5sum, write_manifest

KIND = {
    "genomic.gff": "gff3",
    "genomic.gtf": "gtf",
    "genomic.gbff": "gbff",
    "protein.faa": "protein",
    "cds_from_genomic.fna": "cds",
    "rna.fna": "rna",
}
SEQ_REPORT_COLS = [
    "chrName",
    "genbankAccession",
    "refseqAccession",
    "sequenceName",
    "role",
    "assignedMoleculeLocationType",
    "length",
]


def check_md5(root):
    """Verify md5sum.txt entries; return the set of relative paths checked."""
    md5file = os.path.join(root, "md5sum.txt")
    if not os.path.exists(md5file):
        print("WARNING: no md5sum.txt in package; md5 not checked", file=sys.stderr)
        return set()
    checked = set()
    with open(md5file) as f:
        for line in f:
            if not line.strip():
                continue
            digest, rel = line.strip().split(None, 1)
            rel = rel.lstrip("*")
            path = os.path.join(root, rel)
            if not os.path.exists(path):
                raise SystemExit(f"ERROR: md5sum.txt lists missing file {rel}")
            if md5sum(path) != digest:
                raise SystemExit(f"ERROR: md5 mismatch for {rel}")
            checked.add(os.path.normpath(rel))
    print(f"md5 OK for {len(checked)} files", file=sys.stderr)
    return checked


def seq_report_tsv(jsonl, tsv):
    """Sequence names <-> accessions table (what chr2acc files used to give)."""
    with open(jsonl) as fin, open(tsv, "w") as out:
        out.write("\t".join(SEQ_REPORT_COLS) + "\n")
        for line in fin:
            if line.strip():
                rec = json.loads(line)
                out.write("\t".join(str(jget(rec, c)) for c in SEQ_REPORT_COLS) + "\n")


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--zip", required=True)
    ap.add_argument("--accession", required=True)
    ap.add_argument("--prefix", required=True, help="output file prefix (basename)")
    ap.add_argument("--outdir", required=True)
    ap.add_argument("--manifest", required=True)
    args = ap.parse_args()

    acc, prefix, outdir = args.accession, args.prefix, args.outdir
    os.makedirs(outdir, exist_ok=True)
    tmp = tempfile.mkdtemp(dir=os.path.dirname(args.zip), prefix="unzip_")
    with zipfile.ZipFile(args.zip) as z:
        z.extractall(tmp)
    checked = check_md5(tmp)

    data = os.path.join(tmp, "ncbi_dataset", "data")
    accdir = os.path.join(data, acc)
    if not os.path.isdir(accdir):
        raise SystemExit(f"ERROR: package has no ncbi_dataset/data/{acc}/")

    def md5_flag(path):
        rel = os.path.normpath(os.path.relpath(path, tmp))
        return "yes" if rel in checked else "no"

    rows, genome = [], None
    for name in sorted(os.listdir(accdir)):
        src = os.path.join(accdir, name)
        if name.startswith(acc) and name.endswith("_genomic.fna"):
            if genome:
                raise SystemExit(f"ERROR: two genome FASTAs for {acc}: {genome}, {src}")
            genome = src
            continue
        if name == "sequence_report.jsonl":
            dest = f"{prefix}_sequence_report.jsonl"
            shutil.move(src, os.path.join(outdir, dest))
            seq_report_tsv(os.path.join(outdir, dest),
                           os.path.join(outdir, f"{prefix}_sequence_report.tsv"))
            rows.append(dict(file=dest, kind="sequence_report", md5_checked=md5_flag(src)))
            rows.append(dict(file=f"{prefix}_sequence_report.tsv", kind="sequence_table"))
            continue
        kind = KIND.get(name, "other")
        dest = f"{prefix}_{name}.gz"
        flag = md5_flag(src)
        n_genes = count_gff_genes(src) if kind in ("gff3", "gtf") else ""
        gzip_to(src, os.path.join(outdir, dest))
        rows.append(dict(file=dest, kind=kind, md5_checked=flag, n_genes=n_genes))

    report = os.path.join(data, "assembly_data_report.jsonl")
    if os.path.exists(report):
        dest = f"{prefix}_assembly_data_report.jsonl"
        rows.append(dict(file=dest, kind="data_report", md5_checked=md5_flag(report)))
        shutil.move(report, os.path.join(outdir, dest))

    if genome is None:
        raise SystemExit(f"ERROR: no {acc}*_genomic.fna in the package (suppressed record?)")
    check_fasta(genome)
    dest = f"{prefix}_genomic.fna"
    flag = md5_flag(genome)
    shutil.move(genome, os.path.join(outdir, dest))
    rows.insert(0, dict(file=dest, kind="genome", md5_checked=flag))

    for r in rows:
        r["bytes"] = os.path.getsize(os.path.join(outdir, r["file"]))
    write_manifest(args.manifest, rows)
    shutil.rmtree(tmp)
    print(f"Placed {len(rows)} files in {outdir}", file=sys.stderr)


if __name__ == "__main__":
    main()
