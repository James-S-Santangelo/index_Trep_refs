#!/usr/bin/env python3
"""
Build mock NCBI Datasets data for the test run (no network needed):
  data/ncbi/report_<taxon>.jsonl       what `datasets summary genome taxon` prints
  data/ncbi/report_<taxon>.refresh.jsonl  the same plus one new assembly
  data/ncbi/packages/<acc>/            files `datasets download` would zip
  data/local/                          one local (non-NCBI) assembly
  data/figshare/                       mock figshare API + files for a second
                                       local assembly (zipped gzip FASTA, GFF)
Genomes are small random sequences with N gaps; one record is RefSeq and one
is a previous version, to check that both are filtered out.
Usage: python3 make_test_data.py [outdir]   (default: data/ next to this file)
"""
import gzip
import hashlib
import json
import os
import random
import sys
import zipfile

OUT = sys.argv[1] if len(sys.argv) > 1 else os.path.join(os.path.dirname(__file__), "data")
random.seed(1)


def genome(n_seqs, seq_len, prefix):
    recs = []
    for i in range(n_seqs):
        s = "".join(random.choice("ACGT") for _ in range(seq_len))
        cut = seq_len // 2
        s = s[:cut] + "N" * 100 + s[cut + 100:]          # one gap per sequence
        s = s[:50].lower() + s[50:]                       # soft-masked start
        recs.append((f"{prefix}{i + 1}", s))
    return recs


def fasta(recs):
    return "".join(f">{n} test\n" + "\n".join(s[i:i + 80] for i in range(0, len(s), 80)) + "\n"
                   for n, s in recs)


def gff(recs, n_genes):
    lines = ["##gff-version 3"]
    for g in range(n_genes):
        chrom = recs[g % len(recs)][0]
        lines.append(f"{chrom}\ttest\tgene\t{100 + g * 500}\t{400 + g * 500}\t.\t+\t.\tID=gene{g}")
        lines.append(f"{chrom}\ttest\tmRNA\t{100 + g * 500}\t{400 + g * 500}\t.\t+\t.\tID=rna{g};Parent=gene{g}")
    return "\n".join(lines) + "\n"


def report(acc, organism, name, level, status="current", annotated=False, role="principal_haplotype"):
    r = {
        "accession": acc, "currentAccession": acc, "sourceDatabase":
            "SOURCE_DATABASE_REFSEQ" if acc.startswith("GCF") else "SOURCE_DATABASE_GENBANK",
        "organism": {"taxId": 3899, "organismName": organism,
                     "infraspecificNames": {"cultivar": "TestCult"}},
        "assemblyInfo": {"assemblyLevel": level, "assemblyStatus": status,
                         "assemblyName": name, "assemblyType": "haploid",
                         "diploidRole": role, "releaseDate": "2025-01-01",
                         "submitter": "Test Lab", "bioprojectAccession": "PRJNA1",
                         "biosample": {"accession": "SAMN1"},
                         "pairedAssembly": {"accession": acc.replace("GCA", "GCF")}},
        "assemblyStats": {"totalSequenceLength": "150000", "totalUngappedLength": "149700",
                          "numberOfContigs": 6, "contigN50": 24950, "numberOfScaffolds": 3,
                          "scaffoldN50": 50000, "gcPercent": 50.0},
    }
    if annotated:
        r["annotationInfo"] = {"name": "Test annotation", "provider": "Test Lab",
                               "stats": {"geneCounts": {"total": 20, "proteinCoding": 18}}}
    return r


ASMS = [
    # acc, organism, name, level, annotated, role, seq prefix
    ("GCA_000000001.1", "Trifolium repens", "TrepA_hap1", "Chromosome", True, "principal_haplotype", "chr"),
    ("GCA_000000002.1", "Trifolium repens", "TrepA hap2", "Chromosome", False, "alternate_haplotype", "chr"),
    ("GCA_000000003.1", "Trifolium pratense", "Tprat_v1", "Scaffold", True, "principal_haplotype", "scf"),
]
NEW = ("GCA_000000004.1", "Trifolium occidentale", "Tocc_v1", "Contig", False, "principal_haplotype", "ctg")


def write_package(acc, name, annotated, seqprefix):
    d = os.path.join(OUT, "ncbi", "packages", acc)
    os.makedirs(d, exist_ok=True)
    recs = genome(3, 50000, seqprefix)
    files = {f"{acc}_{name.replace(' ', '_')}_genomic.fna": fasta(recs)}
    files["sequence_report.jsonl"] = "".join(
        json.dumps({"assemblyAccession": acc, "chrName": str(i + 1), "genbankAccession": f"CM{i:06d}.1",
                    "refseqAccession": "", "sequenceName": n, "role": "assembled-molecule",
                    "assignedMoleculeLocationType": "Chromosome", "length": len(s)}) + "\n"
        for i, (n, s) in enumerate(recs))
    if annotated:
        files["genomic.gff"] = gff(recs, 20)
        files["genomic.gtf"] = gff(recs, 20).replace("##gff-version 3\n", "")
        files["protein.faa"] = ">p1\nMKV\n"
        files["cds_from_genomic.fna"] = ">c1\nATGAAAGTT\n"
        files["rna.fna"] = ">r1\nATGAAAGTT\n"
    for fn, txt in files.items():
        with open(os.path.join(d, fn), "w") as f:
            f.write(txt)


os.makedirs(os.path.join(OUT, "ncbi"), exist_ok=True)
base = [report(a, o, n, l, annotated=an, role=r) for a, o, n, l, an, r, _ in ASMS]
base.append(report("GCF_000000001.1", "Trifolium repens", "TrepA_hap1", "Chromosome"))
base.append(report("GCA_000000009.1", "Trifolium repens", "Old", "Contig", status="previous"))
for a, o, n, l, an, r, p in ASMS + [NEW]:
    write_package(a, n, an, p)
with open(os.path.join(OUT, "ncbi", "report_Trifolium.jsonl"), "w") as f:
    f.write("".join(json.dumps(r) + "\n" for r in base))
a, o, n, l, an, r, _ = NEW
with open(os.path.join(OUT, "ncbi", "report_Trifolium.refresh.jsonl"), "w") as f:
    f.write("".join(json.dumps(x) + "\n" for x in base + [report(a, o, n, l, annotated=an, role=r)]))

# Local assembly: gzipped FASTA + plain GFF
os.makedirs(os.path.join(OUT, "local"), exist_ok=True)
recs = genome(2, 40000, "LG")
with gzip.open(os.path.join(OUT, "local", "local_genome.fna.gz"), "wt") as f:
    f.write(fasta(recs))
with open(os.path.join(OUT, "local", "local.gff"), "w") as f:
    f.write(gff(recs, 7))
# Local assembly served by a mock figshare API (article 9001): the genome is a
# zip holding a gzipped FASTA (as some figshare uploads are), the GFF is plain.
fs = os.path.join(OUT, "figshare")
os.makedirs(os.path.join(fs, "articles"), exist_ok=True)
os.makedirs(os.path.join(fs, "files"), exist_ok=True)
recs = genome(2, 30000, "FS")
zpath = os.path.join(fs, "files", "genome.zip")
with zipfile.ZipFile(zpath, "w") as z:
    z.writestr("assembly/final_genome.fa.gz", gzip.compress(fasta(recs).encode()))
gpath = os.path.join(fs, "files", "FS.gene.gff")
with open(gpath, "w") as f:
    f.write(gff(recs, 5))
files = []
for fid, p in ((111, zpath), (222, gpath)):
    b = open(p, "rb").read()
    files.append({"id": fid, "name": os.path.basename(p), "size": len(b),
                  "computed_md5": hashlib.md5(b).hexdigest(),
                  "download_url": "file://" + os.path.abspath(p)})
with open(os.path.join(fs, "articles", "9001"), "w") as f:
    json.dump({"id": 9001, "version": 1, "files": files}, f)
print(f"Test data in {OUT}")
