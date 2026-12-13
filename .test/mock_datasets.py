#!/usr/bin/env python3
"""
Stand-in for the NCBI `datasets` CLI in the test run. Supports
  --version
  summary genome taxon <taxon> [flags] --as-json-lines   -> data/ncbi/report_<taxon>.jsonl
  download genome accession <acc> --filename F [flags]    -> zip of data/ncbi/packages/<acc>
with the package layout of the real CLI (README.md, md5sum.txt,
ncbi_dataset/data/<acc>/..., ncbi_dataset/data/assembly_data_report.jsonl).
Set MOCK_NCBI_REFRESH=1 to serve the report with one extra (new) assembly.
"""
import hashlib
import json
import os
import sys
import zipfile

DATA = os.path.join(os.path.dirname(os.path.abspath(__file__)), "data", "ncbi")
a = sys.argv[1:]
if a[:1] == ["--version"]:
    print("datasets version: mock")
elif a[:3] == ["summary", "genome", "taxon"]:
    suffix = ".refresh.jsonl" if os.environ.get("MOCK_NCBI_REFRESH") else ".jsonl"
    sys.stdout.write(open(os.path.join(DATA, f"report_{a[3]}{suffix}")).read())
elif a[:3] == ["download", "genome", "accession"]:
    acc, out = a[3], a[a.index("--filename") + 1]
    src = os.path.join(DATA, "packages", acc)
    reports = {}
    for fn in ("report_Trifolium.refresh.jsonl",):
        for line in open(os.path.join(DATA, fn)):
            reports[json.loads(line)["accession"]] = line
    members = {f"ncbi_dataset/data/{acc}/{f}": open(os.path.join(src, f), "rb").read()
               for f in sorted(os.listdir(src))}
    members["ncbi_dataset/data/assembly_data_report.jsonl"] = reports[acc].encode()
    members["ncbi_dataset/data/dataset_catalog.json"] = b"{}"
    md5 = "".join(f"{hashlib.md5(b).hexdigest()}  {p}\n" for p, b in members.items())
    with zipfile.ZipFile(out, "w") as z:
        z.writestr("README.md", "mock")
        z.writestr("md5sum.txt", md5)
        for p, b in members.items():
            z.writestr(p, b)
else:
    sys.exit(f"mock datasets: unsupported arguments {a}")
