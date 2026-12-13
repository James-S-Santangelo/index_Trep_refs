"""Helpers shared by the acquire scripts (stdlib only)."""

import bz2
import gzip
import hashlib
import io
import os
import re
import shutil
import sys
import zipfile

CHUNK = 1 << 22


def snake(key):
    """camelCase -> snake_case (NCBI JSON uses camelCase; the schema snake_case)."""
    return re.sub(r"(?<!^)(?=[A-Z])", "_", key).lower()


def jget(rec, path, default=""):
    """
    Value at a dotted path in an NCBI Datasets JSON record, accepting either
    camelCase (CLI output) or snake_case keys. Missing -> default.
    """
    cur = rec
    for key in path.split("."):
        if not isinstance(cur, dict):
            return default
        if key in cur:
            cur = cur[key]
        elif snake(key) in cur:
            cur = cur[snake(key)]
        else:
            return default
    return default if cur is None else cur


def slugify(text):
    """Lower-case directory name; must match slugify() in rules/common.smk."""
    s = re.sub(r"[^A-Za-z0-9]+", "_", text.strip()).strip("_").lower()
    if not s:
        raise ValueError(f"Cannot make a directory name from {text!r}")
    return s


def file_prefix(accession, assembly_name):
    """<accession>_<assembly name> with characters outside [A-Za-z0-9._-] -> '_'."""
    return f"{accession}_{re.sub(r'[^A-Za-z0-9._-]', '_', assembly_name)}"


def md5sum(path):
    h = hashlib.md5()
    with open(path, "rb") as f:
        for block in iter(lambda: f.read(CHUNK), b""):
            h.update(block)
    return h.hexdigest()


def _decompressed(stream):
    """Wrap a binary stream in gzip/bz2 decompression if its magic bytes say so."""
    stream = io.BufferedReader(stream) if not hasattr(stream, "peek") else stream
    magic = stream.peek(3)[:3]
    if magic[:2] == b"\x1f\x8b":
        return gzip.GzipFile(fileobj=stream)
    if magic == b"BZh":
        return bz2.BZ2File(stream)
    return stream


def open_maybe_gzip(path):
    """
    Read a plain, gzip, bzip2 or zip file as uncompressed bytes. A zip must
    hold exactly one file (directories and __MACOSX entries ignored); that
    file may itself be gzipped.
    """
    if zipfile.is_zipfile(path):
        z = zipfile.ZipFile(path)
        members = [m for m in z.infolist()
                   if not m.is_dir() and not m.filename.startswith("__MACOSX/")]
        if len(members) != 1:
            raise SystemExit(f"ERROR: {path} is a zip with {len(members)} files "
                             f"({[m.filename for m in members][:10]}); expected one")
        print(f"Reading {members[0].filename} from zip {path}", file=sys.stderr)
        return _decompressed(z.open(members[0]))
    return _decompressed(open(path, "rb"))


def gzip_to(src, dest):
    """Gzip src (plain or compressed, see open_maybe_gzip) to dest."""
    tmp = dest + ".tmp"
    with open_maybe_gzip(src) as fin, gzip.open(tmp, "wb", compresslevel=6) as fout:
        shutil.copyfileobj(fin, fout, CHUNK)
    os.replace(tmp, dest)


def decompress_to(src, dest):
    """Write src (plain or compressed, see open_maybe_gzip) uncompressed to dest."""
    tmp = dest + ".tmp"
    with open_maybe_gzip(src) as fin, open(tmp, "wb") as fout:
        shutil.copyfileobj(fin, fout, CHUNK)
    os.replace(tmp, dest)


def check_fasta(path):
    """Fail unless the file is a non-empty FASTA."""
    with open(path, "rb") as f:
        first = f.read(1)
    if first != b">":
        raise SystemExit(f"ERROR: {path} is empty or not FASTA (first byte {first!r})")


def count_gff_genes(path):
    """Number of GFF/GTF records whose feature type (column 3) is 'gene'."""
    n = 0
    with open_maybe_gzip(path) as f:
        for line in f:
            if line.startswith(b"#"):
                continue
            cols = line.split(b"\t", 3)
            if len(cols) > 3 and cols[2] == b"gene":
                n += 1
    return n


MANIFEST_COLS = ["file", "kind", "bytes", "md5_checked", "n_genes"]


def write_manifest(path, rows):
    """rows: dicts with MANIFEST_COLS keys (file = basename)."""
    with open(path, "w") as out:
        out.write("\t".join(MANIFEST_COLS) + "\n")
        for r in rows:
            out.write("\t".join(str(r.get(c, "")) for c in MANIFEST_COLS) + "\n")
