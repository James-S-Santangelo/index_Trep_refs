#!/usr/bin/env python3
"""
Download one source file of a local (non-NCBI) assembly.

--source is either a URL (https://, http://, ftp://, file://) or
figshare:<article id>/<file name or file id>, resolved with the figshare API.
For figshare files the md5 figshare reports is checked; a file name or id
that is not in the article fails with the list of the article's files.
"""
import argparse
import hashlib
import json
import os
import sys
import time
import urllib.request

CHUNK = 1 << 22


def api_get(api, path):
    """JSON from the figshare API; api may be a URL or (for tests) a directory."""
    if "://" not in api:
        with open(os.path.join(api, path)) as f:
            return json.load(f)
    req = urllib.request.Request(f"{api.rstrip('/')}/{path}",
                                 headers={"User-Agent": "index_Trep_refs"})
    with urllib.request.urlopen(req, timeout=60) as r:
        return json.load(r)


def resolve_figshare(spec, api):
    """figshare:<article>/<file> -> (download URL, md5 or None, file name)."""
    article, _, wanted = spec[len("figshare:"):].partition("/")
    if not article.isdigit() or not wanted:
        raise SystemExit(f"ERROR: expected figshare:<article id>/<file>, got {spec!r}")
    meta = api_get(api, f"articles/{article}")
    files = meta.get("files", [])
    hits = [f for f in files if wanted in (str(f.get("id")), f.get("name"))]
    if len(hits) != 1:
        listing = "\n".join(f"  {f.get('id')}\t{f.get('name')}\t{f.get('size')} bytes"
                            for f in files)
        raise SystemExit(f"ERROR: {'no' if not hits else 'several'} files match "
                         f"{wanted!r} in figshare article {article} "
                         f"(version {meta.get('version')}). Files:\n{listing}")
    f = hits[0]
    md5 = f.get("computed_md5") or f.get("supplied_md5") or None
    print(f"figshare {article} v{meta.get('version')}: {f.get('name')} (id {f.get('id')}, "
          f"{f.get('size')} bytes, md5 {md5})", file=sys.stderr)
    return f["download_url"], md5, f.get("name")


def download(url, out, md5=None):
    tmp = out + ".part"
    h = hashlib.md5()
    req = urllib.request.Request(url, headers={"User-Agent": "index_Trep_refs"})
    start, n = time.time(), 0
    with urllib.request.urlopen(req, timeout=300) as r, open(tmp, "wb") as fout:
        print(f"Downloading {r.geturl()}", file=sys.stderr)
        for block in iter(lambda: r.read(CHUNK), b""):
            fout.write(block)
            h.update(block)
            n += len(block)
    digest = h.hexdigest()
    print(f"{n} bytes in {time.time() - start:.0f} s, md5 {digest}", file=sys.stderr)
    if md5 and digest != md5:
        os.remove(tmp)
        raise SystemExit(f"ERROR: md5 mismatch for {url}: expected {md5}, got {digest}")
    os.replace(tmp, out)


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--source", required=True)
    ap.add_argument("--out", required=True)
    ap.add_argument("--figshare-api", default="https://api.figshare.com/v2")
    args = ap.parse_args()
    if args.source.startswith("figshare:"):
        url, md5, _ = resolve_figshare(args.source, args.figshare_api)
    else:
        url, md5 = args.source, None
    download(url, args.out, md5)


if __name__ == "__main__":
    main()
