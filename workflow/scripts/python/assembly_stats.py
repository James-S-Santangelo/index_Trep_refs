#!/usr/bin/env python3
"""
Summary statistics of one genome FASTA, written as a one-row TSV:
sequence count, total and ungapped length, gap count, GC %, largest sequence,
scaffold (= sequence) N50/L50, and contig N50/L50 where contigs are the
stretches between runs of >= --min-gap N/n bases. GC % is over A/C/G/T only.
"""
import argparse
import re
import sys

COLS = [
    "n_sequences", "total_length", "ungapped_length", "n_gaps", "gc_percent",
    "largest_sequence", "scaffold_n50", "scaffold_l50", "n_contigs",
    "contig_n50", "contig_l50",
]
UPPER = bytes.maketrans(b"acgtn", b"ACGTN")


def n50_l50(lengths):
    """N50 and L50 of a list of lengths (0, 0 if empty)."""
    total = sum(lengths)
    run = 0
    for i, n in enumerate(sorted(lengths, reverse=True), 1):
        run += n
        if 2 * run >= total:
            return n, i
    return 0, 0


def records(path):
    """Yield sequences (bytes, upper case, no newlines) of a FASTA file."""
    chunks = None
    with open(path, "rb") as f:
        for line in f:
            if line.startswith(b">"):
                if chunks is not None:
                    yield b"".join(chunks).translate(UPPER)
                chunks = []
            elif chunks is None:
                raise SystemExit(f"ERROR: {path} does not start with a FASTA header")
            else:
                chunks.append(line.rstrip(b"\r\n"))
    if chunks is not None:
        yield b"".join(chunks).translate(UPPER)


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--fasta", required=True)
    ap.add_argument("--min-gap", type=int, default=1)
    ap.add_argument("--out", required=True)
    args = ap.parse_args()
    if args.min_gap < 1:
        raise SystemExit("ERROR: --min-gap must be >= 1")

    gap_re = re.compile(rb"N{%d,}" % args.min_gap)
    seq_lens, contig_lens = [], []
    n_gaps = gc = acgt = n_bases = 0
    for seq in records(args.fasta):
        seq_lens.append(len(seq))
        g, c =seq.count(b"G"), seq.count(b"C")
        gc += g + c
        acgt += g + c + seq.count(b"A") + seq.count(b"T")
        n_bases += seq.count(b"N")
        start = 0
        for m in gap_re.finditer(seq):
            if m.start() > start:
                contig_lens.append(m.start() - start)
            start = m.end()
            n_gaps += 1
        if len(seq) > start:
            contig_lens.append(len(seq) - start)

    if not seq_lens:
        raise SystemExit(f"ERROR: no sequences in {args.fasta}")
    s_n50, s_l50 = n50_l50(seq_lens)
    c_n50, c_l50 = n50_l50(contig_lens)
    vals = [
        len(seq_lens), sum(seq_lens), sum(seq_lens) - n_bases, n_gaps,
        f"{100 * gc / acgt:.2f}" if acgt else "NA", max(seq_lens),
        s_n50, s_l50, len(contig_lens), c_n50, c_l50,
    ]
    with open(args.out, "w") as out:
        out.write("\t".join(COLS) + "\n" + "\t".join(map(str, vals)) + "\n")
    print(dict(zip(COLS, vals)), file=sys.stderr)


if __name__ == "__main__":
    main()
