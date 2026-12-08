#!/usr/bin/env python3
"""Merge aligned reads into one consensus sequence and combine it with the reference MSA
(input for BEAST tip dating, following Kjaer et al. 2022).

Reads come from a ratePlacer alignment file (count line, then `length<TAB>start<TAB>sequence`).
ALL reads in the file are merged into one sequence, whatever sample they came from; '-' is
missing data. At each position the most frequent base is used (ties: the base seen first).
Uncovered positions are '-'. The merged sequence is written first, named --sequence-name,
followed by the references. By default, columns where the merged sequence is '-' are
removed from every sequence.

Same behaviour as the paper's merge_and_msa.py with its defaults (most_frequent, trimming),
rewritten without Biopython. The 'random' and 'iupac' merge methods were dropped (unused).
"""
import argparse
from collections import defaultdict

from simtools import read_fasta


def read_alignment(path):
    reads = []
    with open(path) as fh:
        fh.readline()
        for line in fh:
            f = line.rstrip("\n").split("\t")
            if len(f) == 3:
                reads.append((int(f[1]), f[2]))
    return reads


def merge(reads):
    end = max((s + len(q) for s, q in reads), default=0)
    counts = defaultdict(dict)
    for start, seq in reads:
        for i, b in enumerate(seq):
            if b != "-":
                c = counts[start + i]
                c[b] = c.get(b, 0) + 1
    out = []
    for p in range(end):
        c = counts.get(p)
        out.append(max(c.items(), key=lambda x: x[1])[0] if c else "-")
    return "".join(out)


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--alignments", required=True, help="ratePlacer alignment file")
    ap.add_argument("--fasta", required=True, help="reference MSA (FASTA, plain or gzipped)")
    ap.add_argument("--output", required=True, help="output FASTA")
    ap.add_argument("--sequence-name", default="merged_reads", help="name of the merged sequence")
    ap.add_argument("--no-trim", action="store_true", help="keep all columns")
    args = ap.parse_args()

    reads = read_alignment(args.alignments)
    merged = merge(reads)
    records = [(args.sequence_name, merged)] + list(read_fasta(args.fasta))
    width = max(len(s) for _, s in records)
    records = [(n, s + "-" * (width - len(s))) for n, s in records]
    if not args.no_trim:
        keep = [i for i, b in enumerate(records[0][1]) if b != "-"]
        records = [(n, "".join(s[i] for i in keep)) for n, s in records]

    with open(args.output, "w") as fh:
        for n, s in records:
            fh.write(f">{n}\n{s}\n")
    covered = sum(1 for b in merged if b != "-")
    print(f"merge_and_msa: {len(reads)} reads merged; {covered} covered positions; "
          f"{len(records)} sequences of length {len(records[0][1])} written to {args.output}")


if __name__ == "__main__":
    main()
