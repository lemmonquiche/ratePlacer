#!/usr/bin/env python3
"""Split an AliSim alignment into the reference sequences and the ancient (sample) sequences.

References are the tips of the reference tree. Samples are all other sequences, or the names
given with --samples. Sequences keep the order of the alignment file. Both outputs are gzipped
FASTA with one line per sequence.

(Replaces the inline Python step of the Nextflow SIMULATE_SEQUENCES process, which used
fixed name lists.)
"""
import argparse

from simtools import die, open_out, read_fasta, read_newick


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--alignment", required=True, help="AliSim output (FASTA, plain or gzipped)")
    ap.add_argument("--ref-tree", required=True, help="reference tree (Newick); its tips are the references")
    ap.add_argument("--reference-out", required=True, help="output: references (.fa.gz)")
    ap.add_argument("--sample-out", required=True, help="output: ancient sequences (.fa.gz)")
    ap.add_argument("--samples", nargs="+", help="sample names (default: every sequence not in the reference tree)")
    args = ap.parse_args()

    ref_names = [t.name for t in read_newick(args.ref_tree).tips()]
    ref_set = set(ref_names)
    seqs = list(read_fasta(args.alignment))
    names = [n for n, _ in seqs]

    missing = [r for r in ref_names if r not in names]
    if missing:
        die("reference tips missing from the alignment: " + ", ".join(missing))
    if args.samples:
        absent = [s for s in args.samples if s not in names]
        if absent:
            die("samples missing from the alignment: " + ", ".join(absent))
        sample_set = set(args.samples)
    else:
        sample_set = {n for n in names if n not in ref_set}
    if not sample_set:
        die("no sample sequences found (every sequence is a reference tip)")

    n_ref = n_smp = 0
    with open_out(args.reference_out) as ro, open_out(args.sample_out) as so:
        for name, seq in seqs:
            if name in ref_set:
                ro.write(f">{name}\n{seq}\n".encode())
                n_ref += 1
            elif name in sample_set:
                so.write(f">{name}\n{seq}\n".encode())
                n_smp += 1
    print(f"split_alignment: {n_ref} references, {n_smp} samples ({', '.join(sorted(sample_set))})")


if __name__ == "__main__":
    main()
