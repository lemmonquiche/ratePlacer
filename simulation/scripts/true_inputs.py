#!/usr/bin/env python3
"""ratePlacer inputs with the true placement (no tronko): assignment, alignment and read map.

Every read of a sample is assigned to tree 0, node = the sample's true sister branch (from
the true-assignment CSV). Merges three paper scripts:

  generateRatePlacerInputs_trueAssignAlignFull.py   --full   (whole ancient sequences, start 0)
  generateRatePlacerInputs_TrueAssignAlign.py       (reads; start taken from the read name)
  generateRatePlacerInputs_TrueAssignAlign_mask.py  --mask N (also mask possible deamination)

Masking (--mask N) replaces with '-' (missing data) a read base that could be deamination,
judged against the reference at the read's sister node:
  - T where the reference has C, in the first N bases;
  - in the last N bases: A where the reference has G (--library double), or T where the
    reference has C (--library single).

The reads may be FASTA or FASTQ (plain or gzipped); qualities are ignored. Read map lines are
`<index>,<sample>`.

--legacy-ref-match finds the reference as the original mask script did: the first FASTA
header containing the sister node number. Without it the sister tip's own sequence is used.
"""
import argparse

from simtools import (die, number_nodes, parse_read_name, read_fasta, read_newick,
                      read_reads, read_true_assignment)


def legacy_reference(ref_fasta, node):
    for name, seq in read_fasta(ref_fasta):
        if str(node) in name:
            return seq
    return None


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("-r", "--reads", required=True, help="reads, or the ancient sequences with --full")
    ap.add_argument("-t", "--true-assignment", required=True, help="CSV with Name and Sibling columns")
    ap.add_argument("-o", "--out-align", required=True)
    ap.add_argument("-a", "--out-assign", required=True)
    ap.add_argument("-m", "--out-map", required=True)
    ap.add_argument("--full", action="store_true", help="input is whole sequences named by sample (start 0)")
    ap.add_argument("--mask", type=int, default=0, help="mask possible deamination in the first/last N bases")
    ap.add_argument("--library", choices=["double", "single"], default="double")
    ap.add_argument("--ref-msa", help="reference alignment (FASTA); needed with --mask")
    ap.add_argument("--ref-tree", help="reference tree; needed with --mask (maps node -> reference)")
    ap.add_argument("--legacy-ref-match", action="store_true", help="paper behaviour; see above")
    args = ap.parse_args()

    truth = read_true_assignment(args.true_assignment)

    ref_for_sample = {}
    if args.mask > 0:
        if not args.ref_msa:
            die("--mask needs --ref-msa")
        if args.legacy_ref_match:
            for smp, node in truth.items():
                ref_for_sample[smp] = legacy_reference(args.ref_msa, node)
        else:
            if not args.ref_tree:
                die("--mask needs --ref-tree (or --legacy-ref-match)")
            root = read_newick(args.ref_tree)
            number_nodes(root)
            by_number = {}
            stack = [root]
            while stack:
                n = stack.pop()
                by_number[str(n.number)] = n
                stack.extend(n.children)
            refs = dict(read_fasta(args.ref_msa))
            for smp, node in truth.items():
                if node not in by_number:
                    die(f"{smp}: node {node} is not in the reference tree")
                # sister tip, or the first tip of the sister clade if it is internal
                tip = by_number[node].tips()[0]
                ref_for_sample[smp] = refs.get(tip.name)
        for smp, seq in ref_for_sample.items():
            if not seq:
                die(f"{smp}: reference sequence for node {truth[smp]} not found in {args.ref_msa}")

    n = n_masked = 0
    rows = []
    for name, seq, _ in read_reads(args.reads):
        if args.full:
            sample, start = name, 0
        else:
            sample, start = parse_read_name(name)
        if sample not in truth:
            die(f"read {name}: sample {sample!r} is not in {args.true_assignment}")
        if args.mask > 0:
            ref = ref_for_sample[sample]
            s = list(seq)
            L, k = len(s), args.mask
            for pos, base in enumerate(s):
                r = ref[start + pos].upper()
                if pos < k and base == "T" and r == "C":
                    s[pos] = "-"
                elif pos >= L - k and args.library == "single" and base == "T" and r == "C":
                    s[pos] = "-"
                elif pos >= L - k and args.library == "double" and base == "A" and r == "G":
                    s[pos] = "-"
            n_masked += sum(1 for a, b in zip(seq, s) if a != b)
            seq = "".join(s)
        rows.append((sample, start, seq))
        n += 1

    with open(args.out_assign, "w") as fa, open(args.out_align, "w") as fq, open(args.out_map, "w") as fm:
        fa.write(f"{n}\n")
        fq.write(f"{n}\n")
        for i, (sample, start, seq) in enumerate(rows):
            fa.write(f"0 {truth[sample]}\n")
            fq.write(f"{len(seq)}\t{start}\t{seq}\n")
            fm.write(f"{i},{sample}\n")
    msg = f"true_inputs: {n} reads"
    if args.mask > 0:
        msg += f", {n_masked} bases masked"
    print(msg)


if __name__ == "__main__":
    main()
