#!/usr/bin/env python3
"""Convert tronko-assign output into ratePlacer inputs.

Merges three paper scripts, which share the same conversion:

  generateRatePlacerInputs_tronko.py               (no options)
  generateRatePlacerInputs_tronko_errorProfile.py  --error-profile FILE
  readErrorProfileMergedSamples_noProfile_ref_mask.py   --mask N

Inputs:
  --assignments  tronko-assign -o output (tab-separated, one header line; columns 6 and 7
                 are the tree and node numbers). Unassigned reads are skipped.
  --alignments   the files tronko-assign writes with -3, concatenated (may be gzipped): pairs of lines
                 ">read<TAB>reference" and "p1;p2;...;" (reference position of each read
                 base, -1 for an insertion).
  --reads        the reads given to tronko-assign (FASTA or FASTQ, plain or gzipped).

Node numbers: tronko numbers internal nodes 0 .. n-2 and leaves n-1 .. 2n-2. ratePlacer
numbers leaves 1 .. n and internal nodes n+1 .. 2n-1, so internal t -> t + n + 1 and
leaf t -> t - n + 2 (n = number of reference taxa, from --num-taxa or the first line of
--reference-file, i.e. <db>/0_reference.txt).

Alignment: the read from its first to its last aligned base; insertions are dropped and
deletions become '-'.

--error-profile FILE (FASTQ input): per-base log-likelihoods from the Phred qualities:
log(1 - e) for the called base and log(e/3) for the other three. The paper wrote this
profile with the unmasked script and gave it to ratePlacer together with the masked
alignment. As run, the profile is written from the unmasked read, so it also has entries at
masked positions; ratePlacer ignores those (with a warning).

--mask N: as in true_inputs.py, but against the reference tronko aligned the read to
(matched by name).
"""
import argparse
import math

from simtools import die, open_text, read_fasta, read_reads


def read_num_taxa(args):
    if args.num_taxa:
        return args.num_taxa
    if args.reference_file:
        with open(args.reference_file) as fh:
            return int(fh.readline().split()[0])
    die("give --num-taxa or --reference-file")


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--assignments", required=True)
    ap.add_argument("--alignments", required=True)
    ap.add_argument("--reads", required=True)
    ap.add_argument("--num-taxa", type=int)
    ap.add_argument("--reference-file", help="<db>/0_reference.txt (first line gives n)")
    ap.add_argument("--out-align", required=True)
    ap.add_argument("--out-assign", required=True)
    ap.add_argument("--out-map", required=True)
    ap.add_argument("--error-profile", help="write a quality-score error profile (FASTQ input)")
    ap.add_argument("--phred-offset", type=int, default=33)
    ap.add_argument("--mask", type=int, default=0)
    ap.add_argument("--library", choices=["double", "single"], default="double")
    ap.add_argument("--ref-msa", help="reference alignment (FASTA); needed with --mask")
    args = ap.parse_args()

    ntaxa = read_num_taxa(args)

    # 1. assignments, in file order
    info = {}
    with open(args.assignments) as fh:
        fh.readline()
        for line in fh:
            f = line.rstrip("\n").split("\t")
            if len(f) < 7 or f[1] == "unassigned":
                continue
            info[f[0]] = {"tree": int(f[5]), "node": int(f[6])}

    # 2. read sequences and qualities
    for name, seq, qual in read_reads(args.reads):
        if name in info:
            info[name]["seq"] = seq
            info[name]["qual"] = qual
    if args.error_profile and any(v.get("seq") is not None and v.get("qual") is None for v in info.values()):
        die("--error-profile needs FASTQ reads")

    # 3. alignments
    n_unknown = 0
    with open_text(args.alignments) as fh:
        while True:
            head = fh.readline()
            if not head:
                break
            head = head.strip()
            if not head:
                continue
            body = fh.readline().strip()
            f = head.split("\t")
            name = f[0].lstrip(">")
            if name not in info:
                n_unknown += 1
                continue
            info[name]["ref"] = f[1] if len(f) > 1 else ""
            info[name]["pos"] = [int(x) for x in body.split(";") if x != ""]
    if n_unknown:
        print(f"tronko_inputs: {n_unknown} alignments for reads not in the assignment file (skipped)")

    refs = {}
    if args.mask > 0:
        if not args.ref_msa:
            die("--mask needs --ref-msa")
        refs = dict(read_fasta(args.ref_msa))

    reads = [(k, v) for k, v in info.items() if "seq" in v and "pos" in v]
    n_masked = 0
    with open(args.out_align, "w") as fa, open(args.out_assign, "w") as fs, open(args.out_map, "w") as fm:
        ep = open(args.error_profile, "w") if args.error_profile else None
        fa.write(f"{len(reads)}\n")
        fs.write(f"{len(reads)}\n")
        for idx, (name, r) in enumerate(reads):
            fm.write(f"{name}\t{idx}\n")
            node = r["node"]
            node = node + ntaxa + 1 if node < ntaxa - 1 else node - ntaxa + 2
            fs.write(f"{r['tree']} {node}\n")

            pos, seq = r["pos"], list(r["seq"])
            aligned = [i for i, p in enumerate(pos) if p != -1]
            if not aligned:
                die(f"read {name}: no aligned bases")
            first = aligned[0]

            if args.mask > 0:
                ref = refs.get(r["ref"])
                if ref is None:
                    die(f"read {name}: reference {r['ref']!r} not found in {args.ref_msa}")
                L, k = len(seq), args.mask
                for i, p in enumerate(pos):
                    if p == -1:
                        continue          # insertion: not written, so masking is irrelevant
                    b, rb = seq[i], ref[p].upper()
                    if i < k and b == "T" and rb == "C":
                        seq[i] = "-"
                    elif i >= L - k and args.library == "single" and b == "T" and rb == "C":
                        seq[i] = "-"
                    elif i >= L - k and args.library == "double" and b == "A" and rb == "G":
                        seq[i] = "-"
                n_masked += sum(1 for a, b in zip(r["seq"], seq) if a != b)

            # alignment line
            out = [seq[first]]
            last = first
            for i in aligned[1:]:
                gap = pos[i] - pos[last]
                if gap > 1:
                    out.append("-" * (gap - 1))
                out.append(seq[i])
                last = i
            fa.write(f"{pos[aligned[-1]] - pos[first] + 1}\t{pos[first]}\t{''.join(out)}\n")

            # error profile: one line per aligned base of the unmasked read (as run, so masked
            # positions keep their entries); position relative to the start
            if ep is not None:
                qual = r["qual"]
                for i in aligned:
                    if r["seq"][i] == "-":
                        continue
                    e = 10 ** (-(ord(qual[i]) - args.phred_offset) / 10)
                    called = r["seq"][i]
                    lc = float("-inf") if e >= 1 else math.log(1 - e)
                    lo = float("-inf") if e <= 0 else math.log(e / 3)
                    v = {b: (lc if b == called else lo) for b in "ACGT"}
                    ep.write(f"{idx}\t{pos[i] - pos[first]}\t{v['A']:.6f}\t{v['C']:.6f}\t{v['G']:.6f}\t{v['T']:.6f}\n")
        if ep is not None:
            ep.close()

    msg = f"tronko_inputs: {len(reads)} reads ({len(info) - len(reads)} assigned reads without sequence or alignment skipped)"
    if args.mask > 0:
        msg += f", {n_masked} bases masked"
    print(msg)


if __name__ == "__main__":
    main()
