#!/usr/bin/env python3
"""Sample fixed-length reads uniformly from the ancient sequences.

Port of createSampleFrags.py (paper version). Each read picks a sample sequence uniformly
at random, then a start position uniformly from 0 .. L - readLen - 1 (as in the original,
the last possible start is never used). Reads are named

    <sample>_<start>_<index>

which the later steps use to recover the source sample and the true start position.

Differences from the original: input and output are gzipped files given explicitly, and
--seed makes the output reproducible (the paper's runs were unseeded).
"""
import argparse
import random

from simtools import die, open_out, read_fasta


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("-i", "--input", required=True, help="ancient sequences (FASTA, plain or gzipped)")
    ap.add_argument("-o", "--output", required=True, help="output reads (.fa.gz)")
    ap.add_argument("-r", "--read-len", type=int, required=True)
    ap.add_argument("-c", "--num-reads", type=int, required=True)
    ap.add_argument("--seed", type=int, help="random seed (default: unseeded)")
    args = ap.parse_args()

    samples = list(read_fasta(args.input))
    if not samples:
        die(f"no sequences in {args.input}")
    ref_len = {len(s) for _, s in samples}
    if len(ref_len) != 1:
        die(f"ancient sequences differ in length: {sorted(ref_len)}")
    ref_len = ref_len.pop()
    if args.read_len >= ref_len:
        die(f"read length {args.read_len} must be shorter than the sequences ({ref_len})")

    rng = random.Random(args.seed)
    with open_out(args.output) as out:
        for k in range(args.num_reads):
            name, seq = samples[rng.randrange(len(samples))]
            start = rng.randrange(0, ref_len - args.read_len)
            out.write(f">{name}_{start}_{k}\n{seq[start:start + args.read_len]}\n".encode())
    print(f"sample_reads: {args.num_reads} reads of {args.read_len} bp from {len(samples)} sample(s)")


if __name__ == "__main__":
    main()
