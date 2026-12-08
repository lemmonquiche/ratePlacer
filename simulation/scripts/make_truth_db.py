#!/usr/bin/env python3
"""Write <tree>_reference.txt for the true reference tree (no tree or parameter fitting).

Python port of make_infiles_cmd_truth_ULT.R, used for the paper's simulations:
  - keep the reference sequences that are tips of the tree, in the tree's tip order;
  - write "n L", then one sequence per line, then the tree with its tips relabelled 1..n
    and internal node labels removed.

The R version wrote lower-case sequences and re-formatted branch lengths with write.tree();
this version keeps the input's case and branch-length strings. gfl and ratePlacer treat both
the same. The parameter file (<tree>_parameter.txt) is copied separately (see 01_simulate.sh):
the true simulation parameters are used, not fitted ones.
"""
import argparse
import os

from simtools import die, read_fasta, read_newick, write_newick


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--fasta", required=True, help="reference alignment (FASTA, plain or gzipped)")
    ap.add_argument("--tree", required=True, help="true reference tree (Newick, rooted, binary, ultrametric)")
    ap.add_argument("--tree-num", default="0", help="tree number used in the file name (default 0)")
    ap.add_argument("--out", required=True, help="output directory")
    args = ap.parse_args()

    root = read_newick(args.tree)
    if root.length is not None:
        print("make_truth_db: dropping the root branch length")
    tips = root.tips()
    seqs = dict(read_fasta(args.fasta))
    missing = [t.name for t in tips if t.name not in seqs]
    if missing:
        die("tree tips missing from the FASTA: " + ", ".join(missing))
    lengths = {len(seqs[t.name]) for t in tips}
    if len(lengths) != 1:
        die(f"reference sequences differ in length: {sorted(lengths)}")
    if len(tips) < 3:
        die("need at least 3 reference sequences")

    labels = {id(t): str(k) for k, t in enumerate(tips, start=1)}
    os.makedirs(args.out, exist_ok=True)
    path = os.path.join(args.out, f"{args.tree_num}_reference.txt")
    with open(path, "w") as fh:
        fh.write(f"{len(tips)} {lengths.pop()}\n")
        for t in tips:
            fh.write(seqs[t.name] + "\n")
        fh.write(write_newick(root, label=lambda t: labels[id(t)]) + "\n")
    print(f"make_truth_db: wrote {path} ({len(tips)} sequences)")


if __name__ == "__main__":
    main()
