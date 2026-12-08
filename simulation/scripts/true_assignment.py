#!/usr/bin/env python3
"""Find the true placement of each simulated sample in the reference tree.

Each sample in the simulation tree attaches to the branch above its sister clade. This script
finds that clade in the reference tree and writes its ratePlacer node number (the "Sibling";
see docs/file_formats.md, "Node numbering") to a CSV:

    Name,Sibling
    Sample_21,22

The reference tree must be the simulation tree with the samples removed. The paper's runs used
hand-made files (inputs/true_assignment/*.csv, which also have an unused Parent column);
this script reproduces their Sibling values.
"""
import argparse

from simtools import die, number_nodes, read_newick


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--sim-tree", required=True, help="simulation tree (references + samples)")
    ap.add_argument("--ref-tree", required=True, help="reference tree (references only)")
    ap.add_argument("-o", "--out", required=True, help="output CSV")
    args = ap.parse_args()

    sim = read_newick(args.sim_tree)
    ref = read_newick(args.ref_tree)
    number_nodes(ref)
    ref_names = {t.name for t in ref.tips()}
    samples = [t for t in sim.tips() if t.name not in ref_names]
    if not samples:
        die("the simulation tree has no tips outside the reference tree")
    missing = ref_names - {t.name for t in sim.tips()}
    if missing:
        die("reference tips missing from the simulation tree: " + ", ".join(sorted(missing)))

    # reference clades, keyed by their tip set
    clades = {}
    stack = [ref]
    while stack:
        node = stack.pop()
        clades[frozenset(t.name for t in node.tips())] = node
        stack.extend(node.children)

    rows = []
    for s in samples:
        node = s
        sister = set()
        # walk up until the sister side contains at least one reference
        while not sister:
            parent = node.parent
            if parent is None:
                die(f"{s.name}: no reference tips in its sister clade")
            for c in parent.children:
                if c is not node:
                    sister |= {t.name for t in c.tips() if t.name in ref_names}
            node = parent
        hit = clades.get(frozenset(sister))
        if hit is None:
            die(f"{s.name}: its sister clade {sorted(sister)} is not a clade of the reference tree")
        rows.append((s.name, hit.number))

    with open(args.out, "w") as fh:
        fh.write("Name,Sibling\n")
        for name, num in rows:
            fh.write(f"{name},{num}\n")
    for name, num in rows:
        print(f"true_assignment: {name} -> node {num}")


if __name__ == "__main__":
    main()
