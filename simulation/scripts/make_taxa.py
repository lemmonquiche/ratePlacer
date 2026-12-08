#!/usr/bin/env python3
"""Write the taxonomy file tronko-build needs (-x): one line per reference,
`<name>\\t<taxonomy>`.

Port of createTax.py. The simulated references have no real taxonomy, so every reference gets
the same placeholder lineage with a unique species suffix (_0, _1, ...). Placement is
evaluated on tree nodes, not taxonomy, so the labels themselves do not matter. The reference
names are read from the reference tree (createTax.py read them from replicate 000's FASTA;
the names are the same).
"""
import argparse

from simtools import read_newick

LINEAGE = ("d__Bacteria;p__Proteobacteria;c__Gammaproteobacteria;o__Enterobacterales;"
           "f__Enterobacteriaceae;g__Escherichia;s__Escherichia coli")


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--ref-tree", required=True, help="reference tree (Newick)")
    ap.add_argument("-o", "--out", required=True, help="output taxonomy file")
    args = ap.parse_args()

    names = [t.name for t in read_newick(args.ref_tree).tips()]
    with open(args.out, "w") as fh:
        for i, name in enumerate(names):
            fh.write(f"{name}\t{LINEAGE}_{i}\n")
    print(f"make_taxa: wrote {len(names)} references to {args.out}")


if __name__ == "__main__":
    main()
