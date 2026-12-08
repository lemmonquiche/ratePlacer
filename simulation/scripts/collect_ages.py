#!/usr/bin/env python3
"""Collect the age estimates of all replicates into one CSV (the files the figure script reads).

Reads <sim-dir>/<replicate>/<summary> for each replicate and writes

    age,CI_lower,CI_upper,LR_CI_lower,LR_CI_upper,reads_used,replicate

The figure script only uses the `age` column. Replicates without a summary, or without an
estimated_age, are skipped and counted. (Port of collectAges.py, which read the age that the
older ratePlacer printed to stdout.)
"""
import argparse
import os

FIELDS = ["estimated_age", "CI_lower", "CI_upper", "LR_CI_lower", "LR_CI_upper", "reads_used"]


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("-d", "--sim-dir", required=True)
    ap.add_argument("-s", "--summary", required=True, help="summary path inside each replicate directory")
    ap.add_argument("-r", "--replicates", required=True, help="file with one replicate id per line")
    ap.add_argument("-o", "--out", required=True)
    args = ap.parse_args()

    with open(args.replicates) as fh:
        reps = [x.strip() for x in fh if x.strip()]

    n_ok = n_missing = 0
    with open(args.out, "w") as out:
        out.write("age," + ",".join(FIELDS[1:]) + ",replicate\n")
        for rep in reps:
            path = os.path.join(args.sim_dir, rep, args.summary)
            vals = {}
            try:
                with open(path) as fh:
                    for line in fh:
                        if "=" in line:
                            k, v = line.rstrip("\n").split("=", 1)
                            vals[k] = v
            except OSError:
                n_missing += 1
                continue
            if "estimated_age" not in vals:
                n_missing += 1
                continue
            out.write(",".join(vals.get(f, "NA") for f in FIELDS) + f",{rep}\n")
            n_ok += 1
    print(f"collect_ages: {n_ok} replicates -> {args.out}" + (f" ({n_missing} missing)" if n_missing else ""))


if __name__ == "__main__":
    main()
