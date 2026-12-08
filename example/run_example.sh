#!/bin/sh
# Run gfl and ratePlacer on the simulated example dataset.
# The reads come from an ancient lineage with a true age of 0.01 substitutions/site
# (see simulate_example.py). Run from anywhere; build first with `make`.
set -e

EXAMPLE_DIR=$(cd "$(dirname "$0")" && pwd)
BIN=${BIN:-"$EXAMPLE_DIR/../bin"}
OUT="$EXAMPLE_DIR/output"
mkdir -p "$OUT"

# 1. Precompute fractional likelihoods for the reference tree (one tree, numbered 0)
"$BIN/gfl" "$EXAMPLE_DIR/reference" "$OUT/likelihoods" 1

# 2. Estimate the sample age (mode 3), merging reads per branch (min. 500 bp coverage)
"$BIN/ratePlacer" \
    -a "$EXAMPLE_DIR/sample.assign" \
    -q "$EXAMPLE_DIR/sample.align" \
    -e "$EXAMPLE_DIR/sample.error" \
    -l "$OUT/likelihoods" \
    -p "$EXAMPLE_DIR/reference" \
    -n 1 -m 3 -A 0 -c 0 -r 1 -C 500b -k 0 \
    -o "$OUT/sample"

echo
echo "Results ($OUT/sample.summary); true age is 0.01:"
grep -E '^(reads_used|estimated_age|CI_lower|CI_upper|LR_CI_lower|LR_CI_upper)=' "$OUT/sample.summary"
