#!/usr/bin/env bash
# Step 2: build each replicate's tronko database and the BWA index tronko-assign uses (-6).
#
# Per replicate: tronkoDB/ (tronko-build -l on REF_TREE, the replicate's reference.fa.gz and
# SIM_DIR/taxa.csv) and the BWA index files next to reference.fa.gz.
# Only needed for the tronko, damage_nomask and damage_mask conditions of step 4.
#
# Usage: ./02_tronko_build.sh CONFIG
source "$(dirname "$0")/common.sh"

need_tool TRONKO_BUILD BWA
need_file "$SIM_DIR/taxa.csv" "$REF_TREE"

tronko_build_one() {
    local rep=$1 d="$SIM_DIR/$1"
    if done_or_force "$d/tronkoDB/reference_tree.txt" "$d/reference.fa.gz.bwt"; then
        echo "already done"; return 0
    fi
    [ -s "$d/reference.fa.gz" ] || { echo "missing $d/reference.fa.gz (run 01_simulate.sh)"; return 1; }
    rm -rf "$d/tronkoDB"
    mkdir -p "$d/tronkoDB"
    "$TRONKO_BUILD" -l -t "$REF_TREE" -m "$d/reference.fa.gz" -x "$SIM_DIR/taxa.csv" -d "$d/tronkoDB"
    "$BWA" index "$d/reference.fa.gz"
}
export -f tronko_build_one

run_reps tronko_build "tronko_build_one" "$FIRST_REPEAT" "$NUM_REPEATS"
