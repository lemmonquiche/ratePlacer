#!/usr/bin/env bash
# Step 1: simulate the sequences and build each replicate's ratePlacer database.
#
# Per replicate <SIM_DIR>/<rep>/:
#   1. IQ-TREE AliSim: GTR+F+G (parameters from PARAM_FILE) along SIM_TREE, REF_LEN sites
#   2. reference.fa.gz (tips of REF_TREE) and ancient.fa.gz (the other tips, or SAMPLES)
#   3. <DB_NAME>/0_reference.txt from the TRUE reference tree (make_truth_db.py) and
#      <DB_NAME>/0_parameter.txt = PARAM_FILE (true parameters; nothing is fitted)
#   4. gfl: <DB_NAME>/0_likelihood.txt
# Once per SIM_DIR: taxa.csv (for tronko-build) and true_assignment.csv.
#
# Usage: ./01_simulate.sh CONFIG
#
# Replaces the Nextflow SIMULATE_SEQUENCES and GENERATE_RATEPLACER_DATABASE processes.
source "$(dirname "$0")/common.sh"

need_tool PYTHON IQTREE GFL
need_file "$SIM_TREE" "$REF_TREE" "$PARAM_FILE"
mkdir -p "$SIM_DIR"

# AliSim model string from the parameter file: alpha / 4 base frequencies / 6 GTR rates
MODEL=$(awk '{for (i = 1; i <= NF; i++) v[++n] = $i}
    END {
        if (n != 11) { print "bad parameter file: expected 11 numbers, found " n > "/dev/stderr"; exit 1 }
        printf "GTR{%s/%s/%s/%s/%s/%s}+F{%s/%s/%s/%s}+G{%s}", v[6], v[7], v[8], v[9], v[10], v[11], v[2], v[3], v[4], v[5], v[1]
    }' "$PARAM_FILE")
export MODEL
log "AliSim model: $MODEL"

# Per-SIM_DIR files
"$PYTHON" "$SCRIPTS/make_taxa.py" --ref-tree "$REF_TREE" -o "$SIM_DIR/taxa.csv"
if [ -n "${TRUE_ASSIGNMENT}" ]; then
    cp "$TRUE_ASSIGNMENT" "$SIM_DIR/true_assignment.csv"
else
    "$PYTHON" "$SCRIPTS/true_assignment.py" --sim-tree "$SIM_TREE" --ref-tree "$REF_TREE" -o "$SIM_DIR/true_assignment.csv"
fi
cp "$SIM_TREE" "$SIM_DIR/simulation_tree.nwk"
cp "$REF_TREE" "$SIM_DIR/reference_tree.nwk"

simulate_one() {
    local rep=$1 d="$SIM_DIR/$1"
    local db="$d/$DB_NAME"
    if done_or_force "$d/reference.fa.gz" "$d/ancient.fa.gz" "$db/0_likelihood.txt"; then
        echo "already done"; return 0
    fi
    local tmp
    tmp=$(mktemp -d "$d/alisim.XXXXXX")
    "$IQTREE" --alisim "$tmp/alignment" -m "$MODEL" --length "$REF_LEN" -af fasta \
        -t "$SIM_TREE" -seed "$(rep_seed "$rep")"
    local samples=()
    [ -n "$SAMPLES" ] && samples=(--samples $SAMPLES)
    "$PYTHON" "$SCRIPTS/split_alignment.py" --alignment "$tmp/alignment.fa" --ref-tree "$REF_TREE" \
        --reference-out "$d/reference.fa.gz" --sample-out "$d/ancient.fa.gz" ${samples[@]+"${samples[@]}"}
    rm -rf "$tmp"

    rm -rf "$db"
    "$PYTHON" "$SCRIPTS/make_truth_db.py" --fasta "$d/reference.fa.gz" --tree "$REF_TREE" --tree-num 0 --out "$db"
    cp "$PARAM_FILE" "$db/0_parameter.txt"
    "$GFL" "$db" "$db" 1
}
export -f simulate_one

run_reps simulate "simulate_one" "$FIRST_REPEAT" "$NUM_REPEATS"
