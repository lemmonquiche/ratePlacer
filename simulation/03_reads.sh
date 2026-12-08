#!/usr/bin/env bash
# Step 3: sample short reads, then add deamination and sequencing error.
#
# Per replicate, in <SIM_DIR>/<rep>/shortReads/<READ_LEN>/<NUM_READS>/:
#   sample.fa.gz            NUM_READS reads of READ_LEN bp from ancient.fa.gz (sample_reads.py)
#   deamin.fa.gz            deamSim -damage BRIGGS                      (if DAMAGE=1)
#   deamin_seqError.fq.gz   art_illumina ART_OPTS -l READ_LEN, one read per fragment (if DAMAGE=1)
#
# Usage: ./03_reads.sh CONFIG
#
# Replaces the Nextflow SIMULATE_READS, APPLY_DEAMINATION and APPLY_SEQ_ERROR processes.
source "$(dirname "$0")/common.sh"

need_tool PYTHON
[ "$DAMAGE" = "1" ] && need_tool DEAMSIM ART

reads_one() {
    local rep=$1 d="$SIM_DIR/$1"
    local r="$d/$READS_REL"
    local want=("$r/sample.fa.gz")
    [ "$DAMAGE" = "1" ] && want+=("$r/deamin.fa.gz" "$r/deamin_seqError.fq.gz")
    if done_or_force "${want[@]}"; then echo "already done"; return 0; fi
    [ -s "$d/ancient.fa.gz" ] || { echo "missing $d/ancient.fa.gz (run 01_simulate.sh)"; return 1; }
    mkdir -p "$r"
    "$PYTHON" "$SCRIPTS/sample_reads.py" -i "$d/ancient.fa.gz" -o "$r/sample.fa.gz" \
        -r "$READ_LEN" -c "$NUM_READS" --seed "$(rep_seed "$rep")"
    if [ "$DAMAGE" = "1" ]; then
        # shellcheck disable=SC2086
        "$DEAMSIM" -damage "$BRIGGS" $DEAMSIM_OPTS -o "$r/deamin.fa.gz" "$r/sample.fa.gz"
        gunzip -c "$r/deamin.fa.gz" > "$r/deamin.fa"
        # shellcheck disable=SC2086
        "$ART" $ART_OPTS -l "$READ_LEN" -rs "$(rep_seed "$rep")" -i "$r/deamin.fa" -o "$r/deamin_seqError"
        rm -f "$r/deamin.fa"
        gzip -f "$r/deamin_seqError.fq"
    fi
}
export -f reads_one

run_reps "reads_${READ_LEN}_${NUM_READS}" "reads_one" "$FIRST_REPEAT" "$NUM_REPEATS"
