#!/usr/bin/env bash
# Step 4: build the ratePlacer inputs for each condition, run ratePlacer, and collect the ages.
#
# Conditions (CONDITIONS; see configs/defaults.conf):
#   full           true placement of the whole ancient sequences    -k 0, error-free
#   true           true placement of the reads (sample.fa.gz)       -k 0, error-free
#   tronko         tronko-assign on sample.fa.gz                    -k 1, error-free
#   damage_nomask  tronko-assign on deamin_seqError.fq.gz           -k 1, quality-score error profile
#   damage_mask    as damage_nomask, deamination masked (MASK_LEN, LIBRARY)
# All runs: ratePlacer RP_OPTS (as run: -m 3 -A 0 -c 0 -r 1 -C 500b).
#
# "Error-free" = an empty error profile with -E RP_ERROR_RATE_CLEAN (default 1e-8), a
# negligible per-base error rate.
#
# Per replicate: inputs in .../ratePlacerInputs/, tronko output in .../tronko/, results in
# .../ratePlacer/<condition>.summary and .log. Then, per condition, one CSV in SIM_DIR with the
# file names the figure script expects:
#   age_estimates_full.txt
#   age_estimates_<L>_<N>_noReassign.txt                                  (true)
#   age_estimates_<L>_<N>_tronko.txt                                      (tronko)
#   age_estimates_<L>_<N>_tronko_deamin_seqError_errorCorrection_noMask.txt
#   age_estimates_<L>_<N>_tronko_deamin_seqError_errorCorrection_mask_<MASK_LEN>.txt
#
# Usage: ./04_ratePlacer.sh CONFIG          (COLLECT_ONLY=1 to only rebuild the CSVs)
source "$(dirname "$0")/common.sh"

COLLECT_ONLY=${COLLECT_ONLY:-0}
export COLLECT_ONLY

for c in $CONDITIONS; do
    case "$c" in
        full|true|tronko|damage_nomask|damage_mask) ;;
        *) die "unknown condition '$c' in CONDITIONS" ;;
    esac
done
need_tool PYTHON
if [ "$COLLECT_ONLY" != "1" ]; then
    need_tool RATEPLACER
    case " $CONDITIONS " in *" tronko "*|*" damage_"*) need_tool TRONKO_ASSIGN ;; esac
fi
need_file "$SIM_DIR/true_assignment.csv"

EMPTY_PROFILE="$SIM_DIR/empty_error_profile.txt"   # no per-base entries: -E applies everywhere
: > "$EMPTY_PROFILE"
export EMPTY_PROFILE

# summary file of a condition, relative to the replicate directory
summary_rel() {
    case "$1" in
        full)          echo "fullLength/ratePlacer/full.summary" ;;
        damage_mask)   echo "$READS_REL/ratePlacer/damage_mask_${MASK_LEN}.summary" ;;
        *)             echo "$READS_REL/ratePlacer/$1.summary" ;;
    esac
}

# collected CSV name of a condition (as in the paper's file names)
collected_name() {
    local p="age_estimates_${READ_LEN}_${NUM_READS}"
    case "$1" in
        full)          echo "age_estimates_full.txt" ;;
        true)          echo "${p}_noReassign.txt" ;;
        tronko)        echo "${p}_tronko.txt" ;;
        damage_nomask) echo "${p}_tronko_deamin_seqError_errorCorrection_noMask.txt" ;;
        damage_mask)   echo "${p}_tronko_deamin_seqError_errorCorrection_mask_${MASK_LEN}.txt" ;;
    esac
}

# run_rp OUT_PREFIX ASSIGN ALIGN ERROR_PROFILE K [ERROR_RATE]
run_rp() {
    local d="$SIM_DIR/$REP" rate=()
    [ -n "${6:-}" ] && rate=(-E "$6")
    mkdir -p "$(dirname "$1")"
    # shellcheck disable=SC2086
    "$RATEPLACER" -a "$2" -q "$3" -e "$4" -l "$d/$DB_NAME" -p "$d/$DB_NAME" -n 1 \
        $RP_OPTS -k "$5" ${rate[@]+"${rate[@]}"} -t "$RP_THREADS" -o "$1"
    grep -E '^(reads_used|estimated_age|CI_lower|CI_upper|error_rate)=' "$1.summary"
}

# tronko_assign READS OUTDIR [fastq]
tronko_assign() {
    local d="$SIM_DIR/$REP" reads=$1 out=$2 fq=${3:-}
    if done_or_force "$out/tronkoAssignments.txt" "$out/tronkoAlignments.fa.gz"; then return 0; fi
    rm -rf "$out"
    mkdir -p "$out/alignments"
    local opts=$TRONKO_OPTS_FASTA q=()
    if [ "$fq" = "fastq" ]; then opts=$TRONKO_OPTS_FASTQ; q=(-q); fi
    # shellcheck disable=SC2086
    "$TRONKO_ASSIGN" -r -f "$d/tronkoDB/reference_tree.txt" -a "$d/reference.fa.gz" \
        -o "$out/tronkoAssignments.txt" -s ${q[@]+"${q[@]}"} -g "$reads" $opts -3 "$out/alignments"
    find "$out/alignments" -type f -exec cat {} + | gzip -c > "$out/tronkoAlignments.fa.gz"
    rm -rf "$out/alignments"
}

condition_one() {   # condition_one COND (REP set by ratePlacer_one)
    local d="$SIM_DIR/$REP" r="$SIM_DIR/$REP/$READS_REL" cond=$1
    local summary
    summary="$d/$(summary_rel "$cond")"
    if done_or_force "$summary"; then echo "$cond: already done"; return 0; fi
    echo "=== $cond"
    local in="$r/ratePlacerInputs"
    mkdir -p "$in"
    case "$cond" in
        full)
            in="$d/fullLength/ratePlacerInputs"
            mkdir -p "$in"
            "$PYTHON" "$SCRIPTS/true_inputs.py" --full -r "$d/ancient.fa.gz" -t "$SIM_DIR/true_assignment.csv" \
                -o "$in/full_align.txt" -a "$in/full_assign.txt" -m "$in/full_map.txt"
            run_rp "${summary%.summary}" "$in/full_assign.txt" "$in/full_align.txt" "$EMPTY_PROFILE" 0 "$RP_ERROR_RATE_CLEAN"
            ;;
        true)
            "$PYTHON" "$SCRIPTS/true_inputs.py" -r "$r/sample.fa.gz" -t "$SIM_DIR/true_assignment.csv" \
                -o "$in/true_align.txt" -a "$in/true_assign.txt" -m "$in/true_map.txt"
            run_rp "${summary%.summary}" "$in/true_assign.txt" "$in/true_align.txt" "$EMPTY_PROFILE" 0 "$RP_ERROR_RATE_CLEAN"
            ;;
        tronko)
            tronko_assign "$r/sample.fa.gz" "$r/tronko/sample"
            "$PYTHON" "$SCRIPTS/tronko_inputs.py" --assignments "$r/tronko/sample/tronkoAssignments.txt" \
                --alignments "$r/tronko/sample/tronkoAlignments.fa.gz" --reads "$r/sample.fa.gz" \
                --reference-file "$d/$DB_NAME/0_reference.txt" \
                --out-align "$in/tronko_align.txt" --out-assign "$in/tronko_assign.txt" --out-map "$in/tronko_map.txt"
            run_rp "${summary%.summary}" "$in/tronko_assign.txt" "$in/tronko_align.txt" "$EMPTY_PROFILE" 1 "$RP_ERROR_RATE_CLEAN"
            ;;
        damage_nomask|damage_mask)
            local name=damage_nomask mask=()
            if [ "$cond" = "damage_mask" ]; then
                name="damage_mask_${MASK_LEN}"
                mask=(--mask "$MASK_LEN" --library "$LIBRARY" --ref-msa "$d/reference.fa.gz")
            fi
            tronko_assign "$r/deamin_seqError.fq.gz" "$r/tronko/deamin_seqError" fastq
            "$PYTHON" "$SCRIPTS/tronko_inputs.py" --assignments "$r/tronko/deamin_seqError/tronkoAssignments.txt" \
                --alignments "$r/tronko/deamin_seqError/tronkoAlignments.fa.gz" --reads "$r/deamin_seqError.fq.gz" \
                --reference-file "$d/$DB_NAME/0_reference.txt" ${mask[@]+"${mask[@]}"} \
                --out-align "$in/${name}_align.txt" --out-assign "$in/${name}_assign.txt" \
                --out-map "$in/${name}_map.txt" --error-profile "$in/${name}_error.txt"
            run_rp "${summary%.summary}" "$in/${name}_assign.txt" "$in/${name}_align.txt" "$in/${name}_error.txt" 1
            ;;
    esac
}

ratePlacer_one() {
    REP=$1
    export REP
    local c
    for c in $CONDITIONS; do condition_one "$c"; done
}
export -f ratePlacer_one condition_one run_rp tronko_assign summary_rel

if [ "$COLLECT_ONLY" != "1" ]; then
    run_reps "ratePlacer_${READ_LEN}_${NUM_READS}" "ratePlacer_one" "$FIRST_REPEAT" "$NUM_REPEATS" || true
fi

mkdir -p "$SIM_DIR/logs"
replicate_ids "$FIRST_REPEAT" "$NUM_REPEATS" > "$SIM_DIR/logs/collect.replicates"
for c in $CONDITIONS; do
    "$PYTHON" "$SCRIPTS/collect_ages.py" -d "$SIM_DIR" -s "$(summary_rel "$c")" \
        -r "$SIM_DIR/logs/collect.replicates" -o "$SIM_DIR/$(collected_name "$c")"
done
