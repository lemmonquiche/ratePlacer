#!/usr/bin/env bash
# Step 5: BEAST X tip dating of the same simulations, for comparison with ratePlacer.
#
# BEAST_MODE=single (Fig. 1A, S1A, S1B), one run per entry of BEAST_SINGLE_RUNS:
#   fullLength    the whole ancient sequence(s) + references
#   trueSequence  reads (sample.fa.gz) merged into one consensus tip
#   deamin_mask   damaged reads (deamin_seqError.fq.gz), deamination masked (MASK_LEN), merged
# BEAST_MODE=mixed (Fig. 1C, S1C), one run per entry of BEAST_MIXED_RUNS:
#   deamin_mask   reads of ALL samples, masked, merged into one tip (BEAST_TIP_NAME)
#   separate      one tip per sample (fasta_merger.py on deamin_seqError.fq.gz)
#
# Merging: scripts/merge_and_msa.py (consensus; columns the merged reads do not cover are
# dropped). The sequences are written into the BEAUti template (update_sequences.py), BEAST is
# run (BEAST_OPTS), and loganalyser summarises the log. Templates: inputs/beast_templates/
# (chain length 1e8, logged every 1000 states).
#
# Per replicate: <SIM_DIR>/<rep>/shortReads/<L>/<N>/beast_sim/. Replicates
# BEAST_FIRST_REPEAT .. +BEAST_NUM_REPEATS (as in the paper: 000-099). Collected CSVs:
#   single: SIM_DIR/beast/{fullLength,trueSequence,deamin_mask_<MASK_LEN>_seqError}.csv
#   mixed:  SIM_DIR/beast_deamin_mask_<MASK_LEN>_seqError.csv,
#           SIM_DIR/deamin_mask_<MASK_LEN>_seqError_separate.csv
# with the loganalyser column BEAST_COLUMN_SINGLE / BEAST_COLUMN_MIXED (default 4, the median
# in BEAST X's loganalyser; see README.md). The figure script converts with age * -1 * clock.rate.
#
# Usage: ./05_beast.sh CONFIG          (COLLECT_ONLY=1 to only rebuild the CSVs)
source "$(dirname "$0")/common.sh"

COLLECT_ONLY=${COLLECT_ONLY:-0}
case "$BEAST_MODE" in
    single) RUNS=$BEAST_SINGLE_RUNS; LA_OPTS=$LOGANALYSER_OPTS_SINGLE; COLUMN=$BEAST_COLUMN_SINGLE ;;
    mixed)  RUNS=$BEAST_MIXED_RUNS;  LA_OPTS=$LOGANALYSER_OPTS_MIXED;  COLUMN=$BEAST_COLUMN_MIXED ;;
    *) die "BEAST_MODE must be single or mixed, not '$BEAST_MODE'" ;;
esac
export RUNS LA_OPTS COLUMN

# output name of a run (as in the paper's file names)
run_name() {
    case "$BEAST_MODE:$1" in
        single:fullLength)   echo "fullLength" ;;
        single:trueSequence) echo "trueSequence" ;;
        *:deamin_mask)       echo "deamin_mask_${MASK_LEN}_seqError" ;;
        mixed:separate)      echo "separate_samples_deamin_seqError" ;;
        *) echo "unknown BEAST run '$1' for BEAST_MODE=$BEAST_MODE" >&2; return 1 ;;
    esac
}
for x in $RUNS; do run_name "$x" >/dev/null || exit 1; done

need_tool PYTHON
if [ "$COLLECT_ONLY" != "1" ]; then
    need_tool BEAST LOGANALYSER
    need_file "$SIM_DIR/true_assignment.csv"
fi

# beast_run NAME TEMPLATE FASTA...
beast_run() {
    local name=$1 template=$2; shift 2
    local out="$SIM_DIR/$REP/$READS_REL/beast_sim"
    if done_or_force "$out/${name}_beast_analyzed.txt"; then echo "$name: already done"; return 0; fi
    echo "=== $name"
    "$PYTHON" "$SCRIPTS/update_sequences.py" -q --beast-version 1 "$template" "$@" \
        -o "$out/$name.xml" -p "${name}_beast"
    # shellcheck disable=SC2086
    ( cd "$out" && "$BEAST" $BEAST_OPTS "$name.xml" > "$name.out" 2>&1 )
    # shellcheck disable=SC2086
    "$LOGANALYSER" $LA_OPTS "$out/${name}_beast.log" > "$out/${name}_beast_analyzed.txt"
}

beast_one() {
    REP=$1
    export REP
    local d="$SIM_DIR/$REP" r="$SIM_DIR/$REP/$READS_REL"
    local out="$r/beast_sim" in="$r/ratePlacerInputs"
    mkdir -p "$out" "$in"
    local masked="$in/trueAlignment_deamin_mask_${MASK_LEN}_seqError.txt"
    local legacy=(--ref-tree "$REF_TREE")
    [ "$BEAST_LEGACY_REF_MATCH" = "1" ] && legacy=(--legacy-ref-match)
    local x name template
    for x in $RUNS; do
        name=$(run_name "$x")
        template=$BEAST_TEMPLATE_SINGLE
        [ "$BEAST_MODE" = "mixed" ] && template=$BEAST_TEMPLATE_MIXED
        case "$x" in
            fullLength)
                beast_run "$name" "$template" "$d/ancient.fa.gz" "$d/reference.fa.gz" ;;
            trueSequence)
                if ! done_or_force "$in/true_align.txt"; then
                    "$PYTHON" "$SCRIPTS/true_inputs.py" -r "$r/sample.fa.gz" -t "$SIM_DIR/true_assignment.csv" \
                        -o "$in/true_align.txt" -a "$in/true_assign.txt" -m "$in/true_map.txt"
                fi
                "$PYTHON" "$SCRIPTS/merge_and_msa.py" --alignments "$in/true_align.txt" \
                    --fasta "$d/reference.fa.gz" --output "$out/$name.fa" --sequence-name "$BEAST_TIP_NAME"
                gzip -f "$out/$name.fa"
                beast_run "$name" "$template" "$out/$name.fa.gz" ;;
            deamin_mask)
                if ! done_or_force "$masked"; then
                    "$PYTHON" "$SCRIPTS/true_inputs.py" -r "$r/deamin_seqError.fq.gz" -t "$SIM_DIR/true_assignment.csv" \
                        --mask "$MASK_LEN" --library "$LIBRARY" --ref-msa "$d/reference.fa.gz" "${legacy[@]}" \
                        -o "$masked" -a "$in/trueAssignment_deamin_mask_${MASK_LEN}_seqError.txt" \
                        -m "$in/read2sample_deamin_mask_${MASK_LEN}.txt"
                fi
                "$PYTHON" "$SCRIPTS/merge_and_msa.py" --alignments "$masked" \
                    --fasta "$d/reference.fa.gz" --output "$out/$name.fa" --sequence-name "$BEAST_TIP_NAME"
                gzip -f "$out/$name.fa"
                beast_run "$name" "$template" "$out/$name.fa.gz" ;;
            separate)
                "$PYTHON" "$SCRIPTS/fasta_merger.py" "$r/deamin_seqError.fq.gz" "$d/reference.fa.gz" "$out/$name.fa"
                gzip -f "$out/$name.fa"
                beast_run "$name" "$BEAST_TEMPLATE_SEPARATE" "$out/$name.fa.gz" ;;
        esac
    done
}
export -f beast_one beast_run run_name

if [ "$COLLECT_ONLY" != "1" ]; then
    run_reps "beast_${BEAST_MODE}_${READ_LEN}_${NUM_READS}" "beast_one" "$BEAST_FIRST_REPEAT" "$BEAST_NUM_REPEATS" || true
fi

# --- collect: one row per replicate, "age,clock.rate,replicate" (or age_*,...,clock.rate,replicate)
# extract FILE COLUMN STAT...: values of the given statistics, comma-separated, or nothing if any is missing
extract() {
    local f=$1 col=$2; shift 2
    awk -v col="$col" -v stats="$*" '
        BEGIN { n = split(stats, want, " ") }
        { val[$1] = $col }
        END {
            line = ""
            for (i = 1; i <= n; i++) {
                if (!(want[i] in val) || val[want[i]] == "") exit
                line = line (i > 1 ? "," : "") val[want[i]]
            }
            print line
        }' "$f"
}

collect() {   # collect RUN CSV
    local x=$1 csv=$2 name header stats rep f row
    name=$(run_name "$x")
    if [ "$x" = "separate" ]; then
        header="" stats=""
        for s in $BEAST_SEPARATE_STATS; do
            header="$header${s#*:},"; stats="$stats age(${s%%:*})"
        done
        header="${header}clock.rate,replicate"; stats="$stats clock.rate"
    else
        header="age,clock.rate,replicate"; stats="age(Ancient) clock.rate"
    fi
    mkdir -p "$(dirname "$csv")"
    echo "$header" > "$csv"
    local n=0 miss=0
    for rep in $(replicate_ids "$BEAST_FIRST_REPEAT" "$BEAST_NUM_REPEATS"); do
        f="$SIM_DIR/$rep/$READS_REL/beast_sim/${name}_beast_analyzed.txt"
        row=""
        [ -s "$f" ] && row=$(extract "$f" "$COLUMN" $stats)
        if [ -n "$row" ]; then echo "$row,$rep" >> "$csv"; n=$((n + 1)); else miss=$((miss + 1)); fi
    done
    local note=""
    [ "$miss" -gt 0 ] && note=" ($miss missing)"
    log "collected $n replicates (column $COLUMN) -> $csv$note"
}

for x in $RUNS; do
    name=$(run_name "$x")
    case "$BEAST_MODE:$x" in
        single:*)       collect "$x" "$SIM_DIR/beast/$name.csv" ;;
        mixed:deamin_mask) collect "$x" "$SIM_DIR/beast_$name.csv" ;;
        mixed:separate) collect "$x" "$SIM_DIR/deamin_mask_${MASK_LEN}_seqError_separate.csv" ;;
    esac
done
