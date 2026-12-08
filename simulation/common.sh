# Shared setup for the numbered simulation steps (sourced by them; not run directly).
#
#   - loads the run config, then configs/defaults.conf (first value set wins; see defaults.conf)
#   - makes path settings absolute (relative paths are relative to simulation/)
#   - run_reps: runs a per-replicate function over the replicates in parallel (GNU parallel if
#     installed, otherwise xargs -P), one log per replicate and step: <SIM_DIR>/<rep>/logs/<step>.log

set -euo pipefail

SIM_HOME=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
SCRIPTS="$SIM_HOME/scripts"
export SIM_HOME SCRIPTS

if [ $# -lt 1 ] || [ "$1" = "-h" ] || [ "$1" = "--help" ]; then
    sed -n '2,/^$/s/^# \{0,1\}//p' "$0" >&2
    echo "usage: $0 CONFIG" >&2
    exit 2
fi
CONFIG=$1
[ -f "$CONFIG" ] || { echo "error: config not found: $CONFIG" >&2; exit 2; }
CONFIG="$(cd "$(dirname "$CONFIG")" && pwd)/$(basename "$CONFIG")"

cd "$SIM_HOME"
set -a
# shellcheck disable=SC1090
source "$CONFIG"
# shellcheck disable=SC1091
source "$SIM_HOME/configs/defaults.conf"
set +a

log() { echo "[$(date '+%H:%M:%S')] $*" >&2; }
die() { echo "error: $*" >&2; exit 1; }

abs_path() { case "$1" in /*) printf '%s\n' "$1" ;; *) printf '%s\n' "$SIM_HOME/$1" ;; esac; }

: "${SIM_DIR:?SIM_DIR is not set in $CONFIG}"
for _v in SIM_DIR SIM_TREE REF_TREE PARAM_FILE TRUE_ASSIGNMENT \
          BEAST_TEMPLATE_SINGLE BEAST_TEMPLATE_MIXED BEAST_TEMPLATE_SEPARATE; do
    eval "_x=\${$_v:-}"
    if [ -n "$_x" ]; then eval "export $_v=\"\$(abs_path \"\$_x\")\""; fi
done
# tools given as paths (containing '/') are made absolute; bare names are looked up on PATH
for _v in PYTHON RSCRIPT GFL RATEPLACER IQTREE TRONKO_BUILD TRONKO_ASSIGN BWA DEAMSIM ART BEAST LOGANALYSER; do
    eval "_x=\${$_v}"
    case "$_x" in */*) eval "export $_v=\"\$(abs_path \"\$_x\")\"" ;; esac
done
unset _v _x

READS_REL="shortReads/${READ_LEN}/${NUM_READS}"   # per-replicate read directory
export READS_REL

need_tool() {   # need_tool VAR...: fail early if a tool is missing
    local v t
    for v in "$@"; do
        eval "t=\${$v}"
        command -v "$t" >/dev/null 2>&1 || die "$v=$t not found (set $v in the config or environment)"
    done
}

need_file() { local f; for f in "$@"; do [ -e "$f" ] || die "not found: $f"; done; }

replicate_ids() {   # replicate_ids FIRST COUNT
    local i
    for ((i = $1; i < $1 + $2; i++)); do printf "%0${REP_WIDTH}d\n" "$i"; done
}

rep_seed() { echo $(( SEED + 10#$1 )); }   # rep_seed REP [OFFSET]

done_or_force() {   # true (skip) if all files exist and FORCE != 1
    [ "${FORCE}" = "1" ] && return 1
    local f
    for f in "$@"; do [ -s "$f" ] || return 1; done
    return 0
}

run_one() {   # run_one STEP FUNC REP: run FUNC REP with set -e in a fresh bash, logging to a file
    local step=$1 func=$2 rep=$3
    local dir="$SIM_DIR/$rep/logs" rc=0
    mkdir -p "$dir"
    bash -euo pipefail -c '"$@"' _ "$func" "$rep" > "$dir/$step.log" 2>&1 || rc=$?
    if [ "$rc" -eq 0 ]; then
        echo "[$step] $rep ok"
    else
        echo "[$step] $rep FAILED (exit $rc; log: $dir/$step.log)" >&2
    fi
    return "$rc"
}

run_reps() {   # run_reps STEP FUNC FIRST COUNT
    local step=$1 func=$2 first=$3 count=$4 rc=0
    mkdir -p "$SIM_DIR/logs"
    local list="$SIM_DIR/logs/$step.replicates"
    replicate_ids "$first" "$count" > "$list"
    export -f "$func" run_one log done_or_force rep_seed
    log "$step: replicates $(head -1 "$list")-$(tail -1 "$list"), $JOBS at a time, in $SIM_DIR"
    if command -v parallel >/dev/null 2>&1; then
        PARALLEL_SHELL=bash parallel --will-cite -j "$JOBS" --joblog "$SIM_DIR/logs/$step.joblog" \
            run_one "$step" "$func" {} < "$list" || rc=$?
    else
        xargs -P "$JOBS" -n 1 bash -c 'run_one "$@"' _ "$step" "$func" < "$list" || rc=$?
    fi
    if [ "$rc" -ne 0 ]; then
        log "$step: some replicates failed (see the FAILED lines above)"
        return 1
    fi
    log "$step: done"
}
