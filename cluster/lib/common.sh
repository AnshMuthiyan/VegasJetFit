# Shell helpers for scripts that run on Sycamore. Source it; it defines functions and the Python module's name.
# Everything that talks to Slurm is in ../slurmkit (bin/cluster).
: "${SYCAMORE_PYTHON_MODULE:=${SORT_PYTHON_MODULE:-python/3.12}}"   # matches python_module in site.toml

# Load a Python >= 3.11 module on Sycamore (tries configured module, then common fallbacks).
# Does nothing where `module` is unavailable.
load_python() {
    if ! type module >/dev/null 2>&1; then
        return 0
    fi
    if python3 -c 'import sys; sys.exit(sys.version_info < (3, 11))' >/dev/null 2>&1; then
        return 0
    fi
    local mod
    for mod in "$SYCAMORE_PYTHON_MODULE" python/3.12 python/3.11 python/3.14.6; do
        if module load "$mod" >/dev/null 2>&1; then
            if python3 -c 'import sys; sys.exit(sys.version_info < (3, 11))' >/dev/null 2>&1; then
                return 0
            fi
        fi
    done
    return 0
}

# follow_loop SECONDS TITLE PATTERN STOP_MESSAGE CMD [ARGS...]
# Reprint CMD's output every SECONDS (at least 30), one refresh at a time at the lowest CPU priority.
# Stops after two refreshes in a row without a line matching ERE PATTERN, or on Ctrl-C.
follow_loop() {
    local every=$1 title=$2 pattern=$3 stopmsg=$4; shift 4
    if (( every < 30 )); then echo "-f: using the 30 s minimum" >&2; every=30; fi
    renice -n 19 $$ >/dev/null 2>&1 || true
    trap 'echo; exit 0' INT TERM
    local out idle=0
    while :; do
        out=$("$@" 2>&1) || true
        printf '\033[H\033[2J%s  %s  (every %ss; Ctrl-C to stop)\n\n%s\n' "$(date '+%F %T')" "$title" "$every" "$out"
        if grep -qE -- "$pattern" <<<"$out"; then idle=0; else idle=$((idle + 1)); fi
        if (( idle >= 2 )); then echo; echo "$stopmsg"; return; fi
        sleep "$every"
    done
}
