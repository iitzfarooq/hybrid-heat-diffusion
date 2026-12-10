#!/usr/bin/env bash
# Timing sweeps. Appends one row per run to $RUN_DIR/timings.csv and writes
# the machine block to $RUN_DIR/machine.txt.
#
#   bash scripts/bench.sh grid   every version at every thread/process count
#                                on one grid (CFG, default config/default.conf)
#   bash scripts/bench.sh size   the problem-size sweep, 256^2 to 2048^2
#   bash scripts/bench.sh        both
#
# Environment: CFG=config/bench.conf for the 4096^2 grid, REPS=3 repeats,
# FORCE=1 to time a busy machine anyway (the numbers are then not usable).
# Run `make analyse` afterwards to turn the CSV into tables and figures.
set -u
cd "$(dirname "$0")/.."
WHAT=${1:-all}
CFG=${CFG:-config/default.conf}
REPS=${REPS:-3}
RUN_DIR=${RUN_DIR:-results}
CSV=${CSV:-$RUN_DIR/timings.csv}
B=bin
export HEAT_NO_FINAL_IMAGE=1     # time the solver, not the image writer
mkdir -p "$RUN_DIR" out
bash scripts/machine.sh > "$RUN_DIR/machine.txt"

if ! bash scripts/machine.sh --check; then
    [ "${FORCE:-0}" = 1 ] || { echo; echo "Refusing to time this machine (see above). FORCE=1 overrides."; exit 1; }
fi
echo
CORES=$(nproc)

# ---- grid sweep: interleaved passes, so drift in machine state hits every run alike
grid_sweep() {
    local jobs; jobs=$(mktemp); trap 'rm -f "$jobs"' RETURN
    printf 'seq\t%s\n' "$B/heat_seq" >> "$jobs"
    for t in 1 2 4 6 8; do
        [ "$t" -le "$CORES" ] && printf 'omp_t%d\tOMP_NUM_THREADS=%d %s\n' "$t" "$t" "$B/heat_omp" >> "$jobs"
    done
    for s in static "static,1" "dynamic,8" guided; do
        printf 'sched_%s\tOMP_NUM_THREADS=%d OMP_SCHEDULE=%s %s\n' \
            "$(echo "$s" | tr ',' '_')" "$CORES" "$s" "$B/heat_omp" >> "$jobs"
    done
    if [ -x $B/heat_mpi ]; then
        for p in 1 2 4 6 8; do
            [ "$p" -le "$CORES" ] && printf 'mpi_p%d\tmpirun --oversubscribe -np %d %s\n' "$p" "$p" "$B/heat_mpi" >> "$jobs"
        done
    fi
    if [ -x $B/heat_hybrid ]; then
        for combo in "1 8" "2 4" "4 2" "8 1"; do
            set -- $combo
            [ $(( $1 * $2 )) -le "$CORES" ] && \
                printf 'hyb_%dp%dt\tOMP_NUM_THREADS=%d mpirun --oversubscribe -np %d %s\n' \
                    "$1" "$2" "$2" "$1" "$B/heat_hybrid" >> "$jobs"
        done
    fi
    echo "grid sweep on $CFG: $(wc -l < "$jobs") configurations x $REPS passes"
    for pass in $(seq "$REPS"); do
        echo "  pass $pass of $REPS"
        while IFS=$'\t' read -r label cmd; do
            # </dev/null: mpirun reads stdin and would swallow the job list
            out=$(eval "$cmd --config '$CFG' --csv '$CSV' tag=$label" 2>/dev/null </dev/null)
            t=$(echo "$out" | awk '/total/{print $3}')
            printf '    %-16s %s s\n' "$label" "${t:-FAILED}"
        done < "$jobs"
    done
}

# ---- problem-size sweep: steps scaled so each size does about the same work
size_sweep() {
    local sizes="256 3000
512 800
1024 200
2048 50"
    avail() { awk '/MemAvailable/{printf "%d", $2/1024}' /proc/meminfo; }
    echo "problem-size sweep, $REPS repeats"
    while read -r N STEPS; do
        [ -z "$N" ] && continue
        local need=$(( N * N * 8 * 2 / 1048576 + N * N * 8 / 1048576 ))   # two grids + gather
        if [ "$need" -gt $(( $(avail) * 85 / 100 )) ]; then
            echo "  ${N}x${N}: skipped, needs ~${need} MiB"; continue
        fi
        echo "  ${N}x${N}, $STEPS steps"
        local src="0 0 $((N/8)) $((N/8)) 100.0"
        for rep in $(seq "$REPS"); do
            ./$B/heat_seq --config config/small.conf nx=$N ny=$N steps=$STEPS report_every=0 \
                source="$src" --csv "$CSV" tag=size_seq >/dev/null 2>&1 </dev/null
            OMP_NUM_THREADS=8 ./$B/heat_omp --config config/small.conf nx=$N ny=$N steps=$STEPS \
                report_every=0 source="$src" --csv "$CSV" tag=size_omp >/dev/null 2>&1 </dev/null
            if [ -x $B/heat_mpi ]; then
                mpirun --oversubscribe -np 4 ./$B/heat_mpi --config config/small.conf nx=$N ny=$N \
                    steps=$STEPS report_every=0 source="$src" --csv "$CSV" tag=size_mpi \
                    >/dev/null 2>&1 </dev/null
                OMP_NUM_THREADS=4 mpirun --oversubscribe -np 2 ./$B/heat_hybrid --config config/small.conf \
                    nx=$N ny=$N steps=$STEPS report_every=0 source="$src" --csv "$CSV" tag=size_hyb \
                    >/dev/null 2>&1 </dev/null
            fi
        done
    done <<< "$sizes"
}

case "$WHAT" in
    grid) grid_sweep ;;
    size) size_sweep ;;
    all)  grid_sweep; echo; size_sweep ;;
    *)    echo "usage: bench.sh [grid|size|all]"; exit 2 ;;
esac
echo
echo "done. Next: make analyse"
