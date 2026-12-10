#!/usr/bin/env bash
# Correctness check: every parallel version must reproduce the sequential
# output exactly, byte for byte. Run by `make verify`.
#
# A check passes only if its run (1) exits with status 0, (2) writes a dump
# during that run, and (3) that dump matches the sequential reference exactly.
# Each run's dump is deleted first, so a crashed run cannot pass on an old dump.
set -u
cd "$(dirname "$0")/.."
CFG=${CFG:-config/small.conf}
B=bin
REF=out/v_seq.bin
RUN=out/v_run.bin
mkdir -p out
pass=0; fail=0; skip=0
ok()   { printf '  PASS  %s\n' "$1"; pass=$((pass+1)); }
bad()  { printf '  FAIL  %s\n' "$1"; fail=$((fail+1)); }
skip() { printf '  SKIP  %s\n' "$1"; skip=$((skip+1)); }

# check LABEL COMMAND...  -- run COMMAND (which writes $RUN), compare with $REF
check() {
    local label=$1; shift
    rm -f "$RUN"
    if ! "$@" >/dev/null 2>&1; then bad "$label  (run exited with an error)"; return; fi
    if [ ! -f "$RUN" ]; then bad "$label  (run wrote no dump)"; return; fi
    if $B/compare "$REF" "$RUN" >/dev/null; then ok "$label"
    else bad "$label"; $B/compare "$REF" "$RUN" | sed 's/^/        /'; fi
}

echo "Verification against the sequential solver, grid from $CFG"
echo
rm -f "$REF"
$B/heat_seq --config "$CFG" --dump "$REF" >/dev/null || { echo "sequential run failed"; exit 1; }

echo "OpenMP, thread counts"
for t in 1 2 4 8; do
    check "$t thread(s)" env OMP_NUM_THREADS=$t $B/heat_omp --config "$CFG" --dump "$RUN"
done
echo "OpenMP, schedules (8 threads)"
for s in static dynamic,8 guided; do
    check "schedule $s" env OMP_NUM_THREADS=8 OMP_SCHEDULE=$s $B/heat_omp --config "$CFG" --dump "$RUN"
done
if [ -x $B/heat_mpi ]; then
    echo "MPI, process counts"
    # 3, 5 and 7 do not divide the grid evenly, so they test the leftover rows.
    for p in 1 2 3 4 5 7 8; do
        check "$p process(es)" mpirun --oversubscribe -np $p $B/heat_mpi --config "$CFG" --dump "$RUN"
    done
else
    skip "MPI: bin/heat_mpi is not built (7 checks)"
fi
if [ -x $B/heat_hybrid ]; then
    echo "Hybrid, processes x threads"
    for combo in "1 8" "2 4" "4 2" "8 1" "3 3"; do
        set -- $combo
        check "$1 process(es) x $2 thread(s)" env OMP_NUM_THREADS=$2 \
            mpirun --oversubscribe -np $1 $B/heat_hybrid --config "$CFG" --dump "$RUN"
    done
else
    skip "Hybrid: bin/heat_hybrid is not built (5 checks)"
fi

echo
echo "$pass passed, $fail failed, $skip skipped"
rm -f "$REF" "$RUN"
exit $((fail > 0))
