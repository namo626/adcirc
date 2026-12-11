#!/usr/bin/env bash
# time_bins.sh TAG BIN [BIN ...]: run bowl_dx50 and shinnecock with each
# binary (ADCIRC_DG_TIMERS=1), pinned to separate cores, REPS times (default 3).
# Run dirs: $PERF_OUT/<case>_<TAG>_<binname>_r<rep>. Prints the DG timer table.
wt="$(cd "$(dirname "${BASH_SOURCE[0]}")/../../.." && pwd)"
export PERF_OUT=${PERF_OUT:-$wt/tests/dgcg/runs/perf_vec}
mkdir -p "$PERF_OUT"
tag=$1; shift
read -r -a cores <<< "${CORES:-1 2 3 4 5 6 7 8 9 10 11 13}"
reps=${REPS:-3}
export ADCIRC_DG_TIMERS=1
# Repetition r of every binary runs at the same time (2*nbin runs), so the
# binaries see the same machine load; needs 2*nbin cores in CORES.
(( ${#cores[@]} >= 2 * $# )) || { echo "need $((2 * $#)) cores in CORES" >&2; exit 1; }
for ((r = 1; r <= reps; r++)); do
  q=0
  for bin in "$@"; do
    b=$(basename "$bin")
    ADCIRC=$bin bash "$wt/tests/dgcg/perf/run_one.sh" bowl_dx50 4 1.0 0.01 "${tag}_${b}_r$r" "${cores[$q]}" &
    q=$((q + 1))
    ADCIRC=$bin OUTINT=3600 bash "$wt/tests/dgcg/perf/run_one.sh" shinnecock 4 1.5 0.0417 "${tag}_${b}_r$r" "${cores[$q]}" &
    q=$((q + 1))
  done
  wait
done
for d in "$PERF_OUT"/*_"$tag"_*; do
  echo "== $(basename "$d")  wall $(grep -P "\t${tag}_" "$PERF_OUT/results.tsv" | awk -v n="$(basename "$d")" -F'\t' '$2"_"$1==n {print $7}')"
  sed -n '/DG timers/,/DG total/p' "$d/log.txt"
done
