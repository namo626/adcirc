#!/usr/bin/env bash
# Extend the shinnecock RK search past dt=4 and find GWCE's limit (0.5 day).
wt="$(cd "$(dirname "${BASH_SOURCE[0]}")/../../.." && pwd)"
export PERF_OUT=${PERF_OUT:-$wt/tests/dgcg/runs/perf_rk}
R=$wt/tests/dgcg/perf/run_one.sh
chain() { # rk core dt...
  local rk=$1 core=$2; shift 2
  for dt in "$@"; do
    OUTINT=3600 ADCIRC_DG_RK=$rk bash "$R" shinnecock 4 "$dt" 0.5 "rk${rk/,/}_dt$dt" "$core"
    tail -1 "$PERF_OUT/results.tsv" | grep -qP '\t0\tok' || break
  done
}
gchain() { # core dt...
  local core=$1; shift
  for dt in "$@"; do
    OUTINT=3600 bash "$R" shinnecock 0 "$dt" 0.5 "gwce_dt$dt" "$core"
    tail -1 "$PERF_OUT/results.tsv" | grep -qP '\t0\tok' || break
  done
}
chain 3,2 1 5 6 8 &
chain 4,2 2 5 6 8 &
chain 4,3 3 5 6 8 &
chain 5,2 4 5 6 8 &
chain 5,3 5 5 6 8 &
chain 6,3 6 3 4 5 6 8 &
chain 8,2 13 3 4 5 6 8 &
chain 6,2 14 3 4 5 6 8 &
chain 5,4 15 2 3 4 5 6 8 &
gchain 16 3 4 5 6 8 10 12 &
wait
