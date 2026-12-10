#!/usr/bin/env bash
# shinnecock (0.5 day) with the stage-scaled mass check (build2)
wt="$(cd "$(dirname "${BASH_SOURCE[0]}")/../../.." && pwd)"
export PERF_OUT=${PERF_OUT:-$wt/tests/dgcg/runs/perf_rk_sc}
export ADCIRC=$wt/build2/adcirc ADCIRC_DG_STAGECHECK=1 OUTINT=3600
R=$wt/tests/dgcg/perf/run_one.sh
chain() { # rk core dt...
  local rk=$1 core=$2; shift 2
  for dt in "$@"; do
    ADCIRC_DG_RK=$rk bash "$R" shinnecock 4 "$dt" 0.5 "rk${rk/,/}_dt$dt" "$core"
    tail -1 "$PERF_OUT/results.tsv" | grep -qP '\t0\tok' || break
  done
}
chain 3,2 1 5 6 8 &
chain 4,2 2 6 8 10 &
chain 5,2 3 8 10 12 &
chain 6,2 4 8 10 12 &
chain 8,2 5 8 10 12 15 &
chain 10,2 6 8 10 12 15 18 &
chain 12,2 13 10 12 15 18 24 &
chain 16,2 14 12 15 18 24 &
wait
