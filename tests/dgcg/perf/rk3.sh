#!/usr/bin/env bash
# bowl and beach_fric with the stage-scaled mass check (build2, ADCIRC_DG_STAGECHECK=1)
wt="$(cd "$(dirname "${BASH_SOURCE[0]}")/../../.." && pwd)"
export PERF_OUT=${PERF_OUT:-$wt/tests/dgcg/runs/perf_rk_sc}
export ADCIRC=$wt/build2/adcirc ADCIRC_DG_STAGECHECK=1
mkdir -p $PERF_OUT
R=$wt/tests/dgcg/perf/run_one.sh
chain() { # case rnday rk core dt...
  local case=$1 rnday=$2 rk=$3 core=$4; shift 4
  for dt in "$@"; do
    ADCIRC_DG_RK=$rk bash "$R" $case 4 "$dt" "$rnday" "rk${rk/,/}_dt$dt" "$core"
    tail -1 "$PERF_OUT/results.tsv" | grep -qP '\t0\tok' || break
  done
}
B=0.0410446572
chain bowl $B 3,2 7 4 5 6 8 &
chain bowl $B 4,2 8 4 5 6 8 &
chain bowl $B 5,2 9 4 5 6 8 &
chain bowl $B 6,2 10 4 5 6 8 &
chain bowl $B 8,2 11 4 5 6 8 10 12 &
(chain beach_fric 0.5 3,2 17 15.64 19.55 23.46; chain beach_fric 0.5 4,2 17 19.55 23.46 31.28) &
(chain beach_fric 0.5 5,2 18 23.46 31.28 39.1; chain beach_fric 0.5 6,2 18 19.55 23.46 31.28 39.1) &
(chain beach_fric 0.5 8,2 19 19.55 23.46 31.28 39.1 46.92) &
wait
