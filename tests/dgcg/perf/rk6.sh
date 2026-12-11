#!/usr/bin/env bash
# bowl with output every 240 s (so the Thacker error compares the same times
# at every dt), stage check on, after the review fixes
wt="$(cd "$(dirname "${BASH_SOURCE[0]}")/../../.." && pwd)"
export PERF_OUT=${PERF_OUT:-$wt/tests/dgcg/runs/perf_rk6}
mkdir -p "$PERF_OUT"
rm -f "$PERF_OUT/results.tsv"
R=$wt/tests/dgcg/perf/run_one.sh
B=0.0410446572
run() { # rk dt core
  ADCIRC_DG_STAGECHECK=1 OUTINT=240 ADCIRC_DG_RK=$1 bash "$R" bowl 4 "$2" $B "rk${1/,/}_dt$2_sc" "$3"
}
(run 1,1 2 1; run 1,1 3 1; run 1,1 4 1) &
(run 1,1 5 2; run 3,3 6 2) &
(run 4,2 8 3; run 4,2 10 3; run 4,2 12 3) &
(run 8,2 12 4; run 8,2 16 4; run 8,2 20 4) &
wait
