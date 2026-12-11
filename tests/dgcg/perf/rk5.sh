#!/usr/bin/env bash
# RK search after the review fixes: stage-time boundary forcing, input
# validation, and (ADCIRC_DG_STAGECHECK=1) the per-stage mean-depth check
# instead of the per-edge heuristic. Rows with label suffix _sc use the stage
# check; the others use the default per-edge check.
wt="$(cd "$(dirname "${BASH_SOURCE[0]}")/../../.." && pwd)"
export PERF_OUT=${PERF_OUT:-$wt/tests/dgcg/runs/perf_rk5}
mkdir -p "$PERF_OUT"
rm -f "$PERF_OUT/results.tsv"
R=$wt/tests/dgcg/perf/run_one.sh
B=0.0410446572
chain() { # sc(0|1) case rnday outint rk core dt...
  local sc=$1 case=$2 rnday=$3 outint=$4 rk=$5 core=$6 sfx=; shift 6
  [[ $sc == 1 ]] && sfx=_sc
  [[ $outint == - ]] && outint=
  for dt in "$@"; do
    ADCIRC_DG_STAGECHECK=$sc OUTINT=$outint ADCIRC_DG_RK=$rk \
      bash "$R" "$case" 4 "$dt" "$rnday" "rk${rk/,/}_dt$dt$sfx" "$core"
    tail -1 "$PERF_OUT/results.tsv" | grep -qP '\t0\tok' || break
  done
}
# shinnecock, 0.5 day; reference = Euler dt 0.5 (default check)
chain 0 shinnecock 0.5 3600 1,1 1 0.5 &
chain 1 shinnecock 0.5 3600 1,1 2 1.5 2 2.5 3 4 &
chain 1 shinnecock 0.5 3600 3,3 3 2.5 3 4 5 6 &
chain 1 shinnecock 0.5 3600 4,2 4 4 5 6 8 &
chain 1 shinnecock 0.5 3600 5,2 5 5 6 8 10 &
chain 1 shinnecock 0.5 3600 6,2 6 6 8 10 &
chain 1 shinnecock 0.5 3600 8,2 13 8 10 12 &
chain 1 shinnecock 0.5 3600 5,3 14 4 5 6 8 &
chain 0 shinnecock 0.5 3600 5,2 15 6 8 &
(chain 0 shinnecock 0.5 3600 3,3 16 2.5 3
 chain 1 bowl $B - 1,1 16 3 4 5 6) &
# bowl, one period
(chain 1 bowl $B - 3,3 17 3 4 5 6 8
 chain 1 bowl $B - 4,2 17 6 8 10 12) &
(chain 1 bowl $B - 8,2 18 8 10 12 16 20
 chain 1 beach_fric 0.5 - 1,1 18 3.91 5.865 7.82 9.775) &
# beach_fric, 0.5 day; reference = Euler dt 3.91 (default check)
(chain 0 beach_fric 0.5 - 1,1 19 3.91
 chain 1 beach_fric 0.5 - 3,3 19 7.82 9.775 11.73 15.64
 chain 1 beach_fric 0.5 - 4,2 19 15.64 19.55 23.46) &
(chain 1 beach_fric 0.5 - 6,2 20 23.46 31.28 39.1
 chain 1 beach_fric 0.5 - 8,2 20 31.28 39.1 46.92) &
wait
