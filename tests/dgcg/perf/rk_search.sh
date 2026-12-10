#!/usr/bin/env bash
# Largest stable DG time step for each SSP RK scheme (ADCIRC_DG_RK).
# For each case and scheme, run dt = m * base_dt for increasing m until the
# first failure. Chains run in parallel, one per core from CORES.
#   CORES="1 2 3 4 5 6 13 14 15 16 17 18" tests/dgcg/perf/rk_search.sh
here="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
repo="$(cd "$here/../../.." && pwd)"
export PERF_OUT="${PERF_OUT:-$repo/tests/dgcg/runs/perf_rk}"
mkdir -p "$PERF_OUT"
rm -f "$PERF_OUT/results.tsv"
read -r -a cores <<< "${CORES:-1 2 3 4 5 6 13 14 15 16 17 18}"
schemes=(${SCHEMES:-1,1 2,2 3,2 4,2 5,2 3,3 4,3 5,3})
mults=(${MULTS:-1 1.5 2 2.5 3 4 5 6 8})
# case base_dt rnday outint(s; empty = keep fort.15)
cases=("shinnecock 0.5 0.5 3600" "bowl 2.0 0.0410446572 ''" "beach_fric 3.91 0.5 ''")
chains=()
for c in "${cases[@]}"; do
  for s in "${schemes[@]}"; do chains+=("$c $s"); done
done
chain() {
  local case=$1 base=$2 rnday=$3 outint=$4 rk=$5 core=$6 m dt
  [[ $outint == "''" ]] && outint=
  for m in "${mults[@]}"; do
    dt=$(python3 -c "print(round($base*$m, 6))")
    OUTINT=$outint ADCIRC_DG_RK=$rk bash "$here/run_one.sh" "$case" 4 "$dt" "$rnday" "rk${rk/,/}_x$m" "$core"
    tail -1 "$PERF_OUT/results.tsv" | grep -qP '\t0\tok' || break
  done
}
nq=${#cores[@]}
for ((q = 0; q < nq; q++)); do
  (
    for ((i = q; i < ${#chains[@]}; i += nq)); do
      chain ${chains[$i]} "${cores[$q]}"
    done
  ) &
done
wait
sort -k2,2 -k10,10 -k4,4n "$PERF_OUT/results.tsv"
