#!/usr/bin/env bash
# DG-CG (IM=4) vs GWCE (IM=0) serial timing. Needs build/adcirc and
# `python3 tests/dgcg/gen_cases.py; python3 tests/dgcg/gen_cases.py bowl --dx 50`.
# CORES (default "7 8 10 11") lists the cores for the job queues; pick idle
# physical cores. Results go to $PERF_OUT/results.tsv (default tests/dgcg/runs/perf).
here="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
repo="$(cd "$here/../../.." && pwd)"
export PERF_OUT="${PERF_OUT:-$repo/tests/dgcg/runs/perf}"
mkdir -p "$PERF_OUT"
rm -f "$PERF_OUT/results.tsv"
read -r -a cores <<< "${CORES:-7 8 10 11}"
nq=${#cores[@]}
jobs=()
for rep in 1 2 3; do
  # case im dt rnday label
  jobs+=("bowl 4 2.0 0.0410446572 dg_r$rep"           "bowl 0 2.0 0.0410446572 gwce_r$rep")
  jobs+=("bowl_dx50 4 1.0 0.0410446572 dg_r$rep"      "bowl_dx50 0 1.0 0.0410446572 gwce_r$rep")
  jobs+=("lake_at_rest 4 1.596 0.0416666667 dg_r$rep" "lake_at_rest 0 1.596 0.0416666667 gwce_r$rep")
  jobs+=("beach_fric 4 3.91 0.5 dg_r$rep"             "beach_fric 0 3.91 0.5 gwce_r$rep")
  jobs+=("shinnecock 4 0.5 0.125 dg_r$rep"            "shinnecock 0 0.5 0.125 gwce_r$rep")
done
# GWCE at larger time steps (time to solution), one repeat each
jobs+=("shinnecock 0 3.0 0.125 gwce_dt3.0")
for f in 2 4; do
  jobs+=("bowl 0 $(python3 -c "print(2.0*$f)") 0.0410446572 gwce_x$f")
  jobs+=("bowl_dx50 0 $(python3 -c "print(1.0*$f)") 0.0410446572 gwce_x$f")
  jobs+=("lake_at_rest 0 $(python3 -c "print(1.596*$f)") 0.0416666667 gwce_x$f")
  jobs+=("beach_fric 0 $(python3 -c "print(3.91*$f)") 0.5 gwce_x$f")
done
for ((q = 0; q < nq; q++)); do
  (
    for ((i = q; i < ${#jobs[@]}; i += nq)); do
      set -- ${jobs[$i]}
      bash "$here/run_one.sh" "$1" "$2" "$3" "$4" "$5" "${cores[$q]}"
    done
  ) &
done
wait
sort -k2,2 -k1,1 "$PERF_OUT/results.tsv"
