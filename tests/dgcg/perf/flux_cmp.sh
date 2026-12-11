#!/usr/bin/env bash
# flux_cmp.sh: run the dgcg cases with each interior-edge flux
# (ADCIRC_DG_FLUX=llf|llf_elem|upwind), mass check and DG timers on, 12 at a
# time on the cores in CORES. Run dirs and results.tsv in $PERF_OUT (default
# tests/dgcg/runs/perf_flux); summarize with flux_summary.py PERF_OUT.
wt="$(cd "$(dirname "${BASH_SOURCE[0]}")/../../.." && pwd)"
export PERF_OUT=${PERF_OUT:-$wt/tests/dgcg/runs/perf_flux}
mkdir -p "$PERF_OUT"
rm -f "$PERF_OUT/results.tsv"
read -r -a cores <<< "${CORES:-1 2 3 4 5 6 7 8 9 10 11 13}"
# case dt rnday outint(- = case default) label-suffix
runs=(
  "bowl 2.0 0.0410446572 240 dt2"
  "bowl 3.0 0.0410446572 240 dt3"
  "lake_at_rest 1.596 0.0416666667 - dt1.596"
  "beach_fric 3.91 0.5 - dt3.91"
  "shinnecock 1.5 0.5 3600 dt1.5"
  "shinnecock 2.0 0.5 3600 dt2"
  "rain_basin 1.457 0.0416666667 - dt1.457"
  "rain_plane_stop 0.103 0.0607532753 - dt0.103"
  "annulus 174.65625 3.105 - dt174.65625"
  "bowl_dx50 1.0 0.01 - dt1"
)
jobs=()
for r in "${runs[@]}"; do
  for f in llf llf_elem upwind; do jobs+=("$r $f"); done
done
im_of() { case $1 in rain_*) echo 5 ;; *) echo 4 ;; esac; }
q=0
for j in "${jobs[@]}"; do
  read -r c dt rnday oi suf f <<< "$j"
  core=${cores[$((q % ${#cores[@]}))]}
  (
    export ADCIRC_DG_FLUX=$f ADCIRC_DG_MASSCHECK=1 ADCIRC_DG_TIMERS=1
    [[ $oi != - ]] && export OUTINT=$oi
    bash "$wt/tests/dgcg/perf/run_one.sh" "$c" "$(im_of "$c")" "$dt" "$rnday" "${f}_$suf" "$core"
  ) &
  q=$((q + 1))
  (( q % ${#cores[@]} == 0 )) && wait
done
wait
