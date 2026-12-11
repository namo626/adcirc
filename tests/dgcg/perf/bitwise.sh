#!/usr/bin/env bash
# bitwise.sh BIN_A BIN_B: run a set of DG cases (shortened) with two serial
# binaries and compare fort.61/63/64 byte for byte. Run dirs under
# $BW_OUT (default tests/dgcg/runs/bitwise). Cores from CORES (default 1-12).
# Exit status 1 if any output differs or any run failed.
wt="$(cd "$(dirname "${BASH_SOURCE[0]}")/../../.." && pwd)"
out=${BW_OUT:-$wt/tests/dgcg/runs/bitwise}
a=$1; b=$2
read -r -a cores <<< "${CORES:-1 2 3 4 5 6 7 8 9 10 11 13}"
# case IM DT RNDAY OUTINT (- keeps the case's output interval)
cases=(
  "bowl 4 2.0 0.0410446572 300"
  "beach_fric 4 3.91 0.25 -"
  "beach 4 3.91 0.1 -"
  "lake_at_rest 4 1.596 0.0416666667 -"
  "shinnecock 4 1.5 0.0417 600"
  "rain_basin 5 1.457 0.0416666667 -"
  "rain_plane_stop 5 0.103 0.0607532753 -"
  "annulus 4 174.65625 1.0 -"
)
mkdir -p "$out"
q=0
for c in "${cases[@]}"; do
  read -r name im dt rnday oi <<< "$c"
  for tag in A B; do
    bin=$a; [[ $tag == B ]] && bin=$b
    rd=$out/${name}_$tag
    (python3 "$wt/tests/dgcg/perf/prep.py" "$wt/tests/dgcg/cases/$name" "$rd" "$im" "$dt" "$rnday" ${oi/#-/} &&
      cd "$rd" && taskset -c "${cores[$((q % ${#cores[@]}))]}" "$bin" > log.txt 2>&1) &
    q=$((q + 1))
    if (( q % ${#cores[@]} == 0 )); then wait; fi
  done
done
wait
bad=0
for c in "${cases[@]}"; do
  read -r name _ <<< "$c"
  ra=$out/${name}_A; rb=$out/${name}_B
  st=same
  for r in "$ra" "$rb"; do
    grep -q "terminating normally" "$r/log.txt" || { st="FAILED ($(basename "$r"))"; }
  done
  if [[ $st == same ]]; then
    for f in fort.61 fort.63 fort.64; do
      [[ -f $ra/$f ]] || continue
      cmp -s "$ra/$f" "$rb/$f" || st="DIFF $f"
    done
  fi
  [[ $st == same ]] || bad=1
  printf '%-18s %s\n' "$name" "$st"
done
exit $bad
