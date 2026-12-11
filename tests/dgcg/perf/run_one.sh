#!/usr/bin/env bash
# run_one.sh CASE IM DT RNDAY LABEL CORE
# Copy tests/dgcg/cases/CASE, set IM/DT/RNDAY, run serial adcirc pinned to CORE
# (no mass check), and append a row to $PERF_OUT/results.tsv:
#   label case im dt rnday nsteps wall_s exit note
# ADCIRC defaults to build/adcirc; PERF_OUT defaults to tests/dgcg/runs/perf.
here="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
repo="$(cd "$here/../../.." && pwd)"
adcirc="${ADCIRC:-$repo/build/adcirc}"
out="${PERF_OUT:-$repo/tests/dgcg/runs/perf}"
case=$1; im=$2; dt=$3; rnday=$4; label=$5; core=$6
rd="$out/${case}_${label}"
# OUTINT (seconds, optional) sets the fort.63/64 output interval
python3 "$here/prep.py" "$repo/tests/dgcg/cases/$case" "$rd" "$im" "$dt" "$rnday" $OUTINT || exit 1
cd "$rd" || exit 1
start=$(date +%s.%N)
taskset -c "$core" "$adcirc" > log.txt 2>&1
ec=$?
end=$(date +%s.%N)
wall=$(python3 -c "print($end - $start)")
nsteps=$(python3 -c "print(round($rnday*86400/$dt))")
note=ok
pat="fatal error|[^a-z]nan|abort|exceed|unstable|negative depth|negative mean depth|mass violation"
grep -iE "$pat" log.txt | grep -qvi nonfatal && note=$(grep -iE "$pat" log.txt | grep -vi nonfatal | head -1 | tr -s ' \t' ' ' | cut -c1-80)
grep -qi "nonfatal" log.txt && note="$note (nonfatal input warning)"
grep -q "^ *ADCIRC terminating normally\|ADCIRC_Final: ADCIRC terminating normally" log.txt || { [[ $note == ok* ]] && note="did not finish"; }
printf '%s\t%s\t%s\t%s\t%s\t%s\t%.2f\t%s\t%s\t%s\n' "$label" "$case" "$im" "$dt" "$rnday" "$nsteps" "$wall" "$ec" "$note" "${ADCIRC_DG_RK:-1,1}" >> "$out/results.tsv"
