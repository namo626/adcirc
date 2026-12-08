#!/usr/bin/env bash
# DG hot start check: an uninterrupted run (A) against a run hot-started
# from A's first hot start (B). B's output should match A's bitwise.
#
#   tests/dgcg/run_hotstart.sh CASE HSINC [NP_A] [NP_B] [FMT]
#
# A writes a hot start every HSINC steps (pick a multiple of NSPOOLGE so the
# records line up); B restarts from the first one (fort.67 + dg.67). NP_A/NP_B
# are rank counts (1 = serial adcirc). FMT is NHSTAR: 1 = binary (default),
# 5 = NetCDF4 (B uses IHOT = 567; metadata lines are appended to fort.15).
# Output in tests/dgcg/runs/hs_CASE_npA_npB_fFMT/{A,B}; then run
#   python3 tests/dgcg/compare_hotstart.py tests/dgcg/runs/hs_CASE_npA_npB_fFMT
set -u
here="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
repo="$(cd "$here/../.." && pwd)"
case=$1; inc=$2; npa=${3:-1}; npb=${4:-$npa}; fmt=${5:-1}
out=$repo/tests/dgcg/runs/hs_${case}_np${npa}_np${npb}_f${fmt}
rm -rf "$out"; mkdir -p "$out/A" "$out/B"
cp "$repo"/tests/dgcg/cases/"$case"/fort.* "$out/A/"
sed -i -E "s/^[0-9-]+ +[0-9]+( +! NHSTAR NHSINC)/$fmt $inc\1/" "$out/A/fort.15"
grep -q "^$fmt $inc .*NHSTAR" "$out/A/fort.15" || { echo "could not set NHSTAR"; exit 1; }
meta() { printf '%s\n' title institution source history references comments host CF contact "2000-01-01 00:00:00 UTC" >> "$1"; }
[ "$fmt" = 1 ] || meta "$out/A/fort.15"

run() { # dir np
  if [ "$2" = 1 ]; then
    (cd "$1" && ADCIRC_DG_MASSCHECK=1 "$repo/build/adcirc" > log.txt 2>&1)
  else
    (cd "$1" && "$repo/build/adcprep" --np "$2" --partmesh > prep.log 2>&1 &&
      "$repo/build/adcprep" --np "$2" --prepall >> prep.log 2>&1 &&
      ADCIRC_DG_MASSCHECK=1 ${MPIRUN:-mpirun} -np "$2" "$repo/build/padcirc" > log.txt 2>&1)
  fi
}

run "$out/A" "$npa"; echo "A exit $?"
echo "hot start files in A: $(cd "$out/A" && ls fort.6[78]* dg.6[78]* PE0000/fort.6[78]* PE0000/dg.6[78]* 2>/dev/null | tr '\n' ' ')"
cp "$repo"/tests/dgcg/cases/"$case"/fort.* "$out/B/"
cp "$out/A/dg.67" "$out/B/"
if [ "$fmt" = 1 ]; then
  ihot=67
  if [ "$npa" = 1 ]; then cp "$out/A/fort.67" "$out/B/"; else cp "$out/A/PE0000/fort.67" "$out/B/"; fi
else
  ihot=$((fmt * 100 + 67)); cp "$out/A/fort.67.nc" "$out/B/"
fi
sed -i -E "s/^[0-9]+( +! IHOT)/$ihot\1/" "$out/B/fort.15"
[ "$fmt" = 1 ] || meta "$out/B/fort.15"
run "$out/B" "$npb"; echo "B exit $?"
grep -h 'DG hot start\|WARNING: DG' "$out/B/log.txt" | head -5
