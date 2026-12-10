#!/usr/bin/env bash
# Run one DG-CG test case in serial with the mass-balance diagnostic on, then
# summarize it.
#
#   tests/dgcg/run_case.sh CASE [RUNDIR]
#
# CASE is a directory name under tests/dgcg/cases (e.g. bowl, lake_at_rest)
# or a path to a directory with fort.14/fort.15[/fort.13]. RUNDIR defaults to
# tests/dgcg/runs/<case name> and is recreated. Extra environment variables
# (e.g. ADCIRC_DG_JUMPALL=1) pass through. ADCIRC defaults to build/adcirc;
# override with ADCIRC=/path/to/adcirc.
set -euo pipefail

here="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
repo="$(cd "$here/../.." && pwd)"
case_arg="${1:?usage: run_case.sh CASE [RUNDIR]}"
if [[ -d "$case_arg" ]]; then
  case_dir="$(cd "$case_arg" && pwd)"
else
  case_dir="$here/cases/$case_arg"
fi
[[ -f "$case_dir/fort.14" ]] || { echo "no fort.14 in $case_dir (run gen_cases.py?)" >&2; exit 1; }
name="$(basename "$case_dir")"
run_dir="${2:-$here/runs/$name}"
adcirc="${ADCIRC:-$repo/build/adcirc}"

rm -rf "$run_dir"
mkdir -p "$run_dir"
cp "$case_dir"/fort.1[345] "$case_dir"/fort.2[0-9]* "$run_dir"/ 2>/dev/null || true  # mesh, control, met forcing

echo "running $name in $run_dir"
start=$(date +%s)
set +e
(cd "$run_dir" && ADCIRC_DG_MASSCHECK=1 "$adcirc" > log.txt 2>&1)
status=$?
set -e
echo "adcirc exit status $status, $(( $(date +%s) - start )) s"
python3 "$here/analyze.py" "$run_dir"
