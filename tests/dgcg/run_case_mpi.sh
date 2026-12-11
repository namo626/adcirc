#!/usr/bin/env bash
# Run one DG-CG test case in parallel (adcprep + padcirc), then summarize it.
#
#   tests/dgcg/run_case_mpi.sh NP CASE [RUNDIR]
#
# NP is the number of MPI ranks. CASE is as for run_case.sh. RUNDIR defaults
# to tests/dgcg/runs/<case name>_np<NP> and is recreated. The mass-balance
# diagnostic is on (&dgControl massCheck, as in run_case.sh; DG_CONTROL adds
# options). Binaries default to build/{adcprep,padcirc}; override with
# ADCPREP=... and PADCIRC=...; MPIRUN defaults to mpirun.
set -euo pipefail

here="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
repo="$(cd "$here/../.." && pwd)"
np="${1:?usage: run_case_mpi.sh NP CASE [RUNDIR]}"
case_arg="${2:?usage: run_case_mpi.sh NP CASE [RUNDIR]}"
if [[ -d "$case_arg" ]]; then
  case_dir="$(cd "$case_arg" && pwd)"
else
  case_dir="$here/cases/$case_arg"
fi
[[ -f "$case_dir/fort.14" ]] || { echo "no fort.14 in $case_dir (run gen_cases.py?)" >&2; exit 1; }
name="$(basename "$case_dir")"
run_dir="${3:-$here/runs/${name}_np${np}}"
adcprep="${ADCPREP:-$repo/build/adcprep}"
padcirc="${PADCIRC:-$repo/build/padcirc}"
read -ra mpirun <<< "${MPIRUN:-mpirun}"  # may include options, e.g. "mpirun --oversubscribe"

rm -rf "$run_dir"
mkdir -p "$run_dir"
cp "$case_dir"/fort.1[345] "$run_dir"/ 2>/dev/null || true
# Options go in the &dgControl namelist: unless the case's fort.15 has its
# own, append one with the mass-balance check on, plus any options in
# DG_CONTROL (e.g. DG_CONTROL="traceNode=120, traceStart=3600").
if ! grep -qi '^ *&dgControl' "$run_dir/fort.15"; then
  [[ -z "$(tail -c1 "$run_dir/fort.15")" ]] || echo >> "$run_dir/fort.15"
  echo "&dgControl massCheck=.true.${DG_CONTROL:+, $DG_CONTROL} /" >> "$run_dir/fort.15"
fi

echo "running $name on $np ranks in $run_dir"
start=$(date +%s)
set +e
(
  cd "$run_dir" &&
  "$adcprep" --np "$np" --partmesh > adcprep.log 2>&1 &&
  "$adcprep" --np "$np" --prepall >> adcprep.log 2>&1 &&
  "${mpirun[@]}" -np "$np" "$padcirc" > log.txt 2>&1
)
status=$?
set -e
echo "exit status $status, $(( $(date +%s) - start )) s"
python3 "$here/analyze.py" "$run_dir"
