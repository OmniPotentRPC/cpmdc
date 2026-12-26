#!/usr/bin/env bash
# Run the pytest files that the opencpmd-embed job does not run against an
# OpenCPMD build, several files side by side, and fail when a test skips for
# a reason that is not listed below.
#
# usage: run_opencpmd_pytest.sh BUILD_DIR LOG_DIR [JOBS]
set -euo pipefail

build=$(realpath "$1")
mkdir -p "$2"
logs=$(realpath "$2")
jobs=${3:-3}
cd "$(dirname "$0")/../.."

# opencpmd-embed runs the first six. The LAMMPS files need rgpot.lammps and
# LAMMPS, and test_installed.py an installed package.
elsewhere='test_(ase_conformance|lammps_conventions|cold_start|session|free_energy_opencpmd|external_charges|lammps|lammps_[a-z_]+|installed)\.py$'
# Files that take long come first, so that the last ones do not wait for them.
slow=(ase_calculator ipi_c_driver gromacs_opencpmd ipi_driver gromacs_links gromacs)
slow=("${slow[@]/#/tests/python/test_}")
slow=("${slow[@]/%/.py}")
mapfile -t files < <(
  printf '%s\n' "${slow[@]}"
  printf '%s\n' tests/python/test_*.py | grep -Ev "$elsewhere" | grep -Fxv -f <(printf '%s\n' "${slow[@]}")
)

# The environment that Meson gives python-pytest, so that both stay the same.
while IFS= read -r -d '' setting; do
  export "${setting?}"
done < <(meson introspect "$build" --tests | python3 -c '
import json, sys
env = next(t["env"] for t in json.load(sys.stdin) if t["name"] == "python-pytest")
sys.stdout.write("".join(f"{k}={v}\0" for k, v in env.items()))')

run_file() {
  local name status=0 summary
  name=$(basename "$1" .py)
  python -m pytest -q -rs --durations=5 -p no:cacheprovider "$1" > "$2/$name.log" 2>&1 || status=$?
  # 5: every test of the file belongs to the reference evaluator.
  if [ "$status" -eq 5 ]; then status=0; fi
  # OpenCPMD can end the process in the middle of a file, also with status 0.
  # Only pytest's own last line says that the file ran to its end; the output
  # of OpenCPMD can follow it.
  summary=$(grep -aE '^([0-9]+ (passed|skipped|deselected|failed)|no tests ran).* in [0-9.]+s' "$2/$name.log" | tail -n 1) || true
  if [ "$status" -eq 0 ] && [ -z "$summary" ]; then status=1; fi
  if [ "$status" -eq 0 ]; then
    echo "OK   $name: $summary"
  else
    echo "FAIL $name (exit $status)"
    cat "$2/$name.log"
  fi
  return "$status"
}
export -f run_file

failed=0
printf '%s\n' "${files[@]}" | xargs -P "$jobs" -I{} bash -c 'run_file "$1" "$2"' _ {} "$logs" || failed=1

allowed='no (MPI )?GROMACS: |test_gromacs_opencpmd\.py covers it|a separate OpenCPMD SCF|inside the SCF tolerance|the reference well is not$|OpenCPMD stores Hirshfeld charges|ASE v4 plugin API is not present'
if grep -ahE '^SKIPPED' "$logs"/*.log | grep -vE "$allowed"; then
  echo "tests skipped for a reason that run_opencpmd_pytest.sh does not list"
  failed=1
fi
exit "$failed"
