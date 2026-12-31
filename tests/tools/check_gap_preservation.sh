#!/usr/bin/env bash
# SPDX-License-Identifier: GPL-3.0-or-later
# Usage: TESSERA_GAP_THREADS=32 tests/tools/check_gap_preservation.sh build-of14
set -eo pipefail
export VIEW=$(realpath "${1:?Supply a Tessera build directory}")
root=$(cd "$(dirname "$0")" && pwd)
source "$(cat "$VIEW/openfoam_bashrc")" >/dev/null 2>&1 || :
: "${WM_PROJECT_DIR:?Could not load OpenFOAM}"
export LD_LIBRARY_PATH="$VIEW/lib:$LD_LIBRARY_PATH" OMP_DYNAMIC=false
scratch=$(mktemp -d)
trap 'rm -rf -- "$scratch"' EXIT
cp "$root/gap_preservation/gapTest.C" "$scratch/"
mkdir "$scratch/Make"
cp "$root/refill/Make/options" "$scratch/Make/"
printf 'gapTest.C\n\nEXE = $(PWD)/gapTest\n' > "$scratch/Make/files"
cd "$scratch"
wmake >build.log 2>&1 || { tail -30 build.log; exit 1; }
team=${TESSERA_GAP_THREADS:-4}
[[ "$team" =~ ^[1-9][0-9]*$ ]]
python3 -B "$root/gap_preservation/walk.py"
OMP_NUM_THREADS=1 OMP_THREAD_LIMIT=1 ./gapTest >serial.log
OMP_NUM_THREADS=$team OMP_THREAD_LIMIT=$team ./gapTest >parallel.log
grep '^distance ' serial.log >serial.dist
grep '^distance ' parallel.log >parallel.dist
expect=4096
if [[ -n "${TESSERA_GAP_BENCH:-}" ]]; then expect=262144; fi
test "$(wc -l <serial.dist)" -eq "$expect"
cmp serial.dist parallel.dist
