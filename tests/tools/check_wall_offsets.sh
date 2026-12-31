#!/usr/bin/env bash
# SPDX-License-Identifier: GPL-3.0-or-later
set -eo pipefail
export VIEW=$(realpath "${1:?Supply a Tessera build directory}")
root=$(cd "$(dirname "$0")" && pwd)
source "$(cat "$VIEW/openfoam_bashrc")" >/dev/null 2>&1 || :
: "${WM_PROJECT_DIR:?Could not load OpenFOAM}"
export LD_LIBRARY_PATH="$VIEW/lib:$LD_LIBRARY_PATH" OMP_NUM_THREADS=1 OMP_THREAD_LIMIT=1
scratch=$(mktemp -d)
trap 'rm -rf -- "$scratch"' EXIT
cp "$root/wall_offsets/offsetTest.C" "$scratch/"
mkdir "$scratch/Make"
cp "$root/refill/Make/options" "$scratch/Make/"
printf 'offsetTest.C\n\nEXE = $(PWD)/offsetTest\n' > "$scratch/Make/files"
cd "$scratch"
wmake >build.log 2>&1 || { tail -30 build.log; exit 1; }
python3 "$root/wall_offsets/panel.py"
./offsetTest
