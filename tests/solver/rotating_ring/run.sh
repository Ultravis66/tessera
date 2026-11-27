#!/bin/bash
# SPDX-License-Identifier: GPL-3.0-or-later
# Null test of the rotating-frame density-based solver (shockFluidMRF): a ring duct (hub 0.19 m, casing 0.25 m,
# 0.16 m long, 92,160 structured cells from blockMesh, no blades, slip walls) with uniform axial inflow at given
# total conditions, in a frame turning at 1800 rad/s (Rotor 37's speed: the frame moves at 340 to 450 m/s,
# faster than sound). The exact answer is uniform axial flow whatever the frame speed.
#
#   tests/solver/rotating_ring/run.sh [processes, default 8] [work directory]
#   OPENFOAM_VERSION=14 tests/solver/rotating_ring/run.sh ...    under OpenFOAM 14 (default 13)
#
# About 7 minutes on 8 cores (IMPLICIT=1: the implicit step, about 2 minutes). Builds the add-on libraries first if
# they are missing.
set -e
HERE=$(cd "$(dirname "$(readlink -f "$0")")" && pwd)
ROOT=$(cd "$HERE/../../.." && pwd)
N=${1:-8}; W=${2:-$ROOT/work/solver_tests/rotating_ring}
LIBS=${OF_MODELS:-$ROOT/work/of_models}
export OPENFOAM_BASHRC=${OPENFOAM_BASHRC:-/opt/openfoam${OPENFOAM_VERSION:-13}/etc/bashrc}
source "$OPENFOAM_BASHRC" >/dev/null 2>&1 || true
L="$LIBS/lib-of$WM_PROJECT_VERSION"
[ -f "$L/libshockFluidMRF.so" ] || "$ROOT/tools/solver/openfoam/build.sh" "$LIBS"
export LD_LIBRARY_PATH="$L:$LD_LIBRARY_PATH"
rm -rf "$W"; mkdir -p "$(dirname "$W")"; cp -r "$HERE/case" "$W"; cd "$W"
sed -i "s/^\(numberOfSubdomains\s\+\)[0-9]\+;/\1$N;/" system/decomposeParDict
# IMPLICIT=1: the implicit step at a Courant number of 5 (one stage, 1500 steps) instead of the explicit two-stage one
if [ "${IMPLICIT:-0}" = 1 ]; then
    python3 - <<'PY'
import re
s = open('system/fvSolution').read()
s = re.sub(r'PIMPLE\s*\{[^}]*\}', 'PIMPLE\n{\n    implicit        yes;\n    nOuterCorrectors 1;\n    maxCo           5;\n    rDeltaTSmoothingCoeff 0.5;\n    maxDeltaT       1;\n}', s)
open('system/fvSolution', 'w').write(s)
s = open('system/controlDict').read()
s = re.sub(r'(\nendTime\s+)\d+;', r'\g<1>1500;', s); s = re.sub(r'(\nwriteInterval\s+)\d+;', r'\g<1>1500;', s, count=1)
open('system/controlDict', 'w').write(s)
PY
fi
blockMesh > log.blockMesh 2>&1
decomposePar -force > log.decomposePar 2>&1
MPI="mpirun -np $N"; [ "$(id -u)" = 0 ] && MPI="mpirun --allow-run-as-root -np $N"
$MPI foamRun -parallel > log.foamRun 2>&1 || { echo "solver stopped; see $W/log.foamRun"; exit 1; }
reconstructPar -latestTime > log.reconstructPar 2>&1
python3 "$HERE/check.py" "$W"
