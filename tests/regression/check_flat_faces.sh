#!/bin/bash
# SPDX-License-Identifier: GPL-3.0-or-later
# Compile and run the test of flatFaces::fold (foldFlatFaces.C): faces squashed to a line and edges without length.
set -e

here=$(cd "$(dirname "$0")" && pwd)
build=$(cd "${1:?Usage: check_flat_faces.sh BUILD_DIR}" && pwd)
work=$(mktemp -d)
trap 'rm -rf -- "$work"' EXIT

source "$(cat "$build/openfoam_bashrc")" >/dev/null 2>&1 || true
export LD_LIBRARY_PATH="$build/lib${LD_LIBRARY_PATH:+:$LD_LIBRARY_PATH}"
"$WM_CXX" -std=c++17 -O2 -DNoRepository -DNoSizeType -DUSE_OMP -fopenmp \
    "-DWM_$WM_PRECISION_OPTION" "-DWM_LABEL_SIZE=$WM_LABEL_SIZE" \
    "-DCFMESH_OF_VERSION=$WM_PROJECT_VERSION" \
    "-I$build/src/meshLibrary/lnInclude" \
    "-I$WM_PROJECT_DIR/src/OpenFOAM/lnInclude" \
    "-I$WM_PROJECT_DIR/src/OSspecific/POSIX/lnInclude" \
    "-I$WM_PROJECT_DIR/src/triSurface/lnInclude" \
    "-I$WM_PROJECT_DIR/src/meshTools/lnInclude" \
    "$here/flat_faces.C" -L"$build/lib" -Wl,-rpath,"$build/lib" -lmeshLibrary \
    -L"$FOAM_LIBBIN" -Wl,-rpath,"$FOAM_LIBBIN" -ltriSurface -lOpenFOAM -o "$work/flat_faces"
mkdir -p "$work/case/system" "$work/case/constant"
printf '%s\n' 'FoamFile { version 2.0; format ascii; class dictionary; object controlDict; }' \
    'application none; startFrom startTime; startTime 0; stopAt endTime; endTime 1; deltaT 1;' \
    'writeControl timeStep; writeInterval 1; writePrecision 17;' > "$work/case/system/controlDict"
"$work/flat_faces" -case "$work/case" | grep -v '^$\|^ \|^/\*\|^\\\*\|^Build\|^Exec\|^Date\|^Time\|^Host\|^PID\|^Case\|^nProcs\|^sigFpe\|^fileMod\|^allowSys\|^// \|^|\|^=\|^I/O\|^Create' 
exit "${PIPESTATUS[0]}"
