#!/bin/bash
# SPDX-License-Identifier: GPL-3.0-or-later
# Exercise hair-edge discovery against a configured cfMesh build.
# The compiler flag lets the test inspect the private local query.
set -e

here=$(cd "$(dirname "$0")" && pwd)
build=$(cd "${1:?Usage: check_hair_edge_candidates.sh BUILD_DIR}" && pwd)
probe=$(mktemp)
trap 'rm -f -- "$probe"' EXIT

source "$(cat "$build/openfoam_bashrc")" >/dev/null 2>&1 || true
export LD_LIBRARY_PATH="$build/lib${LD_LIBRARY_PATH:+:$LD_LIBRARY_PATH}"
"$WM_CXX" -std=c++17 -O0 -fno-access-control -DNoRepository -DNoSizeType \
    "-DWM_$WM_PRECISION_OPTION" "-DWM_LABEL_SIZE=$WM_LABEL_SIZE" \
    "-I$build/src/meshLibrary/lnInclude" \
    "-I$WM_PROJECT_DIR/src/OpenFOAM/lnInclude" \
    "-I$WM_PROJECT_DIR/src/OSspecific/POSIX/lnInclude" \
    "-I$WM_PROJECT_DIR/src/triSurface/lnInclude" \
    "-I$WM_PROJECT_DIR/src/meshTools/lnInclude" \
    "$here/hair_edge_candidates.C" -L"$build/lib" -lmeshLibrary \
    -L"$FOAM_LIBBIN" -lOpenFOAM -o "$probe"
chmod u+x "$probe"
OMP_NUM_THREADS=1 "$probe"
