#!/bin/bash
# SPDX-License-Identifier: GPL-3.0-or-later
# Compile a query-level probe against an existing Tessera build.
set -e

here=$(cd "$(dirname "$0")" && pwd)
build=$(cd "${1:?Usage: check_octree_proximity.sh BUILD_DIR}" && pwd)
probe=$(mktemp)
trap 'rm -f -- "$probe"' EXIT

source "$(cat "$build/openfoam_bashrc")" >/dev/null 2>&1 || true
export LD_LIBRARY_PATH="$build/lib${LD_LIBRARY_PATH:+:$LD_LIBRARY_PATH}"
"$WM_CXX" -std=c++17 -O0 -DNoRepository -DNoSizeType -DUSE_OMP -fopenmp \
    "-DWM_$WM_PRECISION_OPTION" "-DWM_LABEL_SIZE=$WM_LABEL_SIZE" \
    "-DCFMESH_OF_VERSION=$WM_PROJECT_VERSION" \
    "-I$build/src/meshLibrary/lnInclude" \
    "-I$WM_PROJECT_DIR/src/OpenFOAM/lnInclude" \
    "-I$WM_PROJECT_DIR/src/OSspecific/POSIX/lnInclude" \
    "-I$WM_PROJECT_DIR/src/triSurface/lnInclude" \
    "-I$WM_PROJECT_DIR/src/meshTools/lnInclude" \
    "$here/octree_proximity.C" -L"$build/lib" -Wl,-rpath,"$build/lib" -lmeshLibrary \
    -L"$FOAM_LIBBIN" -Wl,-rpath,"$FOAM_LIBBIN" -ltriSurface -lOpenFOAM -o "$probe"
chmod u+x "$probe"
OMP_NUM_THREADS=1 "$probe"
