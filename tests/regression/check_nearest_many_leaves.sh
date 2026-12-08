#!/bin/bash
# SPDX-License-Identifier: GPL-3.0-or-later
# Compile the probe of nearest-triangle searches in boxes with many octree leaves
# against an existing Tessera build and run it. A second argument "old" builds it
# for a library from before the search down the tree (it then fails).
set -e

here=$(cd "$(dirname "$0")" && pwd)
build=$(cd "${1:?Usage: check_nearest_many_leaves.sh BUILD_DIR [old]}" && pwd)
probe=$(mktemp)
trap 'rm -f -- "$probe"' EXIT

source "$(cat "$build/openfoam_bashrc")" >/dev/null 2>&1 || true
export LD_LIBRARY_PATH="$build/lib${LD_LIBRARY_PATH:+:$LD_LIBRARY_PATH}"
old=; [ "${2:-}" = old ] && old=-DNEAREST_PROBE_OLD_LIBRARY
"$WM_CXX" -std=c++17 -O1 $old -DNoRepository -DNoSizeType -DUSE_OMP -fopenmp \
    "-DWM_$WM_PRECISION_OPTION" "-DWM_LABEL_SIZE=$WM_LABEL_SIZE" \
    "-DCFMESH_OF_VERSION=$WM_PROJECT_VERSION" \
    "-I$build/src/meshLibrary/lnInclude" \
    "-I$WM_PROJECT_DIR/src/OpenFOAM/lnInclude" \
    "-I$WM_PROJECT_DIR/src/OSspecific/POSIX/lnInclude" \
    "-I$WM_PROJECT_DIR/src/triSurface/lnInclude" \
    "-I$WM_PROJECT_DIR/src/meshTools/lnInclude" \
    "$here/nearest_many_leaves.C" -L"$build/lib" -Wl,-rpath,"$build/lib" -lmeshLibrary \
    -L"$FOAM_LIBBIN" -Wl,-rpath,"$FOAM_LIBBIN" -ltriSurface -lOpenFOAM -o "$probe"
chmod u+x "$probe"
OMP_NUM_THREADS=1 "$probe"
