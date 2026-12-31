#!/bin/bash
# SPDX-License-Identifier: GPL-3.0-or-later
# Compile and run the cone repair regression against a configured cfMesh build.
set -e
if [[ $# != 1 ]]; then
    echo "Usage: $0 <cfMesh build directory>" >&2
    exit 2
fi
repo=$(cd "$(dirname "$0")/../.." && pwd)
build=$(realpath "$1")
source "$(cat "$build/openfoam_bashrc")" >/dev/null 2>&1 || true
export LD_LIBRARY_PATH="$build/lib${LD_LIBRARY_PATH:+:$LD_LIBRARY_PATH}"

test_dir=$(mktemp -d)
trap 'rm -f -- "$test_dir/cone_repair"; rmdir -- "$test_dir"' EXIT

"$WM_CXX" -std=c++17 -O1 -DNoRepository -DNoSizeType \
    "-DWM_$WM_PRECISION_OPTION" "-DWM_LABEL_SIZE=$WM_LABEL_SIZE" \
    "-DCFMESH_OF_VERSION=$WM_PROJECT_VERSION" \
    "-I$repo/source/meshLibrary/utilities/cutCell" "-I$build/src/meshLibrary/lnInclude" \
    "-I$WM_PROJECT_DIR/src/OpenFOAM/lnInclude" "-I$WM_PROJECT_DIR/src/OSspecific/POSIX/lnInclude" \
    "-I$WM_PROJECT_DIR/src/meshTools/lnInclude" "-I$WM_PROJECT_DIR/src/triSurface/lnInclude" \
    "$repo/tests/regression/cone_repair.C" -L"$build/lib" -Wl,-rpath,"$build/lib" -lmeshLibrary \
    -L"$FOAM_LIBBIN" -Wl,-rpath,"$FOAM_LIBBIN" -ltriSurface -lOpenFOAM -o "$test_dir/cone_repair"

if ! log=$(env -u CFMESH_REPAIR_WHOLE "$test_dir/cone_repair" 2>&1); then
    printf '%s\n' "$log" >&2
    exit 1
fi
printf '%s\n' "$log"
if ! grep -q '^Repair: done on 2 of 100000 cells,' <<< "$log"; then
    echo "Cone regression did not exercise the local mesh splice" >&2
    exit 1
fi
