#!/bin/bash
# SPDX-License-Identifier: GPL-3.0-or-later
# Exercise point checkpoint and restore against a configured cfMesh build.
set -e

here=$(cd "$(dirname "$0")" && pwd)
build=$(cd "${1:?Usage: check_point_checkpoint.sh BUILD_DIR}" && pwd)
probe=$(mktemp)
trap 'rm -f -- "$probe"' EXIT

source "$(cat "$build/openfoam_bashrc")" >/dev/null 2>&1 || true
export LD_LIBRARY_PATH="$build/lib${LD_LIBRARY_PATH:+:$LD_LIBRARY_PATH}"
"$WM_CXX" -std=c++17 -O0 -DNoRepository -DNoSizeType \
    "-DWM_$WM_PRECISION_OPTION" "-DWM_LABEL_SIZE=$WM_LABEL_SIZE" \
    "-I$build/src/meshLibrary/lnInclude" \
    "-I$WM_PROJECT_DIR/src/OpenFOAM/lnInclude" \
    "-I$WM_PROJECT_DIR/src/OSspecific/POSIX/lnInclude" \
    "$here/point_checkpoint.C" -L"$build/lib" -lmeshLibrary \
    -L"$FOAM_LIBBIN" -lOpenFOAM -o "$probe"
chmod u+x "$probe"
"$probe"
