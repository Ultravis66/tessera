#!/bin/bash
# SPDX-License-Identifier: GPL-3.0-or-later
# Check cell addressing when the final repair reads a saved polyMesh.
set -e

here=$(cd "$(dirname "$0")" && pwd)
build=$(cd "${1:?Usage: check_wide_cell_read.sh BUILD_DIR}" && pwd)
work=$(mktemp -d)
trap 'rm -rf -- "$work"' EXIT
ulimit -c 0

source "$(cat "$build/openfoam_bashrc")" >/dev/null 2>&1 || true
export LD_LIBRARY_PATH="$build/lib${LD_LIBRARY_PATH:+:$LD_LIBRARY_PATH}"

"$WM_CXX" -std=c++17 -O0 -DNoRepository -DNoSizeType \
    "-DWM_$WM_PRECISION_OPTION" "-DWM_LABEL_SIZE=$WM_LABEL_SIZE" \
    "-I$build/src/meshLibrary/lnInclude" \
    "-I$WM_PROJECT_DIR/src/OpenFOAM/lnInclude" \
    "-I$WM_PROJECT_DIR/src/OSspecific/POSIX/lnInclude" \
    "$here/wide_cell_read.C" -L"$build/lib" -lmeshLibrary \
    -L"$FOAM_LIBBIN" -lOpenFOAM -o "$work/wide_cell_read"

mkdir -p "$work/case/system"
cat > "$work/case/system/controlDict" <<'EOF'
FoamFile { version 2.0; format ascii; class dictionary; object controlDict; }
application wide_cell_read;
startFrom startTime;
startTime 0;
stopAt endTime;
endTime 1;
deltaT 1;
writeControl timeStep;
writeInterval 1;
EOF

"$work/wide_cell_read" -case "$work/case"
