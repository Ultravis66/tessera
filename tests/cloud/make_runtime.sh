#!/bin/bash
# SPDX-License-Identifier: GPL-3.0-or-later
# make_runtime.sh [OUT]: packs what a machine without OpenFOAM needs to run the random meshes (random_runs.py) into one file,
# OUT/tessera-runtime.tar.xz (17 MB; default OUT: this directory). In it are OpenFOAM 14 as far as the tests use it (its settings,
# checkMesh, their libraries), the mesher from build-of14 of this checkout, and system libraries that may be missing there.
set -e
here=$(cd "$(dirname "$0")" && pwd); T=$(cd "$here/../.." && pwd); O=${1:-$here}; mkdir -p "$O"
W=$(mktemp -d); trap 'rm -rf -- "$W"' EXIT
F=/opt/openfoam14; P=platforms/linux64GccDPInt32Opt; B=${BUILD:-$T/build-of14}
source $F/etc/bashrc > /dev/null 2>&1 || true
export LD_LIBRARY_PATH=$B/lib:$LD_LIBRARY_PATH
mkdir -p "$W$F/$P/bin" "$W$F/$P/lib" "$W/compat" "$W/build-of14"
cp -a $F/etc $F/bin "$W$F/"
cp -a $F/$P/bin/checkMesh "$W$F/$P/bin/"
cp -a "$B/bin" "$B/lib" "$W/build-of14/"; echo $F/etc/bashrc > "$W/build-of14/openfoam_bashrc"
for f in "$B"/bin/* $F/$P/bin/checkMesh "$B"/lib/*.so; do ldd "$f" 2>/dev/null | awk '/=> \//{print $3}'; done | sort -u > "$W/libs"
grep "^$F/" "$W/libs" | while read -r l; do mkdir -p "$W$(dirname "$l")"; cp -L "$l" "$W$l"; done
grep -E '/lib(mpi|open-pal|open-rte|event|hwloc|z|gomp|udev|cap|numa|ltdl)[-_.a-z0-9]*\.so' "$W/libs" | while read -r l; do cp -L "$l" "$W/compat/"; done
cp -L /usr/bin/time "$W/compat/time"
rm "$W/libs"; find "$W" -name '*.so*' -type f -exec strip --strip-unneeded {} + 2>/dev/null || true
{ git -C "$T" rev-parse HEAD; git -C "$T" status --porcelain | grep -q . && echo "with changes that are not committed"; } > "$W/VERSION" || true
tar -C "$W" -cf - . | xz -T0 -6 > "$O/tessera-runtime.tar.xz"
ls -la "$O/tessera-runtime.tar.xz"; cat "$W/VERSION"
