#!/bin/bash
# SPDX-License-Identifier: GPL-3.0-or-later
# Build cfMesh v2 into ./build: build/lib (libmeshLibrary, libtesseraQuickRegions for checkMesh), build/bin (cartesianMesh, meshRepair,
# meshQualityFields, meshDebug, meshRepair, meshFaceTets and meshLayerWalk). Sources are copied to build/src first, so the source
# tree stays clean. OpenFOAM's bashrc resets FOAM_USER_*, so it is sourced first.
#
#   ./build.sh            incremental build
#   ./build.sh clean      replace the generated source, libraries and binaries
#   BUILD_DIR=/path ./build.sh   build somewhere else (e.g. while a run uses build/)
#   OPENFOAM_VERSION=14 ./build.sh   build against OpenFOAM 14 into build-of14/
#                         (default: 13 if /opt/openfoam13 is installed, else the newest /opt/openfoam<N>)
#   OPENFOAM_BASHRC=/path/etc/bashrc ./build.sh   any other OpenFOAM installation
# The build records the OpenFOAM it was made with (<build>/openfoam_bashrc); the run
# scripts use that one, so a build is never run in another version's environment.
set -e
ROOT=$(cd "$(dirname "$(readlink -f "$0")")" && pwd)
cd "$ROOT"
OFV=${OPENFOAM_VERSION:-}
if [ -z "$OFV" ] && [ -z "${OPENFOAM_BASHRC:-}" ]; then
    # no version asked for: 13 where it is installed (as before), else the newest one in /opt
    if [ -f /opt/openfoam13/etc/bashrc ]; then OFV=13
    else OFV=$(ls -d /opt/openfoam[0-9]* 2>/dev/null | sed 's|/opt/openfoam||' | sort -n | tail -1); fi
fi
OFV=${OFV:-13}
BASHRC=${OPENFOAM_BASHRC:-/opt/openfoam$OFV/etc/bashrc}
[ -f "$BASHRC" ] || { echo "OpenFOAM environment not found: $BASHRC"; exit 1; }
BASHRC=$(realpath "$BASHRC")
source "$BASHRC" >/dev/null 2>&1 || true
if [ -z "${WM_PROJECT_VERSION:-}" ] || ! command -v wmake >/dev/null; then
    echo "Could not load OpenFOAM from $BASHRC" >&2
    exit 1
fi
if [ "$WM_PROJECT_VERSION" = 13 ]; then DEF=$ROOT/build; else DEF=$ROOT/build-of$WM_PROJECT_VERSION; fi
B=$(realpath -m "${BUILD_DIR:-$DEF}")
# Never clean an unrelated directory. The marker also binds incremental
# objects to the installation that supplied their headers and libraries.
if [ -d "$B" ] && [ -n "$(find "$B" -mindepth 1 -maxdepth 1 -print -quit)" ]; then
    if [ ! -f "$B/openfoam_bashrc" ]; then
        if [ "${1:-}" = clean ] || [ -e "$B/src" ] || [ -e "$B/bin" ] || [ -e "$B/lib" ]; then
            echo "Cannot replace existing files in an unmarked build directory: $B" >&2
            exit 1
        fi
    elif [ "${1:-}" = clean ]; then
        rm -rf -- "$B/src" "$B/lib" "$B/bin"
    elif [ "$(realpath -m "$(cat "$B/openfoam_bashrc")")" != "$BASHRC" ]; then
        echo "Build directory belongs to a different OpenFOAM installation. Use a separate BUILD_DIR or rebuild with clean." >&2
        exit 1
    fi
fi
export FOAM_USER_LIBBIN="$B/lib" FOAM_USER_APPBIN="$B/bin"
export WM_NCOMPPROCS=${WM_NCOMPPROCS:-$(nproc)}
mkdir -p "$B/lib" "$B/bin" "$B/src"
echo "$BASHRC" > "$B/openfoam_bashrc"
# A reused build tree may contain objects newer than a different checkout's
# sources. Give changed content the current destination time so wmake sees it.
# Checksums keep byte-identical sources and their dependent objects untouched.
rsync -a --checksum --no-times --delete --exclude lnInclude --exclude 'Make/linux64*' source/ "$B/src/"
# drop objects whose source was deleted
find "$B/src" -path '*/Make/linux64*' -name '*.o' | while read -r o; do
    base=${o%%/Make/*}; rel=${o#*/Make/linux64*/}; [ -f "$base/${rel%.o}.C" ] || rm -f "$o"
done
cd "$B/src"
wmakeLnInclude -u meshLibrary >/dev/null
wmake libso meshLibrary > "$B/build.log" 2>&1 || { grep ' error' "$B/build.log" | head -20; exit 1; }
# (only makes checkMesh quicker: a build without it is complete)
wmake libso quickRegions >> "$B/build.log" 2>&1 || { rm -f "$B/lib/libtesseraQuickRegions.so"; echo "without the quick count of regions for checkMesh, see $B/build.log"; }
for exe in cartesianMesh cartesian2DMesh meshQualityFields meshDebug meshRepair meshFaceTets meshLayerWalk; do
    wmake "executables/$exe" >> "$B/build.log" 2>&1 || { grep ' error' "$B/build.log" | head -20; exit 1; }
done
echo "built in $B: $(ls "$B/bin" | tr '\n' ' ')"
