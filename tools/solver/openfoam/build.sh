#!/bin/bash
# SPDX-License-Identifier: GPL-3.0-or-later
# Build the OpenFOAM add-ons of the solver tools (compiled, because OpenFOAM refuses run-time
# compiled code when run as root):
#   librotatingFrameWork.so  fvModel rotatingFrameWork, wall condition MRFstationaryWall
#   libshockFluidMRF.so      solver module shockFluidMRF, inlet condition totalConditionsInletVelocity
#   libdensityFluid.so       solver module densityFluid: density-based, flux selectable (Kurganov, Tadmor,
#                            AUSMPlusUp, HLLC, Roe), stationary or in one rotating frame (docs/design/density_based_solver.md);
#                            open-boundary condition characteristic (p and U: waves leave, the set value is kept)
#   libbodyFixedMotion.so    rigid-body solver bodyFixedNewmark: free directions of travel that turn with the body
#   libprescribedBodyMotion.so   mesh-point condition prescribedBodyVelocity: the walls of a body whose motion is given
#   libplacedBodyMotion.so   mover placedSixDoFRigidBodyMotion, OpenFOAM's mover for a body moved by the flow put right:
#                            under 14 the body's mesh points where its state says (source placedBodyMotion), under 13
#                            the mesh between the body and the rest turned the way the body turns (placedBodyMotion13)
#   libtransitionModels.so   turbulence models with laminar-turbulent transition: transitionSST (OpenFOAM's kOmegaSSTLM)
#                            and transitionKKL (its kkLOmega), each with the incoming turbulence held up to the body,
#                            the first also right in a rotating frame
#   libporousConduction.so   heat conducted by the solid of a porous zone (fins, foam, packed bed), on top of the fluid's own
#   libjointWalls.so         wall conditions jointOmegaWallFunction, jointEpsilonWallFunction: OpenFOAM's, put right for a fluid
#                            whose mesh does not match that of a solid it touches (static meshes)
#   libparticleRecord.so     function object particleRecord: the particles as points, for the views recorded during a run
#   liblevelRefiner.so       topoChanger levelRefiner (14 only): OpenFOAM's refiner for a mesh that has cells of several sizes from
#                            the start, which can also refine where a field changes from cell to cell (levelRefiner/jumps.C);
#                            made at build time from the refiner of the installed OpenFOAM (levelRefiner/prepare.sh)
# and the test program bodyFixedMotionTest (the rigid body by itself, no mesh) into <prefix>/bin-of<version>.
#
#   tools/solver/openfoam/build.sh [prefix]     default prefix: <repo>/work/of_models
#   OPENFOAM_VERSION=14 tools/solver/openfoam/build.sh    against OpenFOAM 14 (default: 13 if installed, else the newest in /opt)
#   OPENFOAM_BASHRC=/path/etc/bashrc tools/solver/openfoam/build.sh    any other installation
#
# One set of libraries per OpenFOAM version: they go to <prefix>/lib-of<version> (lib-of13,
# lib-of14) and the sources are copied to <prefix>/src-of<version> first, so nothing is built
# inside the repository or the OpenFOAM user directory. <prefix>/lib is kept as a link to
# lib-of13, where the libraries were before there was more than one version. A case names them
# by a path that holds for whichever OpenFOAM runs it:
#   libs ("<prefix>/lib-of$WM_PROJECT_VERSION/libshockFluidMRF.so");
# (the flow setup writes that line), or put the directory on LD_LIBRARY_PATH and name them
# without a path.
set -e
HERE=$(cd "$(dirname "$(readlink -f "$0")")" && pwd)
ROOT=$(cd "$HERE/../../.." && pwd)
B=${1:-$ROOT/work/of_models}
OFV=${OPENFOAM_VERSION:-}
if [ -z "$OFV" ] && [ -z "${OPENFOAM_BASHRC:-}" ]; then
    # no version asked for: 13 where it is installed, else the newest one in /opt
    if [ -f /opt/openfoam13/etc/bashrc ]; then OFV=13
    else OFV=$(ls -d /opt/openfoam[0-9]* 2>/dev/null | sed 's|/opt/openfoam||' | sort -n | tail -1); fi
fi
BASHRC=${OPENFOAM_BASHRC:-/opt/openfoam${OFV:-13}/etc/bashrc}
[ -f "$BASHRC" ] || { echo "OpenFOAM environment not found: $BASHRC"; exit 1; }
source "$BASHRC" >/dev/null 2>&1 || true
V=$WM_PROJECT_VERSION
[ -n "$V" ] || { echo "no OpenFOAM version after sourcing $BASHRC"; exit 1; }
L="$B/lib-of$V"; SRC="$B/src-of$V"
mkdir -p "$B"
# the libraries of OpenFOAM 13 used to be in <prefix>/lib: that directory becomes lib-of13,
# and lib a link to it, so cases that name the old path keep running
if [ -d "$B/lib" ] && [ ! -L "$B/lib" ] && [ ! -e "$B/lib-of13" ]; then mv "$B/lib" "$B/lib-of13"; fi
mkdir -p "$L" "$SRC"
[ -e "$B/lib" ] || [ ! -d "$B/lib-of13" ] || ln -s lib-of13 "$B/lib"
export FOAM_USER_LIBBIN="$L"
for m in rotatingFrameWork shockFluidMRF densityFluid bodyFixedMotion prescribedBodyMotion transitionModels particleRecord porousConduction jointWalls; do
    rm -rf "$SRC/$m"
    cp -r "$HERE/$m" "$SRC/"
    cp "$HERE/ofCompat.H" "$SRC/$m/"
    (cd "$SRC/$m" && wmake libso > "$B/build_$m-of$V.log" 2>&1) || { echo "$m: build failed, see $B/build_$m-of$V.log"; exit 1; }
    echo "$m: built into $L (OpenFOAM $V)"
done
# OpenFOAM's mover for a body moved by the flow, corrected; the two versions' movers are different classes, so
# each has its own source (see placedBodyMotion/placedSixDoFRigidBodyMotion.H for 14,
# placedBodyMotion13/placedSixDoFRigidBodyMotionSolver.H for 13); both build libplacedBodyMotion.so
if [ "$V" -ge 13 ] 2>/dev/null; then
    m=placedBodyMotion
    if [ "$V" -lt 14 ]; then m=placedBodyMotion13; fi
    rm -rf "$SRC/$m"
    cp -r "$HERE/$m" "$SRC/"
    (cd "$SRC/$m" && wmake libso > "$B/build_$m-of$V.log" 2>&1) || { echo "$m: build failed, see $B/build_$m-of$V.log"; exit 1; }
    echo "$m: built into $L (OpenFOAM $V)"
fi
# OpenFOAM's refiner with another rule for the cells it must leave whole: made from the source of the installation
if [ "$V" -ge 14 ] 2>/dev/null; then
    m=levelRefiner
    rm -rf "$SRC/$m"
    cp -r "$HERE/$m" "$SRC/"
    (cd "$SRC/$m" && bash prepare.sh "$FOAM_SRC" > "$B/build_$m-of$V.log" 2>&1 && wmake libso >> "$B/build_$m-of$V.log" 2>&1) || { echo "$m: build failed, see $B/build_$m-of$V.log"; exit 1; }
    echo "$m: built into $L (OpenFOAM $V)"
fi
# the test program for the rigid-body solver
export FOAM_USER_APPBIN="$B/bin-of$V"
mkdir -p "$FOAM_USER_APPBIN"
rm -rf "$SRC/bodyFixedMotionTest"
cp -r "$HERE/bodyFixedMotionTest" "$SRC/"
(cd "$SRC/bodyFixedMotionTest" && wmake > "$B/build_bodyFixedMotionTest-of$V.log" 2>&1) || { echo "bodyFixedMotionTest: build failed, see $B/build_bodyFixedMotionTest-of$V.log"; exit 1; }
echo "bodyFixedMotionTest: built into $FOAM_USER_APPBIN (OpenFOAM $V)"
# OpenFOAM 14 looks for a solver module in lib<name>Solver.so before the libs line is read
if [ "$V" -ge 14 ] 2>/dev/null; then
    ln -sf libshockFluidMRF.so "$L/libshockFluidMRFSolver.so"
    ln -sf libdensityFluid.so "$L/libdensityFluidSolver.so"
fi
