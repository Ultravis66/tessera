#!/usr/bin/env bash
# SPDX-License-Identifier: GPL-3.0-or-later
# A box of the octree and a triangle meet or miss each other whatever the size of the model is.
# usage (sourced OpenFOAM environment): check_box_triangle.sh <build folder>
set -eo pipefail
: "${WM_PROJECT_DIR:?Source the target OpenFOAM bashrc}"
build=$(cd "${1:?build folder}" && pwd); root=$(cd "$(dirname "$0")/../.." && pwd)
scratch=$(mktemp -d)
trap 'rm -rf -- "$scratch"' EXIT
cd "$scratch"
mkdir Make inc
# the mesher's headers and templates by name, as wmake's lnInclude has them
find "$root/source/meshLibrary" -name lnInclude -prune -o -name '*.[CH]' -print | xargs -d '\n' ln -sf -t inc
printf 'test.C\n\nEXE = %s/test\n' "$scratch" > Make/files
printf 'EXE_INC = -I%s/inc -I$(LIB_SRC)/triSurface/lnInclude -I$(LIB_SRC)/meshTools/lnInclude -I$(LIB_SRC)/surfMesh/lnInclude\nEXE_LIBS = -L%s/lib -lmeshLibrary -lOpenFOAM\n' "$scratch" "$build" > Make/options
cat > test.C <<'CPP'
#include "triSurf.H"
#include "meshOctreeCubeCoordinates.H"
#include <random>
#include <iostream>
using namespace Foam;
// A triangle cut into fine pieces gives contacts that are certain: one of its points lies in the box.
static bool touches(const point& a, const point& b, const point& c, const boundBox& bb, const int depth)
{
    const boundBox t(min(a, min(b, c)), max(a, max(b, c)));
    if( !t.overlaps(bb) ) return false;
    if( bb.contains(a) || bb.contains(b) || bb.contains(c) ) return true;
    if( !depth ) return false;
    const point x = 0.5*(a + b), y = 0.5*(b + c), z = 0.5*(c + a);
    return touches(a, x, z, bb, depth-1) || touches(x, b, y, bb, depth-1)
        || touches(z, y, c, bb, depth-1) || touches(x, y, z, bb, depth-1);
}
int main()
{
    std::mt19937 gen(7); std::uniform_real_distribution<double> u(-1, 1);
    label nMet = 0, nTouch = 0, nLost = 0, nChanged = 0; const label n = 4000;
    for(label i=0;i<n;++i)
    {
        // a box of level 3 (an eighth of the root box) and a triangle near it, every third one nearly flat along an axis
        const label px = gen() % 8, py = gen() % 8, pz = gen() % 8;
        const meshOctreeCubeCoordinates cube(px, py, pz, 3);
        const point mid(-1 + 0.25*(px + 0.5), -1 + 0.25*(py + 0.5), -1 + 0.25*(pz + 0.5));
        point p[3];
        for(point& q : p)
        {
            const scalar x = u(gen), y = u(gen), z = u(gen);
            q = mid + 0.5*vector(x, y, i % 3 ? z : 1e-3*z + 0.1);
        }
        bool first = false;
        // Halving every size k times leaves all digits of the coordinates as they are, so the answer must not change.
        for(int k=0;k<=20;k+=5)
        {
            const scalar f = std::ldexp(1.0, -k);
            pointField pts(3); forAll(pts, j) pts[j] = f*p[j];
            LongList<labelledTri> tris; tris.append(labelledTri(0, 1, 2, 0));
            geometricSurfacePatchList patches(1);
            const triSurf surf(tris, patches, edgeLongList(), pts);
            const boundBox rootBox(point(-f, -f, -f), point(f, f, f));
            const bool met = cube.intersectsTriangleExact(surf, rootBox, 0);
            if( !k )
            {
                first = met; nMet += met;
                point lo, hi; cube.cubeBox(rootBox, lo, hi);
                if( touches(p[0], p[1], p[2], boundBox(lo, hi), 6) ) { ++nTouch; if( !met ) ++nLost; }
            }
            else if( met != first ) ++nChanged;
        }
    }
    std::cout << n << " pairs: " << nMet << " meet, " << nLost << " of " << nTouch << " certain contacts lost, "
        << nChanged << " answers changed with the size of the model" << std::endl;
    return nLost || nChanged || nMet < n/20 || nMet > n - n/20;
}
CPP
wmake >build.log 2>&1 || { grep -E 'error|Error' build.log | head -12; exit 1; }
OMP_NUM_THREADS=1 LD_LIBRARY_PATH="$build/lib:$LD_LIBRARY_PATH" ./test
echo "Box against triangle OK on OpenFOAM $WM_PROJECT_VERSION"
