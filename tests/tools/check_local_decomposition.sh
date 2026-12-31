#!/usr/bin/env bash
# SPDX-License-Identifier: GPL-3.0-or-later
# In a sourced OpenFOAM environment, compile outside the source tree.
set -eo pipefail
: "${WM_PROJECT_DIR:?Source the target OpenFOAM bashrc}"
root=$(cd "$(dirname "$0")/../.." && pwd)
scratch=$(mktemp -d)
trap 'rm -rf -- "$scratch"' EXIT
cd "$scratch"
mkdir Make
printf 'test.C\n\nEXE = %s/test\n' "$scratch" > Make/files
printf 'EXE_INC = -I%s/cartesianMesh/cartesianMeshGenerator -I%s/utilities/helperFunctions\nEXE_LIBS = -lOpenFOAM\n' "$root/source/meshLibrary" "$root/source/meshLibrary" > Make/options
cat > test.C <<'CPP'
#include "localFaceQuality.H"
#include <vector>
using namespace Foam;
int main()
{
    // No ring index is its own point label. Unreferenced points would
    // give zero or inverted tets if accidentally used as polygon vertices.
    pointField p(13,point(0,0,-1));
    const point lo(0,0,-1), hi(0,0,1);
    face g(4);
    g[0]=11; g[1]=5; g[2]=12; g[3]=7;
    p[11]=point(-1,-1,0); p[5]=point(1,-1,0);
    p[12]=point(1,1,0); p[7]=point(-1,1,0);
    auto agrees=[&](const point& o,const point& n,bool internal,bool expected)
    {
        const std::vector<label> ring(g.begin(),g.end());
        const std::vector<point> xyz(p.begin(),p.end());
        const bool ok=localRepair::decomposes(ring,xyz,g.centre(p),o,n,internal);
        localRepair::Quality quality;
        localRepair::checkPiece(g,p,o,n,internal,quality);
        return ok==expected && (!quality.invalid && !quality.bad)==expected;
    };
    if( !agrees(lo,hi,true,true) || !agrees(lo,lo,false,true) ) return 1;
    if( !agrees(lo,lo,true,false) ) return 2;
    g.flip();
    if( !agrees(hi,lo,true,true) || !agrees(lo,hi,true,false) ) return 3;
    g.flip();
    // A saddle has positive whole-face pyramids, but its opposing
    // diagonals cannot share a base at these two shallow centres.
    p[11].z()=p[12].z()=0.2;
    p[5].z()=p[7].z()=-0.2;
    const point a(0,0,-0.1), b(0,0,0.1);
    if( !agrees(a,a,false,true) || !agrees(a,b,true,false) ) return 4;
    g.flip();
    if( !agrees(b,b,false,true) || !agrees(b,a,true,false) ) return 5;
    return 0;
}
CPP
wmake >build.log 2>&1 || { tail -24 build.log; exit 1; }
./test
echo "Local decomposition OK on OpenFOAM $WM_PROJECT_VERSION"
