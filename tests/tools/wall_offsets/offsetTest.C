/*---------------------------------------------------------------------------*\
  Tessera: a cartesian mesher for OpenFOAM, based on cfMesh
  Copyright (C) 2026 Mitchell Stolk
  SPDX-License-Identifier: GPL-3.0-or-later
  This file is part of Tessera, free software under the GNU General Public
  License version 3 or (at your option) any later version: see COPYING.
\*---------------------------------------------------------------------------*/
#include "argList.H"
#include "Time.H"
#include "cartesianMeshGeneratorFinalise.C"
#include "cutCellMesher.H"
#include "meshOctreeCreator.H"

using namespace Foam;

static bool panel(label variant)
{
    pointField p(8);
    p[0]=point(-10,-10,0); p[1]=point(10,-10,0);
    p[2]=point(10,10,0); p[3]=point(-10,10,variant==2 ? 4 : 0);
    for( label i=0; i<4; ++i ) p[i+4]=p[i]+vector(0,0,0.04);
    LongList<labelledTri> triangles;
    triangles.append(labelledTri(0,1,2,0));
    if( variant!=1 ) triangles.append(labelledTri(0,2,3,variant==3 ? 1 : 0));
    if( variant==4 )
    {
        triangles.append(labelledTri(4,5,6,0));
        triangles.append(labelledTri(4,6,7,0));
    }
    edgeLongList features;
    if( variant==5 ) features.append(edge(0,2));
    triSurf surface(triangles,geometricSurfacePatchList(2),features,p);
    meshOctree tree(surface);
    meshOctreeCreator(tree).createOctreeWithRefinedBoundary(3);
    const point foot(0,0,0);
    return wallOffsets::flat(tree,{0},foot,1,1,variant==6 ? vector(0,1,0) : vector(0,0,1));
}

// Exercise the actual wall measurement on a volume mesh. A change to
// the face/patch bookkeeping must not make the allowance unreachable.
static bool measuredPanel(const Time& time)
{
    pointField p(4);
    p[0]=point(-10,-10,0); p[1]=point(10,-10,0);
    p[2]=point(10,10,0); p[3]=point(-10,10,0);
    LongList<labelledTri> triangles;
    triangles.append(labelledTri(0,1,2,0));
    triangles.append(labelledTri(0,2,3,0));
    triSurf surface(triangles,geometricSurfacePatchList(1),edgeLongList(),p);
    meshOctree tree(surface);
    meshOctreeCreator(tree).createOctreeWithRefinedBoundary(8,1);
    const label leaf=tree.findLeafContainingVertex(point(0,0,0));
    if( leaf<0 ) return false;
    const scalar h=tree.returnLeaf(leaf).size(tree.rootBox());
    polyMeshGen mesh(time);
    mesh.read();
    auto& pts=mesh.points();
    forAll(pts,i)
        for( label k=0; k<2; ++k )
            if( mag(pts[i][k])<1 ) pts[i][k]*=7*h;
    const auto test=[&](scalar depth, bool enabled, label failed, size_t allowed)
    {
        pts[12].z()=depth*h;
        wallCheck(mesh,tree,{{0},{}},boolList(1,true),dictionary(),false,enabled);
        const auto& result=cutCellMesher::lastWallDamage();
        return result.measured && !result.unresolved && result.faces==failed
            && result.allowances.size()==allowed && result.places.size()==size_t(failed);
    };
    if( !test(0.6,false,4,0) || !test(0.6,true,0,4) || !test(0.8,true,4,0) ) return false;
    cutCellMesher::lastInvalidPlaces().push_back(point(0,0,0));
    return test(0.6,true,4,0);
}

int main(int argc, char** argv)
{
    argList::noParallel();
    #include "setRootCase.H"
    #include "createTime.H"
    if( !measuredPanel(runTime) ) return 9;
    for( label i=0; i<=6; ++i )
        if( panel(i)!=(i==0) ) { Info<<"Unexpected panel decision "<<i<<endl; return 1; }
    for( const char* name : {"bladeTip", "trailing_edge", "LeadingEdge", "clearance", "tipGap"} )
        if( !wallOffsets::protectedName(word(name)) ) return 2;
    using Offset=cutCellMesher::wallDamage::offset;
    const Offset a{"panel",point(0,0,0),0.75,1,0.1,10000};
    std::vector<Offset> offsets(4,a);
    if( !wallOffsets::isolated(offsets) ) return 3;
    offsets.push_back(a);
    if( wallOffsets::isolated(offsets) ) return 4;
    for( label i=4; i<8; ++i )
    {
        if( i>4 ) offsets.push_back(a);
        offsets[i].at=point(6*i,0,0);
    }
    if( !wallOffsets::isolated(offsets) ) return 5;
    offsets.push_back(a); offsets.back().at=point(90,0,0);
    if( wallOffsets::isolated(offsets) ) return 6;
    offsets.assign(1,a);
    offsets[0].depth=0.751;
    if( wallOffsets::isolated(offsets) ) return 7;
    offsets[0]=a; offsets[0].patchArea=900;
    if( wallOffsets::isolated(offsets) ) return 8;
    Info<<"Isolated wall offset tests passed"<<endl;
    return 0;
}
