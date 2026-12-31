/*---------------------------------------------------------------------------*\
  Tessera: a cartesian mesher for OpenFOAM, based on cfMesh
  Copyright (C) 2026 Mitchell Stolk
  SPDX-License-Identifier: GPL-3.0-or-later
  This file is part of Tessera, free software under the GNU General Public
  License version 3 or (at your option) any later version: see COPYING.
\*---------------------------------------------------------------------------*/
// Exercise the real private repair and publish paths without exporting
// the working representation or linking a second mesher into the GUI.
#include "argList.H"
#include "Time.H"
#include <cmath>
#include <fstream>
#include "cartesianMeshGeneratorStacks.C"
#include "centreClearance.H"
#include "conformSurfaceEdges.H"
#include "meshOctreeCreator.H"
#include "sourceWallFootprint.H"
#include "staggeredPanels.H"
#include "coverageTransfer.H"

using namespace Foam;

// The top of the coupled fixture is a 3 by 3 array of equal squares.
// Deliberately place the patch boundary one column too far to the right.
// Only the central square can transfer without touching a third label.
static bool transferFixture(polyMeshGen& mesh)
{
    meshSurfaceEngine mse(mesh);
    const pointField& x=mse.points();
    const auto& faces=mse.boundaryFaces();
    labelList original(faces.size(),2);
    label middle=-1;
    forAll(faces,i)
    {
        const point c=faces[i].centre(x);
        if( mag(c.z()-0.3)>1e-8 ) continue;
        original[i]=c.x()<4 ? 0 : 1;
        if( mag(c-point(3,3,0.3))<1e-8 ) middle=i;
    }
    if( middle<0 ) return false;

    pointField p(7);
    p[0]=point(0,0,0.3); p[1]=point(2,0,0.3); p[2]=point(2,6,0.3);
    p[3]=point(0,6,0.3); p[4]=point(6,0,0.3); p[5]=point(6,6,0.3);
    p[6]=point(0,0,-0.3);
    LongList<labelledTri> tris;
    tris.append(labelledTri(0,1,2,0)); tris.append(labelledTri(0,2,3,0));
    tris.append(labelledTri(1,4,5,1)); tris.append(labelledTri(1,5,2,1));
    tris.append(labelledTri(0,3,6,2));
    for( label variant=0; variant<3; ++variant )
    {
        geometricSurfacePatchList names(3);
        names[0]=geometricSurfacePatch("wall","donor",0);
        names[1]=geometricSurfacePatch(variant==2 ? "patch" : "wall","receiver",1);
        names[2]=geometricSurfacePatch("patch","other",2);
        edgeLongList marks;
        if( variant==1 ) marks.append(edge(1,2));
        const triSurf surf(tris,names,marks,p);
        meshOctree tree(surf);
        meshOctreeCreator(tree).createOctreeWithRefinedBoundary(3);
        labelList patch(original);
        snappedPatchFidelity::tryTransfers(mse,tree,patch);
        forAll(patch,i)
            if( patch[i]!=(variant==0 && i==middle ? 1 : original[i]) ) return false;
    }
    Info<< "Transfer preserved the marked feature and non-wall patch" << endl;
    return true;
}

static bool seamFixtures()
{
    using namespace Foam::snappedPatchFidelity;
    if( !stripArc({0,1,1,0},0,1) || stripArc({0,1,0,1},0,1)
     || stripArc({0,2,1},0,1) || stripArc({0,0,0},0,1)
     || !bothImprove(12,8,10,10,1) || bothImprove(9,8,10,10,1) ) return false;
    for( label kind=0; kind<6; ++kind )
    {
        pointField p(6);
        p[0]=point(0,0,0); p[1]=point(1,0,0);
        p[2]=point(0,1,0); p[3]=point(0,-1,kind==1 ? 0.5 : 0);
        p[4]=p[0]; p[5]=p[1];
        LongList<labelledTri> tris;
        tris.append(labelledTri(0,1,2,0));
        if( kind==2 ) tris.append(labelledTri(5,4,3,1));
        else if( kind==3 ) tris.append(labelledTri(0,1,3,1));
        else tris.append(labelledTri(1,0,3,1));
        if( kind==4 ) tris.append(labelledTri(1,0,3,1));
        const triSurf s(tris,geometricSurfacePatchList(2),edgeLongList(),p);
        CadPartition seam;
        std::set<label> ids{0,1};
        if( kind==4 ) ids.insert(2);
        std::set<Edge> feature;
        if( kind==5 ) feature.insert({0,1});
        if( seam.build(s,ids,{0},{1},p[0],p[1],1e-4,feature)!=(kind==0) ) return false;
        if( !kind )
        {
            point q=Zero;
            scalar d=GREAT;
            if( !seam.project(point(0.3,0.001,0),q,d) || mag(d-1e-6)>1e-12
             || mag(q-point(0.3,0,0))>1e-12 ) return false;
        }
    }
    return true;
}

static bool dividerFixture()
{
    pointField p(7);
    face g(4);
    forAll(g,i)
    {
        p[i]=point(i==1 || i==2,i>=2,i==1 ? 0.05 : 0);
        g[i]=i;
    }
    const point a(0.5,0.5,-1),b(0.5,0.5,1);
    auto check=[&](const std::vector<face>& pieces)
    {
        std::map<Edge,label> rim;
        scalar volume=0;
        for( const face& part:pieces )
        {
            volume+=(part.area(p)&(b-a))/3;
            forAll(part,i)
            {
                const label u=part[i],v=part.nextLabel(i);
                if( !rim.erase({v,u}) && !rim.emplace(Edge{u,v},1).second ) return false;
            }
        }
        forAll(g,i) if( !rim.erase({g[i],g.nextLabel(i)}) ) return false;
        return rim.empty() && mag(volume-2.0/3)<1e-10 && pieces.size()==8;
    };
    return independentDivider(g,p,4,a,b,check) && !independentDivider(g,p,4,b,a,check);
}

static bool railFixture()
{
    pointField x(30);
    face g(30);
    forAll(g,i)
    {
        g[i]=i;
        x[i]=point(i<15 ? i : 29-i,i>=15,0);
    }
    label trials=0;
    bool sound=true;
    auto check=[&](const std::vector<face>& parts,label,label,label)
    {
        ++trials;
        std::map<Edge,label> rim;
        scalar area=0;
        for( const face& part:parts )
        {
            area+=mag(part.area(x));
            forAll(part,i)
            {
                const label a=part[i],b=part.nextLabel(i);
                if( !rim.erase({b,a}) && !rim.emplace(Edge{a,b},1).second ) sound=false;
            }
        }
        forAll(g,i) if( !rim.erase({g[i],g.nextLabel(i)}) ) sound=false;
        sound&=rim.empty() && mag(area-14)<1e-10;
        return false;
    };
    localRepair::staggeredPanels(g,x,check);
    if( !sound || trials!=6 ) return false;
    x[5].z()=0.25;
    localRepair::staggeredPanels(g,x,check);
    return trials==6;
}

// A two-row belt and a one-row receiver. The inserted cap must point
// up from the lower cell, with the outside faces entirely unchanged.
static bool receiverFixture()
{
    Trial t;
    pointField x(12);
    for( label k=0; k<3; ++k ) for( label i=0; i<4; ++i )
        x[4*k+i]=point(i==1 || i==2,i>=2,0.5*k);
    t.slot(5);
    auto part=[&](label i,label j,label k,label l)
    {
        face g(4);
        g[0]=i; g[1]=j; g[2]=k; g[3]=l;
        t.add(std::move(g),0,-1,-1,t.pieces.size());
    };
    part(0,3,2,1);
    for( label i=0; i<8; ++i )
    {
        const label j=i%4==3 ? i-3 : i+1;
        part(i,j,j+4,i+4);
    }
    part(8,9,10,11);
    const auto before=t.pieces;
    if( divideReceiver(t,0,x,[](const Piece& p){return p.original>=1 && p.original<=4;})>=0
     || t.pieces.size()!=10 || t.parent.size()!=1 ) return false;
    if( divideReceiver(t,0,x,[](const Piece& p){return p.original>=5;})!=1
     || t.pieces.size()!=11 || t.parent.size()!=2 || t.parent[1]!=5 ) return false;
    scalar v[2]={0,0};
    for( label i=0; i<11; ++i )
    {
        const Piece& p=t.pieces[i];
        if( i<10 && (p.original!=i || p.g!=before[i].g || p.a!=(i>=5)) ) return false;
        const scalar d=(p.g.area(x)&p.g.centre(x))/3;
        v[p.a]+=d;
        if( p.b>=0 ) v[p.b]-=d;
    }
    return mag(v[0]-0.5)<1e-10 && mag(v[1]-0.5)<1e-10
        && mag(t.pieces.back().g.area(x)-vector(0,0,1))<1e-10;
}

// A tetrahedron with one edge represented by a two-edge chain on
// the opposite side. Only the exact single-patch seam is repairable.
static bool surfaceFixtures()
{
    for( label variant=0; variant<6; ++variant )
    {
        pointField p(5);
        p[0]=point(0,0,0); p[1]=point(1,0,0);
        p[2]=point(0,1,0); p[3]=point(0,0,1);
        p[4]=point(0.5,variant==1 ? 1e-4 : 0,0);
        LongList<labelledTri> tris;
        tris.append(labelledTri(0,1,2,0));
        tris.append(labelledTri(1,4,3,variant==2 ? 1 : 0));
        tris.append(variant==3 ? labelledTri(0,4,3,0) : labelledTri(4,0,3,0));
        tris.append(labelledTri(0,2,3,0));
        tris.append(labelledTri(2,1,3,0));
        edgeLongList features;
        if( variant==4 ) features.append(edge(0,1));
        if( variant==5 ) features.append(edge(1,4));
        triSurf surf(tris,geometricSurfacePatchList(2),features,p);
        const label subset=surf.addFacetSubset("cap");
        surf.addFacetToSubset(subset,0);
        surf.facetCentres();
        surf.facetNormals();
        const label n=conformSurfaceEdges(surf);
        if( n!=(variant==0) || surf.size()!=5+n || surf.facetCentres().size()!=5+n
         || surf.facetNormals().size()!=5+n || conformSurfaceEdges(surf) ) return false;
        forAll(p,i) if( p[i]!=surf.points()[i] ) return false;
        if( n )
        {
            const auto& ef=surf.edgeFacets();
            forAll(surf.edges(),i) if( ef.sizeOfRow(i)!=2 ) return false;
            DynList<label> ids;
            surf.facetInSubsets(5,ids);
            if( ids.size()!=1 || ids[0]!=subset
             || mag(surf[0].area(p)+surf[5].area(p)-tris[0].area(p))>1e-12 ) return false;
        }
    }
    return true;
}

// The two sides of a saddle can each select a valid diagonal without
// sharing one. Construction must use the same base for both cells.
static bool clearanceFixtures()
{
    using namespace localRepair;
    const point q[]={{-1,-1,0.2},{1,-1,-0.2},{1,1,0.2},{-1,1,-0.2}};
    auto f=[&](label i) { return q[i]; };
    auto r=[&](label i) { return q[3-i]; };
    const point fc(Zero), lo(0,0,-0.1), hi(0,0,0.1), far(0,0,0.3);
    if( !clearAtCentres(4,f,fc,lo,nullptr,1e-7)
     || !clearAtCentres(4,r,fc,hi,nullptr,1e-7)
     || clearAtCentres(4,f,fc,lo,&hi,1e-7)
     || !clearAtCentres(4,f,fc,-far,&far,1e-7)
     || clearAtCentres(4,f,fc,lo,&far,0.2)
     || clearAtCentres(2,f,fc,lo,&far,0) ) return false;

    // Three active planes require interval clipping along their
    // intersection. Adding a wall band then makes that corner unreachable.
    const vector X(1,0,0), Y(0,1,0), Z(0,0,1);
    for( scalar scale : {1e-5,1.0,1e3} )
    {
        const point o=scale*point(100,-40,61);
        const point a=o-0.1*scale*X, b=o-0.2*scale*Y, c=o-0.3*scale*Z;
        centreWindow w(o,scale);
        vector d;
        if( !w.triangle(a,a+scale*Y,a+scale*Z,1)
         || !w.triangle(b,b+scale*Z,b+scale*X,1)
         || !w.triangle(c,c+scale*Y,c+scale*X,-1)
         || !w.target(d)
         || mag(d/scale+vector(0.1000001,0.2000001,0.3000001))>1e-9
         || !w.wall(o+0.5*scale*Z,Z) || w.target(d) ) return false;
        centreWindow opposed(o,scale);
        if( !opposed.triangle(a,a+scale*Y,a+scale*Z,1)
         || !opposed.triangle(o,o+scale*Y,o+scale*Z,-1)
         || opposed.target(d) || opposed.triangle(o,o,o,1)
         || opposed.wall(o-scale*Z,Z) ) return false;
    }
    return true;
}

// The volume fixture has an oblique source edge at x+y=15, z=-0.6.
// Sample both sides of its projection bound using the real octree.
static bool footprintTest(meshOctree& tree)
{
    face g(4);
    pointField p(4);
    forAll(g,i) g[i]=i;
    p[0]=point(6.4,7,-0.59); p[1]=point(8.4,7,-0.59);
    p[2]=point(8.4,8,-0.59); p[3]=point(6.4,8,-0.59);
    using footprint=localRepair::sourceWallFootprint;
    const footprint legal(tree,Ids{0},g,p,0.1);
    const footprint shallow(tree,Ids{0},g,p,0.005);
    const footprint foreign(tree,Ids{1},g,p,0.1);
    if( legal.chords.size()!=1 || legal.hubs.empty() || !shallow.hubs.empty()
     || !shallow.chords.empty() || !foreign.chords.empty() || !foreign.hubs.empty() )
        return false;
    const auto& chord=legal.chords[0];
    for( const auto& e : {chord.a,chord.b} )
        if( mag(e.position.x()+e.position.y()-15)>1e-6
         || mag(e.position.z()+0.6)>1e-6 || mag(e.offset-0.01)>1e-6 ) return false;
    return true;
}

// Every face must be used by its owner and (if internal) its neighbour.
// Check the two orientations of each cell edge independently of the
// decomposition test, and catch stale hub labels after point compaction.
static bool sharedAddressing(const polyMeshGen& mesh)
{
    const label nf=mesh.faces().size(), ni=mesh.nInternalFaces();
    std::vector<label> used(nf,0);
    std::vector<bool> points(mesh.points().size(),false);
    forAll(mesh.cells(),c)
    {
        std::map<Edge,Ids> directed;
        for( label f : mesh.cells()[c] )
        {
            if( f<0 || f>=nf ) return false;
            const bool own=mesh.owner()[f]==c;
            if( !own && (f>=ni || mesh.neighbour()[f]!=c) ) return false;
            const label mask=own ? 1 : 2;
            if( used[f]&mask ) return false;
            used[f]|=mask;
            const face& g=mesh.faces()[f];
            if( g.size()<3 ) return false;
            forAll(g,i)
            {
                const label a=g[i], b=g.nextLabel(i);
                if( a<0 || a>=mesh.points().size() || a==b ) return false;
                points[a]=true;
                directed[edgeKey(a,b)].push_back(own ? a : b);
            }
        }
        for( const auto& kv : directed )
            if( kv.second.size()!=2 || kv.second[0]==kv.second[1] ) return false;
    }
    for( label i=0; i<nf; ++i ) if( used[i]!=(i<ni ? 3 : 1) ) return false;
    return std::find(points.begin(),points.end(),false)==points.end();
}

static int sharedFansTest
(
    polyMeshGen& mesh, const labelHashSet& bad, meshOctree& tree,
    const std::vector<Ids>& regions, const pointField& original, bool stagger
)
{
    const label nc=mesh.cells().size(), nf=mesh.faces().size(), ni=mesh.nInternalFaces();
    const label hub=original.size()-1;
    if( bad.size()!=4 || !sharedAddressing(mesh) ) return 31;
    for( label f : bad.sortedToc() )
        if( f>=ni || mesh.faces()[f].size()!=3 || mesh.faces()[f].which(hub)<0 ) return 32;

    // Start on the pentagon. Its neighbour is the square with the
    // failing fan, across the vertical strip at x=2.
    label seed=-1, other=-1, strip=-1;
    for( label f=ni; f<nf; ++f )
    {
        const face& g=mesh.faces()[f];
        const point p=g.centre(original);
        if( mag(p.z()+0.45)>1e-8 ) continue;
        if( g.size()==5 ) seed=f;
        if( mag(p-point(2.5,1.5,-0.45))<1e-8 ) other=f;
    }
    if( seed<0 || other<0 ) return 33;
    const label left=mesh.owner()[seed], right=mesh.owner()[other];
    for( label f : mesh.cells()[left] )
        if( f<ni && (mesh.owner()[f]==right || mesh.neighbour()[f]==right) ) strip=f;
    if( stagger )
    {
        // Protect the second subpanel, not the first wall-adjacent one.
        strip=-1;
        for( label f : mesh.cells()[left] )
            if( f<ni && mag(mesh.faces()[f].centre(original)-point(2,1.5,-0.225))<1e-8 ) strip=f;
    }
    if( strip<0 ) return 34;
    const labelList starts(1,seed);
    Ids patch(nf,-1);
    for( label h=ni; h<nf; ++h ) patch[h]=mesh.faceIsInPatch(h);
    if( regions.size()==2 && (patch[seed]!=0 || patch[other]!=1) ) return 55;
    std::vector<face> faces;
    std::vector<cell> cells;
    forAll(mesh.faces(),i) faces.push_back(mesh.faces()[i]);
    forAll(mesh.cells(),i) cells.push_back(mesh.cells()[i]);
    const labelList own(mesh.owner()), nei(mesh.neighbour());
    meshOctreeCreator(tree).createOctreeWithRefinedBoundary(3);
    auto blocked=[&]()
    {
        cartesianMeshGenerator::topologyStats s;
        stackRepair(mesh,bad,3.5,tree,regions,s).growSharedEdges(starts);
        if( s.sharedStrips || s.volumeRepairs || mesh.points().size()!=original.size()
         || mesh.faces().size()!=nf || mesh.cells().size()!=nc || mesh.nInternalFaces()!=ni
         || mesh.owner()!=own || mesh.neighbour()!=nei ) return false;
        forAll(original,i) if( original[i]!=mesh.points()[i] ) return false;
        forAll(mesh.faces(),i)
            if( faces[i].size()!=mesh.faces()[i].size()
             || !std::equal(faces[i].begin(),faces[i].end(),mesh.faces()[i].begin()) ) return false;
        forAll(mesh.cells(),i)
            if( cells[i].size()!=mesh.cells()[i].size()
             || !std::equal(cells[i].begin(),cells[i].end(),mesh.cells()[i].begin()) ) return false;
        return true;
    };
    for( label f : {strip,bad.sortedToc()[0]} )
    {
        const label tag=mesh.addFaceSubset("monitor");
        mesh.addFaceToSubset(tag,f);
        if( !blocked() ) return 35;
        mesh.removeFaceSubset(tag);
    }
    const label pin=mesh.addPointSubset("lockHub");
    mesh.addPointToSubset(pin,hub);
    if( !blocked() ) return 36;
    mesh.removePointSubset(pin);
    const label zone=mesh.addCellSubset("differentZone");
    mesh.addCellToSubset(zone,right);
    if( !blocked() ) return 37;
    mesh.removeCellSubset(zone);

    const label wall=mesh.addFaceSubset("measuredWall");
    mesh.addFaceToSubset(wall,seed);
    cartesianMeshGenerator::topologyStats s;
    stackRepair(mesh,bad,3.5,tree,regions,s).growSharedEdges(starts);
    if( s.sharedStrips!=1 || s.volumeRepairs!=1 || s.volumeFaces!=bad.size() ) return 38;
    if( s.sharedStaggered!=(stagger ? 1 : 0) ) return 49;
    // Two left rows and two or four right rows. The new edge receives
    // one point at each distinct level, replacing two existing hubs.
    const label rightRows=stagger ? 4 : 2;
    if( mesh.cells().size()!=nc+2+rightRows || mesh.points().size()!=original.size()+rightRows-1
     || mesh.faces().size()-mesh.nInternalFaces()!=nf-ni+2 || !sharedAddressing(mesh) ) return 39;
    for( label p=0; p<original.size()-2; ++p ) if( original[p]!=mesh.points()[p] ) return 40;
    for( label p=original.size()-2; p<mesh.points().size(); ++p )
    {
        const point& q=mesh.points()[p];
        if( mag(q.x()-2)>1e-8 || q.y()<=1 || q.y()>=2 ) return 41;
    }
    for( label f=ni; f<nf; ++f )
    {
        if( f==seed || f==other ) continue;
        bool found=false;
        for( label g=mesh.nInternalFaces(); g<mesh.faces().size(); ++g )
            if( mesh.faceIsInPatch(g)==patch[f] && face::compare(faces[f],mesh.faces()[g])==1 )
            { found=true; break; }
        if( !found ) return 42;
    }
    const auto& named=polyMeshGenModifier(mesh).faceSubsetsAccess().at(wall);
    // The field overload indexes the vertices of this face. Passing
    // pointFieldPMG directly selects the static whole-ring template.
    const pointField& current=mesh.points();
    label measured=0;
    forAll(mesh.faces(),f) if( named.contains(f) )
    {
        const point x=mesh.faces()[f].centre(current);
        if( f<mesh.nInternalFaces() || x.x()>=2 || x.y()<1 || x.y()>2
         || mag(x.z()+0.45)>1e-8 ) return 43;
        ++measured;
    }
    if( measured!=2 ) return 43;
    if( regions.size()==2 )
    {
        if( mesh.boundaries().size()!=2 || mesh.boundaries()[1].patchName()!="partition" )
            return 56;
        scalar area=0;
        for( label h=mesh.nInternalFaces(); h<mesh.faces().size(); ++h )
        {
            const face& g=mesh.faces()[h];
            if( mesh.faceIsInPatch(h)!=1 ) continue;
            for( label v:g ) if( current[v].x()<2-1e-12 ) return 57;
            area+=mag(g.area(current));
        }
        if( mag(area-6)>1e-9 ) return 58;
        Info<< "Shared partition labels and areas retained" << endl;
    }
    mesh.write();
    if( stagger ) Info<< "Shared stagger advanced through two and four rows" << endl;
    else Info<< "Shared edge advanced through pentagon and quad fans" << endl;
    return 0;
}

// More eligible pairs than one batch. Commit them in seed order
// even if the worker that finishes first is at the end of the batch.
static int sharedBatchTest
(
    polyMeshGen& mesh, const labelHashSet& bad, meshOctree& tree,
    const std::vector<Ids>& regions, const pointField& original
)
{
    const label count=144;
    const label nc=mesh.cells().size(), nf=mesh.faces().size(), ni=mesh.nInternalFaces();
    if( bad.size()!=4*count || !sharedAddressing(mesh) ) return 44;
    DynamicList<label> starts;
    for( label f=ni; f<nf; ++f )
    {
        const point x=mesh.faces()[f].centre(original);
        if( mag(x.z()+0.45)<1e-8 && label(x.x())%4==1 && label(x.y())%4==1 )
            starts.append(f);
    }
    if( starts.size()!=count ) return 45;
    const label monitor=mesh.addFaceSubset("tail");
    const face last=mesh.faces()[ni-1];
    mesh.addFaceToSubset(monitor,ni-1);
    meshOctreeCreator(tree).createOctreeWithRefinedBoundary(3);
    cartesianMeshGenerator::topologyStats s;
    const auto begin=std::chrono::steady_clock::now();
    stackRepair(mesh,bad,3.5,tree,regions,s).growSharedEdges(starts);
    const auto duration=std::chrono::steady_clock::now()-begin;
    if( s.sharedStrips!=count || s.sharedFanRepairs!=count
     || s.sharedRepairedFaces!=bad.size() || s.volumeFaces!=bad.size()
     || s.sharedTrials!=s.sharedStrips+s.sharedRejectCells+s.sharedRejectSurface
     || s.sharedWorkers<1 || s.sharedWorkers>threadBudget::requested() ) return 46;
    if( mesh.cells().size()!=nc+4*count || mesh.points().size()!=original.size()-count
     || mesh.nInternalFaces()!=ni-2*count || mesh.faces().size()!=nf
     || !sharedAddressing(mesh) ) return 47;
    const auto& named=polyMeshGenModifier(mesh).faceSubsetsAccess().at(monitor);
    label matches=0;
    forAll(mesh.faces(),f) if( named.contains(f) )
    {
        if( f>=mesh.nInternalFaces() || !face::compare(last,mesh.faces()[f]) ) return 48;
        ++matches;
    }
    if( matches!=1 ) return 48;
    mesh.write();
    Info<< "Shared batch rebuilt " << count << " pairs, team " << s.sharedWorkers
        << ", repair time " << std::chrono::duration<double>(duration).count() << " s" << endl;

    // Force concurrent misses outside the source after timing the repair.
    // They must neither produce a triangle nor flood the warning stream.
    label hits=0;
    # ifdef USE_OMP
    # pragma omp parallel for reduction(+:hits)
    # endif
    for( label k=0; k<128; ++k )
    {
        const point far(1e8+k,1e8,1e8);
        point q=far;
        scalar d=GREAT;
        label triangle=-1;
        tree.findNearestSurfacePointInRegion(q,d,triangle,0,far);
        if( triangle>=0 ) ++hits;
    }
    return hits ? 50 : 0;
}

// Each centre seed has two writable opposite edges. The surrounding
// named dividers isolate three columns and must survive publication.
static int sharedChainTest
(
    polyMeshGen& mesh, const labelHashSet& bad, meshOctree& tree,
    const std::vector<Ids>& regions, const pointField& original
)
{
    const label count=144, n=48, firstHub=original.size()-3*count;
    const label nc=mesh.cells().size(), nf=mesh.faces().size(), ni=mesh.nInternalFaces();
    if( bad.size()!=12*count || !sharedAddressing(mesh) ) return 51;
    auto group=[](label c)
    {
        const label x=c%48, y=(c/48)%48;
        return x<45 && x%5>=1 && x%5<=3 && y%3==1 ? 9*(y/3)+x/5 : -1;
    };
    DynamicList<label> starts;
    for( label f=ni; f<nf; ++f )
    {
        const label c=mesh.owner()[f];
        if( group(c)>=0 && (c%n)%5==2 && mag(mesh.faces()[f].centre(original).z()+0.45)<1e-8 )
            starts.append(f);
    }
    if( starts.size()!=count ) return 52;
    const label border=mesh.addFaceSubset("perimeters");
    const label lock=mesh.addFaceSubset("sharedPanel");
    std::set<Ids> protectedFaces;
    auto key=[](const face& f)
    {
        Ids ids(f.begin(),f.end());
        std::sort(ids.begin(),ids.end());
        return ids;
    };
    label locked=0;
    for( label f=0; f<ni; ++f )
    {
        const label a=mesh.owner()[f], b=mesh.neighbour()[f];
        if( group(a)!=group(b) )
        {
            mesh.addFaceToSubset(border,f);
            protectedFaces.insert(key(mesh.faces()[f]));
        }
        else if( group(a)>=0 && a<n*n && b==a+1 && (a%n)%5==1 )
        {
            mesh.addFaceToSubset(lock,f);
            ++locked;
        }
    }
    if( locked!=count || label(protectedFaces.size())!=24*count ) return 53;
    meshOctreeCreator(tree).createOctreeWithRefinedBoundary(3);
    // A protected shared panel must block a three-column transaction.
    const labelList own(mesh.owner()), nei(mesh.neighbour());
    std::vector<face> before;
    forAll(mesh.faces(),i) before.push_back(mesh.faces()[i]);
    cartesianMeshGenerator::topologyStats blocked;
    stackRepair(mesh,bad,3.5,tree,regions,blocked).growConnectedEdges(starts);
    if( blocked.chainRepairs || mesh.faces().size()!=nf || mesh.cells().size()!=nc
     || mesh.points().size()!=original.size() || mesh.owner()!=own || mesh.neighbour()!=nei )
        return 54;
    forAll(original,i) if( original[i]!=mesh.points()[i] ) return 55;
    forAll(mesh.faces(),f) if( face::compare(before[f],mesh.faces()[f])!=1 ) return 56;
    mesh.removeFaceSubset(lock);

    cartesianMeshGenerator::topologyStats s;
    const auto begin=std::chrono::steady_clock::now();
    stackRepair(mesh,bad,3.5,tree,regions,s).growConnectedEdges(starts);
    const auto duration=std::chrono::steady_clock::now()-begin;
    if( s.chainRepairs!=count || s.chainRepairedFaces!=bad.size() || s.chainStaggered
     || s.chainTrials!=s.chainRepairs+s.chainRejectSurface+s.chainRejectCells
     || s.chainWorkers<1 || s.chainWorkers>threadBudget::requested() ) return 57;
    if( mesh.cells().size()!=nc || !sharedAddressing(mesh) ) return 58;
    for( label i=0; i<firstHub; ++i ) if( mesh.points()[i]!=original[i] ) return 59;
    const auto& named=polyMeshGenModifier(mesh).faceSubsetsAccess().at(border);
    forAll(mesh.faces(),f) if( named.contains(f) )
        if( f>=mesh.nInternalFaces() || !protectedFaces.erase(key(mesh.faces()[f])) ) return 60;
    if( !protectedFaces.empty() ) return 61;
    // Each old failed hub was at z=0.04. Both shared edges need new
    // points on the wall, the first interface and the transition.
    std::set<Edge> seams;
    for( label i=firstHub; i<mesh.points().size(); ++i )
    {
        const point& p=mesh.points()[i];
        if( mag(p.z()-0.04)<1e-8 ) return 62;
        const label x=std::lround(p.x()), y=std::floor(p.y());
        const label k=std::lround((p.z()+0.45)/0.30);
        if( x<45 && (x%5==2 || x%5==3) && y%3==1 && mag(p.x()-x)<1e-7
         && k>=0 && k<=2 && mag(p.z()+0.45-0.30*k)<1e-7 )
            seams.emplace(n*y+x,k);
    }
    if( label(seams.size())!=6*count ) return 63;
    mesh.write();
    Info<< "Shared chain rebuilt " << count << " triples, team " << s.chainWorkers
        << ", repair time " << std::chrono::duration<double>(duration).count() << " s" << endl;
    return 0;
}

// Two opposing saddles. A pair can split either one, but then the
// other is still incident on a trial cell and has no common base.
static int automaticChainTest
(
    polyMeshGen& mesh, const labelHashSet& bad, meshOctree& tree,
    const std::vector<Ids>& regions, const pointField& original, bool stepped, bool ridge
)
{
    const label nc=mesh.cells().size(), nf=mesh.faces().size(), ni=mesh.nInternalFaces();
    if( bad.size()!=2 || !sharedAddressing(mesh) ) return 64;
    const label border=mesh.addFaceSubset("perimeter");
    auto inside=[](label c) { return c>=60 || (c%15>=6 && c%15<=8); };
    for( label f=0; f<ni; ++f )
        if( inside(mesh.owner()[f])!=inside(mesh.neighbour()[f]) )
            mesh.addFaceToSubset(border,f);
    label seed=-1;
    for( label f=ni; f<nf; ++f )
        if( mag(mesh.faces()[f].centre(original)-point(2.5,3,stepped ? -1.1 : -0.825))<1e-8 ) seed=f;
    if( seed<0 ) return 65;
    for( label f : bad.sortedToc() )
        if( f>=ni || (mesh.owner()[f]!=mesh.owner()[seed] && mesh.neighbour()[f]!=mesh.owner()[seed]) )
            return 66;
    const labelList starts(1,seed);
    meshOctreeCreator(tree).createOctreeWithRefinedBoundary(3);
    cartesianMeshGenerator::topologyStats pairs;
    stackRepair(mesh,bad,3.5,tree,regions,pairs).growSharedEdges(starts);
    if( pairs.sharedCandidates!=2 || !pairs.sharedTrials || pairs.sharedStrips
     || mesh.cells().size()!=nc || mesh.faces().size()!=nf || mesh.points().size()!=original.size() )
        return 67;
    forAll(original,i) if( mesh.points()[i]!=original[i] ) return 68;

    std::vector<face> oldFaces;
    std::vector<cell> oldCells;
    if( ridge )
    {
        forAll(mesh.faces(),i) oldFaces.push_back(mesh.faces()[i]);
        forAll(mesh.cells(),i) oldCells.push_back(mesh.cells()[i]);
    }
    if( ridge )
    {
        cartesianMeshGenerator::topologyStats s;
        stackRepair(mesh,bad,3.5,tree,regions,s).growConnectedEdges(starts);
        if( !s.chainCandidates || !s.chainRejectSurface || s.volumeRepairs
         || mesh.points().size()!=original.size() || mesh.faces().size()!=nf
         || mesh.cells().size()!=nc || !sharedAddressing(mesh) ) return 88;
        forAll(original,i) if( mesh.points()[i]!=original[i] ) return 89;
        forAll(mesh.faces(),i)
            if( mesh.faces()[i].size()!=oldFaces[i].size() ||
                !std::equal(oldFaces[i].begin(),oldFaces[i].end(),mesh.faces()[i].begin()) ) return 90;
        forAll(mesh.cells(),i)
            if( mesh.cells()[i].size()!=oldCells[i].size() ||
                !std::equal(oldCells[i].begin(),oldCells[i].end(),mesh.cells()[i].begin()) ) return 91;
        Info<< "Rejected off-surface chord without changing the mesh" << endl;
    }
    cartesianMeshGenerator::topologyStats s;
    stackRepair(mesh,bad,3.5,tree,regions,s).growFronts(starts,labelList());
    if( !s.sharedTrials || s.sharedStrips || s.chainStaggered!=label(stepped)
     || s.chainRepairs!=label(!ridge) || s.frontDoubleRepairs!=label(ridge)
     || s.chainRepairedFaces+s.frontRepairedFaces!=2 || !sharedAddressing(mesh) ) return 69;
    forAll(original,i) if( mesh.points()[i]!=original[i] ) return 70;
    if( stepped )
    {
        label hanging=0;
        for( label i=original.size(); i<mesh.points().size(); ++i )
            if( mag(mesh.points()[i].z()-0.275)<1e-8 ) ++hanging;
        if( hanging!=2 ) return 85;
    }
    // Re-measure the children of all three wall faces independently.
    // The ridge case must not take the attractive but off-surface
    // chord between the two midpoint projections.
    const pointField& pts=mesh.points();
    label inspected=0;
    for( label f=mesh.nInternalFaces(); f<mesh.faces().size(); ++f )
    {
        const face& wall=mesh.faces()[f];
        if( wall.centre(pts).z()>-0.8 ) continue;
        bool changed=false;
        for( label v : wall ) if( v>=original.size() ) changed=true;
        if( !changed ) continue;
        ++inspected;
        const scalar limit=0.0025*mag(wall.area(pts));
        for( label i=-1; i<wall.size(); ++i )
        {
            const point x=i<0 ? wall.centre(pts) : 0.5*(pts[wall[i]]+pts[wall.nextLabel(i)]);
            point q=x;
            scalar d=GREAT;
            label triangle=-1;
            tree.findNearestSurfacePointInRegion(q,d,triangle,0,x);
            if( triangle<0 || !(magSqr(q-x)<=limit) ) return 86;
        }
    }
    if( inspected<3 ) return 87;
    mesh.write();
    Info<< "Opposite failed panels reached connected fallback" << endl;
    return 0;
}

// A single seed at the end of an L. Only the seed has a failed fan.
// The middle must also find the healthy arm on its adjacent edge.
static int sharedCornerTest
(
    polyMeshGen& mesh, const labelHashSet& bad, meshOctree& tree,
    const std::vector<Ids>& regions, const pointField& original
)
{
    const label nc=mesh.cells().size(), ni=mesh.nInternalFaces(), nf=mesh.faces().size();
    const label fixed=original.size()-3;
    if( bad.size()!=4 || !sharedAddressing(mesh) ) return 71;
    for( label f : bad.sortedToc() )
        if( mesh.owner()[f]!=11 || mesh.neighbour()[f]!=36 ) return 72;
    auto inside=[](label c) { return c%25==11 || c%25==12 || c%25==17; };
    const label border=mesh.addFaceSubset("cornerPerimeter");
    const label walls=mesh.addFaceSubset("cornerWalls");
    label seed=-1, guards=0;
    std::vector<face> old(3);
    for( label f=0; f<ni; ++f )
        if( inside(mesh.owner()[f])!=inside(mesh.neighbour()[f]) )
        {
            mesh.addFaceToSubset(border,f);
            ++guards;
        }
    for( label f=ni; f<nf; ++f )
    {
        const label c=mesh.owner()[f];
        if( c>=25 || !inside(c) ) continue;
        if( c==11 ) seed=f;
        old[c==11 ? 0 : c==12 ? 1 : 2]=mesh.faces()[f];
        mesh.addFaceToSubset(walls,f);
    }
    if( seed<0 || guards!=24 ) return 73;
    // Independently sum the three columns, including transition cells.
    // This catches a missing closing triangle even when the two signed
    // errors exactly cancel over the entire repaired region.
    auto volumes=[&]()
    {
        std::vector<scalar> sum(3,0);
        skewnessSmoother geometry(mesh,skewnessSmoother::geometryOnly());
        forAll(mesh.cells(),c)
        {
            point x;
            scalar v;
            geometry.cellCentreAndVolume(c,x,v);
            const label ij=label(x.x())+5*label(x.y());
            if( inside(ij) ) sum[ij==11 ? 0 : ij==12 ? 1 : 2]+=v;
        }
        return sum;
    };
    const auto before=volumes();
    meshOctreeCreator(tree).createOctreeWithRefinedBoundary(3);
    cartesianMeshGenerator::topologyStats s;
    stackRepair(mesh,bad,3.5,tree,regions,s).growConnectedEdges(labelList(1,seed));
    if( s.chainRepairs!=1 || s.chainRepairedFaces!=4 || s.chainStaggered
     || mesh.cells().size()!=nc || mesh.points().size()!=fixed+6
     || mesh.faces().size()-mesh.nInternalFaces()!=nf-ni || !sharedAddressing(mesh) )
        return 74;
    const pointField& p=mesh.points();
    for( label i=0; i<fixed; ++i ) if( p[i]!=original[i] ) return 75;
    label a=-1, b=-1;
    for( label i=fixed; i<mesh.points().size(); ++i )
    {
        if( mag(p[i].z()+0.45)>1e-7 ) continue;
        if( mag(p[i].x()-2)<1e-7 && p[i].y()>2 && p[i].y()<3 ) a=i;
        if( mag(p[i].y()-3)<1e-7 && p[i].x()>2 && p[i].x()<3 ) b=i;
    }
    if( a<0 || b<0 ) return 76;
    // Vertices 14, 20, 21 form the two original edges. Both new
    // nodes must be projected away from their old straight segments.
    const point x=p[14]+(p[a].y()-2)*(p[20]-p[14]);
    const point y=p[20]+(p[b].x()-2)*(p[21]-p[20]);
    if( mag(x-p[a])<0.01 || mag(y-p[b])<0.01 ) return 77;
    const scalar closing=((p[20]-p[a]) & ((p[b]-p[a])^(p[21]-p[a])))/6;
    if( mag(closing)<1e-5 ) return 78;
    const auto& named=polyMeshGenModifier(mesh).faceSubsetsAccess().at(walls);
    const auto after=volumes();
    std::set<label> seen;
    forAll(mesh.faces(),f) if( named.contains(f) )
    {
        const face& g=mesh.faces()[f];
        const label arm=g.which(a)<0 ? 2 : (g.which(b)<0 ? 0 : 1);
        if( f<mesh.nInternalFaces() || mesh.faceIsInPatch(f)!=0 || !seen.insert(arm).second
         || g.size()!=(arm==1 ? 6 : 5) || g.area(p).z()>-0.99 ) return 79;
        const face& was=old[arm];
        for( label v : was ) if( g.which(v)<0 ) return 80;
        const scalar bound=0.0025*mag(g.area(p));
        if( sqr(g.centre(p).z()+0.45)>bound ) return 81;
        forAll(g,i)
            if( sqr(0.5*(p[g[i]].z()+p[g.nextLabel(i)].z())+0.45)>bound ) return 82;
        const scalar raw=(((g.centre(p)-p[a]) & g.area(p))
            -((was.centre(original)-p[a]) & was.area(original)))/3;
        const scalar corrected=raw+(arm==1 ? -closing : arm==2 ? closing : 0);
        if( mag(after[arm]-before[arm]-corrected)>1e-7 ) return 83;
    }
    if( seen.size()!=3 ) return 84;
    mesh.write();
    Info<< "Adjacent wall edges projected through healthy neighbour" << endl;
    return 0;
}

// Retain every physical layer and close unequal seam heights on B.
// No common height exists across all three columns, in either order.
static int transitionFrontTest
(
    polyMeshGen& mesh, const labelHashSet& bad, meshOctree& tree,
    const std::vector<Ids>& regions, const pointField& original, bool batch, bool core
)
{
    const label nc=mesh.cells().size(), nf=mesh.faces().size(), ni=mesh.nInternalFaces();
    const labelList own(mesh.owner()), nei(mesh.neighbour());
    const label nx=batch ? 60 : 5, ny=batch ? 36 : 3, stride=nx*ny;
    const label groups=stride/15;
    const scalar dz=core ? 0.15 : 0.3;
    // Each 5x3 tile has three columns A/B/C. Mirroring exchanges A
    // and C. Account for the two merged bands before tagging cells.
    auto role=[&](label c) -> label
    {
        const label x=c%nx, y=c/nx%ny;
        if( y%3!=1 || x%5<1 || x%5>3 ) return 0;
        return (x/5+y/3)%2 ? 4-x%5 : x%5;
    };
    Ids grid;
    for( label c=0; c<4*stride; ++c )
        if( !(role(c)==1 && c/stride==1) && !(role(c)==3 && c/stride==2) )
            grid.push_back(c);
    if( nc!=label(grid.size()) || !sharedAddressing(mesh) ) return 107;
    auto key=[](const face& g)
    {
        Ids ids(g.begin(),g.end());
        std::sort(ids.begin(),ids.end());
        return ids;
    };
    const label border=mesh.addFaceSubset("transitionShell");
    const label lock=mesh.addFaceSubset("transitionLocked");
    std::set<Ids> guard;
    DynamicList<label> starts;
    label stops=0, locked=0;
    for( label f=0; f<nf; ++f )
    {
        const label a=grid[own[f]];
        if( f>=ni )
        {
            if( role(a)==1 && a<stride && mesh.faces()[f].normal(original).z()<-0.9 )
                starts.append(f);
            continue;
        }
        const label b=grid[nei[f]];
        const bool cap=a/stride==2 && b==a+stride;
        const bool endA=cap && role(a)==1;
        if( (role(a)>0)!=(role(b)>0) || endA )
        {
            stops+=endA;
            mesh.addFaceToSubset(border,f);
            guard.insert(key(mesh.faces()[f]));
        }
        if( cap && role(a)==2 )
        {
            ++locked;
            mesh.addFaceToSubset(lock,f);
        }
    }
    if( starts.size()!=groups || stops!=(core ? 2 : 1)*groups || locked!=groups ) return 108;
    meshOctreeCreator(tree).createOctreeWithRefinedBoundary(3);
    // With B's third cap protected, the remaining shorter transition
    // would change its old volume by over 10%. Do not publish it.
    cartesianMeshGenerator::topologyStats blocked;
    stackRepair(mesh,bad,3.5,tree,regions,blocked).growVariableFronts(starts);
    if( blocked.frontRepairs || blocked.frontRejectCells<groups || blocked.frontCandidates!=groups
     || mesh.cells().size()!=nc || mesh.faces().size()!=nf
     || mesh.points().size()!=original.size() || mesh.owner()!=own || mesh.neighbour()!=nei )
    {
        Info<< "Locked transition candidates " << blocked.frontCandidates
            << " cell rejections " << blocked.frontRejectCells
            << " repairs " << blocked.frontRepairs << endl;
        return 109;
    }
    forAll(original,i) if( original[i]!=mesh.points()[i] ) return 110;
    mesh.removeFaceSubset(lock);

    cartesianMeshGenerator::topologyStats s;
    const auto begin=std::chrono::steady_clock::now();
    stackRepair(mesh,bad,3.5,tree,regions,s).growVariableFronts(starts);
    const auto elapsed=std::chrono::steady_clock::now()-begin;
    if( s.frontRepairs!=groups || s.frontColumns!=3*groups || s.frontRepairedFaces!=bad.size()
     || !sharedAddressing(mesh) || mesh.cells().size()!=nc ) return 111;
    // The two hubs vanish. One new point per original panel edge:
    // on A-B at levels 0,1,2 and B-C at levels 0,1,2,3.
    const label keep=original.size()-2*groups;
    if( mesh.points().size()!=keep+7*groups ) return 112;
    for( label v=0; v<keep; ++v ) if( mesh.points()[v]!=original[v] ) return 113;
    std::set<std::pair<label,label>> rails;
    for( label j=1; j<ny; j+=3 ) for( label i=0; i<nx; i+=5 )
        for( label x=i+2; x<=i+3; ++x )
        {
            const bool mirror=(i/5+j/3)%2;
            const label height=mirror ? i+5-x : x-i;
            for( label k=0; k<=height; ++k ) rails.emplace(j*nx+x,k);
        }
    for( label v=keep; v<mesh.points().size(); ++v )
    {
        const point& p=mesh.points()[v];
        const label x=label(p.x()+0.5), j=label(p.y()), k=label(p.z()/dz+2.5);
        if( mag(p.x()-x)>1e-7 || mag(p.z()+(2-k)*dz)>1e-7
         || !rails.erase({j*nx+x,k}) ) return 114;
    }
    const auto& named=polyMeshGenModifier(mesh).faceSubsetsAccess().at(border);
    forAll(mesh.faces(),f) if( named.contains(f) )
        if( f>=mesh.nInternalFaces() || !guard.erase(key(mesh.faces()[f])) ) return 115;
    if( !guard.empty() || !rails.empty() ) return 116;
    mesh.write();
    Info<< "Variable fronts rebuilt " << groups << " groups, team " << s.frontWorkers
        << ", repair time " << std::chrono::duration<double>(elapsed).count()
        << " s, transition heights 2 and 3" << endl;
    return 0;
}

// Vary the path length across rows. Select only one interior wall
// per group and require traversal to both ends. A named exterior panel
// is never available as an escape route from a difficult column.
static int variableFrontTest
(
    polyMeshGen& mesh, const labelHashSet& bad, meshOctree& tree,
    const std::vector<Ids>& regions, const pointField& original, bool ribbon, bool stepped, bool buried, bool tiled
)
{
    const label n=ribbon ? 9 : 48, ny=ribbon ? 3 : 48;
    const label count=ribbon ? 1 : 96, columns=ribbon ? 7 : 432;
    const label nc=mesh.cells().size(), nf=mesh.faces().size(), ni=mesh.nInternalFaces();
    const label keep=original.size()-(ribbon ? 0 : columns);
    if( bad.size()!=(ribbon ? 6 : 4*columns) || !sharedAddressing(mesh) ) return 93;
    auto group=[&](label c)
    {
        const label x=c%n, y=(c/n)%ny;
        // split_row appends the extra cells at the end of the grid.
        if( stepped && c>=4*n*ny ) return label(0);
        if( ribbon ) return label(y==1 && x>0 && x<8 ? 0 : -1);
        const label widths[]={2,3,4,5,6,7,4,5};
        return label(y%3==1 && x%8>=1 && x%8<=widths[(y/3)%8] ? (y/3)*6+x/8 : -1);
    };
    DynamicList<label> starts;
    for( label f=ni; f<nf; ++f )
    {
        const label c=mesh.owner()[f];
        if( c<n*ny && group(c)>=0 && (ribbon ? c%n==4 : (c%n)%8==2)
         && mesh.faces()[f].normal(original).z()<-0.9 ) starts.append(f);
    }
    if( starts.size()!=count ) return 94;
    const label border=mesh.addFaceSubset("frontPerimeters");
    const label lock=mesh.addFaceSubset("frontLocked");
    const labelList own(mesh.owner()), nei(mesh.neighbour());
    std::set<Ids> guard;
    auto key=[](const face& g)
    {
        Ids result(g.begin(),g.end());
        std::sort(result.begin(),result.end());
        return result;
    };
    for( label f=0; f<ni; ++f )
    {
        const label a=own[f],b=nei[f];
        if( group(a)!=group(b) )
        {
            mesh.addFaceToSubset(border,f);
            guard.insert(key(mesh.faces()[f]));
        }
        else if( group(a)>=0 && a<n*ny && b<n*ny ) mesh.addFaceToSubset(lock,f);
    }
    meshOctreeCreator(tree).createOctreeWithRefinedBoundary(3);
    cartesianMeshGenerator::topologyStats closed;
    stackRepair(mesh,bad,3.5,tree,regions,closed).growVariableFronts(starts);
    if( closed.frontRepairs || mesh.cells().size()!=nc || mesh.faces().size()!=nf ||
        mesh.points().size()!=original.size() || mesh.owner()!=own || mesh.neighbour()!=nei )
        return 95;
    forAll(original,i) if( original[i]!=mesh.points()[i] ) return 96;
    mesh.removeFaceSubset(lock);
    cartesianMeshGenerator::topologyStats s;
    const auto begin=std::chrono::steady_clock::now();
    stackRepair repair(mesh,bad,3.5,tree,regions,s);
    if( buried )
    {
        // Neither side of a failed face touches the first row. No wall
        // hint is supplied to the production regeneration entry point.
        for( label f : bad.sortedToc() )
            if( own[f]<n*ny || nei[f]<n*ny ) return 106;
        repair.regenerate();
    }
    else if( ribbon ) repair.growFronts(starts,labelList());
    else repair.growVariableFronts(starts);
    const auto elapsed=std::chrono::steady_clock::now()-begin;
    if( s.frontRepairs!=count || s.frontColumns!=columns || s.frontRepairedFaces!=bad.size()
     || s.frontMaxColumns!=7 || s.frontTrials!=s.frontRepairs+s.frontRejectSurface+s.frontRejectCells
     || s.frontWorkers<1 || s.frontWorkers>threadBudget::requested() ) return 97;
    // All six new rails must cross the four staggered panels. A
    // fallback ending before the split row would only add 18 points.
    if( (stepped || tiled) && mesh.points().size()!=keep+6*5 ) return 105;
    if( !ribbon && (s.frontDoubleRepairs!=24 || mesh.cells().size()!=nc+24) ) return 102;
    if( !sharedAddressing(mesh) ) return 98;
    if( !ribbon )
    {
        // Twelve groups of two and twelve of three each add two
        // projections per shared edge. All others use one. Each
        // projected rail must continue through two more interfaces.
        const label rails=columns-count+12*(1+2);
        if( mesh.points().size()!=keep+3*rails ) return 103;
        label projected=0;
        for( label i=keep; i<mesh.points().size(); ++i )
            if( mag(mesh.points()[i].z()+0.45)<1e-7 ) ++projected;
        if( projected!=rails ) return 104;
    }
    for( label i=0; i<keep; ++i ) if( original[i]!=mesh.points()[i] ) return 99;
    const auto& named=polyMeshGenModifier(mesh).faceSubsetsAccess().at(border);
    forAll(mesh.faces(),f) if( named.contains(f) )
        if( f>=mesh.nInternalFaces() || !guard.erase(key(mesh.faces()[f])) ) return 100;
    if( !guard.empty() ) return 101;
    mesh.write();
    Info<< "Variable fronts rebuilt " << count << " groups, team " << s.frontWorkers
        << ", repair time " << std::chrono::duration<double>(elapsed).count() << " s" << endl;
    return 0;
}

bool surfaceTest(polyMeshGen&,const labelHashSet&,meshOctree&);

int main(int argc, char** argv)
{
    argList::noParallel();
    #include "setRootCase.H"
    #include "createTime.H"
    if( !seamFixtures() ) return 54;
    if( !dividerFixture() ) return 53;
    if( !railFixture() ) return 52;
    if( !receiverFixture() ) return 51;
    if( !surfaceFixtures() ) return 16;
    if( !clearanceFixtures() ) return 14;
    const triSurf surface(fileName("dummy.stl"));
    meshOctree tree(surface);
    std::vector<Ids> regions(1, Ids{0});
    polyMeshGen mesh(runTime);
    mesh.read();
    labelHashSet bad;
    std::string row;
    std::ifstream input("faceTetFailures.csv");
    std::getline(input,row);
    while( std::getline(input,row) ) bad.insert(std::stoi(row));
    if( !bad.size() ) return 1;

    cartesianMeshGenerator::topologyStats stats;
    const pointField original(mesh.points().snapshot());
    const label n=mesh.faces().size(), start=mesh.nInternalFaces();
    std::vector<face> outer;
    for( label f=start; f<n; ++f ) outer.push_back(mesh.faces()[f]);
    const auto fixture=runTime.path().name();
    if( fixture=="coupled" && !transferFixture(mesh) ) return 55;
    if( fixture=="variable_transition" || fixture=="variable_core" || fixture=="variable_transition_batch" )
        return transitionFrontTest(mesh,bad,tree,regions,original,fixture=="variable_transition_batch",fixture=="variable_core");
    if( fixture=="variable_front" || fixture=="variable_ribbon"
     || fixture=="variable_step" || fixture=="variable_deep" || fixture=="variable_tile" )
        return variableFrontTest(mesh,bad,tree,regions,original,
            fixture!="variable_front",fixture=="variable_step",fixture=="variable_deep",
            fixture=="variable_tile");
    if( fixture=="shared_chain" ) return sharedChainTest(mesh,bad,tree,regions,original);
    if( fixture=="shared_corner" ) return sharedCornerTest(mesh,bad,tree,regions,original);
    if( fixture=="shared_chain_auto" || fixture=="shared_chain_step" || fixture=="shared_chain_ridge" )
        return automaticChainTest(mesh,bad,tree,regions,original,
            fixture=="shared_chain_step",fixture=="shared_chain_ridge");
    if( fixture=="shared_batch" ) return sharedBatchTest(mesh,bad,tree,regions,original);
    if( fixture=="shared_seam" )
    {
        if( surface.patches().size()!=2 ) return 59;
        regions.push_back({1});
        return sharedFansTest(mesh,bad,tree,regions,original,false);
    }
    if( fixture=="shared_fans" || fixture=="shared_stagger" )
        return sharedFansTest(mesh,bad,tree,regions,original,fixture=="shared_stagger");
    if( fixture=="wall_tiles" || fixture=="wall_tile_row" )
    {
        const bool layer=fixture=="wall_tile_row";
        if( bad.size()!=1 || bad.sortedToc()[0]<start ) return 60;
        const label count=mesh.cells().size();
        // A distinct cell set prevents the earlier shared-front repair
        // from consuming the seed. This isolates the wall-only fallback.
        const label zone=mesh.addCellSubset("target");
        mesh.addCellToSubset(zone,mesh.owner()[bad.sortedToc()[0]]);
        meshOctreeCreator(tree).createOctreeWithRefinedBoundary(3);
        stackRepair(mesh,bad,3.5,tree,regions,stats).growFronts(bad.sortedToc(),labelList());
        if( stats.volumeRepairs!=1 || stats.volumeFaces!=1 || !sharedAddressing(mesh)
         || mesh.points().size()!=original.size()+(layer ? 6 : 3)
         || mesh.cells().size()!=count+(layer ? 15 : 0) ) return 61;
        forAll(original,i) if( original[i]!=mesh.points()[i] ) return 62;
        mesh.write();
        return 0;
    }
    const bool fans=fixture=="volume_fans";
    if( fixture=="separator" || fixture=="volume" || fans )
    {
        // Isolate the new templates from the earlier hybrid, fan and
        // pair repairs. Each input has an actual failed decomposition.
        if( bad.size()!=1 ) return 24;
        const bool wall=fixture=="volume" || fans;
        meshOctreeCreator(tree).createOctreeWithRefinedBoundary(3);
        labelHashSet starts;
        if( wall )
        {
            if( !footprintTest(tree) ) return 30;
            for( label f=start; f<n; ++f )
            {
                const point q=mesh.faces()[f].centre(original);
                if( mag(q-point(1.5,1.5,-0.6))<1e-8 ) starts.insert(f);
            }
            if( starts.size()!=1 ) return 25;
        }
        const std::vector<Ids> unmapped(1);
        const label marked=mesh.addFaceSubset("named");
        mesh.addFaceToSubset(marked,bad.sortedToc()[0]);
        const label nc=mesh.cells().size();
        stackRepair(mesh,bad,3.5,tree,unmapped,stats).growFronts
            (starts.sortedToc(),bad.sortedToc());
        if( mesh.points().size()!=original.size() || mesh.cells().size()!=nc
         || mesh.faces().size()!=n || stats.coreRepairs || stats.volumeRepairs ) return 26;
        mesh.removeFaceSubset(marked);
        stats=cartesianMeshGenerator::topologyStats();
        stackRepair(mesh,bad,3.5,tree,regions,stats).growFronts
            (starts.sortedToc(),wall ? labelList() : bad.sortedToc());
        if( wall )
        {
            if( stats.volumeRepairs!=1 || stats.volumeFaces!=1 || !stats.volumeCells
             || mesh.cells().size()<=nc || mesh.points().size()<=original.size() ) return 27;
        }
        else if( stats.coreRepairs!=1 || stats.coreFaces!=1 || stats.coreCells!=2
              || mesh.points().size()!=original.size()+2 || mesh.cells().size()!=nc ) return 28;
        const label fixedPoints=original.size()-(fans ? 2 : 0);
        for( label i=0; i<fixedPoints; ++i )
            if( original[i]!=mesh.points()[i] ) return 29;
        mesh.write();
        return 0;
    }
    if( mesh.cells().size()==24 || mesh.cells().size()==36 )
    {
        const bool regional=mesh.cells().size()==24;
        if( bad.size()!=(regional ? 2 : 1) ) return 17;
        meshOctreeCreator(tree).createOctreeWithRefinedBoundary(3);
        const label marked=mesh.addFaceSubset("protectedInterface");
        // Interior reconstruction is independent of source mapping.
        // Protect every bad divider so it cannot consume either pocket
        // during the unmapped-wall rollback test.
        for( label f : bad.sortedToc() ) mesh.addFaceToSubset(marked,f);
        // With no surface mapping the wall cannot be reconstructed.
        // A named divider must not be replaced by a hybrid split.
        const std::vector<Ids> unmapped(1);
        const label oldCells=mesh.cells().size();
        std::vector<face> before;
        forAll(mesh.faces(),i) before.push_back(mesh.faces()[i]);
        stackRepair(mesh,bad,3.5,tree,unmapped,stats).regenerate();
        if( stats.regionalRepairs || stats.hybridRepairs || stats.coreRepairs
         || stats.volumeRepairs || mesh.faces().size()!=n
         || mesh.points().size()!=original.size() || mesh.cells().size()!=oldCells ) return 18;
        forAll(original,i) if( original[i]!=mesh.points()[i] ) return 19;
        forAll(mesh.faces(),i) if( face::compare(before[i],mesh.faces()[i])!=1 ) return 20;
        mesh.removeFaceSubset(marked);
        stats=cartesianMeshGenerator::topologyStats();
        stackRepair(mesh,bad,3.5,tree,regions,stats).regenerate();
        if( regional )
        {
            if( stats.regionalRepairs!=1 || stats.regionalBands!=4 || stats.regionalFaces!=2
             || stats.hybridRepairs ) return 21;
        }
        else if( stats.hybridRepairs!=1 || stats.hybridTets!=4 || stats.hybridPyramids!=4
             || stats.hybridFaces!=1 || stats.regionalRepairs ) return 22;
        forAll(original,i) if( original[i]!=mesh.points()[i] ) return 23;
        mesh.write();
        return 0;
    }
    if( mesh.cells().size()==1 || mesh.cells().size()==18 || (start==6 && mesh.cells().size()==2) )
    {
        if( !surfaceTest(mesh,bad,tree) ) return 15;
        mesh.write();
        return 0;
    }
    if( mesh.cells().size()==2 )
    {
        // The same interface must survive when marked as a named face,
        // or when it separates two distinct regions.
        if( bad.size()!=1 || !bad.found(0) ) return 2;
        const label keep=mesh.addFaceSubset("monitor");
        mesh.addFaceToSubset(keep,0);
        stackRepair(mesh,bad,3.5,tree,regions,stats).refill();
        mesh.removeFaceSubset(keep);
        const label zone=mesh.addCellSubset("zone");
        mesh.addCellToSubset(zone,1);
        stackRepair(mesh,bad,3.5,tree,regions,stats).refill();
        mesh.removeCellSubset(zone);
        if( stats.refillTrials || mesh.faces().size()!=n || mesh.points().size()!=original.size() )
            return 3;
        stackRepair(mesh,bad,3.5,tree,regions,stats).refill();
        if( stats.refills!=1 || stats.refillCells!=2 || stats.refillFaces!=1
         || mesh.points().size()!=original.size()+1 || mesh.nInternalFaces()!=4 )
            return 4;
    }
    else if( start==mesh.cells().size()-1 )
    {
        // No single pair has a clean outer shell. Each neighbour is
        // also incident on a failing face of the next cell.
        const label parents=mesh.cells().size();
        if( bad.size()!=start ) return 9;
        const label block=mesh.addFaceSubset("separator");
        mesh.addFaceToSubset(block,start-1);
        stackRepair(mesh,bad,3.5,tree,regions,stats).refill();
        mesh.removeFaceSubset(block);
        const label zone=mesh.addCellSubset("middle");
        mesh.addCellToSubset(zone,parents/2);
        stackRepair(mesh,bad,3.5,tree,regions,stats).refill();
        mesh.removeCellSubset(zone);
        if( stats.refills || mesh.points().size()!=original.size()
         || mesh.faces().size()!=n || mesh.cells().size()!=parents ) return 10;
        forAll(original,i) if( mag(original[i]-mesh.points()[i])>0 ) return 11;
        stackRepair(mesh,bad,3.5,tree,regions,stats).refill();
        if( parents>14 )
        {
            if( stats.refills || mesh.faces().size()!=n || mesh.points().size()!=original.size() )
                return 12;
            Info<<"Oversize group unchanged"<<endl;
            return 0;
        }
        if( stats.multiRefills!=1 || stats.refills!=1 || stats.multiParents!=parents
         || stats.multiCells!=parents || stats.multiFaces!=start || stats.refillFaces!=start
         || mesh.points().size()!=original.size()+start || mesh.nInternalFaces()!=4*start )
            return 13;
    }
    else
    {
        stackRepair(mesh,bad,3.5,tree,regions,stats).restore();
        if( stats.adaptiveColumns!=1 || stats.restoredLayers!=2 ) return 5;
    }

    forAll(original,i) if( mag(original[i]-mesh.points()[i])>0 ) return 6;
    const label offset=mesh.nInternalFaces();
    if( mesh.faces().size()-offset!=n-start ) return 7;
    for( label f=0; f<n-start; ++f )
        if( mesh.faceIsInPatch(offset+f)!=0
         || face::compare(outer[f],mesh.faces()[offset+f])!=1 ) return 8;
    mesh.write();
    return 0;
}
