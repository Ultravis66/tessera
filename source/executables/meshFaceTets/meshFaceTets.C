/*---------------------------------------------------------------------------*\
  Tessera: a cartesian mesher for OpenFOAM, based on cfMesh
  Copyright (C) 2026 Mitchell Stolk
  SPDX-License-Identifier: GPL-3.0-or-later
  This file is part of Tessera, free software under the GNU General Public
  License version 3 or (at your option) any later version: see COPYING.
\*---------------------------------------------------------------------------*/
// Read exactly the serial mesh just written. The quality loop's best pass can
// predate symmetry projection, snapped repair, renumbering and output rounding.
#include "argList.H"
#include "Time.H"
#include "polyMesh.H"
#include "flatFaces.H"
#include "polyMeshTetDecomposition.H"
#include "tetPointRef.H"
#include <algorithm>
#include <vector>
#include <fstream>
#include <iomanip>
#include <set>
using namespace Foam;

namespace
{
// A closed serial volume has two oppositely oriented boundary sides
// per edge, including edges that lie on the seam between two patches.
// The per-patch connectivity test alone cannot establish this.
struct Side
{
    label lo, hi, faceId;
    size_t start, end;   // oriented face corners, not point labels
    bool operator<(const Side& b) const
    {
        if( lo!=b.lo ) return lo<b.lo;
        if( hi!=b.hi ) return hi<b.hi;
        return mag(faceId)<mag(b.faceId);
    }
};

// Each boundary corner has one outgoing side. Crossing that side to
// the opposite face gives the next corner at this vertex. In a closed
// manifold all corners at a vertex form exactly one cycle, including
// corners on other named patches. Skip endpoints of defective edges
// because their successor map need not be a permutation.
bool boundaryPoints
(
    const pointField& points, const std::vector<Side>& sides,
    std::vector<size_t>& next, std::vector<label>& rings,
    const fileName& path
)
{
    const size_t seen=next.size();
    for( const auto& side : sides )
    {
        const label v=side.faceId>0 ? side.lo : side.hi;
        if( rings[v]<0 || next[side.start]==seen ) continue;
        ++rings[v];
        size_t corner=side.start;
        do
        {
            const size_t other=next[corner];
            if( other>=seen ) return false;
            next[corner]=seen;
            corner=other;
        } while( corner!=side.start );
    }
    std::ofstream csv(path.c_str());
    csv << std::setprecision(17) << "point,x,y,z,rings\n";
    size_t total=0, bad=0, skipped=0;
    forAll(points,v)
    {
        if( !rings[v] ) continue;
        ++total;
        if( rings[v]<0 ) { ++skipped; continue; }
        if( rings[v]==1 ) continue;
        ++bad;
        const point& x=points[v];
        csv << v << ',' << x.x() << ',' << x.y() << ',' << x.z()
            << ',' << rings[v] << '\n';
    }
    csv.close();
    if( !csv ) return false;
    Info<< "Final boundary points: " << bad << " pinched of " << total
        << ", " << skipped << " at defective edges" << endl;
    return true;
}

bool boundaryEdges(const polyMesh& mesh, const fileName& dir)
{
    const auto& faces=mesh.faces();
    const auto& points=mesh.points();
    #if CFMESH_OF_VERSION >= 14
    const auto& patches=mesh.boundary();
    #else
    const auto& patches=mesh.boundaryMesh();
    #endif
    std::vector<Side> sides;
    size_t total=0;
    for( label f=mesh.nInternalFaces(); f<mesh.nFaces(); ++f ) total+=faces[f].size();
    sides.reserve(total);
    for( label f=mesh.nInternalFaces(); f<mesh.nFaces(); ++f )
    {
        const face& g=faces[f];
        const size_t first=sides.size();
        forAll(g,i)
        {
            const label a=g[i], b=g.nextLabel(i);
            const size_t u=first+i, v=first+(i+1)%g.size();
            if( a<b ) sides.push_back({a,b,f+1,u,v});
            else      sides.push_back({b,a,-(f+1),u,v});
        }
    }
    std::sort(sides.begin(),sides.end());
    std::vector<size_t> next(total,total);
    std::vector<label> rings(points.size(),0);
    const fileName path(dir/"boundaryEdgeFailures.csv");
    std::ofstream csv(path.c_str());
    csv << std::setprecision(17)
        << "pointA,pointB,x,y,z,faces,balance,firstFace,lastFace,firstPatch,lastPatch\n";
    size_t edges=0, bad=0;
    for( size_t i=0; i<sides.size(); )
    {
        const label a=sides[i].lo, b=sides[i].hi;
        size_t j=i;
        label balance=0;
        while( j<sides.size() && sides[j].lo==a && sides[j].hi==b )
        {
            balance+=sides[j].faceId>0 ? 1 : -1;
            ++j;
        }
        ++edges;
        if( j-i==2 && balance==0 && a!=b )
        {
            next[sides[i].start]=sides[i+1].end;
            next[sides[i+1].start]=sides[i].end;
        }
        else
        {
            rings[a]=rings[b]=-1;
            ++bad;
            const point mid=0.5*(points[a]+points[b]);
            const label f=mag(sides[i].faceId)-1, g=mag(sides[j-1].faceId)-1;
            csv << a << ',' << b << ',' << mid.x() << ',' << mid.y() << ',' << mid.z()
                << ',' << j-i << ',' << balance << ',' << f << ',' << g << ','
                << patches[patches.whichPatch(f)].name().c_str() << ','
                << patches[patches.whichPatch(g)].name().c_str() << '\n';
        }
        i=j;
    }
    csv.close();
    if( !csv ) return false;
    Info<< "Final boundary edges: " << bad << " defects of " << edges << endl;
    return boundaryPoints(points,sides,next,rings,dir/"boundaryPointFailures.csv");
}

// Faces squashed to a line: narrower than a millionth of their length, by the measure the mesher goes by (flatFaces.H: the
// side of a cell in a layer that is thinner still is not one). checkMesh asks for an area above 1e-300 and says nothing of
// them, though the direction of such a face is made of rounding.
bool squashedFaces(const polyMesh& mesh, const fileName& dir)
{
    const auto& faces=mesh.faces();
    const auto& points=mesh.points();
    const auto& area=mesh.faceAreas();
    #if CFMESH_OF_VERSION >= 14
    const auto& patches=mesh.boundary();
    #else
    const auto& patches=mesh.boundaryMesh();
    #endif
    std::ofstream csv((dir/"squashedFaces.csv").c_str());
    csv << std::setprecision(17) << "face,owner,neighbour,patch,x,y,z,area,length\n";
    label nFlat=0, nWall=0;
    forAll(faces,f)
    {
        const face& g=faces[f];
        if( !flatFaces::squashed(points,g) ) continue;
        point lo=points[g[0]], hi=lo;
        for( const label v : g ) { lo=min(lo,points[v]); hi=max(hi,points[v]); }
        const scalar length=mag(hi-lo);
        ++nFlat;
        const bool inner=mesh.isInternalFace(f);
        if( !inner ) ++nWall;
        const point x=0.5*(lo+hi);
        csv << f << ',' << mesh.faceOwner()[f] << ',' << (inner ? mesh.faceNeighbour()[f] : -1) << ','
            << (inner ? "internal" : patches[patches.whichPatch(f)].name().c_str())
            << ',' << x.x() << ',' << x.y() << ',' << x.z() << ',' << mag(area[f]) << ',' << length << '\n';
    }
    csv.close();
    if( !csv ) return false;
    Info<< "Final face shapes: " << nFlat << " squashed to a line of " << mesh.nFaces() << ", " << nWall << " on the boundary" << endl;
    return true;
}
}

int main(int argc, char *argv[])
{
    argList::noParallel();
    #include "setRootCase.H"
    Time runTime(Time::controlDictName, args, false);
    polyMesh mesh
    (
        IOobject
        (
            polyMesh::defaultRegion, runTime.constant(), runTime,
            IOobject::MUST_READ
        )
    );
    if( !boundaryEdges(mesh,runTime.path()) || !squashedFaces(mesh,runTime.path()) ) return 3;
    const scalar tol = polyMeshTetDecomposition::minTetQuality;
    labelHashSet bad;
    const bool failed = polyMeshTetDecomposition::checkFaceTets(mesh, tol, false, &bad);
    if( failed != bool(bad.size()) ) return 2;
    const labelList ids(bad.sortedToc());
    const auto& points = mesh.points();
    const auto& faces = mesh.faces();
    const auto& centres = mesh.cellCentres();
    const auto& fc = mesh.faceCentres();
    const auto& area = mesh.faceAreas();
    #if CFMESH_OF_VERSION >= 14
    const auto& boundary = mesh.boundary();
    #else
    const auto& boundary = mesh.boundaryMesh();
    #endif
    const fileName dir(runTime.path()/"postProcessing"/"checkMesh"/"constant");
    mkDir(dir);
    std::ofstream csv((runTime.path()/"faceTetFailures.csv").c_str());
    csv << std::setprecision(17)
        << "face,owner,neighbour,patch,x,y,z,area,centreFailure,baseFailure\n";
    label nPoints = 0;
    for( const label id : ids ) nPoints += faces[id].size();
    std::ofstream vtk;
    if( ids.size() )
    {
        vtk.open((dir/"tesseraFaceTets.vtk").c_str());
        vtk << std::setprecision(17) << "# vtk DataFile Version 3.0\nTessera face tetrahedra\nASCII\n"
            << "DATASET POLYDATA\nPOINTS " << nPoints << " double\n";
    }
    std::set<label> cells;
    for( const label id : ids )
    {
        const face& f = faces[id];
        const label own = mesh.faceOwner()[id];
        const label nei = mesh.isInternalFace(id) ? mesh.faceNeighbour()[id] : -1;
        cells.insert(own);
        if( nei >= 0 ) cells.insert(nei);
        bool fan = false, base = false;
        forAll(f, i)
        {
            const point& a = points[f[i]];
            const point& b = points[f.nextLabel(i)];
            vtk << a.x() << ' ' << a.y() << ' ' << a.z() << '\n';
            if( tetPointRef(a,b,fc[id],centres[own]).quality() > -tol
             || (nei >= 0 && tetPointRef(a,b,fc[id],centres[nei]).quality() < tol) )
                fan = true;
            // Test a *common* triangulation for both adjacent cells.
            bool good = true;
            for( label j = 1; j+1 < f.size() && good; ++j )
            {
                const point& u = points[f[(i+j)%f.size()]];
                const point& v = points[f[(i+j+1)%f.size()]];
                good = tetPointRef(a,u,v,centres[own]).quality() < -tol
                    && (nei < 0 || tetPointRef(a,u,v,centres[nei]).quality() > tol);
            }
            if( good ) base = true;
        }
        const point& x = fc[id];
        csv << id << ',' << own << ',' << nei << ',';
        if( nei < 0 ) csv << boundary[boundary.whichPatch(id)].name().c_str();
        else csv << "internal";
        csv << ',' << x.x() << ',' << x.y() << ',' << x.z() << ',' << mag(area[id])
            << ',' << int(fan) << ',' << int(!base) << '\n';
    }
    if( ids.size() )
    {
        vtk << "POLYGONS " << ids.size() << ' ' << nPoints + ids.size() << '\n';
        label index = 0;
        for( const label id : ids )
        {
            vtk << faces[id].size();
            forAll(faces[id], i) vtk << ' ' << index++;
            vtk << '\n';
        }
        vtk.close();
        if( !vtk ) return 3;
    }
    csv.close();
    if( !csv ) return 3;
    Info<< "Final face tets: " << ids.size() << " faces, " << label(cells.size())
        << " affected cells of " << mesh.nCells() << endl;
    return 0;
}
