/*---------------------------------------------------------------------------*\
  Tessera: a cartesian mesher for OpenFOAM, based on cfMesh
  Copyright (C) 2026 Mitchell Stolk
  SPDX-License-Identifier: GPL-3.0-or-later
-------------------------------------------------------------------------------
License
    This file is part of Tessera.

    Tessera is free software; you can redistribute it and/or modify it
    under the terms of the GNU General Public License as published by the
    Free Software Foundation; either version 3 of the License, or (at your
    option) any later version.

    Tessera is distributed in the hope that it will be useful, but WITHOUT
    ANY WARRANTY; without even the implied warranty of MERCHANTABILITY or
    FITNESS FOR A PARTICULAR PURPOSE.  See the GNU General Public License
    for more details.

    You should have received a copy of the GNU General Public License
    along with Tessera.  If not, see <http://www.gnu.org/licenses/>.
\*---------------------------------------------------------------------------*/

/*---------------------------------------------------------------------------*\
    cartesianMeshGenerator: final stages after boundary-layer refinement
    (split from cartesianMeshGenerator.C; see docs/ARCHITECTURE.md)
\*---------------------------------------------------------------------------*/

// ===========================================================================
// FILE INDEX
//
// finaliseMesh() runs, in order:
//   splitEdgeGeometryPass          V10 split-edge geometry restore (transaction)
//   validateBeforeRenumber         validity counts
//   mergePeriodicFaceFans          V9C proof / V9D commit on periodic patches
//   renumberAndRenameBoundaries    renumber, renameBoundary, addressing audits
//   postRenameNegativeCellRescue   late negative-cell rescue (postBLRescue*)
//   reportLayerCoverage            layer coverage per wall
//   cutCellFinalRepair             cut cells: last local repair, wall check
//   zipUpCells                     every cell closed by topology
// auditFinalAddressing(stage)      owner/neighbour rebuild and check (V4.6)
// ===========================================================================

#include <array>
#include "boundaryContacts.H"
#include "missingWall.H"
#include "shapeCheck.H"
#include "objectRefinement.H"
#include "cellPolish.H"
#include "wallDents.H"
#include "wallFolds.H"
#include "spreadPoints.H"
#include "patchKinds.H"
#include "wallPatches.H"
#include "sharpEnds.H"
#include "crowdedPoints.H"
#include "flatFaces.H"
#include "scopeTimer.H"
#include "meshOptimizer.H"
#include "cartesianMeshGenerator.H"
#include "runSummary.H"
#include "cartesianMeshGeneratorHelpers.H"
#include "cutCellMesher.H"
#include "meshQualitySettings.H"
#include "threadBudget.H"

#include "DynList.H"
#include "isolatedWallOffsets.H"
#include "snappedPatchFidelity.H"
#include <fstream>

#include <algorithm>
#include <map>
#include <numeric>
#include <set>
#include <unordered_map>
#include <vector>

namespace Foam
{

// ---------------------------------------------------------------------------
// Cells closed by topology (zip-up). A point of one face can lie on an edge of
// the next face of its cell, which does not have it: where a face is left with
// fewer points along a line than the faces beside it (a foot of the layers'
// outer edge moved into the corner where a fan's line ends, so that the side
// of its column runs along the sharp edge over the feet of other columns; the
// blocks of fans at the corners of a turned box). The cell's edges along there
// are then each in one of its faces: the cell is closed in shape but not by
// topology, and checkMesh -allTopology calls it open ("may be fixable using
// the zipUpMesh utility"). As zipUpMesh (OpenFOAM's polyMeshZipUpCells): the
// edges of an open cell that are each in one of its faces are chained, a chain
// stopping at a point where more than two of them meet; a chain from one end
// of such an edge to the other gives the points to put in the faces that have
// that edge, in their order along it; the cell beyond such a face may open by
// it and is closed in the next cycle. Unlike zipUpMesh, which stops the
// program at a cell with an edge in more than two of its faces, such a cell is
// passed over (points put in there would leave each piece of that edge in
// more than two faces), and a point goes in only where the chain is straight:
// every point of it between the ends of the edge, in order, within a
// millionth of the edge's length off it, and not in that face yet. No point is
// moved and no face changes its shape. The cells are found on the threads; the
// faces are changed one cell after the other, in the order of the cells.
// ---------------------------------------------------------------------------
namespace
{
// the edges of a cell and in how many of its faces each is
void cellEdgeUse
(
    const faceListPMG& faces,
    const cell& c,
    DynList<edge, 64>& es,
    DynList<label, 64>& use
)
{
    es.clear();
    use.clear();
    forAll(c, fI)
    {
        const face& f = faces[c[fI]];
        forAll(f, eI)
        {
            const edge e = f.faceEdge(eI);
            const label pos = es.containsAtPosition(e);
            if( pos < 0 )
            {
                es.append(e);
                use.append(1);
            }
            else
            {
                ++use[pos];
            }
        }
    }
}

// marks the cells with an edge in one of their faces only and none in more
// than two (the cells to close); returns how many cells have an edge in one
// of their faces only
label markOpenCells(const polyMeshGen& mesh, std::vector<char>& toClose)
{
    const faceListPMG& faces = mesh.faces();
    const cellListPMG& cells = mesh.cells();
    const label nCells = cells.size();
    toClose.assign(nCells, 0);
    label nOpen = 0;
    # ifdef USE_OMP
    # pragma omp parallel for num_threads(threadBudget::requested()) schedule(dynamic, 1024) reduction(+ : nOpen)
    # endif
    for( label cellI = 0; cellI < nCells; ++cellI )
    {
        DynList<edge, 64> es;
        DynList<label, 64> use;
        cellEdgeUse(faces, cells[cellI], es, use);
        bool single = false, over = false;
        forAll(use, i)
        {
            if( use[i] == 1 )
                single = true;
            else if( use[i] > 2 )
                over = true;
        }
        if( single )
        {
            ++nOpen;
            if( !over )
                toClose[cellI] = 1;
        }
    }
    return nOpen;
}

void zipUpCells(polyMeshGen& mesh)
{
    std::vector<char> toClose;
    const label nOpenBefore = markOpenCells(mesh, toClose);
    if( !nOpenBefore )
        return;

    label nOpen = nOpenBefore, nChanged = 0, nCycles = 0, nNotStraight = 0;
    while( nOpen && nCycles < 100 )
    {
        ++nCycles;
        const faceListPMG& faces = mesh.faces();
        const cellListPMG& cells = mesh.cells();
        const pointFieldPMG& points = mesh.points();

        // the straight chains of the cells to close, in the order of the
        // cells, each as its points in their order along it
        std::vector<std::vector<label>> lines;
        forAll(cells, cellI)
        {
            if( !toClose[cellI] )
                continue;
            DynList<edge, 64> es;
            DynList<label, 64> use;
            cellEdgeUse(faces, cells[cellI], es, use);
            std::vector<edge> single;
            forAll(use, i)
                if( use[i] == 1 )
                    single.push_back(es[i]);
            // a point in more than two of those edges is a corner where
            // chains stop
            auto corner = [&single](const label p)
            {
                label n = 0;
                for( const edge& e : single )
                    if( e.start() == p || e.end() == p )
                        ++n;
                return n > 2;
            };
            std::vector<char> taken(single.size(), 0);
            for( size_t k = 0; k < single.size(); ++k )
                if( corner(single[k].start()) && corner(single[k].end()) )
                    taken[k] = 1;
            for( size_t k = 0; k < single.size(); ++k )
            {
                if( taken[k] )
                    continue;
                taken[k] = 1;
                std::vector<label> chain{single[k].start(), single[k].end()};
                bool headStop = corner(chain.front());
                bool tailStop = corner(chain.back());
                bool grown = true;
                while( grown && !(headStop && tailStop) )
                {
                    grown = false;
                    for( size_t m = 0; m < single.size(); ++m )
                    {
                        if( taken[m] )
                            continue;
                        const label s = single[m].start(), e = single[m].end();
                        if( !headStop && (chain.front() == s || chain.front() == e) )
                            chain.insert(chain.begin(), chain.front() == s ? e : s);
                        else if( !tailStop && (chain.back() == s || chain.back() == e) )
                            chain.push_back(chain.back() == s ? e : s);
                        else
                            continue;
                        taken[m] = 1;
                        grown = true;
                        if( chain.front() == chain.back() )
                        {
                            // a closed loop
                            chain.erase(chain.begin());
                            headStop = tailStop = true;
                            break;
                        }
                        headStop = headStop || corner(chain.front());
                        tailStop = tailStop || corner(chain.back());
                    }
                }
                if( chain.size() < 3 )
                    continue;
                // the points by their distance along the line from the
                // chain's first point to its last (as zipUpMesh)
                const point p0 = points[chain.front()];
                const vector dir = points[chain.back()] - p0;
                std::vector<std::pair<scalar, label>> along;
                for( const label p : chain )
                    along.push_back(std::make_pair((points[p] - p0) & dir, p));
                std::stable_sort
                (
                    along.begin(),
                    along.end(),
                    [](const std::pair<scalar, label>& x, const std::pair<scalar, label>& y)
                    {
                        return x.first < y.first;
                    }
                );
                std::vector<label> line;
                for( const std::pair<scalar, label>& d : along )
                    line.push_back(d.second);
                // straight: every point between the ends, in order, within a
                // millionth of the length off the line, none twice
                const point a = points[line.front()];
                const vector ab = points[line.back()] - a;
                const scalar l2 = magSqr(ab);
                bool straight = l2 > VSMALL;
                scalar tPrev = 0;
                for( size_t i = 1; straight && i + 1 < line.size(); ++i )
                {
                    const vector ap = points[line[i]] - a;
                    const scalar t = (ap & ab)/l2;
                    if( !(t > tPrev && t < 1) || magSqr(ap - t*ab) > 1e-12*l2 )
                        straight = false;
                    tPrev = t;
                    for( size_t j = 0; j < i; ++j )
                        if( line[j] == line[i] )
                            straight = false;
                }
                if( straight )
                    lines.push_back(line);
                else
                    ++nNotStraight;
            }
        }
        if( lines.empty() )
            break;

        // the faces at the first point of each line (one pass over the faces,
        // on the threads; then in the order of the faces)
        std::vector<label> firsts;
        for( const std::vector<label>& l : lines )
            firsts.push_back(l.front());
        std::sort(firsts.begin(), firsts.end());
        firsts.erase(std::unique(firsts.begin(), firsts.end()), firsts.end());
        const label nFaces = faces.size();
        std::vector<char> atFirst(nFaces, 0);
        # ifdef USE_OMP
        # pragma omp parallel for num_threads(threadBudget::requested()) schedule(static, 4096)
        # endif
        for( label faceI = 0; faceI < nFaces; ++faceI )
        {
            const face& f = faces[faceI];
            forAll(f, pI)
            {
                if( std::binary_search(firsts.begin(), firsts.end(), f[pI]) )
                {
                    atFirst[faceI] = 1;
                    break;
                }
            }
        }
        std::unordered_map<label, std::vector<label>> facesAt;
        for( label faceI = 0; faceI < nFaces; ++faceI )
        {
            if( !atFirst[faceI] )
                continue;
            const face& f = faces[faceI];
            forAll(f, pI)
                if( std::binary_search(firsts.begin(), firsts.end(), f[pI]) )
                    facesAt[f[pI]].push_back(faceI);
        }

        // the points of each line put in every face that has the line's ends
        // as an edge (and none of those points yet)
        std::map<label, face> changed;
        for( const std::vector<label>& l : lines )
        {
            const label a = l.front(), b = l.back();
            for( const label faceI : facesAt[a] )
            {
                const auto it = changed.find(faceI);
                const face f = it == changed.end() ? faces[faceI] : it->second;
                const label n = f.size();
                label at = -1;
                bool forward = true;
                for( label i = 0; i < n; ++i )
                {
                    const label next = f[(i + 1) % n];
                    if( f[i] == a && next == b )
                    {
                        at = i;
                        forward = true;
                        break;
                    }
                    if( f[i] == b && next == a )
                    {
                        at = i;
                        forward = false;
                        break;
                    }
                }
                if( at < 0 )
                    continue;
                bool has = false;
                for( size_t j = 1; !has && j + 1 < l.size(); ++j )
                    forAll(f, i)
                        if( f[i] == l[j] )
                            has = true;
                if( has )
                    continue;
                face nf(n + label(l.size()) - 2);
                label k = 0;
                for( label i = 0; i <= at; ++i )
                    nf[k++] = f[i];
                if( forward )
                {
                    for( size_t j = 1; j + 1 < l.size(); ++j )
                        nf[k++] = l[j];
                }
                else
                {
                    for( label j = label(l.size()) - 2; j >= 1; --j )
                        nf[k++] = l[j];
                }
                for( label i = at + 1; i < n; ++i )
                    nf[k++] = f[i];
                changed[faceI] = nf;
            }
        }
        if( changed.empty() )
            break;
        {
            polyMeshGenModifier modifier(mesh);
            faceListPMG& mf = modifier.facesAccess();
            for( const std::pair<const label, face>& fc : changed )
                mf[fc.first] = fc.second;
        }
        nChanged += label(changed.size());
        mesh.clearAddressingData();
        nOpen = markOpenCells(mesh, toClose);
    }

    Info<< "Zip-up: " << nOpenBefore << " cells were not closed by topology (a point of one face on an edge of the"
        << " next, which does not have it): " << nChanged << " faces given the points along their edges in " << nCycles
        << " cycles; ";
    if( nOpen )
        Info<< nOpen << " cells left open (" << nNotStraight << " chains not straight, passed over; cells with an edge"
            << " in more than two of their faces are passed over)" << endl;
    else
        Info<< "none left" << endl;
}
}

// ---------------------------------------------------------------------------
// Everything after boundary-layer refinement: final validation, the V10
// split-edge pass, the V9C/V9D periodic face-fan merge, renumbering and
// boundary renaming (each with addressing audits), and the closing reports.
// ---------------------------------------------------------------------------
void cartesianMeshGenerator::finaliseMesh()
{
    scopeTimer timer_("cartesianMeshGenerator::finaliseMesh");

    splitEdgeGeometryPass();
    validateBeforeRenumber();
    mergePeriodicFaceFans();
    renumberAndRenameBoundaries();
    postRenameNegativeCellRescue();
    reportLayerCoverage();
    // cut cells: last local repair of faces that would fail checkMesh
    cutCellFinalRepair();
    // every cell closed by topology: a point of one face on an edge of the
    // next gets into that face (zipUpCells above)
    zipUpCells(mesh_);
    joinCoincidentPoints();
    removeWallFlaps();
    traceContacts("closing the cells");
}


bool cartesianMeshGenerator::spliceWindows
(
    cutCellMesher::meshPiece& whole, const std::vector<std::shared_ptr<cutCellMesher::meshPiece>>& windows
)
{
    if( !cutCellMesher::splicePieces(mesh_, whole, windows) ) return false;
    // (the cells of the windows among those round them)
    renumberMesh();
    polyMeshGenModifier(mesh_).clearTopologyAddressing();
    // the repair has been done, piece by piece: what it would count, the pockets and the wall
    cutCellMesher::failedLayerSpots().clear();
    cutCellMesher::repairOnlyChecks() = true;
    cutCellFinalRepair();
    cutCellMesher::repairOnlyChecks() = false;
    return true;
}


// ---------------------------------------------------------------------------
// Wall check: how far the finished boundary stands from the input surface.
// A point of a sound wall face lies on the surface: it is a point where the
// surface cut a grid edge, or the foot of a layer column. A point off it is
// wall that no step put there on purpose: a cell absorbed into the wall, a
// face of the layers' outer edge that got no column or was not taken for one.
// checkMesh sees none of this, and each cause found so far was found by eye;
// so the mesher measures the result itself, whatever the cause, says what it
// found, and (offset layers) hands every place where the wall stands off by
// more than 0.15 of the layer thickness to the retreat, which thins the
// layers there and meshes again.
// Measured: every point of a wall face against all walls of the surface (a
// face may reach across the junction of two patches, a blade's foot on a hub,
// with every point on the surface: those are counted apart, by the distance
// from their own patch); every point of a face on a flat boundary that is cut
// exactly against that boundary.
// ---------------------------------------------------------------------------
namespace
{
void wallCheck
(
    const polyMeshGen& mesh, const meshOctree& octree,
    const std::vector<std::vector<label>>& regions,
    const boolList& wallRegions,
    const dictionary& thickness, const bool feedRetreat, const bool permitFlat,
    cutCellMesher::wallDamage* snapped = nullptr, const bool written = true
)
{
    scopeTimer timer_("cartesianMeshGenerator::wallCheck");
    const meshOctreeSearchTreeScope searchTree_(octree);
    const pointFieldPMG& points = mesh.points();
    const faceListPMG& faces = mesh.faces();
    const PtrList<boundaryPatch>& bnd = mesh.boundaries();
    scalar farthest = 0; point farAt(vector::zero); label farPatch = -1;
    label nMeasured = 0, nOff = 0, nBridge = 0, nSpots = 0;
    scalar farSpots = 0;        // (the farthest point of the faces handed to the retreat)
    std::vector<label> offOf(bnd.size(), 0);
    std::vector<scalar> farOf(bnd.size(), 0);
    // (boundaryLayers/retreatClear: a face off the surface by a twentieth of its size and of the layers'
    // thickness goes to the retreat, also on a patch without layers next to a wall with them; the walls
    // with layers, to tell)
    const bool strict = cutCellMesher::layerRetreatClear();
    auto& result=snapped ? *snapped : cutCellMesher::lastWallDamage();
    result = cutCellMesher::wallDamage();
    const cutCellMesher::remeshWindow& window = cutCellMesher::window();
    const bool assess=permitFlat && !window.active();
    std::vector<cutCellMesher::wallDamage::offset> candidates;
    boolList layeredMask(octree.surface().patches().size(), false);
    scalar maxT = 0;
    forAll(bnd, p)
    {
        const scalar Tp = thickness.lookupOrDefault<scalar>(bnd[p].patchName(), 0);
        if( Tp <= 0 || size_t(p) >= regions.size() ) continue;
        maxT = max(maxT, Tp);
        for( const label r : regions[p] ) if( r < layeredMask.size() ) layeredMask[r] = true;
    }
    const scalar tiny = 1e-7*mag(octree.rootBox().max() - octree.rootBox().min());
    auto nearLayers = [&](const point& x, const scalar size, point& q) -> bool
    {
        if( maxT <= 0 ) return false;
        scalar d2; label t, r = -1;
        octree.findNearestSurfacePointWithin(q, d2, t, r, x, 2*maxT + size, &layeredMask);
        return r >= 0;
    };
    // The surface patches that end up in walls of the mesh. A wall face is measured against these alone for
    // the damage (cutCellMesher::wallDamage): a pocket beside a symmetry plane whose sides are named after the
    // wall lies on the plane with every point, and measured against the plane as well it stands on the surface.
    // (A sharp trailing edge running into two symmetry planes: cells missing behind it, the hole in each plane
    // lined with faces of the airfoil up to 5.4 mm from it, and none of them counted.)
    const wallPatches wallOf(bnd, regions, wallRegions);
    boolList bodyRegions(octree.surface().patches().size(), false);
    forAll(bnd, p)
    {
        // (a snapped mesh stands on every patch with its points: an inlet or a far field with a dent is as wrong. The
        // sides of a box round a body smaller than its cells were 0.84 of a cell off, and nothing said so)
        if( size_t(p) >= regions.size() || (bnd[p].patchType() != "wall" && !snapped) ) continue;
        for( const label r : regions[p] ) if( r < bodyRegions.size() ) bodyRegions[r] = true;
    }
    // (the index of each point in its patch's list: a list over all points,
    // -1 outside the patch being measured; the same indices as a map)
    std::vector<label> atOf(points.size(), -1);
    forAll(bnd, p)
    {
        if( size_t(p) >= regions.size() || regions[p].empty() ) continue;
        bool isWall = false;
        for( const label r : regions[p] ) if( r < wallRegions.size() && wallRegions[r] ) isWall = true;
        const label start = bnd[p].patchStart(), n = bnd[p].patchSize();
        // the patch's points, each measured once
        autoPtr<scopeTimer> part(new scopeTimer("wall check: points"));
        // (in a window: those of the faces inside it. The others were measured as well and left out after it: a
        // car's window, 27 s on a thread or two, spent on points whose nearest wall is far away)
        std::vector<char> counted(window.active() ? n : 0, 0);
        # ifdef USE_OMP
        # pragma omp parallel for num_threads(threadBudget::requested()) schedule(dynamic, 256) if( window.active() )
        # endif
        for( label f = 0; f < label(counted.size()); ++f ) counted[f] = window.inCore(points[faces[start + f][0]]);
        std::vector<label> pts;
        for( label f = start; f < start + n; ++f )
            if( counted.empty() || counted[f - start] )
            forAll(faces[f], i)
                if( atOf[faces[f][i]] < 0 )
                {
                    atOf[faces[f][i]] = label(pts.size());
                    pts.push_back(faces[f][i]);
                }
        const bool bodyPatch = wallOf.kind[p] || snapped;
        const boolList& bodyOf = snapped ? bodyRegions : wallOf.surfaceOf(p);
        std::vector<scalar> dist(pts.size(), 0), distOwn(pts.size(), 0), distBody(pts.size(), 0);
        std::vector<char> unresolved(pts.size(), 0);
        std::vector<point> footBody(pts.size());
        std::vector<point> foot(pts.size());
        boolList ownRegions(wallRegions.size(), false);
        for( const label r : regions[p] ) if( r < ownRegions.size() ) ownRegions[r] = true;
        // A patch can have parts that are cut (wallRegions: the regions of the last cut's distance
        // field) and flat parts that lie in a boundary plane of the domain, which the cut takes as
        // a plane and leaves out of that field. A point on such a flat part is on the surface of its
        // own patch; measured against the cut regions alone it stood as far off as the nearest of
        // them. (A cylinder round a propeller with flat end caps, one patch: all 8448 faces of the
        // caps were counted off the surface, by up to 0.24 m, the distance to the cylinder's side or
        // to the hub; 2175 of them, within reach of the layered shaft and hub ends, were handed to
        // the retreat as lumps 0.02 to 0.24 m high, and the layers were thinned round both ends of
        // the shaft in six rounds for it.) So a wall's points are measured against the cut regions
        // and the patch's own, whichever is nearest.
        boolList wallOrOwn(wallRegions);
        for( const label r : regions[p] ) if( r < wallOrOwn.size() ) wallOrOwn[r] = true;
        # ifdef USE_OMP
        # pragma omp parallel for num_threads(threadBudget::requested()) schedule(dynamic, 256)
        # endif
        for( label i = 0; i < label(pts.size()); ++i )
        {
            const point x = points[pts[i]];
            // one search for a point on its own patch (nearly every point);
            // a second, among the patch's own triangles, only where the
            // nearest wall is another patch's
            point q; scalar d2; label t, r = -1;
            octree.findNearestSurfacePoint(q, d2, t, r, x, 10, true, isWall ? &wallOrOwn : &ownRegions);
            if( r < 0 || !std::isfinite(d2) || d2 < 0 )
            {
                footBody[i] = foot[i] = x;
                unresolved[i] = bodyPatch;
                continue;
            }
            dist[i] = std::sqrt(d2);
            distOwn[i] = dist[i];
            foot[i] = q;
            distBody[i] = dist[i];
            footBody[i] = q;
            if( bodyPatch && !bodyOf[r] )
            {
                point qb; scalar b2; label tb, rb = -1;
                octree.findNearestSurfacePoint(qb, b2, tb, rb, x, 10, false, &bodyOf);
                if( rb >= 0 && b2 >= 0 && std::isfinite(b2) )
                    { distBody[i] = std::sqrt(b2); footBody[i] = qb; }
                else unresolved[i] = 1;
            }
            if( isWall && !ownRegions[r] )
            {
                point qo; scalar o2; label to, ro = -1;
                octree.findNearestSurfacePoint(qo, o2, to, ro, x, 10, false, &ownRegions);
                if( ro >= 0 ) distOwn[i] = std::sqrt(o2);
            }
        }
        part.reset(new scopeTimer("wall check: faces"));
        for( const char missed : unresolved )
            result.unresolved += missed;
        scalar patchArea=0;
        const size_t firstCandidate=candidates.size();
        const scalar T = thickness.lookupOrDefault<scalar>(bnd[p].patchName(), 0);
        // Each face on its own, on all threads. What is counted and handed on is put together below, in the order
        // of the faces: the same on any number of threads
        struct measured
        {
            bool counts = false, atWall = false, spot = false;
            scalar d = 0, dOwn = 0, dBody = 0, size = 0, h = 0;
            label worst = -1, worstBody = -1, leaf = -1;
            vector a = vector(0, 0, 0);
            point at = point(0, 0, 0);
        };
        std::vector<measured> each(n);
        # ifdef USE_OMP
        # pragma omp parallel for num_threads(threadBudget::requested()) schedule(dynamic, 256)
        # endif
        for( label f = start; f < start + n; ++f )
        {
            const face& fc = faces[f];
            if( fc.size() < 3 ) continue;
            if( !counted.empty() && !counted[f - start] ) continue;
            measured& m = each[f - start];
            m.counts = true;
            scalar &d = m.d, &dOwn = m.dOwn, &dBody = m.dBody;
            label &worst = m.worst, &worstBody = m.worstBody;
            worst = worstBody = atOf[fc[0]];
            forAll(fc, i)
            {
                const label k = atOf[fc[i]];
                if( dist[k] > d ) { d = dist[k]; worst = k; }
                dOwn = max(dOwn, distOwn[k]);
                if( distBody[k] > dBody ) { dBody = distBody[k]; worstBody = k; }
            }
            vector& a = m.a;
            for( label i = 1; i + 1 < fc.size(); ++i )
                a += 0.5*((points[fc[i]] - points[fc[0]]) ^ (points[fc[i + 1]] - points[fc[0]]));
            const scalar size = m.size = std::sqrt(mag(a));
            // (a wall face with a point off the surface by more than half a grid cell: see wallDamage. One that
            // lies on another boundary, a symmetry plane or an inlet, may reach across the corner between the two:
            // it counts from a whole cell off the walls)
            if( isWall && bodyPatch && dBody > 0.05*size && dBody > tiny )
            {
                m.atWall = true;
                m.leaf = octree.findLeafContainingVertex(footBody[worstBody]);
                m.h = m.leaf >= 0 ? octree.returnLeaf(m.leaf).size(octree.rootBox()) : size;
                // (a mesh put together from windows that were made before the cells were refined at this place:
                // measured in the cells it was made with, not in those of the octree at hand, which is the last
                // window's. A propeller's 22 damaged faces counted as 184 when put together, with cells half the
                // size at eight places, and a whole series of rounds began again for it)
                for( const cutCellMesher::layerRetreat& s : cutCellMesher::wallCheckSizes() )
                    if( s.h > m.h && magSqr(footBody[worstBody] - s.at) < sqr(4*s.h) ) m.h = s.h;
            }
            // (boundaryLayers/retreatClear: a face off the surface by a twentieth of its size and of the layers'
            // thickness; else by 0.15 of the layers' thickness)
            const bool lump = strict ? d > 0.05*size && d > tiny && d > 0.05*(T > 0 ? T : maxT) : d > 0.15*T;
            // (on a patch without layers: noted at the nearest point of the layered wall, where the layers go)
            m.at = foot[worst];
            m.spot = feedRetreat && lump && (T > 0 || (strict && nearLayers(foot[worst], size, m.at)));
        }
        for( label f = start; f < start + n; ++f )
        {
            const measured& m = each[f - start];
            if( !m.counts ) continue;
            const face& fc = faces[f];
            const scalar d = m.d, dOwn = m.dOwn, dBody = m.dBody, size = m.size, h = m.h;
            const label worst = m.worst, worstBody = m.worstBody, leaf = m.leaf;
            const vector& a = m.a;
            if( assess ) patchArea+=mag(a);
            ++nMeasured;
            if( d > farthest ) { farthest = d; farAt = points[pts[worst]]; farPatch = p; }
            farOf[p] = max(farOf[p], d);
            if( m.atWall )
            {
                if( d > 0.5*h || dBody > h )
                {
                    cutCellMesher::wallDamage& damage = result;
                    ++damage.faces;
                    if( dBody <= 2.5*h ) damage.dents.push_back(f);
                    if( assess && damage.faces<=8 && leaf>=0 && dBody<=0.75*h && dOwn<=0.75*h )
                    {
                        const point& base=footBody[worstBody];
                        scalar reach=0;
                        forAll(fc,i) reach=max(reach,mag(points[fc[i]]-base));
                        if( !wallOffsets::protectedName(bnd[p].patchName())
                         && wallOffsets::flat(octree,regions[p],base,reach,h,a) )
                            candidates.push_back({bnd[p].patchName(),points[pts[worstBody]],dBody,h,mag(a),0});
                    }
                    if( dBody > damage.cells*h )
                    {
                        damage.cells = dBody/h;
                        damage.farthest = dBody;
                        damage.at = points[pts[worstBody]];
                        damage.patch = bnd[p].patchName();
                    }
                    cutCellMesher::layerRetreat place{footBody[worstBody], dBody, T > 0 ? T : maxT};
                    place.h = h;
                    damage.places.push_back(place);
                    damage.standing.push_back(f);
                }
            }
            if( d > 0.05*size ) { ++nOff; ++offOf[p]; }
            else if( dOwn > 0.05*size ) ++nBridge;
            if( m.spot )
            {
                cutCellMesher::failedLayerSpots().push_back(cutCellMesher::layerRetreat{m.at, d, T > 0 ? T : maxT});
                ++nSpots;
                farSpots = max(farSpots, d);
                ++result.steps;
                if( d > result.stepDistance )
                {
                    result.stepDistance = d;
                    result.stepAt = points[pts[worst]];
                    result.stepPatch = bnd[p].patchName();
                }
            }
        }
        for( size_t i=firstCandidate; i<candidates.size(); ++i ) candidates[i].patchArea=patchArea;
        for( const label v : pts ) atOf[v] = -1;
    }
    if( !nMeasured ) return;
    result.measured = true;
    // A whole mesh only, with every exception accounted for. Keep the
    // strict result if any other location still needs a repair.
    if( assess && !result.unresolved && size_t(result.faces)==candidates.size()
     && cutCellMesher::lastInvalidPlaces().empty() && !cutCellMesher::lastMissingPart().lost()
     && wallOffsets::isolated(candidates) )
    {
        result.allowances.swap(candidates);
        result.faces=0;
        result.places.clear();
        result.standing.clear();
        result.dents.clear();
        Info<< "Wall check: " << label(result.allowances.size())
            << " isolated offsets on flat panels within the requested allowance" << endl;
    }
    {
        const cutCellMesher::wallDamage& damage = result;
        if( damage.faces )
            Info<< "Wall check: DAMAGED WALL: " << damage.faces << " wall faces stand off the input surface by more than half"
                << " a grid cell, the worst by " << damage.cells << " cells (" << damage.farthest << " m), at " << damage.at
                << " on " << damage.patch << endl;
        // where they are: faces within eight grid cells of the worst one left count as one place
        if( damage.faces > 1 )
        {
            const auto& all = damage.places;
            std::vector<label> order(all.size());
            for( size_t i = 0; i < all.size(); ++i ) order[i] = label(i);
            const auto cellsOff = [&](const label i) { return all[i].depth/max(all[i].h, VSMALL); };
            std::stable_sort(order.begin(), order.end(), [&](const label x, const label y) { return cellsOff(x) > cellsOff(y); });
            std::vector<char> listed(all.size(), 0);
            label nPlaces = 0;
            Info<< "Wall check: the worst places (faces, cells off):";
            for( const label i : order )
            {
                if( listed[i] ) continue;
                if( nPlaces == 12 ) { Info<< " ..."; break; }
                label n = 0;
                for( const label j : order )
                    if( !listed[j] && magSqr(all[j].at - all[i].at) <= sqr(8*all[i].h) ) { listed[j] = 1; ++n; }
                Info<< (nPlaces++ ? ", " : " ") << all[i].at << " " << n << " " << cellsOff(i);
            }
            Info<< endl;
        }
    }
    // (for the retreat: a round of thinning that made this worse is taken back)
    // (boundaryLayers/retreatClear: the faces handed to the retreat and their farthest point, which the rounds compare)
    if( snapped )
    {
        if( written )
        {
            runSummary::set("snappedMeasuredFaces",nMeasured);
            runSummary::set("snappedMaxDistance",farthest);
            runSummary::set("snappedBridgeFaces",nBridge);
        }
    }
    else cutCellMesher::lastWallCheck() = std::pair<label, scalar>(nSpots, strict ? farSpots : farthest);
    if( !snapped )
    {
        cutCellMesher::lastWallDamage().checked = nMeasured;
        cutCellMesher::lastWallDamage().off = nOff;
    }
    Info<< "Wall check: of " << nMeasured << " boundary faces " << nOff
        << " have a point farther from the input surface than a twentieth of the face's own size";
    if( farPatch >= 0 )
        Info<< "; the farthest point stands " << farthest << " m off, at " << farAt << " on " << bnd[farPatch].patchName();
    Info<< endl;
    if( nOff )
    {
        Info<< "Wall check: by patch (faces, farthest point):";
        forAll(bnd, p) if( offOf[p] ) Info<< " " << bnd[p].patchName() << " " << offOf[p] << " " << farOf[p];
        Info<< endl;
    }
    if( nBridge )
        Info<< "Wall check: " << nBridge << " more faces lie on the surface with every point, but reach from their own patch onto"
            << " another (across the junction of two walls, which the mesh does not follow sharply there)" << endl;
    if( nSpots )
        Info<< "Wall check: " << nSpots << " faces stand off a wall with offset layers by more than "
            << (strict ? "a twentieth of their size and of the layers'" : "0.15 of the layers'")
            << " thickness there (places for the layers to retreat from)" << endl;
}
}


// A cut-cell retreat can change how the next mesh is generated. Snapped
// measurements never initiate one: they rank the passes of the quality loop
// and ask for its one pass with finer cells at the damaged wall.
void cartesianMeshGenerator::tracePatchArea(const char* stage) const
{
    tracePlace(stage);
    traceCrowded(stage);
    traceFlat(stage);
    if( !std::getenv("CFMESH_TRACE_PATCHES") || !octreePtr_ ) return;
    snappedPatchFidelity::compare(octreePtr_->surface(),mesh_,surfaceRegionsByPatch(),stage);
}

void cartesianMeshGenerator::traceContacts(const char* stage) const
{
    traceFlat(stage);
    static const bool on = std::getenv("CFMESH_TRACE_CONTACTS");
    if( !on ) return;
    const boundaryContacts found(mesh_);
    Info<< "Contacts after " << stage << ": " << label(found.edges.size()) << " edges (" << found.nWith(1) << " of one face, "
        << found.nWith(3) << " of three, " << found.nWith(4) << " of four), " << label(found.points.size()) << " points" << endl;
}


// (CFMESH_TRACE_FLAT: the faces squashed to a line after each step)
void cartesianMeshGenerator::traceFlat(const char* stage) const
{
    if( !flatFaces::traced() ) return;
    const faceListPMG& faces = mesh_.faces();
    const label nInternal = mesh_.nInternalFaces();
    flatFaces::trace(stage, mesh_.points(), faces.size(), [&](const label f) -> const face& { return faces[f]; },
        [&](const label f) { return word(f < nInternal ? "internal" : "boundary"); });
}


// (CFMESH_TRACE_AT="x y z r": the points and wall faces within r of a place after each step, and the smallest of them)
void cartesianMeshGenerator::tracePlace(const char* stage) const
{
    static const char* place = std::getenv("CFMESH_TRACE_AT");
    if( !place ) return;
    double x = 0, y = 0, z = 0, r = 0;
    if( std::sscanf(place, "%lf %lf %lf %lf", &x, &y, &z, &r) != 4 ) return;
    const point at(x, y, z);
    const pointFieldPMG& points = mesh_.points();
    const faceListPMG& faces = mesh_.faces();
    label nPoints = 0, nFaces = 0, nWall = 0, nWallPoints = 0;
    scalar shortest = GREAT, shortestWall = GREAT, smallest = GREAT;
    point where(vector::zero);
    std::vector<label> wallPoints;
    forAll(points, p) if( magSqr(points[p] - at) < r*r ) ++nPoints;
    forAll(faces, f)
    {
        const face& pts = faces[f];
        bool near = false;
        for( const label v : pts ) near = near || magSqr(points[v] - at) < r*r;
        if( !near ) continue;
        ++nFaces;
        const bool wall = f >= mesh_.nInternalFaces();
        if( wall )
        {
            ++nWall;
            const scalar a = std::sqrt(mag(pts.area(static_cast<const pointField&>(points))));
            if( a < smallest ) { smallest = a; where = points[pts[0]]; }
        }
        forAll(pts, i)
        {
            const label a = pts[i], b = pts[pts.fcIndex(i)];
            if( magSqr(points[a] - at) >= r*r ) continue;
            const scalar l = mag(points[a] - points[b]);
            shortest = min(shortest, l);
            if( wall ) { shortestWall = min(shortestWall, l); wallPoints.push_back(a); }
        }
    }
    std::sort(wallPoints.begin(), wallPoints.end());
    nWallPoints = label(std::unique(wallPoints.begin(), wallPoints.end()) - wallPoints.begin());
    Info<< "Place after " << stage << ": " << nPoints << " points, " << nFaces << " faces, " << nWall << " of them on the boundary with "
        << nWallPoints << " points; shortest edge " << shortest << ", on the boundary " << shortestWall << ", smallest boundary face "
        << smallest << " at " << where << endl;
}


// (CFMESH_TRACE_CROWDED: neighbouring points of the walls that stand in one place after each step)
void cartesianMeshGenerator::traceCrowded(const char* stage) const
{
    static const char* on = std::getenv("CFMESH_TRACE_CROWDED");
    if( !on ) return;
    meshSurfaceEngine mse(const_cast<polyMeshGen&>(mesh_));
    const meshSurfacePartitioner part(mse);
    const auto found = crowdedPoints::find(mse, 0.05);
    Info<< "Crowded after " << stage << ": " << label(found.size()) << " edges of the walls under a twentieth of those beside them" << endl;
    if( std::string(on) != "2" ) return;
    const VRWGraph& patches = part.pointPatches();
    for( const auto& x : found )
    {
        const point& a = mse.points()[mse.boundaryPoints()[x.a]];
        Info<< "  crowded " << 1000*a.x() << ' ' << 1000*a.y() << ' ' << 1000*a.z() << " length " << x.length/x.size << " of " << 1000*x.size << " mm, patches";
        forAllRow(patches, x.a, i) Info<< ' ' << patches(x.a, i);
        Info<< " |";
        forAllRow(patches, x.b, i) Info<< ' ' << patches(x.b, i);
        Info<< " faces " << mse.pointFaces().sizeOfRow(x.a) << ' ' << mse.pointFaces().sizeOfRow(x.b) << endl;
    }
}


void cartesianMeshGenerator::traceWalls(const char* stage) const
{
    tracePlace(stage);
    traceCrowded(stage);
    traceFlat(stage);
    static const bool on = std::getenv("CFMESH_TRACE_WALLS");
    if( !on || !surfacePtr_ || !octreePtr_ || &octreePtr_->surface() != surfacePtr_ ) return;
    cutCellMesher::wallDamage found;
    const label n = surfacePtr_->patches().size();
    Info<< "Walls after " << stage << ":" << endl;
    wallCheck(mesh_, *octreePtr_, surfaceRegionsByPatch(), cutCellMesher::lastCutRegions().size() == n
        ? cutCellMesher::lastCutRegions() : boolList(n, true), dictionary(), false, false, &found, false);
    Info<< "Walls after " << stage << ": " << found.faces << " damaged faces, " << openCellCount() << " cells that do not close" << endl;
    // (2: and the faces the untangling works on, each with its middle, in a file for every stage)
    if( std::string(std::getenv("CFMESH_TRACE_WALLS")) != "2" ) return;
    static label nStage = 0;
    std::string name(stage);
    for( char& c : name ) if( c == ' ' ) c = '_';
    std::ofstream file(std::string(db_.path()) + "/trace" + std::to_string(100 + nStage++) + "_" + name + ".txt");
    const auto put = [&](const char* kind, const labelHashSet& of)
    {
        Info<< "Walls after " << stage << ": " << of.size() << " faces " << kind << endl;
        forAllConstIter(labelHashSet, of, it)
        {
            const face& f = mesh_.faces()[it.key()];
            point c(vector::zero);
            for( const label v : f ) c += mesh_.points()[v];
            c /= f.size();
            file << kind << ' ' << c.x() << ' ' << c.y() << ' ' << c.z() << ' ' << std::sqrt(mag(f.area(static_cast<const pointField&>(mesh_.points())))) << ' '
                << (it.key() >= mesh_.nInternalFaces() ? 1 : 0) << '\n';
        }
    };
    labelHashSet of;
    polyMeshGenChecks::checkFacePyramids(mesh_, false, VSMALL, &of); put("pyramid", of); of.clear();
    polyMeshGenChecks::checkFaceFlatness(mesh_, false, 0.8, &of); put("flatness", of); of.clear();
    polyMeshGenChecks::checkCellPartTetrahedra(mesh_, false, VSMALL, &of); put("tets", of); of.clear();
    polyMeshGenChecks::checkFaceAreas(mesh_, false, VSMALL, &of); put("area", of); of.clear();
    polyMeshGenChecks::checkFaceSkewness(mesh_, false, 3.5, &of); put("skew", of);
}


namespace
{
// The damaged wall faces put together to separate places: those within eight grid cells of each other are one. What is
// done to the points of one place changes no cell of another. The number of the place of each face, and how many
struct damagedPlaces
{
    std::vector<label> of;
    label n = 0;

    static bool near(const cutCellMesher::layerRetreat& a, const cutCellMesher::layerRetreat& b)
    {
        return magSqr(a.at - b.at) < sqr(8*max(a.h, b.h));
    }

    damagedPlaces(const std::vector<cutCellMesher::layerRetreat>& places, const size_t nFaces)
    :
        of(nFaces, 0)
    {
        // (thousands of them: as one. There are rounds to come)
        if( nFaces > 5000 || places.size() < nFaces ) { n = nFaces ? 1 : 0; return; }
        std::vector<label> top(nFaces);
        std::iota(top.begin(), top.end(), 0);
        const auto first = [&](label i) { while( top[i] != i ) i = top[i] = top[top[i]]; return i; };
        std::vector<label> order(top);
        std::sort(order.begin(), order.end(), [&](const label a, const label b) { return places[a].at.x() < places[b].at.x(); });
        scalar widest = 0;
        for( size_t i = 0; i < nFaces; ++i ) widest = max(widest, 8*places[i].h);
        for( size_t i = 0; i < nFaces; ++i )
            for( size_t j = i + 1; j < nFaces && places[order[j]].at.x() - places[order[i]].at.x() < widest; ++j )
                if( near(places[order[i]], places[order[j]]) ) top[max(first(order[i]), first(order[j]))] = min(first(order[i]), first(order[j]));
        std::vector<label> number(nFaces, -1);
        for( size_t i = 0; i < nFaces; ++i )
        {
            label& k = number[first(label(i))];
            if( k < 0 ) k = n++;
            of[i] = k;
        }
    }
};
}


bool cartesianMeshGenerator::mendWallDents
(
    const std::vector<label>& found,
    const std::vector<std::vector<label>>& regions, const dictionary& cutSettings,
    std::vector<std::pair<label, point>>& before, const bool atOnce
)
{
    if( found.empty() || Pstream::parRun() ) return false;
    scopeTimer timer("cartesianMeshGenerator::mendWallDents");
    const faceListPMG& faces = mesh_.faces();
    const PtrList<boundaryPatch>& bnd = mesh_.boundaries();
    // the walls of the surface, and the wall patches of the mesh
    const label nRegions = octreePtr_->surface().patches().size();
    const wallPatches wallOf(bnd, regions, cutCellMesher::lastCutRegions().size() == nRegions
        ? cutCellMesher::lastCutRegions() : boolList(nRegions, true));
    // A snapped mesh stands on every patch of the surface, not on its walls alone, and a point between two of its
    // patches belongs on the line where they meet: on that patch's surface and on this one's. (Only drawn onto the
    // nearest wall, no point where a sphere sticks out through a far field could move, and six faces were left.)
    const bool snapped = !cutCellMesher::enabled(meshDict_);
    std::vector<boolList> ofPatch;
    if( snapped )
    {
        ofPatch.assign(bnd.size(), boolList(nRegions, false));
        forAll(bnd, p) if( size_t(p) < regions.size() ) for( const label r : regions[p] ) if( r < nRegions ) ofPatch[p][r] = true;
    }
    std::vector<label> points;
    for( const label f : found ) for( const label v : faces[f] ) points.push_back(v);
    std::sort(points.begin(), points.end());
    points.erase(std::unique(points.begin(), points.end()), points.end());
    // (the points of faces on patches without a type alone: see wallPatches)
    std::vector<char> ofTyped(points.size(), 0);
    if( !snapped )
        for( const label f : found )
            forAll(bnd, p)
                if( f >= bnd[p].patchStart() && f < bnd[p].patchStart() + bnd[p].patchSize() && wallOf.kind[p] != 1 )
                    for( const label v : faces[f] )
                        ofTyped[std::lower_bound(points.begin(), points.end(), v) - points.begin()] = 1;
    std::vector<wallDents::dent> all(points.size());
    std::vector<std::vector<label>> patchesAt(snapped ? points.size() : 0);
    if( snapped )
    {
        std::unordered_map<label, label> place;
        for( size_t i = 0; i < points.size(); ++i ) place[points[i]] = label(i);
        forAll(bnd, p)
            for( label f = bnd[p].patchStart(); f < bnd[p].patchStart() + bnd[p].patchSize(); ++f )
                for( const label v : faces[f] )
                {
                    const auto it = place.find(v);
                    if( it != place.end() && (patchesAt[it->second].empty() || patchesAt[it->second].back() != p) ) patchesAt[it->second].push_back(p);
                }
    }
    # ifdef USE_OMP
    # pragma omp parallel for num_threads(threadBudget::requested()) schedule(dynamic, 64)
    # endif
    for( label i = 0; i < label(points.size()); ++i )
    {
        const point x = mesh_.points()[points[i]];
        point q; scalar d2; label t, r = -1;
        if( !snapped ) octreePtr_->findNearestSurfacePoint(q, d2, t, r, x, 10, true, ofTyped[i] ? &wallOf.typed : &wallOf.all);
        else
        {
            // (onto each in turn until it stays: the nearest point of the line, or close to it)
            q = x;
            const label nAt = label(patchesAt[i].size());
            for( label step = 0; step < 40*nAt; ++step )
            {
                const point was = q;
                octreePtr_->findNearestSurfacePoint(q, d2, t, r, was, 10, true, &ofPatch[patchesAt[i][step % nAt]]);
                if( r < 0 || nAt == 1 ) break;
                if( step >= nAt && magSqr(q - was) < 1e-16*magSqr(q - x) ) break;
            }
            d2 = magSqr(q - x);
        }
        const label leaf = octreePtr_->findLeafContainingVertex(x);
        const scalar h = leaf < 0 ? 0 : octreePtr_->returnLeaf(leaf).size(octreePtr_->rootBox());
        // (up to two and a half cells: a move is kept only where every cell it touches stays valid. At a sharp
        // trailing edge one point of 138 stood 1.9 cells off, where the grid is refined once more, and stayed there)
        const bool off = r >= 0 && h > 0 && std::isfinite(d2) && d2 > sqr(0.1*h) && d2 <= sqr(2.5*h);
        all[i] = wallDents::dent{off ? points[i] : -1, q, off ? std::sqrt(d2)/h : 0};
    }
    std::vector<wallDents::dent> dents;
    for( const auto& d : all ) if( d.point >= 0 ) dents.push_back(d);
    for( const auto& d : dents ) before.emplace_back(d.point, mesh_.points()[d.point]);
    if( atOnce )
    {
        pointFieldPMG& all = polyMeshGenModifier(mesh_).pointsAccess();
        for( const auto& d : dents ) all[d.point] = d.to;
        mesh_.clearAddressingData();
        return !dents.empty();
    }
    const label nMoved = wallDents(mesh_).mend
    (
        dents,
        wallDents::limits
        {
            Foam::min(cutSettings.lookupOrDefault<scalar>("repairMaxSkewness", 3.5), cutCellMesher::acceptedSkewness()),
            cutSettings.lookupOrDefault<scalar>("repairMaxNonOrtho", 80),
            0.98*cutCellMesher::acceptedSkewness(),
            85
        },
        [&](const label f)
        {
            if( snapped ) return false;
            forAll(bnd, p) if( f >= bnd[p].patchStart() && f < bnd[p].patchStart() + bnd[p].patchSize() ) return !wallOf.kind[p];
            return true;
        }
    );
    // Where the line between two patches is too far, or the way to it is barred, a point goes onto the patch that its
    // faces look at. (The mesh ends in a blunt face there, less than a cell high.)
    label nBeside = 0;
    if( snapped )
    {
        std::unordered_map<label, label> place;
        for( size_t i = 0; i < points.size(); ++i ) place[points[i]] = label(i);
        std::vector<vector> out(points.size(), vector::zero);
        const pointField& pts = polyMeshGenModifier(mesh_).pointsAccess();
        for( const label f : found )
        {
            const vector a = faces[f].area(pts);
            for( const label v : faces[f] ) out[place[v]] += a;
        }
        std::unordered_map<label, point> was;
        for( const auto& b : before ) was.emplace(b.first, b.second);
        std::vector<wallDents::dent> onto(points.size(), wallDents::dent{-1, point::zero, 0});
        # ifdef USE_OMP
        # pragma omp parallel for num_threads(threadBudget::requested()) schedule(dynamic, 64)
        # endif
        for( label i = 0; i < label(points.size()); ++i )
        {
            const point x = pts[points[i]];
            const auto it = was.find(points[i]);
            if( patchesAt[i].size() < 2 || mag(out[i]) < VSMALL || (it != was.end() && magSqr(it->second - x) > 0) ) continue;
            const label leaf = octreePtr_->findLeafContainingVertex(x);
            if( leaf < 0 ) continue;
            const scalar h = octreePtr_->returnLeaf(leaf).size(octreePtr_->rootBox());
            scalar best = 0.5;
            for( const label p : patchesAt[i] )
            {
                point q; scalar d2; label t, r = -1;
                octreePtr_->findNearestSurfacePointWithin(q, d2, t, r, x, 1.5*h, &ofPatch[p]);
                if( r < 0 || d2 > sqr(1.5*h) ) continue;
                // (on one of them already: there it stays)
                if( d2 < sqr(0.02*h) ) { onto[i].point = -1; break; }
                const scalar d = std::sqrt(d2), along = ((q - x) & out[i])/(d*mag(out[i]));
                if( along > best ) { best = along; onto[i] = wallDents::dent{points[i], q, d/h}; }
            }
        }
        std::vector<wallDents::dent> rest;
        for( const auto& d : onto ) if( d.point >= 0 ) rest.push_back(d);
        for( const auto& d : rest ) if( !was.count(d.point) ) before.emplace_back(d.point, mesh_.points()[d.point]);
        nBeside = wallDents(mesh_).mend
        (
            rest,
            wallDents::limits
            {
                Foam::min(cutSettings.lookupOrDefault<scalar>("repairMaxSkewness", 3.5), cutCellMesher::acceptedSkewness()),
                cutSettings.lookupOrDefault<scalar>("repairMaxNonOrtho", 80), 0.98*cutCellMesher::acceptedSkewness(), 85
            },
            [](const label) { return false; }
        );
        if( rest.size() )
            Info<< "Wall check: " << nBeside << " of " << label(rest.size())
                << " points between two patches went onto the one their faces look at" << endl;
    }
    if( nMoved || nBeside ) mesh_.clearAddressingData();
    Info<< "Wall check: " << nMoved << " of " << label(dents.size()) << " points of " << label(found.size())
        << " wall faces that stand off were moved back to the surface" << endl;
    return nMoved + nBeside > 0;
}

// A few wall faces of a mesh with layers are left inside out at a sharp edge: one of their points stands out by half a
// small cell, and the faces round it fold over it. The repairs move no point of a curved wall. Here it goes to the
// middle of the wall points beside it, on the surface, if every cell it touches is valid then. (One such face out of 4.1
// million cost a rotor a second whole mesh.)
label cartesianMeshGenerator::flattenWallSpikes(const labelHashSet& bad)
{
    if( bad.empty() || bad.size() > 256 || !octreePtr_ || Pstream::parRun() || mesh_.procBoundaries().size() ) return 0;
    const faceListPMG& faces = mesh_.faces();
    const PtrList<boundaryPatch>& bnd = mesh_.boundaries();
    const label start = mesh_.nInternalFaces();
    const std::vector<std::vector<label>> regions = surfaceRegionsByPatch();
    const label nRegions = octreePtr_->surface().patches().size();
    const wallPatches wallOf(bnd, regions, !cutCellMesher::enabled(meshDict_) || cutCellMesher::lastCutRegions().size() != nRegions
        ? boolList(nRegions, true) : cutCellMesher::lastCutRegions());
    const auto patchOf = [&](const label f)
    {
        forAll(bnd, p) if( f >= bnd[p].patchStart() && f < bnd[p].patchStart() + bnd[p].patchSize() ) return p;
        return label(-1);
    };
    std::vector<label> todo;
    forAllConstIter(labelHashSet, bad, it)
    {
        const label p = it.key() < start ? label(-1) : patchOf(it.key());
        if( p >= 0 && wallOf.kind[p] ) todo.push_back(it.key());
    }
    if( todo.empty() ) return 0;
    scopeTimer timer("cartesianMeshGenerator::flattenWallSpikes");
    std::sort(todo.begin(), todo.end());
    const pointField& pts = polyMeshGenModifier(mesh_).pointsAccess();
    // the points of those faces, the points beside each along the wall and the patches it is on
    std::map<label, std::vector<label>> beside, patchesAt;
    for( const label f : todo ) for( const label v : faces[f] ) { beside[v]; patchesAt[v]; }
    for( label f = start; f < faces.size(); ++f )
    {
        const face& g = faces[f];
        label p = -2;
        forAll(g, i)
        {
            const auto it = beside.find(g[i]);
            if( it == beside.end() ) continue;
            if( p == -2 ) p = patchOf(f);
            it->second.push_back(g.nextLabel(i));
            it->second.push_back(g.prevLabel(i));
            patchesAt[g[i]].push_back(p);
        }
    }
    const auto unique = [](std::vector<label>& l) { std::sort(l.begin(), l.end()); l.erase(std::unique(l.begin(), l.end()), l.end()); };
    for( auto& x : beside ) unique(x.second);
    for( auto& x : patchesAt ) unique(x.second);
    // whether a face looks out of its cell
    const labelList& own = mesh_.owner();
    const cellListPMG& cells = mesh_.cells();
    const auto wrong = [&](const label f)
    {
        const cell& c = cells[own[f]];
        point guess(vector::zero), sum(vector::zero);
        forAll(c, i) guess += faces[c[i]].centre(pts);
        guess /= c.size();
        scalar volume = 0;
        forAll(c, i)
        {
            const point fc = faces[c[i]].centre(pts);
            const scalar v = (own[c[i]] == own[f] ? 1 : -1)*(faces[c[i]].area(pts) & (fc - guess));
            sum += v*(0.75*fc + 0.25*guess);
            volume += v;
        }
        if( !(volume > VSMALL) ) return true;
        return !((faces[f].area(pts) & (faces[f].centre(pts) - sum/volume)) > VSMALL);
    };
    const scalar most = Foam::min(scalar(3.5), cutCellMesher::acceptedSkewness());
    const wallDents::limits limit{most, 80, 0.98*cutCellMesher::acceptedSkewness(), 85};
    wallDents mender(mesh_);
    const auto fixed = [&](const label f) { const label p = patchOf(f); return p < 0 || !wallOf.kind[p]; };
    label nMoved = 0, nMended = 0;
    std::unordered_map<label, char> tried;
    for( label turn = 0; turn < 8; ++turn )
    {
        // of each face the point that has farthest to go of those not tried yet
        std::vector<wallDents::dent> now;
        std::set<label> chosen;
        for( const label f : todo )
        {
            if( !wrong(f) ) continue;
            wallDents::dent best{-1, point::zero, 0};
            for( const label v : faces[f] )
            {
                if( tried.count(v) || chosen.count(v) ) continue;
                const std::vector<label>& ring = beside[v];
                point middle(vector::zero);
                for( const label w : ring ) middle += pts[w];
                middle /= scalar(ring.size());
                // (between two patches it stays on the line where they meet: onto each in turn)
                point q = middle;
                bool ok = true;
                for( label step = 0; step < 12 && ok; ++step )
                {
                    const label p = patchesAt[v][step % patchesAt[v].size()];
                    if( p < 0 || size_t(p) >= regions.size() || regions[p].empty() ) { ok = false; break; }
                    boolList mine(nRegions, false);
                    for( const label r : regions[p] ) if( r < nRegions ) mine[r] = true;
                    point near; scalar d2; label t, r = -1;
                    octreePtr_->findNearestSurfacePoint(near, d2, t, r, q, 10, true, &mine);
                    if( r < 0 || !std::isfinite(d2) ) { ok = false; break; }
                    q = near;
                    if( patchesAt[v].size() == 1 ) break;
                }
                const label leaf = octreePtr_->findLeafContainingVertex(pts[v]);
                const scalar h = leaf < 0 ? 0 : octreePtr_->returnLeaf(leaf).size(octreePtr_->rootBox());
                const scalar d = mag(q - pts[v]);
                if( ok && h > 0 && d < h && d > best.off ) best = wallDents::dent{v, q, d};
            }
            if( best.point >= 0 ) { now.push_back(best); chosen.insert(best.point); }
        }
        if( now.empty() ) break;
        for( const auto& d : now ) tried[d.point] = 1;
        nMoved += mender.mend(now, limit, fixed);
    }
    for( const label f : todo ) if( !wrong(f) ) ++nMended;
    if( nMoved ) mesh_.clearAddressingData();
    Info<< "Wall spikes: " << label(todo.size()) << " wall faces looked into their own cell; " << nMoved
        << " of their points went back between their neighbours, and " << nMended << " faces are right now" << endl;
    return nMoved;
}

// Where a wall runs into a flat boundary, a face made there can lie in the plane of the boundary with every point and
// have the name of the wall. (A compressor blade through a periodic plane: two triangles in the plane, 0.8 mm from the
// blade, whose patch they were; the wall check took them for a hole in the blade, and no point of theirs may move.)
// And one that spans the blunt crease between the two belongs to the patch it is nearer to with its farthest point, or
// is cut in two there.
bool cartesianMeshGenerator::facesToTheirPatches
(
    const std::vector<label>& found, const std::vector<std::vector<label>>& regions
)
{
    if( found.empty() || Pstream::parRun() || mesh_.procBoundaries().size() ) return false;
    const PtrList<boundaryPatch>& bnd = mesh_.boundaries();
    const faceListPMG& faces = mesh_.faces();
    const label nRegions = octreePtr_->surface().patches().size(), start = mesh_.nInternalFaces();
    std::vector<label> patchOf(nRegions, -1);
    std::vector<boolList> ofPatch(bnd.size(), boolList(nRegions, false));
    forAll(bnd, p)
        if( size_t(p) < regions.size() )
            for( const label r : regions[p] ) if( r < nRegions ) { patchOf[r] = p; ofPatch[p][r] = true; }
    std::vector<label> goes(found.size(), -1);
    // (of a face that is cut in two: the corners between which, the part from the first to the second goes to the patch)
    std::vector<std::pair<label, label>> cut(found.size(), std::make_pair(label(-1), label(-1)));
    const pointField& pts = polyMeshGenModifier(mesh_).pointsAccess();
    const cellListPMG& cells = mesh_.cells();
    const labelList& own = mesh_.owner();
    const scalar mostSkew = Foam::min(scalar(3.5), cutCellMesher::acceptedSkewness());
    // In a corner of 20 degrees the last cells of a snapped mesh lie on one wall and look at the other from half a cell
    // away, with the name of the wall behind them: their points were never drawn onto the right one. The patch that such
    // a face looks at, where its own lies behind it or beside it, or -1
    const bool snapped = !cutCellMesher::enabled(meshDict_);
    // (with layers that are one cell yet a face goes only to a patch that has layers too if its own has)
    const labelHashSet layered(layersWhole_ ? layeredPatches() : labelHashSet());
    const auto mayGo = [&](const label from, const label to) { return layered.found(from) == layered.found(to); };
    const auto looksAt = [&](const face& f, const label at, const point& centre, const scalar h) -> label
    {
        const vector out = f.area(pts);
        if( mag(out) < VSMALL ) return -1;
        const auto towards = [&](const label p, scalar& far)
        {
            point q; scalar d2; label t, near = -1;
            octreePtr_->findNearestSurfacePointWithin(q, d2, t, near, centre, 1.5*h, &ofPatch[p]);
            if( near < 0 || d2 > sqr(1.5*h) ) return scalar(-1);
            far = std::sqrt(d2);
            return ((q - centre) & out)/(far*mag(out) + VSMALL);
        };
        label mine = -1, best = -1;
        forAll(bnd, p) if( at >= bnd[p].patchStart() && at < bnd[p].patchStart() + bnd[p].patchSize() ) mine = p;
        scalar far = GREAT, nearest = GREAT;
        if( mine < 0 || towards(mine, far) > 0.3 ) return -1;
        forAll(bnd, p)
        {
            if( p == mine || !mayGo(mine, p) || (bnd[p].patchType() != "wall" && bnd[p].patchType() != "patch") ) continue;
            if( towards(p, far) > 0.6 && far < nearest ) { nearest = far; best = p; }
        }
        return best;
    };
    # ifdef USE_OMP
    # pragma omp parallel for num_threads(threadBudget::requested()) schedule(dynamic, 16)
    # endif
    for( label i = 0; i < label(found.size()); ++i )
    {
        const face& f = faces[found[i]];
        // (not f.centre(mesh_.points()): that takes the points of the mesh for the points of one polygon)
        point centre(vector::zero);
        for( const label v : f ) centre += mesh_.points()[v];
        centre /= f.size();
        const label leaf = octreePtr_->findLeafContainingVertex(centre);
        if( leaf < 0 ) continue;
        const scalar h = octreePtr_->returnLeaf(leaf).size(octreePtr_->rootBox());
        point q; scalar d2; label t, r = -1;
        // (the face must be on the surface: over a hole no patch is the right one)
        octreePtr_->findNearestSurfacePoint(q, d2, t, r, centre);
        if( r < 0 || r >= nRegions ) continue;
        if( snapped && d2 > sqr(0.1*h) ) goes[i] = looksAt(f, found[i], centre, h);
        if( goes[i] >= 0 || d2 > sqr(0.25*h) ) continue;
        std::vector<label> about(1, patchOf[r]);
        bool on = true;
        for( const label v : f )
        {
            octreePtr_->findNearestSurfacePoint(q, d2, t, r, mesh_.points()[v]);
            on = on && r >= 0 && r < nRegions && d2 <= sqr(0.15*h);
            if( on ) about.push_back(patchOf[r]);
        }
        if( !on ) continue;
        // how far its points are from a patch, at most this far
        const auto reach = [&](const label p, const scalar most)
        {
            scalar far2 = 0;
            for( const label v : f )
            {
                label near = -1;
                octreePtr_->findNearestSurfacePointWithin(q, d2, t, near, mesh_.points()[v], most, &ofPatch[p]);
                if( near < 0 || d2 > sqr(most) ) return GREAT;
                far2 = Foam::max(far2, d2);
            }
            return std::sqrt(far2);
        };
        std::sort(about.begin(), about.end());
        about.erase(std::unique(about.begin(), about.end()), about.end());
        // (less than half a cell is a low step on a wall; a boundary that must be plane or match its other half gets
        // only what lies in it)
        scalar best = 0.49*h;
        label mine = -1;
        forAll(bnd, p) if( found[i] >= bnd[p].patchStart() && found[i] < bnd[p].patchStart() + bnd[p].patchSize() ) mine = p;
        for( const label p : about )
        {
            if( p < 0 || p == mine || !mayGo(mine, p) ) continue;
            const word& type = bnd[p].patchType();
            const scalar d = reach(p, type == "wall" || type == "patch" ? best : Foam::min(best, 0.05*h));
            if( d < best ) { best = d; goes[i] = p; }
        }
        if( goes[i] >= 0 || f.size() < 4 || mine < 0 || layersWhole_ ) continue;
        // Too far from both with one corner or another, it is cut from corner to corner: a part for each.
        const auto away = [&](const label p, std::vector<scalar>& x)
        {
            x.assign(f.size(), GREAT);
            forAll(f, k)
            {
                label near = -1;
                octreePtr_->findNearestSurfacePointWithin(q, d2, t, near, pts[f[k]], 0.49*h, &ofPatch[p]);
                if( near >= 0 && d2 <= sqr(0.49*h) ) x[k] = std::sqrt(d2);
            }
        };
        std::vector<scalar> toMine, toOther;
        away(mine, toMine);
        point inside(vector::zero);
        const cell& cl = cells[own[found[i]]];
        forAll(cl, k) inside += faces[cl[k]].centre(pts);
        inside /= cl.size();
        const vector whole = f.area(pts);
        const label n = f.size();
        const auto good = [&](const face& g)
        {
            if( (g.area(pts) & whole) < 0.02*magSqr(whole) ) return false;
            localRepair::Quality quality;
            localRepair::checkPiece(g, pts, inside, vector::zero, false, quality);
            return !quality.invalid && quality.skew <= mostSkew;
        };
        best = 0.49*h;
        for( const label p : about )
        {
            if( p < 0 || p == mine || (bnd[p].patchType() != "wall" && bnd[p].patchType() != "patch") ) continue;
            away(p, toOther);
            for( label a = 0; a < n; ++a )
                for( label len = 2; len < n - 1; ++len )
                {
                    scalar d = 0;
                    face one(len + 1), rest(n - len + 1);
                    for( label k = 0; k <= len; ++k ) { one[k] = f[(a + k) % n]; d = Foam::max(d, toOther[(a + k) % n]); }
                    for( label k = len; k <= n; ++k ) { rest[k - len] = f[(a + k) % n]; d = Foam::max(d, toMine[(a + k) % n]); }
                    if( d < best && good(one) && good(rest) ) { best = d; goes[i] = p; cut[i] = std::make_pair(a, (a + len) % n); }
                }
        }
    }
    const label n = label(goes.size() - std::count(goes.begin(), goes.end(), label(-1)));
    if( !n ) return false;

    wordList names(bnd.size()), types(bnd.size());
    labelLongList owners(faces.size() - start), patches(faces.size() - start);
    forAll(bnd, p)
    {
        names[p] = bnd[p].patchName();
        types[p] = bnd[p].patchType();
        for( label f = bnd[p].patchStart(); f < bnd[p].patchStart() + bnd[p].patchSize(); ++f ) patches[f - start] = p;
    }
    word from, to;
    label nCut = 0;
    for( size_t i = 0; i < goes.size(); ++i )
        if( goes[i] >= 0 && cut[i].first < 0 )
        {
            if( from.empty() ) { from = names[patches[found[i] - start]]; to = names[goes[i]]; }
            patches[found[i] - start] = goes[i];
        }
    VRWGraph rows;
    for( label f = start; f < faces.size(); ++f )
    {
        rows.appendList(faces[f]);
        owners[f - start] = own[f];
    }
    std::vector<label> cutAt(faces.size() - start, -1);
    for( size_t i = 0; i < goes.size(); ++i ) if( goes[i] >= 0 && cut[i].first >= 0 ) { cutAt[found[i] - start] = label(i); ++nCut; }
    if( nCut )
    {
        // (the part that stays takes the place of the face, the other comes after all of them)
        rows.clear();
        for( label f = start; f < faces.size(); ++f )
        {
            const label i = cutAt[f - start];
            if( i < 0 ) { rows.appendList(faces[f]); continue; }
            DynList<label> rest;
            const label n = faces[f].size();
            for( label k = cut[i].second; k != cut[i].first; k = (k + 1) % n ) rest.append(faces[f][k]);
            rest.append(faces[f][cut[i].first]);
            rows.appendList(rest);
        }
        for( label f = start; f < faces.size(); ++f )
        {
            const label i = cutAt[f - start];
            if( i < 0 ) continue;
            DynList<label> one;
            const label n = faces[f].size();
            for( label k = cut[i].first; k != cut[i].second; k = (k + 1) % n ) one.append(faces[f][k]);
            one.append(faces[f][cut[i].second]);
            rows.appendList(one);
            owners.append(own[f]);
            patches.append(goes[i]);
        }
    }
    polyMeshGenModifier modifier(mesh_);
    modifier.replaceBoundary(names, rows, owners, patches);
    PtrList<boundaryPatch>& made = modifier.boundariesAccess();
    forAll(made, p) made[p].patchType() = types[p];
    modifier.clearAll();
    if( n > nCut )
        Info<< "Wall check: " << n - nCut << " boundary faces that lie on another patch of the surface than their own were given to that one ("
            << from << " to " << to << (n - nCut > 1 ? ", .." : "") << ")" << endl;
    if( nCut )
        Info<< "Wall check: " << nCut << " boundary faces that reach across the edge between two patches were cut in two, a part for each" << endl;
    return true;
}


// The points left that stand off and cannot be moved: joined with a point beside them that is on the surface
//- Neighbouring wall points in one place are moved apart along the wall, and joined where there is no room for that
bool cartesianMeshGenerator::spreadCrowdedPoints()
{
    if( Pstream::parRun() || mesh_.procBoundaries().size() ) return false;
    scopeTimer timer("cartesianMeshGenerator::spreadCrowdedPoints");
    const dictionary settings = meshDict_.isDict("cutCell") ? meshDict_.subDict("cutCell") : dictionary();
    const scalar most = Foam::min(settings.lookupOrDefault<scalar>("repairMaxSkewness", 3.5), cutCellMesher::acceptedSkewness());
    const scalar angle = settings.lookupOrDefault<scalar>("repairMaxNonOrtho", 80);
    label nFound = 0, nMoved = 0, nJoined = 0, nLeft = 0;
    for( label round = 0; round < 6; ++round )
    {
        const spreadPoints spread(mesh_, *octreePtr_, most, angle);
        if( !round ) nFound = spread.nFound;
        nMoved += spread.nMoved;
        nLeft = label(spread.left.size());
        if( spread.left.empty() ) break;
        // (of two that have a corner between them, the corner stays)
        labelList nPatches;
        {
            const meshSurfaceEngine mse(mesh_);
            const labelList& bp = mse.bp();
            const meshSurfacePartitioner part(mse);
            const VRWGraph& patches = part.pointPatches();
            nPatches.setSize(mesh_.points().size(), 0);
            forAll(bp, i) if( bp[i] >= 0 ) nPatches[i] = patches.sizeOfRow(bp[i]);
        }
        const PtrList<boundaryPatch>& bnd = mesh_.boundaries();
        const pointFieldPMG& points = mesh_.points();
        std::map<label, std::set<label>> with;
        std::vector<wallFolds::fold> folds;
        for( const auto& it : spread.left )
        {
            const bool first = nPatches[it.first] <= nPatches[it.second];
            for( const label go : {first ? it.first : it.second, first ? it.second : it.first} )
            {
                const label stay = go == it.first ? it.second : it.first;
                if( nPatches[go] > nPatches[stay] ) continue;
                if( with[go].empty() ) folds.push_back(wallFolds::fold{go, 1/(mag(points[go] - points[stay]) + 1e-12)});
                with[go].insert(stay);
                break;
            }
        }
        const label n = wallFolds(mesh_).join
        (
            folds, wallDents::limits{most, angle, most, angle},
            [&](const label f)
            {
                forAll(bnd, p) if( f >= bnd[p].patchStart() && f < bnd[p].patchStart() + bnd[p].patchSize() )
                    return bnd[p].patchType() != "wall" && bnd[p].patchType() != "patch";
                return true;
            },
            [&](const label) { return true; },
            [&](const label, const point&, const std::vector<point>&) { return true; },
            [&](const label v, const label w) { const auto it = with.find(v); return it != with.end() && it->second.count(w) > 0; }
        );
        nJoined += n;
        if( !n ) break;
    }
    if( nFound )
        Info<< "Wall points: " << nFound << " edges of the walls were all but of no length (two points in one place); " << nMoved
            << " points were moved along the wall, " << nJoined << " joined with the one beside them, " << nLeft << " such edges are left"
            << endl;
    return nJoined > 0;
}


bool cartesianMeshGenerator::joinStandingPoints
(
    const std::vector<label>& found, const std::vector<std::vector<label>>& regions, const dictionary& cutSettings
)
{
    if( found.empty() || found.size() > 4096 || Pstream::parRun() || mesh_.procBoundaries().size() ) return false;
    scopeTimer timer("cartesianMeshGenerator::joinStandingPoints");
    const PtrList<boundaryPatch>& bnd = mesh_.boundaries();
    const pointField& points = polyMeshGenModifier(mesh_).pointsAccess();
    const label nRegions = octreePtr_->surface().patches().size();
    std::vector<boolList> ofPatch(bnd.size(), boolList(nRegions, false));
    forAll(bnd, p) if( size_t(p) < regions.size() ) for( const label r : regions[p] ) if( r < nRegions ) ofPatch[p][r] = true;
    const auto patchAt = [&](const label f)
    {
        forAll(bnd, p) if( f >= bnd[p].patchStart() && f < bnd[p].patchStart() + bnd[p].patchSize() ) return p;
        return label(-1);
    };
    const auto cellAt = [&](const point& x)
    {
        const label leaf = octreePtr_->findLeafContainingVertex(x);
        return leaf < 0 ? scalar(0) : octreePtr_->returnLeaf(leaf).size(octreePtr_->rootBox());
    };
    // how far off the surface, in cells
    const auto off = [&](const label v)
    {
        point q; scalar d2; label t, r = -1;
        octreePtr_->findNearestSurfacePoint(q, d2, t, r, points[v]);
        const scalar h = cellAt(points[v]);
        return r < 0 || h <= 0 || !std::isfinite(d2) ? GREAT : std::sqrt(d2)/h;
    };
    std::vector<label> all;
    for( const label f : found ) for( const label v : mesh_.faces()[f] ) all.push_back(v);
    std::sort(all.begin(), all.end());
    all.erase(std::unique(all.begin(), all.end()), all.end());
    std::vector<wallFolds::fold> folds;
    for( const label v : all )
    {
        const scalar x = off(v);
        if( x > 0.1 && x < 2.5 ) folds.push_back(wallFolds::fold{v, x});
    }
    if( folds.empty() ) return false;
    const scalar most = Foam::min(cutSettings.lookupOrDefault<scalar>("repairMaxSkewness", 3.5), cutCellMesher::acceptedSkewness());
    const label n = wallFolds(mesh_).join
    (
        folds,
        wallDents::limits{most, cutSettings.lookupOrDefault<scalar>("repairMaxNonOrtho", 80), 0.98*cutCellMesher::acceptedSkewness(), 85},
        [&](const label f) { const label p = patchAt(f); return p < 0 || (bnd[p].patchType() != "wall" && bnd[p].patchType() != "patch"); },
        [&](const label v) { return off(v) < 0.05; },
        [&](const label f, const point& centre, const std::vector<point>& at)
        {
            const label p = patchAt(f);
            const scalar reach = 0.45*cellAt(centre);
            if( p < 0 || reach <= 0 ) return false;
            point q; scalar d2; label t, r = -1;
            octreePtr_->findNearestSurfacePointWithin(q, d2, t, r, centre, reach, &ofPatch[p]);
            if( r < 0 || d2 > sqr(reach) ) return false;
            for( const point& x : at )
            {
                r = -1;
                octreePtr_->findNearestSurfacePointWithin(q, d2, t, r, x, reach, &ofPatch[p]);
                if( r < 0 || d2 > sqr(reach) ) return false;
            }
            return true;
        }
    );
    if( n )
        Info<< "Wall check: " << n << " of " << label(folds.size()) << " points that stand off the surface and could not be moved"
            << " onto it were joined with a point beside them" << endl;
    return n > 0;
}


//- Move the points of wall faces that stand off the input surface back onto it, place by place. check: measures the
//  walls again. For every kind of mesh: cut cells after their final repair, a snapped mesh after its last smoothing
bool cartesianMeshGenerator::mendDamagedWalls
(
    const std::function<void()>& check, const std::vector<std::vector<label>>& regions, const dictionary& cutSettings,
    const size_t nSpots, const bool last
)
{
    auto& spots = cutCellMesher::failedLayerSpots();
    bool repaired = false;
    if( facesToTheirPatches(cutCellMesher::lastWallDamage().standing, regions) )
    {
        spots.resize(nSpots, cutCellMesher::layerRetreat());
        check();
        repaired = true;
    }
    // Where all that is left at a place is dents up to a cell deep, their points go back onto the surface, and the
    // wall is measured again. All of a place or none of it: with some mended the rounds go on from other places
    // than those the mesh failed at. (A notch between two blades: from 92 dents 24 points could move, and the rounds
    // that follow ended with three damaged faces, not none.) But each place on its own: on a car 67 of 73 faces
    // came back to the surface and were put off it again, round after round, for six faces elsewhere. After the
    // last round whatever is better stays.
    const cutCellMesher::wallDamage was(cutCellMesher::lastWallDamage());
    const label nWas = label(was.standing.size());
    if( was.faces && nWas && !was.dents.empty() )
    {
        const damagedPlaces place(was.places, nWas);
        std::vector<label> had(place.n, 0), has(place.n, 0);
        std::vector<char> tried(place.n, last), isDent(nWas, 0);
        {
            std::vector<label> dents(was.dents);
            std::sort(dents.begin(), dents.end());
            std::vector<label> deeper(place.n, 0);
            for( label i = 0; i < nWas; ++i )
            {
                ++had[place.of[i]];
                isDent[i] = std::binary_search(dents.begin(), dents.end(), was.standing[i]);
                if( !isDent[i] ) ++deeper[place.of[i]];
            }
            for( label k = 0; k < place.n; ++k ) if( !deeper[k] ) tried[k] = 1;
        }
        std::vector<label> found;
        std::unordered_map<label, label> placeOfPoint;
        for( label i = 0; i < nWas; ++i )
            if( isDent[i] && tried[place.of[i]] )
            {
                found.push_back(was.standing[i]);
                for( const label v : mesh_.faces()[was.standing[i]] ) placeOfPoint[v] = place.of[i];
            }
        const auto spotsWere = spots;
        const auto checkWas = cutCellMesher::lastWallCheck();
        std::vector<std::pair<label, point>> pointsWere;
        if( mendWallDents(found, regions, cutSettings, pointsWere) )
        {
            spots.resize(nSpots, cutCellMesher::layerRetreat());
            check();
            // what is left, and of which place
            const cutCellMesher::wallDamage now(cutCellMesher::lastWallDamage());
            const size_t nNow = now.standing.size();
            if( place.n == 1 ) has[0] = label(nNow);
            else
                for( size_t j = 0; j < nNow; ++j )
                {
                    std::vector<char> counted(place.n, 0);
                    for( label i = 0; i < nWas; ++i )
                        if( !counted[place.of[i]] && damagedPlaces::near(was.places[i], now.places[j]) )
                            { counted[place.of[i]] = 1; ++has[place.of[i]]; }
                }
            std::vector<char> kept(place.n, 0);
            label nTried = 0, nKept = 0;
            for( label k = 0; k < place.n; ++k )
            {
                if( !tried[k] ) continue;
                ++nTried;
                kept[k] = last ? has[k] < had[k] : has[k] == 0;
                nKept += kept[k];
            }
            if( nKept < nTried )
            {
                pointFieldPMG& points = polyMeshGenModifier(mesh_).pointsAccess();
                for( const auto& p : pointsWere )
                {
                    const auto it = placeOfPoint.find(p.first);
                    if( it == placeOfPoint.end() || !kept[it->second] ) points[p.first] = p.second;
                }
                mesh_.clearAddressingData();
                if( nKept )
                {
                    spots.resize(nSpots, cutCellMesher::layerRetreat());
                    check();
                }
                else
                {
                    cutCellMesher::lastWallDamage() = was;
                    cutCellMesher::lastWallCheck() = checkWas;
                    spots = spotsWere;
                }
            }
            repaired = repaired || nKept > 0;
            Info<< "Wall check: that mended " << nKept << " of " << nTried << (nTried == 1 ? " place" : " places")
                << (nKept < nTried ? " and the points of the others are back where they were" : "") << "; of " << nWas
                << " damaged wall faces " << cutCellMesher::lastWallDamage().faces << " are left" << endl;
        }
    }
    if( cutCellMesher::lastWallDamage().faces && !layersWhole_ && joinStandingPoints(cutCellMesher::lastWallDamage().standing, regions, cutSettings) )
    {
        spots.resize(nSpots, cutCellMesher::layerRetreat());
        check();
        repaired = true;
    }
    // (with its points on the surface a face can show whose it is, or where it is to be cut)
    if( cutCellMesher::lastWallDamage().faces && facesToTheirPatches(cutCellMesher::lastWallDamage().standing, regions) )
    {
        spots.resize(nSpots, cutCellMesher::layerRetreat());
        check();
        repaired = true;
    }
    return repaired;
}


std::vector<std::unordered_map<label, point>> cartesianMeshGenerator::polishParts
(
    const std::vector<labelHashSet>& parts, const std::vector<std::vector<label>>& regions, const scalar skewness, std::vector<label>& left
)
{
    scopeTimer timer("cartesianMeshGenerator::polishParts");
    const label nPatches = mesh_.boundaries().size(), nRegions = octreePtr_->surface().patches().size(), nParts = label(parts.size());
    std::vector<boolList> ofPatch(nPatches, boolList(nRegions, false));
    for( label p = 0; p < nPatches; ++p )
        if( size_t(p) < regions.size() ) for( const label r : regions[p] ) if( r < nRegions ) ofPatch[p][r] = true;
    // (onto each patch in turn until the point stays: on the line between two of them)
    const auto onto = [&](point& x, const label* patches, const int n)
    {
        point q = x;
        scalar d2;
        label t, r = -1;
        for( label step = 0; step < 40*n; ++step )
        {
            const point last = q;
            octreePtr_->findNearestSurfacePoint(q, d2, t, r, last, 10, true, &ofPatch[patches[step % n]]);
            if( r < 0 ) return false;
            if( n == 1 || (step >= n && magSqr(q - last) < 1e-16*magSqr(q - x)) ) break;
        }
        x = q;
        return true;
    };
    const cellPolish polish(mesh_, cellPolish::limits(skewness));
    std::vector<std::unordered_map<label, point>> beside(nParts), before(nParts);
    left.assign(nParts, 0);
    # ifdef USE_OMP
    # pragma omp parallel for num_threads(threadBudget::requested()) schedule(dynamic, 1)
    # endif
    for( label k = 0; k < nParts; ++k ) beside[k] = polish.centresBeside(parts[k]);
    # ifdef USE_OMP
    # pragma omp parallel for num_threads(threadBudget::requested()) schedule(dynamic, 1)
    # endif
    for( label k = 0; k < nParts; ++k ) left[k] = polish.mend(parts[k], beside[k], onto, 10, 100, before[k]);
    return before;
}


bool cartesianMeshGenerator::polishCells(const labelHashSet& bad, const scalar skewness)
{
    if( Pstream::parRun() || bad.empty() || !surfacePtr_ || !octreePtr_ || &octreePtr_->surface() != surfacePtr_ ) return false;
    // the cells round them, two deep, in parts that share no cell
    std::vector<labelHashSet> parts;
    {
        const VRWGraph& pointCells = mesh_.addressingData().pointCells();
        const VRWGraph& cellPoints = mesh_.addressingData().cellPoints();
        labelHashSet all(bad), front(bad);
        for( label ring = 0; ring < 2; ++ring )
        {
            labelHashSet next;
            forAllConstIter(labelHashSet, front, it)
                forAllRow(cellPoints, it.key(), i)
                    forAllRow(pointCells, cellPoints(it.key(), i), j)
                        if( all.insert(pointCells(cellPoints(it.key(), i), j)) ) next.insert(pointCells(cellPoints(it.key(), i), j));
            front = next;
        }
        std::vector<label> seeds;
        forAllConstIter(labelHashSet, all, it) seeds.push_back(it.key());
        std::sort(seeds.begin(), seeds.end());
        labelHashSet taken;
        for( const label seed : seeds )
        {
            if( !taken.insert(seed) ) continue;
            parts.push_back(labelHashSet());
            std::vector<label> todo(1, seed);
            while( !todo.empty() )
            {
                const label c = todo.back();
                todo.pop_back();
                parts.back().insert(c);
                forAllRow(cellPoints, c, i)
                    forAllRow(pointCells, cellPoints(c, i), j)
                    {
                        const label other = pointCells(cellPoints(c, i), j);
                        if( all.found(other) && taken.insert(other) ) todo.push_back(other);
                    }
            }
        }
    }
    std::vector<label> left;
    const auto before = polishParts(parts, surfaceRegionsByPatch(), skewness, left);
    // (judged as checkMesh does it; a part that is not better for it goes back)
    pointFieldPMG& points = polyMeshGenModifier(mesh_).pointsAccess();
    const auto errors = [](const regionQuality& q) { return q.negativeCells + q.pyramidFaces + q.errorNonOrth + q.openCells + q.aboveTarget; };
    label nMoved = 0, nHad = 0, nHas = 0, most = 0;
    point there(vector::zero);
    const auto stays = [&](const labelHashSet& part, const label n)
    {
        nHas += n;
        if( n <= most ) return;
        most = n;
        there = mesh_.addressingData().cellCentres()[part.begin().key()];
    };
    for( size_t k = 0; k < parts.size(); ++k )
    {
        const regionQuality now = evaluateRegion(parts[k], skewness);
        if( before[k].empty() ) { nHad += errors(now); stays(parts[k], errors(now)); continue; }
        const label flat = cellPolish::facesWithoutArea(mesh_, parts[k]);
        std::vector<std::pair<label, point>> to;
        for( const auto& p : before[k] ) { to.emplace_back(p.first, points[p.first]); points[p.first] = p.second; }
        const regionQuality then = evaluateRegion(parts[k], skewness);
        nHad += errors(then);
        if( errors(now) >= errors(then) || now.faceTets > then.faceTets + 4 || flat > cellPolish::facesWithoutArea(mesh_, parts[k]) ) { stays(parts[k], errors(then)); continue; }
        for( const auto& p : to ) points[p.first] = p.second;
        stays(parts[k], errors(now));
        nMoved += label(to.size());
    }
    if( nMoved ) mesh_.clearAddressingData();
    Info<< "Cells with an error or a face more skewed than " << skewness << ": " << label(parts.size()) << " places, " << nMoved
        << " points moved a little there, " << nHad << " -> " << nHas << " such faces and cells";
    if( most ) Info<< ", " << most << " of them near " << there;
    Info<< endl;
    return nHas == 0;
}


// A point of the wall goes back onto the surface on its own only if every cell it touches stays valid. Where the line between
// two walls runs beside the edges of the mesh, a blade on its hub, some have to go together, and the cells beside them have to
// make room. Here all go, and what turns over by that is untangled with the points of the walls sliding on them. Each part of
// the mesh that moved is kept or put back as a whole.
bool cartesianMeshGenerator::settleWall(const std::vector<std::vector<label>>& regions, const dictionary& cutSettings, const label nSteps)
{
    const label mostFaces = 1000;
    const cutCellMesher::wallDamage was(cutCellMesher::lastWallDamage());
    if( !was.faces || was.faces > mostFaces || was.standing.empty() || mesh_.boundaries().size() != octreePtr_->surface().patches().size() ) return false;
    scopeTimer timer("cartesianMeshGenerator::settleWall");
    pointFieldPMG& points = polyMeshGenModifier(mesh_).pointsAccess();
    const label nPoints = points.size();
    pointField old(nPoints);
    # ifdef USE_OMP
    # pragma omp parallel for num_threads(threadBudget::requested()) schedule(static)
    # endif
    for( label i = 0; i < nPoints; ++i ) old[i] = points[i];
    const auto spotsWere = cutCellMesher::failedLayerSpots();
    const auto checkWas = cutCellMesher::lastWallCheck();
    std::vector<std::pair<label, point>> before;
    if( !mendWallDents(was.standing, regions, cutSettings, before, true) ) return false;
    if( nSteps > 1 )
    {
        // (on the way only the points inside the mesh give way: those of the wall are not on it yet)
        std::vector<point> to;
        labelLongList onTheirWay;
        for( const auto& p : before ) { to.push_back(points[p.first]); onTheirWay.append(p.first); }
        for( label step = 1; step < nSteps; ++step )
        {
            const scalar share = scalar(step)/scalar(nSteps);
            for( size_t i = 0; i < before.size(); ++i )
                points[before[i].first] = step == 1 ? before[i].second + share*(to[i] - before[i].second)
                    : points[before[i].first] + (to[i] - before[i].second)/scalar(nSteps);
            mesh_.clearAddressingData();
            meshOptimizer optimizer(mesh_);
            optimizer.lockPoints(onTheirWay);
            optimizer.stopUntanglingWhenStagnant(3);
            optimizer.untangleMeshFV(2, 30, 0);
        }
        for( size_t i = 0; i < before.size(); ++i ) points[before[i].first] = to[i];
        mesh_.clearAddressingData();
    }
    {
        meshOptimizer optimizer(mesh_);
        optimizer.keepOnSurface(*octreePtr_);
        optimizer.stopUntanglingWhenStagnant(3);
        optimizer.untangleMeshFV(3, 50, 2);
    }
    mesh_.clearAddressingData();

    // the points that moved, in groups that share no cell
    std::unordered_map<label, label> group;
    std::vector<label> moved;
    for( label i = 0; i < nPoints; ++i ) if( points[i] != old[i] ) { group.emplace(i, -1); moved.push_back(i); }
    std::vector<labelHashSet> cellsOf;
    {
        const VRWGraph& pointCells = mesh_.addressingData().pointCells();
        const cellListPMG& cells = mesh_.cells();
        const faceListPMG& faces = mesh_.faces();
        for( const label seed : moved )
        {
            if( group[seed] >= 0 ) continue;
            const label k = label(cellsOf.size());
            cellsOf.push_back(labelHashSet());
            std::vector<label> front(1, seed);
            group[seed] = k;
            while( !front.empty() )
            {
                const label p = front.back();
                front.pop_back();
                forAllRow(pointCells, p, i)
                {
                    const label c = pointCells(p, i);
                    if( !cellsOf[k].insert(c) ) continue;
                    forAll(cells[c], cfI)
                        for( const label v : faces[cells[c][cfI]] )
                        {
                            const auto it = group.find(v);
                            if( it == group.end() || it->second >= 0 ) continue;
                            it->second = k;
                            front.push_back(v);
                        }
                }
            }
        }
    }
    const label nGroups = label(cellsOf.size());
    // What the untangling leaves is often a cell or two that lack almost nothing: see cellPolish. (Groups share no cell)
    {
        std::vector<label> left;
        const auto also = polishParts(cellsOf, regions, cutCellMesher::acceptedSkewness(), left);
        label nPolished = 0, nParts = 0;
        for( label k = 0; k < nGroups; ++k )
        {
            nPolished += label(also[k].size());
            nParts += !also[k].empty() && !left[k];
            for( const auto& p : also[k] ) if( group.emplace(p.first, k).second ) moved.push_back(p.first);
        }
        if( nPolished ) Info<< "Wall check: cells beside them that were still turned over: " << nPolished << " points moved, " << nParts
            << " parts of the mesh without an error by that" << endl;
        std::sort(moved.begin(), moved.end());
    }
    const auto damageOf = [&](const std::vector<label>& standing)
    {
        std::vector<label> n(nGroups, 0);
        for( const label f : standing )
            for( const label v : mesh_.faces()[f] )
            {
                const auto it = group.find(v);
                if( it == group.end() ) continue;
                ++n[it->second];
                break;
            }
        return n;
    };
    measureSnappedWalls(false);
    const std::vector<label> hadFaces = damageOf(was.standing), hasFaces = damageOf(cutCellMesher::lastWallDamage().standing);
    const auto errors = [](const regionQuality& q) { return q.negativeCells + q.pyramidFaces + q.errorNonOrth + q.openCells; };
    const scalar most = cutCellMesher::acceptedSkewness();
    label nKept = 0, nBack = 0;
    for( label k = 0; k < nGroups; ++k )
    {
        const regionQuality now = evaluateRegion(cellsOf[k], most);
        const label flat = cellPolish::facesWithoutArea(mesh_, cellsOf[k]);
        std::vector<std::pair<label, point>> to;
        for( const label p : moved ) if( group[p] == k ) { to.emplace_back(p, points[p]); points[p] = old[p]; }
        const regionQuality then = evaluateRegion(cellsOf[k], most);
        // (a skewed face or two where the wall is right for it: they are smoothed later on, the wall is not put right there)
        const label flatThen = cellPolish::facesWithoutArea(mesh_, cellsOf[k]);
        const bool better = flat <= flatThen && errors(now) <= errors(then) && (hasFaces[k] < hadFaces[k] || (hasFaces[k] == hadFaces[k] && errors(now) < errors(then)))
            && (now.aboveTarget <= then.aboveTarget || now.maxSkew <= then.maxSkew
                || (now.maxSkew < 3*most && now.aboveTarget - then.aboveTarget < hadFaces[k] - hasFaces[k]));
        if( std::getenv("CFMESH_TRACE_SETTLE") )
            Info<< "settle " << k << " at " << old[to[0].first] << " points " << label(to.size()) << " cells " << cellsOf[k].size() << " faces off " << hadFaces[k] << " -> " << hasFaces[k]
                << " errors " << errors(then) << " -> " << errors(now) << " above " << then.aboveTarget << " -> " << now.aboveTarget << " skew " << then.maxSkew << " -> " << now.maxSkew
                << " nonortho " << then.maxNonOrtho << " -> " << now.maxNonOrtho << " flat " << flatThen << " -> " << flat << (better ? " kept" : " back") << endl;
        if( !better ) { ++nBack; continue; }
        for( const auto& p : to ) points[p.first] = p.second;
        ++nKept;
    }
    mesh_.clearAddressingData();
    if( nKept && nBack ) measureSnappedWalls(false);
    if( !nKept )
    {
        cutCellMesher::lastWallDamage() = was;
        cutCellMesher::lastWallCheck() = checkWas;
        cutCellMesher::failedLayerSpots() = spotsWere;
    }
    Info<< "Wall check: all points " << (nSteps > 1 ? "together, step by step," : "at once") << " and the cells beside them untangled: of "
        << nGroups << " parts of the mesh that moved " << nKept << " are better for it, the others are back as they were; " << was.faces << " -> "
        << cutCellMesher::lastWallDamage().faces << " damaged wall faces" << endl;
    return nKept > 0;
}


bool cartesianMeshGenerator::mendSnappedWalls()
{
    if( Pstream::parRun() || !surfacePtr_ || !octreePtr_ || &octreePtr_->surface() != surfacePtr_ ) return false;
    const auto check = [this]() { measureSnappedWalls(false); };
    check();
    // (again while it helps: a face that has got the name of its own patch lets its points go there)
    bool mended = false;
    for( label round = 0; round < 4 && cutCellMesher::lastWallDamage().faces; ++round )
    {
        const label was = cutCellMesher::lastWallDamage().faces;
        const bool now = mendDamagedWalls
            (check, surfaceRegionsByPatch(), meshDict_.subOrEmptyDict("cutCell"), cutCellMesher::failedLayerSpots().size(), true);
        mended = mended || now;
        if( !now || cutCellMesher::lastWallDamage().faces >= was ) break;
    }
    if( layersWhole_ )
        for( const label nSteps : {1, 4} )
            if( settleWall(surfaceRegionsByPatch(), meshDict_.subOrEmptyDict("cutCell"), nSteps) ) mended = true;
    return drawIntoSharpEdges() || mended;
}

namespace
{
struct noStrips
{
    bool on(const label) const { return false; }
    bool refinesWell(const label, const scalar) const { return false; }
};
}

namespace
{
missingWall::naming namesAsked(const label nRegions, const std::vector<std::vector<label>>& regions, const label nPatches)
{
    missingWall::naming names;
    names.patchOf.assign(nRegions, -1);
    for( size_t p = 0; p < regions.size(); ++p ) for( const label r : regions[p] ) names.patchOf[r] = label(p);
    // (a region without a patch in the mesh: asked for too, none of its faces can be its own)
    for( label& p : names.patchOf ) if( p < 0 ) p = nPatches;
    return names;
}
}

bool cartesianMeshGenerator::drawIntoSharpEdges()
{
    if( Pstream::parRun() || !surfacePtr_ || !octreePtr_ || &octreePtr_->surface() != surfacePtr_ ) return false;
    scopeTimer timer("cartesianMeshGenerator::drawIntoSharpEdges");
    const auto short_ = [this]()
    {
        missingWall::naming names = namesAsked(surfacePtr_->patches().size(), surfaceRegionsByPatch(), mesh_.boundaries().size());
        return missingWall(mesh_, *octreePtr_, boolList(surfacePtr_->patches().size(), true), 1.5,
            [](const point&) { return true; }, noStrips(), &names);
    };
    const missingWall was(short_());
    // (more places than that: thin edges all over, which want finer cells)
    if( was.places.size() > 256 ) return false;
    // (the end can also stand off by less than counts as missing: faces across a corner of 20 degrees, 0.8 of a cell from
    // both walls. Of places close to each other one will do: it is looked for twelve cells round each)
    std::vector<cutCellMesher::layerRetreat> places(was.places);
    const size_t nMissing = places.size();
    if( cutCellMesher::lastWallDamage().places.size() <= 4096 )
        for( const auto& p : cutCellMesher::lastWallDamage().places )
        {
            if( p.h <= 0 || p.h >= GREAT ) continue;
            bool beside = false;
            for( size_t i = places.size(); i-- > nMissing && !beside; ) beside = magSqr(places[i].at - p.at) < sqr(3*p.h);
            if( !beside ) places.push_back(p);
        }
    if( places.empty() ) return false;
    const auto ends = sharpEnds::find(mesh_, *octreePtr_, places);
    if( ends.empty() ) return false;
    std::vector<std::pair<label, point>> before;
    for( const auto& d : ends ) before.emplace_back(d.point, mesh_.points()[d.point]);
    const cutCellMesher::wallDamage damageWas(cutCellMesher::lastWallDamage());
    const dictionary cutSettings(meshDict_.subOrEmptyDict("cutCell"));
    const scalar steepest = cutSettings.lookupOrDefault<scalar>("repairMaxNonOrtho", 80);
    const scalar most = Foam::min(cutSettings.lookupOrDefault<scalar>("repairMaxSkewness", 3.5), cutCellMesher::acceptedSkewness());
    const label nMoved = wallDents(mesh_).mend
        (ends, wallDents::limits{most, steepest, 0.98*cutCellMesher::acceptedSkewness(), 85}, [](const label) { return false; });
    if( !nMoved )
    {
        Info<< "Wall check: the mesh stops short of a sharp edge in " << label(places.size()) << " places; none of "
            << label(ends.size()) << " points at its end could go on to the edge" << endl;
        return false;
    }
    mesh_.clearAddressingData();
    const missingWall now(short_());
    measureSnappedWalls(false);
    const label nFaces = cutCellMesher::lastWallDamage().faces;
    const bool better = now.places.size() <= was.places.size() && nFaces <= damageWas.faces
        && (now.places.size() < was.places.size() || nFaces < damageWas.faces);
    Info<< "Wall check: the mesh stopped short of a sharp edge in " << label(places.size()) << " places; " << nMoved << " of "
        << label(ends.size()) << " points at its end were drawn on to the edge: " << label(was.places.size()) << " -> "
        << label(now.places.size()) << " places without the surface, " << damageWas.faces << " -> " << nFaces
        << " wall faces that stand off" << (better ? "" : ": the points are back where they were") << endl;
    if( better ) return true;
    pointFieldPMG& points = polyMeshGenModifier(mesh_).pointsAccess();
    for( const auto& p : before ) points[p.first] = p.second;
    mesh_.clearAddressingData();
    cutCellMesher::lastWallDamage() = damageWas;
    return false;
}


// It was run on the mesh kept, after everything else and after its wall was measured: a mesh whose boundary that
// changed was left without a measured wall. In the pass the wall is measured after it, and a pass that comes out
// without errors needs no other.
bool cartesianMeshGenerator::repairSnappedCells
(
    const label errors, const scalar skewness, const scalar nonOrtho, const bool toLimit, const bool onPart
)
{
    if( Pstream::parRun() || cutCellMesher::enabled(meshDict_) || mesh_.procBoundaries().size() ) return false;
    const meshQualitySettings settings(meshDict_);
    // (down to the skewness aimed at, not only to the one accepted: with faces between the two left the next pass
    // makes the whole mesh again, with finer cells there)
    // (toLimit: to the one accepted. A change that brings a face under that but not down to the one aimed at is none in
    // the first call: 3.86 to 3.77 was left to the very end, after four more meshes for that one face, each of them worse)
    const scalar most = toLimit
        ? cutCellMesher::acceptedSkewness() : Foam::min(settings.targetMaxSkewness, cutCellMesher::acceptedSkewness());
    const bool skewOnly = errors == 0;
    if( skewOnly && skewness <= most ) return false;
    // (it has no map from the old cells to the new, for selections of cells)
    DynList<label> selections;
    mesh_.cellSubsetIndices(selections);
    if( !settings.active || !settings.validityGate || selections.size() ) return false;
    scopeTimer timer("cartesianMeshGenerator::repairSnappedCells");
    dictionary gate;
    gate.add("finalRepair", true);
    gate.add("repairMaxSkewness", most);
    gate.add("repairMaxNonOrtho", skewOnly ? Foam::max(scalar(70), nonOrtho) : scalar(89));
    for( const char* none : {"absorbFraction", "absorbInvalidFraction", "finalAbsorbFraction", "dropFraction"} )
        gate.add(none, scalar(0));
    Info<< "Snapped mesh: " << errors << " validity errors, max skewness " << skewness << "; repairing the cells there" << endl;
    // (a skewed face: first with the boundary as it is, and where that is not enough with it free to change)
    scalar left = skewness;
    bool changed = skewOnly && cutCellMesher::repairSnappedSkew(mesh_, gate, left);
    const bool free = !toLimit && (!skewOnly || !changed || left >= most);
    if( free ) changed = cutCellMesher::finalRepair(mesh_, gate) || changed;
    if( !changed ) return false;
    mesh_.clearAddressingData();
    if( free && !onPart ) mendSnappedWalls();
    constrainSymmetryPlanes();
    return true;
}


// written: this is the mesh that goes to the disk. Only then does the
// summary get the numbers: a pass measured for the ranking may be rejected,
// and its wall is not that of the mesh kept. (An S-bend stood 0.05 m off its
// input in two faces, and the summary had the zero of the pass after it.)
// A slab, a duct or a chamber thinner than its cells has none of them clear of its walls, and a snapped mesh is
// made of those: it had nothing there, and said so only when all was done. (An airfoil in a slab 0.2 thick, cells of
// 0.25 far from it: 95 % of the volume and all four outer boundaries gone, in a mesh without one bad cell.) So a
// pass that has lost most of a patch says where, and which cells would fit, and the next pass has them.
// And one without a single face: the pocket behind an opening narrower than the cells. The octree takes the pocket for
// a part of the body, so no point of its wall is missed. Finer cells along the border of that patch with those that are in
// the mesh, where the opening is.
void cartesianMeshGenerator::borderOfEmptyPatches(std::vector<cutCellMesher::wallDamage::finer>& places) const
{
    const triSurf& surf = *surfacePtr_;
    // (a snapped mesh can have a face or two of it at the opening: less than a tenth of its area counts as nothing. With
    // cut cells a patch may lie inside another body for the most part)
    const bool snapped = !cutCellMesher::enabled(meshDict_);
    const auto nextToGone = [&](const word& patch)
    {
        const cutCellMesher::missingPart& part = cutCellMesher::lastMissingPart();
        if( !part.nearlyAll() ) return false;
        const auto mapped = patchDestinations_.find(part.patch);
        return (mapped == patchDestinations_.end() ? part.patch : mapped()) == patch;
    };
    HashTable<label> written;
    HashTable<scalar> areaOf;
    if( snapped )
        forAll(surf, t)
        {
            const word& name = surf.patches()[surf[t].region()].name();
            const auto mapped = patchDestinations_.find(name);
            const word& to = mapped == patchDestinations_.end() ? name : mapped();
            if( !areaOf.found(to) ) areaOf.insert(to, 0);
            areaOf[to] += mag(surf[t].area(surf.points()));
        }
    forAll(mesh_.boundaries(), p)
    {
        const boundaryPatch& patch = mesh_.boundaries()[p];
        label n = patch.patchSize();
        if( snapped && n && n <= 1000 && areaOf.found(patch.patchName()) )
        {
            scalar area = 0;
            for( label f = patch.patchStart(); f < patch.patchStart() + patch.patchSize(); ++f )
            {
                const face& q = mesh_.faces()[f];
                vector a = vector::zero;
                for( label i = 1; i + 1 < q.size(); ++i )
                    a += 0.5*((mesh_.points()[q[i]] - mesh_.points()[q[0]]) ^ (mesh_.points()[q[i + 1]] - mesh_.points()[q[0]]));
                area += mag(a);
            }
            if( area < 0.1*areaOf[patch.patchName()] ) n = 0;
        }
        // (with cut cells the cut has compared the areas, and left out what lies in other bodies: of a pocket behind a
        // narrow opening one face was left)
        if( !snapped && n && n <= 1000 && nextToGone(patch.patchName()) ) n = 0;
        written.insert(patch.patchName(), n);
    }
    boolList empty(surf.patches().size(), false);
    bool any = false;
    const wordList& past = cutCellMesher::lastPatchesPastBoundary();
    forAll(empty, r)
    {
        const word& name = surf.patches()[r].name();
        const auto mapped = patchDestinations_.find(name);
        const auto found = written.find(mapped == patchDestinations_.end() ? name : mapped());
        empty[r] = (found == written.end() || !found()) && findIndex(past, name) < 0;
        any = any || empty[r];
    }
    if( !any ) return;
    // Those the flow reaches: a point beside the wall lies in the same bodies as the largest cell. (The foot of a block on
    // the floor has no faces by right: the block is on one side of it, and what is past the floor on the other.)
    {
        if( !mesh_.cells().size() ) return;
        std::vector<label> tris;
        std::vector<std::vector<label>> ofRegion(empty.size());
        forAll(surf, t)
        {
            const label r = surf[t].region();
            if( r >= 0 && r < empty.size() && empty[r] && mag(surf[t].area(surf.points())) > VSMALL ) ofRegion[r].push_back(t);
        }
        for( const auto& of : ofRegion )
            for( size_t i = 0; i < of.size(); i += 1 + of.size()/256 ) tris.push_back(of[i]);
        const scalarField& volumes = mesh_.addressingData().cellVolumes();
        label largest = 0;
        forAll(volumes, c) if( volumes[c] > volumes[largest] ) largest = c;
        std::vector<point> at(1, mesh_.addressingData().cellCentres()[largest]);
        for( const label t : tris )
        {
            const point x = surf[t].centre(surf.points());
            const vector n = surf[t].area(surf.points());
            const scalar h = min(octreeCellSizeAt(x), std::sqrt(mag(n)));
            at.push_back(x + (0.01*h/mag(n))*n);
            at.push_back(x - (0.01*h/mag(n))*n);
        }
        const partsAround within(surf, at, threadBudget::requested());
        const std::vector<label> flow = within(0);
        boolList reached(empty.size(), false);
        for( size_t i = 0; i < tris.size(); ++i )
            if( within(label(2*i + 1)) == flow || within(label(2*i + 2)) == flow ) reached[surf[tris[i]].region()] = true;
        any = false;
        forAll(empty, r) { empty[r] = empty[r] && reached[r]; any = any || empty[r]; }
        if( !any ) return;
    }
    const VRWGraph& edgeFacets = surf.edgeFacets();
    const edgeLongList& edges = surf.edges();
    std::set<std::array<label, 4>> taken;
    std::vector<cutCellMesher::wallDamage::finer> found;
    forAll(edges, e)
    {
        bool in = false, out = false;
        forAllRow(edgeFacets, e, i)
        {
            const label r = surf[edgeFacets(e, i)].region();
            if( r >= 0 && r < empty.size() ) (empty[r] ? out : in) = true;
        }
        if( !in || !out ) continue;
        const point a = surf.points()[edges[e].start()], b = surf.points()[edges[e].end()];
        const scalar h0 = octreeCellSizeAt(0.5*(a + b));
        if( !(h0 > VSMALL) ) continue;
        const label n = max(label(1), label(std::ceil(min(mag(b - a)/h0, scalar(1000)))));
        for( label i = 0; i < n; ++i )
        {
            const point x = a + ((i + 0.5)/n)*(b - a);
            const scalar h = octreeCellSizeAt(x);
            if( !(h > VSMALL) ) continue;
            const std::array<label, 4> key{{label(std::lround(std::log2(h/h0))), label(std::floor(x.x()/h)), label(std::floor(x.y()/h)), label(std::floor(x.z()/h))}};
            if( !taken.insert(key).second ) continue;
            // (how fine is not known: a round of the loop asks for a quarter of the size at most)
            found.push_back(cutCellMesher::wallDamage::finer{x, 2.6*h, h/64});
            // (a long border: a part that lies in another one, or cells far too large all over)
            if( found.size() > 256 ) return;
        }
    }
    places.insert(places.end(), found.begin(), found.end());
}

void cartesianMeshGenerator::findLostPatches() const
{
    if( Pstream::parRun() || !surfacePtr_ || !octreePtr_ || &octreePtr_->surface() != surfacePtr_ ) return;
    scopeTimer timer("cartesianMeshGenerator::findLostPatches");
    const auto regions = surfaceRegionsByPatch();
    missingWall::naming names = namesAsked(surfacePtr_->patches().size(), regions, mesh_.boundaries().size());
    const missingWall found(mesh_, *octreePtr_, boolList(surfacePtr_->patches().size(), true), 1.5,
        [](const point&) { return true; }, noStrips(), &names);
    std::vector<std::vector<label>> asked(regions);
    forAll(surfacePtr_->patches(), r) if( names.patchOf[r] == mesh_.boundaries().size() ) asked.push_back(std::vector<label>(1, r));
    word which;
    label nLost = 0;
    for( const std::vector<label>& of : asked )
    {
        label seen = 0, gone = 0;
        for( const label r : of ) { seen += names.seen[r]; gone += names.gone[r]; }
        if( seen >= gone ) continue;
        if( !nLost++ ) which = surfacePtr_->patches()[of[0]].name();
    }
    cutCellMesher::wallDamage& damage = cutCellMesher::lastWallDamage();
    if( !nLost )
    {
        borderOfEmptyPatches(damage.lost);
        if( !damage.lost.empty() )
        {
            const label n = label(damage.lost.size());
            damage.lostPatch = true;
            damage.faces += n;
            damage.missing += n;
            damage.missingInFaces += n;
            Info<< "Wall check: a patch of the surface has no face in the mesh, or next to none; its opening may be narrower than the cells, in "
                << n << (n == 1 ? " place" : " places") << " where it meets the patches that are there" << endl;
            return;
        }
        // Nor where the mesh stops short of an edge or a corner: cells of half the size there. (Not for more places
        // than the loop refines damaged walls at: a body with thin edges all over wants finer cells to begin with.)
        const label n = label(found.places.size());
        if( !n || n > 256 ) return;
        for( const auto& p : found.places )
            damage.lost.push_back(cutCellMesher::wallDamage::finer{p.at, 2.6*p.h, 0.5*p.h});
        damage.faces += n;
        damage.missing += n;
        damage.missingInFaces += n;
        damage.missingCells = max(damage.missingCells, found.cells);
        Info<< "Wall check: in " << n << (n == 1 ? " place" : " places") << " the mesh stops short of the surface, up to "
            << found.cells << " cells, the farthest at " << found.at << " on "
            << surfacePtr_->patches()[found.region].name() << endl;
        return;
    }
    scalar least = GREAT, most = 0;
    for( const auto& p : names.places )
    {
        damage.lost.push_back(cutCellMesher::wallDamage::finer{p.at, 2.6*p.h, p.fits});
        least = min(least, p.fits);
        most = max(most, p.h);
    }
    const label n = label(damage.lost.size());
    damage.lostPatch = true;
    damage.faces += n;
    damage.missing += n;
    damage.missingInFaces += n;
    Info<< "Wall check: the mesh has lost most of " << nLost << " of the surface's patches (" << which << (nLost > 1 ? ", .." : "")
        << "), in " << n << " places with cells of up to " << most << "; cells of " << least << " or more would fit there" << endl;
}

bool cartesianMeshGenerator::cornersTooNarrow(const std::vector<cutCellMesher::layerRetreat>& places) const
{
    if( cutCellMesher::enabled(meshDict_) || places.size() <= 32 || !octreePtr_ || !surfacePtr_
     || &octreePtr_->surface() != surfacePtr_ ) return false;
    std::vector<cutCellMesher::layerRetreat> some(places);
    if( some.size() > 256 ) some.resize(256);
    scalar angle = 60;
    label nNarrow = 0;
    return sharpEnds::nearSharpEdges(*octreePtr_, some, angle, nNarrow) >= 0.9*scalar(some.size());
}

void cartesianMeshGenerator::measureSnappedWalls(const bool written) const
{
    scopeTimer timer("cartesianMeshGenerator::measureSnappedWalls");
    if( written ) runSummary::set("snappedMeasuredFaces",0);
    if( !surfacePtr_ || !octreePtr_ || &octreePtr_->surface()!=surfacePtr_ ) return;
    const auto regions=surfaceRegionsByPatch();
    cutCellMesher::wallDamage report;
    wallCheck(mesh_,*octreePtr_,regions,boolList(surfacePtr_->patches().size(),true),
              dictionary(),false,false,&report,written);
    // (While the layers are one cell thick yet, a wall that stands more than three cells from any layers waits: after the split
    // more can be done for it, faces cut and points joined. A plate thinner than its cells, without layers, was left with 77
    // such faces of 401 after a first try with less, and with none of 418 without that try. But not the hub of a propeller
    // whose blades alone have layers: the faces at their feet could not be mended after the split)
    if( layersWhole_ && report.standing.size() )
    {
        const labelHashSet layered(layeredPatches());
        const PtrList<boundaryPatch>& bnd = mesh_.boundaries();
        const size_t nWas = report.standing.size();
        const bool both = report.places.size() == nWas;
        boolList withLayers(surfacePtr_->patches().size(), false);
        forAll(bnd, p)
            if( layered.found(p) && size_t(p) < regions.size() )
                for( const label r : regions[p] ) if( r < withLayers.size() ) withLayers[r] = true;
        const auto besideLayers = [&](const label f)
        {
            point centre(vector::zero);
            for( const label v : mesh_.faces()[f] ) centre += mesh_.points()[v];
            centre /= mesh_.faces()[f].size();
            const label leaf = octreePtr_->findLeafContainingVertex(centre);
            if( leaf < 0 ) return true;
            const scalar far = 3*octreePtr_->returnLeaf(leaf).size(octreePtr_->rootBox());
            point q; scalar d2; label t, r = -1;
            octreePtr_->findNearestSurfacePointWithin(q, d2, t, r, centre, far, &withLayers);
            return r >= 0 && d2 <= sqr(far);
        };
        size_t n = 0;
        for( size_t i = 0; i < nWas; ++i )
        {
            const label f = report.standing[i];
            bool stays = false;
            forAll(bnd, p) stays = stays || (layered.found(p) && f >= bnd[p].patchStart() && f < bnd[p].patchStart() + bnd[p].patchSize());
            if( !stays && !besideLayers(f) ) continue;
            report.standing[n] = f;
            if( both ) report.places[n] = report.places[i];
            ++n;
        }
        report.standing.resize(n);
        if( both ) report.places.resize(n);
        report.faces -= label(nWas - n);
    }
    cutCellMesher::lastWallDamage()=report;
    if( !written ) return;
    runSummary::set("snappedWallDamagedFaces",report.faces);
    runSummary::set("snappedWallUnmeasured",report.unresolved);
    runSummary::set("snappedWallWorstCells",report.cells);
    runSummary::set("snappedWallWorstDistance",report.farthest);
    runSummary::set("snappedWallWorstPatch",std::string(report.patch));
    // wall of the input that has no face in the mesh: a gap or a thin part that the cells did not follow
    missingWall::naming names = namesAsked(surfacePtr_->patches().size(), regions, mesh_.boundaries().size());
    names.hidden = true;
    const missingWall found(mesh_, *octreePtr_, boolList(surfacePtr_->patches().size(), true), 1.5,
        [](const point&) { return true; }, noStrips(), &names);
    snappedPatchFidelity::compare(*surfacePtr_,mesh_,regions,nullptr,&names);
    runSummary::set("snappedMissingPlaces", double(found.places.size()));
    if( found.places.size() )
        Info<< "Wall check: " << label(found.places.size()) << " places where the mesh leaves out part of the surface (" << found.missing
            << " of " << found.samples << " points of it), up to " << found.cells << " cells deep, the deepest at "
            << found.at << " on " << surfacePtr_->patches()[found.region].name() << endl;
    // Why, where it is the shape: between two walls at a small angle no whole cell fits for many cells from the edge,
    // and a snapped mesh, made of whole cells, ends there however fine they are.
    std::vector<cutCellMesher::layerRetreat> all(found.places);
    all.insert(all.end(), report.places.begin(), report.places.end());
    if( all.empty() ) return;
    if( all.size() > 256 ) all.resize(256);
    scalar angle = 60;
    label nNarrow = 0;
    const label nSharp = sharpEnds::nearSharpEdges(*octreePtr_, all, angle, nNarrow);
    runSummary::set("snappedNarrowGapPlaces", double(nNarrow));
    if( nNarrow )
        Info<< "Wall check: " << nNarrow << " of " << label(all.size()) << " places where the wall is not right lie in a gap between two"
            << " walls less than two and a half cells apart: the mesh ends there, and the gap beyond is closed. Give it finer cells"
            << " (narrowGaps, localRefinement), or use cut cells (cutCell { enabled yes; })" << endl;
    runSummary::set("snappedSharpEdgePlaces", double(nSharp));
    if( !nSharp ) return;
    runSummary::set("snappedSharpEdgeAngle", angle);
    Info<< "Wall check: " << nSharp << " of " << label(all.size()) << " places where the wall is not right lie by an edge where two walls meet"
        << " at a small angle (down to " << angle << " degrees). Snapped cells do not fit into such an angle; cut cells"
        << " do (cutCell { enabled yes; })" << endl;
}

void cartesianMeshGenerator::checkShape() const
{
    if( Pstream::parRun() ) return;
    if( !surfacePtr_ || !octreePtr_ || &octreePtr_->surface() != surfacePtr_ || !mesh_.cells().size() )
    {
        runSummary::setJson("wallShape", "{\"measured\": false, \"why\": \"the mesh was made on a stretched surface\"}");
        return;
    }
    scopeTimer timer("cartesianMeshGenerator::checkShape");
    // In cells of the size that was asked for: on the patch, or in a zone of the user (a cell or more inside it). Those the
    // mesher made smaller by itself on a thin part do not make the same small loss there four times as large.
    const scalar maxCell = readScalar(meshDict_.lookup("maxCellSize"));
    const std::vector<scalar>& onRegion = cutCellMesher::sizesAsked();
    PtrList<objectRefinement> zones;
    std::vector<scalar> zoneSize;
    forAllConstIter(IDLList<entry>, zonesAsked_, it)
    {
        if( !it().isDict() ) continue;
        zones.append(objectRefinement::New(it().keyword(), it().dict()));
        zones.last().calculateAdditionalRefLevels(maxCell);
        zoneSize.push_back(maxCell/Foam::pow(2, label(zones.last().additionalRefinementLevels())));
    }
    // (a body that was left out whole is on no region of the surface any more)
    const label nRegions = surfacePtr_->patches().size();
    std::vector<scalar> ofLeftOut;
    for( const word& name : crossingParts::leftOut().names )
    {
        scalar asked = meshDict_.lookupOrDefault<scalar>("boundaryCellSize", maxCell);
        for( const word& key : {word("patchCellSize"), word("localRefinement")} )
        {
            if( !meshDict_.isDict(key) || !meshDict_.subDict(key).isDict(name) ) continue;
            // schema-path: own = /localRefinement/<name>
            const dictionary& own = meshDict_.subDict(key).subDict(name);
            asked = min(asked, own.lookupOrDefault<scalar>("cellSize", maxCell/Foam::pow(2, own.lookupOrDefault<label>("additionalRefinementLevels", 0))));
        }
        ofLeftOut.push_back(maxCell/Foam::pow(2, max(scalar(0), std::ceil(std::log2(maxCell/max(asked, VSMALL)) - 1e-6))));
    }
    const auto sizeAsked = [&](const label region, const point& x)
    {
        scalar h = region >= nRegions ? ofLeftOut[region - nRegions]
            : region >= 0 && region < label(onRegion.size()) && onRegion[region] > 0 ? onRegion[region] : maxCell;
        forAll(zones, z)
        {
            const scalar own = zoneSize[z];
            if( own >= h ) continue;
            const vector tiny = 1e-3*own*vector(1, 1, 1);
            bool inside = true;
            for( label k = 0; k < 6 && inside; ++k )
            {
                point y = x;
                y[k/2] += k % 2 ? own : -own;
                inside = zones[z].intersectsObject(boundBox(y - tiny, y + tiny));
            }
            if( inside ) h = own;
        }
        return h;
    };
    std::vector<char> ofDomain;
    for( const char k : patchKinds(*surfacePtr_, meshDict_) ) ofDomain.push_back(k == 1);
    const shapeCheck found(mesh_, *octreePtr_, sizeAsked, ofDomain);
    // (under the names the user knows)
    std::vector<std::string> nameOf;
    const auto known = [&](const word& name)
    {
        const auto dest = patchDestinations_.find(name);
        nameOf.push_back(dest == patchDestinations_.end() ? name : dest());
    };
    forAll(surfacePtr_->patches(), r) known(surfacePtr_->patches()[r].name());
    for( const word& name : crossingParts::leftOut().names ) known(name);
    const auto regions = surfaceRegionsByPatch();
    for( size_t p = 0; p < regions.size(); ++p )
        for( const label r : regions[p] ) nameOf[r] = mesh_.boundaries()[p].patchName();
    runSummary::setJson("wallShape", found.json(nameOf, runSummary::quoted));
    if( !found.why.empty() )
    {
        Info<< "Shape check: not made, " << found.why.c_str() << endl;
        return;
    }
    if( found.openPieces )
        Info<< "Shape check: " << found.openPieces << " pieces of the surface are not closed; whether their walls are all in the mesh"
            << " is not looked at" << endl;
    if( found.places.empty() )
    {
        Info<< "Shape check: no wall of the mesh stands more than " << found.mostExtra() << " cells off the surface, and none of the surface"
            << " is missing (" << found.faces << " faces, " << found.samples << " points of the surface)" << endl;
        return;
    }
    Info<< "Shape check: the mesh does not follow the surface in " << label(found.places.size())
        << (found.places.size() == 1 ? " place" : " places") << " (" << found.missing << " of " << found.samples
        << " points of the surface have no wall near them, " << found.standing << " of " << found.faces << " faces stand off it):";
    for( size_t i = 0; i < found.places.size() && i < 12; ++i )
    {
        const shapeCheck::place& p = found.places[i];
        Info<< (i ? ", " : " ") << p.at << " " << p.cells << " cells (" << p.metres << " m) on "
            << nameOf[p.regions[0]].c_str();
    }
    Info<< (found.places.size() > 12 ? " ..." : "") << endl;
}

bool cartesianMeshGenerator::cutCellFinalRepair(const bool last)
{
    if( !cutCellMesher::enabled(meshDict_) )
        return false;
    // with the thickness of the offset layers on each patch, so the repair
    // can tell a whole layer column from a sliver
    dictionary thickness;
    if( surfacePtr_ )
    {
        const scalarList layerThick = cutCellMesher::offsetLayerThicknesses(meshDict_, *surfacePtr_);
        forAll(surfacePtr_->patches(), pI)
        {
            const word& name = surfacePtr_->patches()[pI].name();
            const scalar t = layerThick[pI];
            if( t <= 0 ) continue;
            // under the surface patch's name and, for a patch the mesher
            // split (name_<number>), under the name the mesh patch gets back
            wordList names(1, name);
            const std::string::size_type us = name.rfind('_');
            if( us != std::string::npos && us + 1 < name.size()
             && name.find_first_not_of("0123456789", us + 1) == std::string::npos )
                names.append(word(name.substr(0, us)));
            forAll(names, i)
            {
                const scalar had = thickness.lookupOrDefault<scalar>(names[i], 0);
                thickness.set(names[i], max(had, t));
            }
        }
    }
    // Supply the cutting policy to the shared repair routine. Offset runs
    // can have an empty thickness table when no patch requests layers.
    // schema-path: cutSettings = /cutCell
    dictionary cutSettings(meshDict_.subOrEmptyDict("cutCell"));
    // (with layers the repair keeps the sharp edges of the walls that have none)
    if( !cutSettings.found("recoverSharpEdges") ) cutSettings.add("recoverSharpEdges", true);
    // Use the actual rename/merge destinations, including regex rules and
    // generated subpatches. An unmapped destination cannot authorise a removal.
    std::vector<std::vector<label>> regions;
    cutCellMesher::wallDistanceTest withinDistance;
    const bool haveSource = octreePtr_ && &octreePtr_->surface() == surfacePtr_;
    if( haveSource )
    {
        regions.resize(mesh_.boundaries().size());
        const auto& patches = octreePtr_->surface().patches();
        forAll(patches, r)
        {
            const word& name = patches[r].name();
            const auto dest = patchDestinations_.find(name);
            const word& target = dest == patchDestinations_.end() ? name : dest();
            forAll(mesh_.boundaries(), p)
                if( mesh_.boundaries()[p].patchName() == target ) regions[p].push_back(r);
        }
    }
    const bool tips = last && haveSource && !taperTips_.empty();
    // (a mesh large enough for rounds on windows: see repairSettings::limitDents)
    const bool large = haveSource && cutCellMesher::offsetLayers(meshDict_) && thickness.size()
        && (cutCellMesher::window().active() || label(mesh_.cells().size()) >= cutCellMesher::windowsFrom());
    // (or one without layers, made again because the repair left dents: keepWallCells)
    const bool dentsOnly = haveSource && !thickness.size() && cutCellMesher::keepWallCells();
    // Without offset layers the repair takes out at the wall only the cells that leave no dent in it. Where that leaves
    // a few faces checkMesh would reject, it goes on from there with every cell it may take. Where it leaves very many, or a
    // dent all the same, it is made on the mesh as it was before it, with every cell it may take from the start. The mesh
    // with the fewest wrong places is kept. (It took any cell first, and the whole mesh was made again for the dents: the coarse
    // Rotor 37 with the planner, 18 of 107 s for two wall faces.)
    // schema-path: cutSettings = /cutCell
    const bool mayRepeat = haveSource && !thickness.size() && !cutCellMesher::offsetLayers(meshDict_) && !cutCellMesher::keepWallCells()
        && !cutCellMesher::repairOnlyChecks() && !cutCellMesher::window().active() && label(mesh_.cells().size()) < 5000000
        && cutCellMesher::layerFallback() && cutSettings.lookupOrDefault<bool>("wallCheck", true)
        && !cutSettings.found("maxWallRepairDistance");
    // (thousands of cells turned inside out, layers split though they had folded: with every cell from the start. An
    // orifice's 60 rounds without dents left 1288 wrong faces in 37 s, and the 23 rounds after them none in 2 s)
    bool everyCell = false;
    std::unique_ptr<const meshStateSnapshot> beforeRepair;
    if( mayRepeat )
    {
        // (the volumes of the addressing are never negative: each of its pyramids is taken as at least nothing)
        const vectorField& centres = mesh_.addressingData().faceCentres();
        const vectorField& areas = mesh_.addressingData().faceAreas();
        const cellListPMG& cells = mesh_.cells();
        const labelList& owner = mesh_.owner();
        label nTurned = 0;
        # ifdef USE_OMP
        # pragma omp parallel for num_threads(listThreads(cells.size())) schedule(static) reduction(+ : nTurned)
        # endif
        for( label c = 0; c < cells.size(); ++c )
        {
            const cell& shell = cells[c];
            scalar volume = 0;
            forAll(shell, i)
            {
                const scalar part = areas[shell[i]] & (centres[shell[i]]-centres[shell[0]]);
                volume += owner[shell[i]] == c ? part : -part;
            }
            if( volume <= 0 ) ++nTurned;
        }
        everyCell = nTurned >= 1000;
        if( !everyCell ) beforeRepair.reset(new meshStateSnapshot(mesh_));
        if( nTurned ) Info<< "Final repair: " << nTurned << " cells are turned inside out" << (everyCell ? "; it takes every cell out that may be" : "") << endl;
    }
    cutCellMesher::noNewDents() = mayRepeat && !everyCell;
    cutCellMesher::dentRefused() = false;
    // (the surface patches of each boundary, and of any, as marks: one search of the octree looks for all
    // of them at once. A search for each of a wing's thousand patches, at every point of a cell that might
    // be taken out at the wall, took longer than all else that is tried for that cell)
    std::vector<boolList> regionsOf;
    boolList regionsOfAny;
    if( haveSource && (tips || large || dentsOnly || mayRepeat || cutSettings.found("maxWallRepairDistance")) )
    {
        const label nRegions = octreePtr_->surface().patches().size();
        regionsOfAny = boolList(nRegions, false);
        regionsOf.assign(regions.size(), regionsOfAny);
        for( size_t p = 0; p < regions.size(); ++p )
            for( const label r : regions[p] ) regionsOf[p][r] = regionsOfAny[r] = true;
        const auto within = [this](const point& x, const boolList& of, const scalar most)
        {
            point q; scalar d2; label t, r = -1;
            octreePtr_->findNearestSurfacePointWithin(q, d2, t, r, x, most, &of);
            return r >= 0 && d2 < sqr(most);
        };
        withinDistance = [&, within](const point& x, label patch, scalar tolerance)
        {
            if( patch < 0 && tolerance <= 0 )
            {
                // is x a place for a wall point: within half a grid cell of any wall, with a little to spare?
                // (of the grid cell at x and of that at the wall, the smaller: the wall check measures with the latter,
                // and next to a step in the cell size a place within half a cell of 4 mm is a dent in cells of 2 mm)
                const label leaf = octreePtr_->findLeafContainingVertex(x);
                if( leaf < 0 ) return false;
                const scalar most = 0.45*octreePtr_->returnLeaf(leaf).size(octreePtr_->rootBox());
                point q; scalar d2; label t, r = -1;
                octreePtr_->findNearestSurfacePointWithin(q, d2, t, r, x, most, &regionsOfAny);
                if( r < 0 || d2 >= sqr(most) ) return false;
                const label foot = octreePtr_->findLeafContainingVertex(q);
                return foot < 0 || d2 < sqr(0.45*octreePtr_->returnLeaf(foot).size(octreePtr_->rootBox()));
            }
            if( patch < 0 || size_t(patch) >= regions.size() ) return false;
            return within(x, regionsOf[patch], tolerance);
        };
    }
    traceContacts(last ? "the repairs of the pass" : "the layers");
    bool repaired = cutCellMesher::finalRepair
    (
        mesh_, cutSettings,
        thickness.size() ? &thickness : nullptr, finalHeightPatches_,
        everyCell ? cutCellMesher::wallDistanceTest() : withinDistance, bareTaper_
    );
    cutCellMesher::noNewDents() = false;
    // (no cell left alone for the dent it would leave: with every cell the repair would do the same)
    if( !cutCellMesher::dentRefused() ) beforeRepair.reset();
    traceContacts("the final repair");
    // Earlier changes feed back into column retraction. Wait until
    // the pass has its final columns, before checking the written walls.
    if( tips )
    {
        std::vector<label> patchOf(surfacePtr_->patches().size(), -1);
        for( label p = 0; p < label(regions.size()); ++p )
            for( const label r : regions[p] ) patchOf[r] = p;
        std::vector<cutCellMesher::taperTip> mapped;
        for( auto tip : taperTips_ )
        {
            tip.end = patchOf[tip.end]; tip.side1 = patchOf[tip.side1]; tip.side2 = patchOf[tip.side2];
            if( tip.end >= 0 && tip.side1 >= 0 && tip.side2 >= 0
             && tip.end != tip.side1 && tip.end != tip.side2 ) mapped.push_back(tip);
        }
        if( cutCellMesher::splitTipWalls(mesh_, mapped, withinDistance) ) repaired = true;
    }
    // schema-path: cutSettings = /cutCell
    if( haveSource && cutSettings.lookupOrDefault<bool>("wallCheck", true) )
    {
        const auto check = [&]()
        {
            wallCheck
            (
                mesh_, *octreePtr_, regions,
                cutCellMesher::lastCutRegions().size() == octreePtr_->surface().patches().size()
              ? cutCellMesher::lastCutRegions()
              : boolList(octreePtr_->surface().patches().size(), true),
                thickness,
                cutCellMesher::offsetLayers(meshDict_) && thickness.size()
             && cutSettings.lookupOrDefault<bool>("wallCheckRetreat", true),
                cutSettings.lookupOrDefault<bool>("allowIsolatedWallOffsets", false)
            );
        };
        auto& spots = cutCellMesher::failedLayerSpots();
        const size_t nSpots = spots.size();
        check();
        // (only offset layers have rounds that go on from a mesh that is not mended all the way)
        const bool noRounds = last || !cutCellMesher::offsetLayers(meshDict_) || !thickness.size();
        if( mendDamagedWalls(check, regions, cutSettings, nSpots, noRounds) ) repaired = true;
        if( beforeRepair )
        {
            const auto wrong = []() { return cutCellMesher::lastFinalFailures() + cutCellMesher::lastWallDamage().faces; };
            // the repair with every cell it may take; back to the mesh before it where that is no better
            const auto again = [&](const char* how)
            {
                const label nFailing = cutCellMesher::lastFinalFailures(), nWrong = wrong();
                const cutCellMesher::wallDamage damage(cutCellMesher::lastWallDamage());
                const std::vector<point> invalid(cutCellMesher::lastInvalidPlaces());
                const meshStateSnapshot kept(mesh_);
                if( !*how ) beforeRepair->restore(mesh_);
                cutCellMesher::finalRepair(mesh_, cutSettings, nullptr, finalHeightPatches_, cutCellMesher::wallDistanceTest(), bareTaper_);
                check();
                mendDamagedWalls(check, regions, cutSettings, nSpots, noRounds);
                const bool better = wrong() < nWrong;
                Info<< "Final repair: " << nFailing << " faces that checkMesh would reject and " << damage.faces
                    << " damaged wall faces are left; " << (*how ? how : "from the mesh before it") << ", with every cell taken out that may be, "
                    << cutCellMesher::lastFinalFailures() << " and " << cutCellMesher::lastWallDamage().faces
                    << (better ? "" : ": no better, as it was") << endl;
                repaired = true;
                if( better ) return;
                kept.restore(mesh_);
                cutCellMesher::lastWallDamage() = damage;
                cutCellMesher::lastInvalidPlaces() = invalid;
                cutCellMesher::lastFinalFailures() = nFailing;
            };
            // (with a few faces left going on from there does what can be done: from the start it was no better in nine of nine
            // meshes. Dents alone it does mend, an S-bend's, unless they are many: those are not of the repair)
            const label nFailing = cutCellMesher::lastFinalFailures();
            if( nFailing && nFailing <= 64 ) again("going on from there");
            else if( nFailing || fewDamagedWalls(cutCellMesher::lastWallDamage()) ) again("");
        }
    }
    // The same the other way round: wall of the input that the mesh does not have (an edge thinner than its cells,
    // cut off)
    if( haveSource && cutSettings.lookupOrDefault<bool>("wallCheck", true) && !Pstream::parRun() )
    {
        scopeTimer missingTimer("cartesianMeshGenerator::missingWall");
        cutCellMesher::wallDamage& damage = cutCellMesher::lastWallDamage();
        const boolList walls = cutCellMesher::lastCutRegions().size() == octreePtr_->surface().patches().size()
          ? cutCellMesher::lastCutRegions() : boolList(octreePtr_->surface().patches().size(), true);
        // (a small mesh with offset layers has rounds as well: no windows, but whole meshes of seconds)
        const bool roundsLeft = !last && (large || (cutCellMesher::offsetLayers(meshDict_) && thickness.size()));
        struct { const cutCellMesher::thinWithoutLayers* thin;
            bool on(const label t) const { return thin && thin->on(t); }
            bool refinesWell(const label t, const scalar h) const { return thin && thin->on(t) && thin->refinesWell(*thin->on(t), h); }
        } strips{roundsLeft ? &cutCellMesher::lastThinWithoutLayers() : nullptr};
        const missingWall found(mesh_, *octreePtr_, walls, 1.0, [](const point& x)
        {
            return !cutCellMesher::window().active() || cutCellMesher::window().inCore(x);
        }, strips);
        damage.missing = label(found.places.size());
        damage.missingCells = found.cells;
        damage.holes = found.holes;
        damage.missingBare = placesWithoutLayers(found);
        if( damage.holes )
            Info<< "Wall check: HOLES IN THE WALL: " << damage.holes << " points of the surface lie in holes through a part"
                << " thinner than its cells: the flow passes through it there" << endl;
        // (no rounds for it: the next pass gets cells of half the size there. A part was kept that was gone or a sieve, and a
        // few holes stay where its sides pass a corner of the grid the wrong way)
        damage.lost.clear();
        if( damage.holes && !roundsLeft && !cutCellMesher::window().active() )
            for( size_t i = 0; i < found.places.size(); ++i )
                if( found.placeInHole[i] )
                    damage.lost.push_back(cutCellMesher::wallDamage::finer{found.places[i].at, 2.6*found.places[i].h, 0.5*found.places[i].h});
        if( damage.missing )
        {
            Info<< "Wall check: " << damage.missing << " places where the mesh leaves out part of the wall (" << found.missing
                << " of " << found.samples << " points of the surface), up to " << found.cells << " cells deep, the deepest at "
                << found.at << " on " << octreePtr_->surface().patches()[found.region].name() << endl;
            if( roundsLeft )
            {
                damage.missingInFaces = damage.missing;
                damage.faces += damage.missing;
                if( found.cells > damage.cells ) { damage.at = found.at; damage.farthest = found.depth; damage.cells = found.cells; }
                scalar most = 0;
                forAllConstIter(dictionary, thickness, iter) most = max(most, readScalar(iter().stream()));
                scalarField layersOf(walls.size(), 0);
                for( label p = 0; p < label(regions.size()); ++p )
                    for( const label r : regions[p] )
                        layersOf[r] = thickness.lookupOrDefault<scalar>(mesh_.boundaries()[p].patchName(), 0);
                for( size_t i = 0; i < found.places.size(); ++i )
                {
                    cutCellMesher::layerRetreat place(found.places[i]);
                    const scalar T = layersOf[found.placeRegion[i]];
                    place.stack = T > 0 ? T : most;
                    damage.places.push_back(place);
                    cutCellMesher::failedLayerSpots().push_back(place);
                }
            }
        }
    }
    // Cells that checkMesh would reject, or whose faces are more skewed than the mesh may be, where rounds on
    // windows can still do something about them
    if( !last && large )
    {
        cutCellMesher::wallDamage& damage = cutCellMesher::lastWallDamage();
        scalar full = 0;
        forAllConstIter(dictionary, thickness, iter) full = max(full, readScalar(iter().stream()));
        label n = 0;
        for( const point& x : cutCellMesher::lastInvalidPlaces() )
        {
            if( cutCellMesher::window().active() && !cutCellMesher::window().inCore(x) ) continue;
            const label leaf = octreePtr_->findLeafContainingVertex(x);
            if( leaf < 0 ) continue;
            const scalar h = octreePtr_->returnLeaf(leaf).size(octreePtr_->rootBox());
            cutCellMesher::layerRetreat place{x, 0.5*h, full};
            place.h = h;
            damage.places.push_back(place);
            cutCellMesher::failedLayerSpots().push_back(place);
            if( !damage.faces && !n ) { damage.at = x; damage.farthest = 0.5*h; damage.cells = 0.5; }
            ++n;
        }
        damage.predictedInvalid = n;
        damage.faces += n;
        if( n )
            Info<< "Wall check: " << n << " faces or cells that checkMesh would reject, or more skewed than "
                << min(scalar(4), cutCellMesher::acceptedSkewness()) << ", count as damaged places too" << endl;
        // The same where the boundary is no closed surface: two parts of the wall that touch along an edge or in a
        // point. Rounds on windows cost seconds here; after the quality passes the whole mesh would be made again.
        // (an open slit between points at one place is closed here, not by another round)
        joinCoincidentPoints();
        separateTouchingPoints(true);
        const boundaryContacts found(mesh_);
        std::vector<cutCellMesher::layerRetreat> at;
        for( const label v : found.points )
        {
            const point& x = mesh_.points()[v];
            if( cutCellMesher::window().active() && !cutCellMesher::window().inCore(x) ) continue;
            const label leaf = octreePtr_->findLeafContainingVertex(x);
            if( leaf < 0 ) continue;
            const scalar h = octreePtr_->returnLeaf(leaf).size(octreePtr_->rootBox());
            bool near = false;
            for( const auto& s : at ) if( magSqr(s.at - x) < sqr(h) ) { near = true; break; }
            if( near ) continue;
            cutCellMesher::layerRetreat place{x, 0.5*h, full};
            place.h = h;
            at.push_back(place);
        }
        damage.touching = label(at.size());
        damage.faces += damage.touching;
        for( const auto& place : at )
        {
            damage.places.push_back(place);
            cutCellMesher::failedLayerSpots().push_back(place);
        }
        if( damage.touching )
        {
            if( damage.faces == damage.touching ) { damage.at = at[0].at; damage.farthest = 0.5*at[0].h; damage.cells = 0.5; }
            Info<< "Wall check: " << damage.touching << " places where two parts of the wall touch along an edge or in a point ("
                << label(found.edges.size()) << " edges, " << label(found.points.size()) << " points) count as damaged places too" << endl;
        }
    }
    // (offsets are allowed only where nothing else is wrong: the rounds go on for the rest)
    if( cutCellMesher::lastWallDamage().faces ) cutCellMesher::lastWallDamage().allowances.clear();
    // Searches of the surface whose box held more octree leaves than a box
    // search collects (meshOctreeCube::maxLeavesInBox): said once they
    // happen, since a search that reads a list cut short can miss triangles.
    // The nearest-triangle searches go down the tree there and miss none.
    {
        static label reported = 0;
        const label nShort = meshOctree::boxSearchesCutShort();
        if( nShort > reported )
        {
            reported = nShort;
            const label nTree = meshOctree::boxSearchesByTree();
            Info<< "Surface search: " << nShort << " searches of the surface so far held more than "
                << label(meshOctreeCube::maxLeavesInBox) << " octree leaves in their box, where the list of leaves stops; "
                << nTree << " of them, for the nearest triangle, went down the tree instead and missed none";
            if( nShort > nTree )
                Info<< "; " << nShort - nTree << " read the short list and may have missed triangles";
            Info<< endl;
            if( meshOctree::treeSearchesChecked() )
                Info<< "Surface search: " << meshOctree::treeSearchesChecked() << " searches down the tree compared with every"
                    << " triangle of the surface (CFMESH_NEAREST_CHECK): " << meshOctree::treeSearchesWrong()
                    << " gave another distance" << endl;
        }
    }
    // the size of the grid cells at each place the layers could not be kept
    // (the retreat refines there where thinning gains nothing)
    if( haveSource )
        for( cutCellMesher::layerRetreat& s : cutCellMesher::failedLayerSpots() )
        {
            if( s.h > 0 ) continue;
            const label leaf = octreePtr_->findLeafContainingVertex(s.at);
            if( leaf >= 0 ) s.h = octreePtr_->returnLeaf(leaf).size(octreePtr_->rootBox());
        }
    return repaired;
}


// The wall of the cut has places that are not right (a cell of three walls, a crease between two patches), and the repair
// mends them. It came after the layers, where hardly a point at the wall can still move: a compressor, right without
// layers, had 39 faces off its surface with them, and refining there, or leaving the layers out, did not take them away.
// Now the layers are made on a wall that is right.
bool cartesianMeshGenerator::repairBeforeLayers()
{
    if( Pstream::parRun() || !hasBoundaryLayers() || !surfacePtr_ || !octreePtr_ || &octreePtr_->surface() != surfacePtr_ ) return true;
    scopeTimer timer("cartesianMeshGenerator::repairBeforeLayers");
    // the patches have the types of the surface until they are renamed at the end; the repair goes by those of the mesh
    std::map<word, word> had;
    {
        PtrList<boundaryPatch>& bnd = polyMeshGenModifier(mesh_).boundariesAccess();
        const std::vector<word> asked = patchTypesAsked(*surfacePtr_, meshDict_);
        forAll(bnd, p)
        {
            had[bnd[p].patchName()] = bnd[p].patchType();
            forAll(surfacePtr_->patches(), r)
                if( surfacePtr_->patches()[r].name() == bnd[p].patchName() && !asked[r].empty() ) bnd[p].patchType() = asked[r];
        }
    }
    Info<< "Cut cells: the repair before the layers" << endl;
    cutCellFinalRepair(true);
    PtrList<boundaryPatch>& bnd = polyMeshGenModifier(mesh_).boundariesAccess();
    forAll(bnd, p)
    {
        const auto was = had.find(bnd[p].patchName());
        if( was != had.end() ) bnd[p].patchType() = was->second;
    }
    mesh_.clearAddressingData();
    // (what the wall check found is of this mesh, not of the one with layers)
    cutCellMesher::failedLayerSpots().clear();
    if( cutCellMesher::stopEarly().damagedWall && fewDamagedWalls(cutCellMesher::lastWallDamage()) )
    {
        Info<< "Wall check: " << cutCellMesher::lastWallDamage().faces << " wall faces are damaged before there are any layers;"
            << " no layers are made on them" << endl;
        return false;
    }
    cutCellMesher::lastWallDamage() = cutCellMesher::wallDamage();
    return true;
}


// The cut follows no part thinner than its cells unless it is told to, and what it leaves out no later step brings back:
// what the wall check would say of the finished mesh can be said here.
label cartesianMeshGenerator::placesWithoutLayers(const missingWall& found) const
{
    const scalarList thick(cutCellMesher::offsetLayerThicknesses(meshDict_, octreePtr_->surface()));
    label n = 0;
    for( const label r : found.placeRegion ) n += !(r >= 0 && r < thick.size() && thick[r] > 0);
    return n;
}


bool cartesianMeshGenerator::cutLeftOutWall() const
{
    if( Pstream::parRun() || !surfacePtr_ || !octreePtr_ || &octreePtr_->surface() != surfacePtr_ ) return false;
    cutCellMesher::wallDamage& damage = cutCellMesher::lastWallDamage();
    damage = cutCellMesher::wallDamage();
    if( cutCellMesher::lostThinPart() ) return true;
    // schema-path: cutSettings = /cutCell
    const dictionary cutSettings = meshDict_.subOrEmptyDict("cutCell");
    if( !cutSettings.lookupOrDefault<bool>("wallCheck", true) ) return false;
    scopeTimer timer("cartesianMeshGenerator::missingWall");
    const boolList walls = cutCellMesher::lastCutRegions().size() == octreePtr_->surface().patches().size()
      ? cutCellMesher::lastCutRegions() : boolList(octreePtr_->surface().patches().size(), true);
    const missingWall found(mesh_, *octreePtr_, walls, 1.0, [](const point&) { return true; }, noStrips());
    damage.missing = label(found.places.size());
    damage.missingCells = found.cells;
    damage.holes = found.holes;
    damage.missingBare = placesWithoutLayers(found);
    return cutCellMesher::lostThinPart() && !fewPlacesLost();
}


// A large mesh with offset layers is made again round the places where its wall is not right, in rounds. A few places
// where a thin part is missing, or has a hole, are made again with them; a whole part gone, or many places, are worth a
// new mesh at once.
bool cartesianMeshGenerator::fewPlacesLost() const
{
    return mesh_.cells().size() >= cutCellMesher::windowsFrom() && cutCellMesher::offsetLayers(meshDict_)
        && cutCellMesher::layerRetreatRounds() > 0 && !cutCellMesher::lastMissingPart().lost()
        && cutCellMesher::lastWallDamage().missing <= 256;
}


// ---------------------------------------------------------------------------
// Owner/neighbour addressing rebuilt from scratch and checked (V4.6 audit).
// Snapshot/retry paths can leave stale addressing; returns false if broken.
// ---------------------------------------------------------------------------
bool cartesianMeshGenerator::auditFinalAddressing(const word& stage)
{
            const label nFaces = mesh_.faces().size();
            const label nCells = mesh_.cells().size();

            const PtrList<boundaryPatch>& bnd =
                mesh_.boundaries();

            const label boundaryStart =
                bnd.size()
              ? bnd[0].patchStart()
              : nFaces;

            const labelList& owner = mesh_.owner();
            const labelList& neighbour = mesh_.neighbour();

            label firstNegative = -1;
            label nNegative = 0;
            label nInternalNegative = 0;
            label nBoundaryPositive = 0;
            label nBadOwner = 0;
            label nBadNeighbour = 0;
            label nPositiveAfterFirstNegative = 0;

            forAll(owner, faceI)
            {
                if
                (
                    owner[faceI] < 0
                 || owner[faceI] >= nCells
                )
                    ++nBadOwner;
            }

            forAll(neighbour, faceI)
            {
                const label nei = neighbour[faceI];

                if( nei < 0 )
                {
                    ++nNegative;

                    if( firstNegative < 0 )
                        firstNegative = faceI;

                    if( faceI < boundaryStart )
                        ++nInternalNegative;
                }
                else
                {
                    if( firstNegative >= 0 )
                        ++nPositiveAfterFirstNegative;

                    if( faceI >= boundaryStart )
                        ++nBoundaryPositive;

                    if( nei >= nCells )
                        ++nBadNeighbour;
                }
            }

            const label expectedFirstNegative =
                boundaryStart < nFaces
              ? boundaryStart
              : -1;

            const bool valid =
                owner.size() == nFaces
             && neighbour.size() == nFaces
             && firstNegative == expectedFirstNegative
             && nInternalNegative == 0
             && nBoundaryPositive == 0
             && nPositiveAfterFirstNegative == 0
             && nBadOwner == 0
             && nBadNeighbour == 0;

            Info
                << "CFMITCH V4.6 FINAL ADDRESSING:"
                << " stage=" << stage
                << " valid=" << (valid ? "yes" : "no")
                << " faces=" << nFaces
                << " owner=" << owner.size()
                << " neighbour=" << neighbour.size()
                << " boundaryStart=" << boundaryStart
                << " firstNegative=" << firstNegative
                << " negative=" << nNegative
                << " internalNegative=" << nInternalNegative
                << " boundaryPositive=" << nBoundaryPositive
                << " positiveAfterFirstNegative="
                << nPositiveAfterFirstNegative
                << " badOwner=" << nBadOwner
                << " badNeighbour=" << nBadNeighbour
                << endl;

            return valid;
}


// ---------------------------------------------------------------------------
// V10 split-edge pass: restores constrained split-edge geometry after layer
// refinement as one transaction (no surface point or topology change).
// ---------------------------------------------------------------------------
void cartesianMeshGenerator::splitEdgeGeometryPass()
{


}


// ---------------------------------------------------------------------------
// Validity counts (negative cells, pyramids) just before renumbering.
// ---------------------------------------------------------------------------
void cartesianMeshGenerator::validateBeforeRenumber()
{
    scopeTimer timer_("finalise: validateBeforeRenumber");

        // Validate immediately before renumbering. (For the log alone: nothing here changes the mesh)
        mesh_.clearAddressingData();
        if( diagnosticLog::verbose() )
        {
            labelHashSet negBeforeRenumber;
            labelHashSet pyrBeforeRenumber;
            polyMeshGenChecks::checkCellVolumes(mesh_, false, &negBeforeRenumber);
            polyMeshGenChecks::checkFacePyramids(mesh_, false, -SMALL, &pyrBeforeRenumber);
            Info << "Pre-renumber validation: negVol=" << negBeforeRenumber.size()
                 << " badPyramids=" << pyrBeforeRenumber.size() << endl;

            CFMitchOFHardQuality preRenumberOF;
            evaluateOpenFOAMHardQuality(mesh_, preRenumberOF);
            printOpenFOAMCandidateQuality("PRE_RENUMBER", preRenumberOF);

            // Print pre-renumber bad pyramid face/cell IDs so they can be
            // queried against postRefBL_cellProvenance.csv (also pre-renumber).
            if( pyrBeforeRenumber.size() > 0 )
            {
                const labelList& own = mesh_.owner();
                const labelList& nei = mesh_.neighbour();

                labelHashSet badCells;

                Info << "Pre-renumber bad pyramid face/cell map:" << endl;

                Info << "  pyrBeforeRenumber raw IDs:";
                forAllConstIter(labelHashSet, pyrBeforeRenumber, it2)
                    Info << " " << it2.key();
                Info << endl;

                forAllConstIter(labelHashSet, pyrBeforeRenumber, it)
                {
                    const label faceI = it.key();

                    label ownCell = -1;
                    label neiCell = -1;

                    if( faceI >= 0 && faceI < own.size() )
                    {
                        ownCell = own[faceI];
                        badCells.insert(ownCell);
                    }

                    if( faceI >= 0 && faceI < nei.size() )
                    {
                        neiCell = nei[faceI];
                        badCells.insert(neiCell);
                    }

                    Info << "  badPyrFace=" << faceI
                         << " owner=" << ownCell
                         << " neighbour=" << neiCell
                         << endl;
                }

                Info << "Pre-renumber bad pyramid candidate cells:";
                forAllConstIter(labelHashSet, badCells, it)
                    Info << " " << it.key();
                Info << endl;
            }
        }
}


// ---------------------------------------------------------------------------
// V9C proof / V9D commit: merge fans of boundary faces on periodic patches
// into single faces where the merged face is proven valid and better.
// ---------------------------------------------------------------------------
void cartesianMeshGenerator::mergePeriodicFaceFans()
{
    scopeTimer timer_("finalise: mergePeriodicFaceFans");

        // CFMitch V4.6
        //
        // Snapshot/retry paths can recreate owner/neighbour addressing
        // for an earlier topology.  renumberMesh() consumes those arrays
        // before clearing them, so invalidate them at the last possible
        // point before renumbering.

        // ============================================================
        // ============================================================
        // CFMITCH V9C CONNECTED VIRTUAL PERIODIC MERGE
        //
        // Non-destructive proof pass.
        //
        // V9B proved that the exact Foundation/OpenFOAM selector identifies:
        //
        //     155 total skew > 4 faces
        //      46 periodic boundary owner groups
        //
        // V9A rejected all 46 because it incorrectly treated all same-owner,
        // same-patch faces as one cluster and used an excessively tight
        // coplanarity gate.
        //
        // V9C:
        //
        //   1. selects exact Foundation skew > 4 faces;
        //   2. groups periodic boundary faces by owner;
        //   3. splits each owner group into SHARED-EDGE connected components;
        //   4. validates manifold component topology;
        //   5. reconstructs the single exterior perimeter;
        //   6. constructs the hypothetical merged polygon;
        //   7. reconstructs the owner cell centre for the hypothetical
        //      post-merge topology using the Foundation primitiveMesh
        //      centre/volume construction;
        //   8. evaluates exact Foundation uncoupled-boundary skewness.
        //
        // IMPORTANT:
        //
        //   * NO faces are replaced.
        //   * NO faces are removed.
        //   * NO points are moved.
        //   * NO points are removed.
        //
        // This pass is diagnostic/proof only.  V9D may physically apply only
        // components which V9C proves safe/useful.
        // ============================================================
        {
            bool v9cEnabled = false;

            // CFMITCH V11B diagnostic only.
            // Continue normal-threshold-rejected periodic components
            // through virtual proof, but NEVER physically stage them.
            bool v11bProbeNormalRejected = false;

            // CFMITCH V11C production candidate:
            // allow a normal/plane-rejected periodic fan to be physically
            // staged only after the complete exact virtual proof succeeds.
            bool v11cCommitProvenNormalRejected = false;

            if( meshDict_.isDict("boundaryLayers") )
            {
                const dictionary& v9cBL =
                    meshDict_.subDict("boundaryLayers");

                if
                (
                    v9cBL.found
                    (
                        "cfmitchV9MergePeriodicFaceFans"
                    )
                )
                {
                    v9cEnabled =
                        Switch
                        (
                            v9cBL.lookup
                            (
                                "cfmitchV9MergePeriodicFaceFans"
                            )
                        );
                }
            }

            if( meshDict_.isDict("boundaryLayers") )
            {
                const dictionary& v11bBL =
                    meshDict_.subDict("boundaryLayers");

                if
                (
                    v11bBL.found
                    (
                        "cfmitchV11BProbeNormalRejected"
                    )
                )
                {
                    v11bProbeNormalRejected =
                        Switch
                        (
                            v11bBL.lookup
                            (
                                "cfmitchV11BProbeNormalRejected"
                            )
                        );
                }
            }

            if( meshDict_.isDict("boundaryLayers") )
            {
                const dictionary& v11cBL =
                    meshDict_.subDict("boundaryLayers");

                if
                (
                    v11cBL.found
                    (
                        "cfmitchV11CCommitProvenNormalRejected"
                    )
                )
                {
                    v11cCommitProvenNormalRejected =
                        Switch
                        (
                            v11cBL.lookup
                            (
                                "cfmitchV11CCommitProvenNormalRejected"
                            )
                        );
                }
            }

            if( v9cEnabled )
            {
                if( Pstream::parRun() )
                {
                    FatalErrorIn
                    (
                        "CFMITCH V9C virtual periodic merge"
                    )
                        << "V9C is currently serial-only"
                        << abort(FatalError);
                }

                wordList v9cPeriodicPatchNames;

                // Same semantic-role location used by PatchRoleMap.
                if( meshDict_.isDict("boundaryLayers") )
                {
                    const dictionary& v9cBL =
                        meshDict_.subDict("boundaryLayers");

                    if( v9cBL.isDict("patchRoles") )
                    {
                        const dictionary& v9cRoles =
                            v9cBL.subDict("patchRoles");

                        if( v9cRoles.found("periodic") )
                        {
                            v9cRoles.lookup("periodic")
                                >> v9cPeriodicPatchNames;
                        }
                    }
                }

                Info
                    << "CFMITCH V9C CONFIG:"
                    << " enabled=yes"
                    << " semanticPeriodicPatches="
                    << v9cPeriodicPatchNames
                    << " mode=virtual-only"
                    << endl;

                if( v9cPeriodicPatchNames.size() == 0 )
                {
                    FatalErrorIn
                    (
                        "CFMITCH V9C virtual periodic merge"
                    )
                        << "Enabled but "
                        << "boundaryLayers.patchRoles.periodic is empty"
                        << abort(FatalError);
                }

                // --------------------------------------------------------
                // Exact current OpenFOAM/Foundation defect population.
                // fanSkewFaces is populated only when collectFanData=true.
                // --------------------------------------------------------

                CFMitchOFHardQuality v9cOFBefore;

                evaluateOpenFOAMHardQuality
                (
                    mesh_,
                    v9cOFBefore,
                    false,
                    nullptr,
                    true
                );

                Info
                    << "CFMITCH V9C EXACT SELECTOR:"
                    << " skewGt4="
                    << v9cOFBefore.highSkewFaces
                    << " maxSkew="
                    << v9cOFBefore.maxSkew
                    << " selectedFaceSet="
                    << v9cOFBefore.fanSkewFaces.size()
                    << endl;

                const faceListPMG& v9cFaces =
                    mesh_.faces();

                const label v9cFaceCountBefore =
                    v9cFaces.size();

                const cellListPMG& v9cCells =
                    mesh_.cells();

                const pointFieldPMG& v9cPoints =
                    mesh_.points();

                const labelList& v9cOwner =
                    mesh_.owner();

                const labelList& v9cNeighbour =
                    mesh_.neighbour();

                const PtrList<boundaryPatch>& v9cBoundaries =
                    mesh_.boundaries();

                const scalar v9cRootVSmall =
                    Foam::sqrt(VSMALL);

                // --------------------------------------------------------
                // Exact Foundation/OpenFOAM face::areaAndCentre geometry.
                // --------------------------------------------------------

                const auto v9cFaceGeometry =
                [&v9cPoints]
                (
                    const face& f,
                    point& fc,
                    vector& fa
                ) -> bool
                {
                    const label nPoints =
                        f.size();

                    if( nPoints < 3 )
                    {
                        fc = vector::zero;
                        fa = vector::zero;
                        return false;
                    }

                    if( nPoints == 3 )
                    {
                        const point& p0 =
                            v9cPoints[f[0]];

                        const point& p1 =
                            v9cPoints[f[1]];

                        const point& p2 =
                            v9cPoints[f[2]];

                        fa =
                            scalar(0.5)
                           *((p1-p0)^(p2-p0));

                        fc =
                            (scalar(1.0)/scalar(3.0))
                           *(p0+p1+p2);

                        return mag(fa) > VSMALL;
                    }

                    point pAvg(vector::zero);

                    forAll(f, fp)
                    {
                        pAvg +=
                            v9cPoints[f[fp]];
                    }

                    pAvg /= scalar(nPoints);

                    vector sumA(vector::zero);

                    forAll(f, fp)
                    {
                        const point& p0 =
                            v9cPoints[f[fp]];

                        const point& p1 =
                            v9cPoints
                            [
                                f.nextLabel(fp)
                            ];

                        sumA +=
                            (p1-p0)^(pAvg-p0);
                    }

                    const scalar magSumA =
                        mag(sumA);

                    if( magSumA <= VSMALL )
                    {
                        fc = pAvg;
                        fa = vector::zero;
                        return false;
                    }

                    const vector sumAHat =
                        sumA/magSumA;

                    scalar sumAn = 0;
                    vector sumAnc(vector::zero);

                    forAll(f, fp)
                    {
                        const point& p0 =
                            v9cPoints[f[fp]];

                        const point& p1 =
                            v9cPoints
                            [
                                f.nextLabel(fp)
                            ];

                        const vector a =
                            (p1-p0)^(pAvg-p0);

                        const vector c =
                            p0+p1+pAvg;

                        const scalar an =
                            a & sumAHat;

                        sumAn += an;
                        sumAnc += an*c;
                    }

                    fa =
                        scalar(0.5)*sumA;

                    if( sumAn > VSMALL )
                    {
                        fc =
                            (scalar(1.0)/scalar(3.0))
                           *sumAnc/sumAn;
                    }
                    else
                    {
                        fc = pAvg;
                    }

                    return mag(fa) > VSMALL;
                };

                // --------------------------------------------------------
                // Exact Foundation cell-centre construction for ONE cell.
                //
                // If removedFaces != nullptr, those current faces are
                // omitted and a single hypothetical merged boundary face is
                // inserted using mergedFc/mergedFa.
                // --------------------------------------------------------

                const auto v9cCellCentre =
                [
                    &v9cFaces,
                    &v9cCells,
                    &v9cOwner,
                    &v9cNeighbour,
                    &v9cFaceGeometry
                ]
                (
                    const label cellI,
                    const labelHashSet* removedFaces,
                    const point* mergedFc,
                    const vector* mergedFa,
                    point& cc,
                    scalar& signedVol
                ) -> bool
                {
                    if
                    (
                        cellI < 0
                     || cellI >= label(v9cCells.size())
                    )
                    {
                        return false;
                    }

                    const cell& c =
                        v9cCells[cellI];

                    point cEst(vector::zero);
                    label nVirtualFaces = 0;

                    forAll(c, cfI)
                    {
                        const label faceI =
                            c[cfI];

                        if
                        (
                            removedFaces
                         && removedFaces->found(faceI)
                        )
                        {
                            continue;
                        }

                        if
                        (
                            faceI < 0
                         || faceI >= label(v9cFaces.size())
                        )
                        {
                            return false;
                        }

                        point fc(vector::zero);
                        vector fa(vector::zero);

                        if
                        (
                            !v9cFaceGeometry
                            (
                                v9cFaces[faceI],
                                fc,
                                fa
                            )
                        )
                        {
                            return false;
                        }

                        cEst += fc;
                        ++nVirtualFaces;
                    }

                    if( mergedFc && mergedFa )
                    {
                        cEst += *mergedFc;
                        ++nVirtualFaces;
                    }

                    if( nVirtualFaces < 4 )
                        return false;

                    cEst /= scalar(nVirtualFaces);

                    vector weightedCentre(vector::zero);
                    scalar vol3 = 0;

                    forAll(c, cfI)
                    {
                        const label faceI =
                            c[cfI];

                        if
                        (
                            removedFaces
                         && removedFaces->found(faceI)
                        )
                        {
                            continue;
                        }

                        point fc(vector::zero);
                        vector fa(vector::zero);

                        if
                        (
                            !v9cFaceGeometry
                            (
                                v9cFaces[faceI],
                                fc,
                                fa
                            )
                        )
                        {
                            return false;
                        }

                        scalar pyr3Vol = 0;

                        if
                        (
                            faceI < label(v9cOwner.size())
                         && v9cOwner[faceI] == cellI
                        )
                        {
                            pyr3Vol =
                                fa & (fc-cEst);
                        }
                        else if
                        (
                            faceI
                          < label(v9cNeighbour.size())
                         && v9cNeighbour[faceI] == cellI
                        )
                        {
                            pyr3Vol =
                                fa & (cEst-fc);
                        }
                        else
                        {
                            return false;
                        }

                        const point pc =
                            scalar(0.75)*fc
                          + scalar(0.25)*cEst;

                        weightedCentre +=
                            pyr3Vol*pc;

                        vol3 += pyr3Vol;
                    }

                    if( mergedFc && mergedFa )
                    {
                        // All V9C merged components are boundary faces whose
                        // owner is cellI, so use owner orientation.
                        const scalar pyr3Vol =
                            (*mergedFa)
                          & ((*mergedFc)-cEst);

                        const point pc =
                            scalar(0.75)*(*mergedFc)
                          + scalar(0.25)*cEst;

                        weightedCentre +=
                            pyr3Vol*pc;

                        vol3 += pyr3Vol;
                    }

                    signedVol =
                        vol3/scalar(3.0);

                    if( Foam::mag(vol3) > VSMALL )
                    {
                        cc =
                            weightedCentre/vol3;
                    }
                    else
                    {
                        cc = cEst;
                    }

                    return true;
                };

                // --------------------------------------------------------
                // Exact Foundation uncoupled boundary skew formula.
                // --------------------------------------------------------

                const auto v9cBoundarySkew =
                [
                    &v9cPoints,
                    v9cRootVSmall
                ]
                (
                    const face& f,
                    const point& fc,
                    const vector& fa,
                    const point& ownCc
                ) -> scalar
                {
                    const vector Cpf =
                        fc-ownCc;

                    vector normal =
                        fa;

                    normal /=
                        mag(normal)
                      + v9cRootVSmall;

                    const vector d =
                        normal*(normal & Cpf);

                    const vector sv =
                        Cpf
                      - (
                            (fa & Cpf)
                           /(
                                (fa & d)
                              + v9cRootVSmall
                            )
                        )*d;

                    const vector svHat =
                        sv
                       /(mag(sv)+v9cRootVSmall);

                    scalar fd =
                        scalar(0.4)*mag(d)
                      + v9cRootVSmall;

                    forAll(f, fp)
                    {
                        fd =
                            Foam::max
                            (
                                fd,
                                Foam::mag
                                (
                                    svHat
                                  & (
                                        v9cPoints[f[fp]]
                                      - fc
                                    )
                                )
                            );
                    }

                    return
                        mag(sv)/fd;
                };

                // --------------------------------------------------------
                // Exact undirected shared-edge test.
                //
                // CFMITCH V9C NEXTLABEL EDGE FIX
                //
                // face::nextLabel(i) returns the NEXT POINT LABEL, not the
                // next local face index.  Do not index the face again.
                // --------------------------------------------------------

                const auto v9cShareEdge =
                []
                (
                    const face& a,
                    const face& b
                ) -> bool
                {
                    forAll(a, ai)
                    {
                        label a0 = a[ai];
                        label a1 = a.nextLabel(ai);

                        if( a1 < a0 )
                            std::swap(a0, a1);

                        forAll(b, bi)
                        {
                            label b0 = b[bi];
                            label b1 = b.nextLabel(bi);

                            if( b1 < b0 )
                                std::swap(b0, b1);

                            if
                            (
                                a0 == b0
                             && a1 == b1
                            )
                            {
                                return true;
                            }
                        }
                    }

                    return false;
                };

                label v9cOwnerGroups = 0;
                label v9cBadOwnerGroups = 0;
                label v9cComponents = 0;
                label v9cBadComponents = 0;
                label v9cSingletonBadComponents = 0;

                label v9cRejectedNormal = 0;
                label v9cRejectedPlane = 0;
                label v9cRejectedManifold = 0;
                label v9cRejectedPerimeter = 0;
                label v9cRejectedCellCentre = 0;
                label v9cRejectedVirtualSkew = 0;

                label v9cValidVirtualComponents = 0;
                label v9cEligibleComponents = 0;

                label v9cPeriodicBadFacesSeen = 0;
                label v9cEligibleOldBadFaces = 0;

                scalar v9cWorstEligibleMergedSkew = 0;
                scalar v9cLargestCentreShift = 0;

                // ========================================================
                // CFMITCH V9D PROVEN PERIODIC MERGE
                //
                // V9C remains the eligibility/proof engine.
                //
                // V9D stages ONLY components for which V9C proves:
                //   * coherent local plane/orientation
                //   * valid single perimeter
                //   * positive virtual owner volume
                //   * exact Foundation merged boundary skew < 4
                //   * strict skew improvement
                //
                // One existing component face is retained as the keeper
                // and rewritten to the outer perimeter polygon.  Every
                // sibling fragment is removed later in one batch.
                //
                // No point coordinates are modified.
                // ========================================================

                std::map<label, face> v9dReplacementFaces;

                boolList v9dRemoveFace
                (
                    v9cFaces.size(),
                    false
                );

                label v9dStoredComponents = 0;
                label v9dFacesToRemove = 0;

                // --------------------------------------------------------
                // Process semantic periodic patches.
                // --------------------------------------------------------

                forAll(v9cBoundaries, patchI)
                {
                    const boundaryPatch& bp =
                        v9cBoundaries[patchI];

                    bool isPeriodicRole = false;

                    forAll(v9cPeriodicPatchNames, roleI)
                    {
                        if
                        (
                            v9cPeriodicPatchNames[roleI]
                         == bp.patchName()
                        )
                        {
                            isPeriodicRole = true;
                            break;
                        }
                    }

                    if( !isPeriodicRole )
                        continue;

                    std::map<label, DynamicList<label> >
                        ownerFaces;

                    const label patchStart =
                        bp.patchStart();

                    const label patchEnd =
                        patchStart
                      + bp.patchSize();

                    for
                    (
                        label faceI=patchStart;
                        faceI<patchEnd;
                        ++faceI
                    )
                    {
                        if
                        (
                            faceI < 0
                         || faceI >= label(v9cOwner.size())
                        )
                        {
                            continue;
                        }

                        const label ownCell =
                            v9cOwner[faceI];

                        if
                        (
                            ownCell < 0
                         || ownCell >= label(v9cCells.size())
                        )
                        {
                            continue;
                        }

                        ownerFaces[ownCell].append(faceI);
                    }

                    for
                    (
                        std::map
                        <
                            label,
                            DynamicList<label>
                        >::const_iterator ownerIter =
                            ownerFaces.begin();
                        ownerIter != ownerFaces.end();
                        ++ownerIter
                    )
                    {
                        ++v9cOwnerGroups;

                        const label ownCell =
                            ownerIter->first;

                        const DynamicList<label>& group =
                            ownerIter->second;

                        bool ownerHasBad = false;

                        forAll(group, gi)
                        {
                            if
                            (
                                v9cOFBefore
                               .fanSkewFaces
                               .found(group[gi])
                            )
                            {
                                ownerHasBad = true;
                                break;
                            }
                        }

                        if( !ownerHasBad )
                            continue;

                        ++v9cBadOwnerGroups;

                        // ----------------------------------------------
                        // Split same-owner/same-patch faces into exact
                        // SHARED-EDGE connected components.
                        // ----------------------------------------------

                        boolList assigned
                        (
                            group.size(),
                            false
                        );

                        forAll(group, seedLocal)
                        {
                            if( assigned[seedLocal] )
                                continue;

                            DynamicList<label> queue;
                            DynamicList<label> component;

                            assigned[seedLocal] = true;
                            queue.append(seedLocal);

                            label qHead = 0;

                            while
                            (
                                qHead
                              < label(queue.size())
                            )
                            {
                                const label localI =
                                    queue[qHead++];

                                const label faceI =
                                    group[localI];

                                component.append(faceI);

                                forAll(group, testLocal)
                                {
                                    if
                                    (
                                        assigned[testLocal]
                                    )
                                    {
                                        continue;
                                    }

                                    if
                                    (
                                        v9cShareEdge
                                        (
                                            v9cFaces[faceI],
                                            v9cFaces
                                            [
                                                group[testLocal]
                                            ]
                                        )
                                    )
                                    {
                                        assigned[testLocal] =
                                            true;

                                        queue.append
                                        (
                                            testLocal
                                        );
                                    }
                                }
                            }

                            ++v9cComponents;

                            label oldBadFaces = 0;

                            forAll(component, ci)
                            {
                                if
                                (
                                    v9cOFBefore
                                   .fanSkewFaces
                                   .found(component[ci])
                                )
                                {
                                    ++oldBadFaces;
                                }
                            }

                            if( oldBadFaces == 0 )
                                continue;

                            ++v9cBadComponents;

                            v9cPeriodicBadFacesSeen +=
                                oldBadFaces;

                            if( component.size() < 2 )
                            {
                                ++v9cSingletonBadComponents;

                                Info
                                    << "CFMITCH V9C VIRTUAL MERGE:"
                                    << " patch="
                                    << bp.patchName()
                                    << " owner=" << ownCell
                                    << " componentFaces="
                                    << component.size()
                                    << " oldBadFaces="
                                    << oldBadFaces
                                    << " eligible=no"
                                    << " reason=singleton"
                                    << endl;

                                continue;
                            }

                            // ------------------------------------------
                            // Reference plane and coplanarity.
                            // ------------------------------------------

                            point refFc(vector::zero);
                            vector refFa(vector::zero);

                            if
                            (
                                !v9cFaceGeometry
                                (
                                    v9cFaces[component[0]],
                                    refFc,
                                    refFa
                                )
                            )
                            {
                                ++v9cRejectedNormal;
                                continue;
                            }

                            const scalar magRefFa =
                                mag(refFa);

                            if( magRefFa <= VSMALL )
                            {
                                ++v9cRejectedNormal;
                                continue;
                            }

                            const vector refN =
                                refFa/magRefFa;

                            const face& refFace =
                                v9cFaces[component[0]];

                            const point refP =
                                v9cPoints[refFace[0]];

                            scalar clusterScale = 0;
                            scalar maxPlaneError = 0;
                            scalar minNormalCos = GREAT;

                            bool normalOK = true;
                            bool v11bNormalGeometryOK = true;
                            bool v11bNormalThresholdFailed = false;

                            forAll(component, ci)
                            {
                                point fc(vector::zero);
                                vector fa(vector::zero);

                                if
                                (
                                    !v9cFaceGeometry
                                    (
                                        v9cFaces
                                        [
                                            component[ci]
                                        ],
                                        fc,
                                        fa
                                    )
                                )
                                {
                                    normalOK = false;
                                    v11bNormalGeometryOK = false;
                                    break;
                                }

                                const scalar ma =
                                    mag(fa);

                                if( ma <= VSMALL )
                                {
                                    normalOK = false;
                                    v11bNormalGeometryOK = false;
                                    break;
                                }

                                const scalar normalCos =
                                    (fa & refFa)
                                   /(ma*magRefFa+VSMALL);

                                minNormalCos =
                                    Foam::min
                                    (
                                        minNormalCos,
                                        normalCos
                                    );

                                if
                                (
                                    normalCos
                                  < scalar(1.0)
                                  - scalar(1e-6)
                                )
                                {
                                    normalOK = false;
                                    v11bNormalThresholdFailed = true;
                                    if( !v11bProbeNormalRejected && !v11cCommitProvenNormalRejected )
                                        break;
                                }

                                const face& f =
                                    v9cFaces[component[ci]];

                                forAll(f, fp)
                                {
                                    const point& p =
                                        v9cPoints[f[fp]];

                                    clusterScale =
                                        Foam::max
                                        (
                                            clusterScale,
                                            mag(p-refP)
                                        );

                                    maxPlaneError =
                                        Foam::max
                                        (
                                            maxPlaneError,
                                            Foam::mag
                                            (
                                                refN
                                              & (p-refP)
                                            )
                                        );
                                }
                            }

                            const bool v11bProbeComponent =
                                (v11bProbeNormalRejected || v11cCommitProvenNormalRejected)
                             && v11bNormalGeometryOK
                             && v11bNormalThresholdFailed
                             && !normalOK;

                            if
                            (
                                !normalOK
                             && !v11bProbeComponent
                            )
                            {
                                ++v9cRejectedNormal;

                                Info
                                    << "CFMITCH V9C VIRTUAL MERGE:"
                                    << " patch="
                                    << bp.patchName()
                                    << " owner=" << ownCell
                                    << " componentFaces="
                                    << component.size()
                                    << " oldBadFaces="
                                    << oldBadFaces
                                    << " minNormalCos="
                                    << minNormalCos
                                    << " eligible=no"
                                    << " reason=normal"
                                    << endl;

                                continue;
                            }

                            if( v11bProbeComponent )
                            {
                                ++v9cRejectedNormal;

                                Info
                                    << "CFMITCH V11B NORMAL_GATE_BYPASS:"
                                    << " patch=" << bp.patchName()
                                    << " owner=" << ownCell
                                    << " componentFaces=" << component.size()
                                    << " oldBadFaces=" << oldBadFaces
                                    << " minNormalCos=" << minNormalCos
                                    << " probeOnly=yes"
                                    << endl;
                            }

                            // Semantic periodic patches are planar.
                            // 1e-4 of component span remains extremely
                            // conservative (~10-50 nm for these Rotor faces)
                            // while avoiding V9A's picometre-scale gate.
                            const scalar planeTol =
                                Foam::max
                                (
                                    scalar(1e-10),
                                    scalar(1e-4)
                                   *Foam::max
                                    (
                                        clusterScale,
                                        scalar(1e-12)
                                    )
                                );

                            if
                            (
                                maxPlaneError
                              > planeTol
                              && !v11bProbeComponent
                            )
                            {
                                ++v9cRejectedPlane;

                                Info
                                    << "CFMITCH V9C VIRTUAL MERGE:"
                                    << " patch="
                                    << bp.patchName()
                                    << " owner=" << ownCell
                                    << " componentFaces="
                                    << component.size()
                                    << " oldBadFaces="
                                    << oldBadFaces
                                    << " planeError="
                                    << maxPlaneError
                                    << " planeTol="
                                    << planeTol
                                    << " minNormalCos="
                                    << minNormalCos
                                    << " eligible=no"
                                    << " reason=plane"
                                    << endl;

                                continue;
                            }

                            // ------------------------------------------
                            // Component edge incidence.
                            // ------------------------------------------

                            typedef
                                std::pair<label,label>
                                V9CEdge;

                            std::map<V9CEdge,label>
                                edgeCount;

                            bool manifoldOK = true;

                            forAll(component, ci)
                            {
                                const face& f =
                                    v9cFaces
                                    [
                                        component[ci]
                                    ];

                                forAll(f, fp)
                                {
                                    label a =
                                        f[fp];

                                    label b =
                                        f.nextLabel(fp);

                                    if( a == b )
                                    {
                                        manifoldOK = false;
                                        break;
                                    }

                                    if( b < a )
                                        std::swap(a,b);

                                    const V9CEdge e(a,b);

                                    std::map
                                    <
                                        V9CEdge,
                                        label
                                    >::iterator eIter =
                                        edgeCount.find(e);

                                    if
                                    (
                                        eIter
                                     == edgeCount.end()
                                    )
                                    {
                                        edgeCount.insert
                                        (
                                            std::make_pair
                                            (
                                                e,
                                                label(1)
                                            )
                                        );
                                    }
                                    else
                                    {
                                        ++(eIter->second);

                                        if
                                        (
                                            eIter->second > 2
                                        )
                                        {
                                            manifoldOK =
                                                false;

                                            break;
                                        }
                                    }
                                }

                                if( !manifoldOK )
                                    break;
                            }

                            if( !manifoldOK )
                            {
                                ++v9cRejectedManifold;

                                Info
                                    << "CFMITCH V9C VIRTUAL MERGE:"
                                    << " patch="
                                    << bp.patchName()
                                    << " owner=" << ownCell
                                    << " componentFaces="
                                    << component.size()
                                    << " oldBadFaces="
                                    << oldBadFaces
                                    << " eligible=no"
                                    << " reason=nonManifold"
                                    << endl;

                                continue;
                            }

                            // ------------------------------------------
                            // Boundary edges occur exactly once.
                            // A single-disk component must have degree 2
                            // at every perimeter point and form one loop.
                            // ------------------------------------------

                            std::map
                            <
                                label,
                                DynamicList<label>
                            > perimeterNeighbours;

                            label nPerimeterEdges = 0;

                            V9CEdge firstPerimeterEdge
                            (
                                -1,
                                -1
                            );

                            for
                            (
                                std::map
                                <
                                    V9CEdge,
                                    label
                                >::const_iterator eIter =
                                    edgeCount.begin();
                                eIter != edgeCount.end();
                                ++eIter
                            )
                            {
                                if( eIter->second != 1 )
                                    continue;

                                const label a =
                                    eIter->first.first;

                                const label b =
                                    eIter->first.second;

                                if( nPerimeterEdges == 0 )
                                {
                                    firstPerimeterEdge =
                                        eIter->first;
                                }

                                perimeterNeighbours[a]
                                    .append(b);

                                perimeterNeighbours[b]
                                    .append(a);

                                ++nPerimeterEdges;
                            }

                            bool perimeterOK =
                                nPerimeterEdges >= 3;

                            if( perimeterOK )
                            {
                                for
                                (
                                    std::map
                                    <
                                        label,
                                        DynamicList<label>
                                    >::const_iterator pIter =
                                        perimeterNeighbours
                                       .begin();
                                    pIter
                                     != perimeterNeighbours
                                       .end();
                                    ++pIter
                                )
                                {
                                    if
                                    (
                                        pIter->second.size()
                                     != 2
                                    )
                                    {
                                        perimeterOK = false;
                                        break;
                                    }
                                }
                            }

                            DynamicList<label> perimeter;

                            if( perimeterOK )
                            {
                                labelHashSet visited;

                                const label startPoint =
                                    firstPerimeterEdge.first;

                                label previousPoint = -1;
                                label currentPoint =
                                    startPoint;

                                for
                                (
                                    label step=0;
                                    step<nPerimeterEdges;
                                    ++step
                                )
                                {
                                    if
                                    (
                                        visited.found
                                        (
                                            currentPoint
                                        )
                                    )
                                    {
                                        perimeterOK =
                                            false;

                                        break;
                                    }

                                    visited.insert
                                    (
                                        currentPoint
                                    );

                                    perimeter.append
                                    (
                                        currentPoint
                                    );

                                    std::map
                                    <
                                        label,
                                        DynamicList<label>
                                    >::const_iterator pIter =
                                        perimeterNeighbours
                                       .find(currentPoint);

                                    if
                                    (
                                        pIter
                                     == perimeterNeighbours
                                       .end()
                                     || pIter->second.size()
                                        != 2
                                    )
                                    {
                                        perimeterOK =
                                            false;

                                        break;
                                    }

                                    const DynamicList<label>&
                                        nbr =
                                            pIter->second;

                                    label nextPoint =
                                        nbr[0];

                                    if
                                    (
                                        nextPoint
                                     == previousPoint
                                    )
                                    {
                                        nextPoint =
                                            nbr[1];
                                    }

                                    previousPoint =
                                        currentPoint;

                                    currentPoint =
                                        nextPoint;
                                }

                                if
                                (
                                    currentPoint
                                 != startPoint
                                 || perimeter.size()
                                    != nPerimeterEdges
                                 || visited.size()
                                    != nPerimeterEdges
                                )
                                {
                                    perimeterOK = false;
                                }
                            }

                            if( !perimeterOK )
                            {
                                ++v9cRejectedPerimeter;

                                Info
                                    << "CFMITCH V9C VIRTUAL MERGE:"
                                    << " patch="
                                    << bp.patchName()
                                    << " owner=" << ownCell
                                    << " componentFaces="
                                    << component.size()
                                    << " oldBadFaces="
                                    << oldBadFaces
                                    << " perimeterEdges="
                                    << nPerimeterEdges
                                    << " eligible=no"
                                    << " reason=perimeter"
                                    << endl;

                                continue;
                            }

                            // ------------------------------------------
                            // Build the hypothetical merged polygon.
                            // ------------------------------------------

                            face merged
                            (
                                perimeter.size()
                            );

                            forAll(perimeter, pi)
                            {
                                merged[pi] =
                                    perimeter[pi];
                            }

                            point mergedFc(vector::zero);
                            vector mergedFa(vector::zero);

                            if
                            (
                                !v9cFaceGeometry
                                (
                                    merged,
                                    mergedFc,
                                    mergedFa
                                )
                            )
                            {
                                ++v9cRejectedPerimeter;
                                continue;
                            }

                            // Orient like the existing boundary faces.
                            if
                            (
                                (mergedFa & refFa)
                              < scalar(0)
                            )
                            {
                                face reversed
                                (
                                    merged.size()
                                );

                                forAll(merged, mi)
                                {
                                    reversed[mi] =
                                        merged
                                        [
                                            merged.size()
                                          - 1
                                          - mi
                                        ];
                                }

                                merged = reversed;

                                if
                                (
                                    !v9cFaceGeometry
                                    (
                                        merged,
                                        mergedFc,
                                        mergedFa
                                    )
                                )
                                {
                                    ++v9cRejectedPerimeter;
                                    continue;
                                }
                            }

                            if
                            (
                                (mergedFa & refFa)
                              <= scalar(0)
                            )
                            {
                                ++v9cRejectedPerimeter;
                                continue;
                            }

                            // ------------------------------------------
                            // Exact current owner centre.
                            // ------------------------------------------

                            point oldOwnCc(vector::zero);
                            scalar oldSignedVol = 0;

                            if
                            (
                                !v9cCellCentre
                                (
                                    ownCell,
                                    nullptr,
                                    nullptr,
                                    nullptr,
                                    oldOwnCc,
                                    oldSignedVol
                                )
                            )
                            {
                                ++v9cRejectedCellCentre;
                                continue;
                            }

                            // Current exact max skew of every fragment in
                            // this component.
                            scalar oldMaxSkew = 0;

                            forAll(component, ci)
                            {
                                point fc(vector::zero);
                                vector fa(vector::zero);

                                if
                                (
                                    !v9cFaceGeometry
                                    (
                                        v9cFaces
                                        [
                                            component[ci]
                                        ],
                                        fc,
                                        fa
                                    )
                                )
                                {
                                    continue;
                                }

                                oldMaxSkew =
                                    Foam::max
                                    (
                                        oldMaxSkew,
                                        v9cBoundarySkew
                                        (
                                            v9cFaces
                                            [
                                                component[ci]
                                            ],
                                            fc,
                                            fa,
                                            oldOwnCc
                                        )
                                    );
                            }

                            // ------------------------------------------
                            // Virtual topology:
                            //
                            // remove every fragment in the component,
                            // insert exactly one merged boundary polygon,
                            // and reconstruct this cell's Foundation centre.
                            // ------------------------------------------

                            labelHashSet removedFaces;

                            forAll(component, ci)
                            {
                                removedFaces.insert
                                (
                                    component[ci]
                                );
                            }

                            point virtualOwnCc(vector::zero);
                            scalar virtualSignedVol = 0;

                            if
                            (
                                !v9cCellCentre
                                (
                                    ownCell,
                                    &removedFaces,
                                    &mergedFc,
                                    &mergedFa,
                                    virtualOwnCc,
                                    virtualSignedVol
                                )
                            )
                            {
                                ++v9cRejectedCellCentre;
                                continue;
                            }

                            const scalar centreShift =
                                mag
                                (
                                    virtualOwnCc
                                  - oldOwnCc
                                );

                            v9cLargestCentreShift =
                                Foam::max
                                (
                                    v9cLargestCentreShift,
                                    centreShift
                                );

                            const scalar virtualSkew =
                                v9cBoundarySkew
                                (
                                    merged,
                                    mergedFc,
                                    mergedFa,
                                    virtualOwnCc
                                );

                            ++v9cValidVirtualComponents;

                            const bool volumeSignOK =
                                oldSignedVol > scalar(0)
                             && virtualSignedVol
                                > scalar(0);

                            const bool virtualSkewOK =
                                virtualSkew
                              < scalar(4.0);

                            const bool improves =
                                virtualSkew
                              < oldMaxSkew;

                            const bool v11bWouldPassVirtualProof =
                                volumeSignOK
                             && virtualSkewOK
                             && improves;

                            // CFMITCH V11B HARD SAFETY INTERLOCK:
                            // probe components can NEVER enter V9D staging.
                            const bool v11cEscalatedEligible =
                                v11bProbeComponent
                             && v11cCommitProvenNormalRejected
                             && v11bWouldPassVirtualProof;

                            // CFMITCH V11C:
                            // The normal/plane tests remain conservative pre-screens.
                            // A failed pre-screen may be overridden only by the complete
                            // exact virtual topology proof already used by V9C/V9D.
                            const bool eligible =
                                (
                                    !v11bProbeComponent
                                 && v11bWouldPassVirtualProof
                                )
                             || v11cEscalatedEligible;

                            if( v11cEscalatedEligible )
                            {
                                Info
                                    << "CFMITCH V11C ESCALATED MERGE:"
                                    << " patch=" << bp.patchName()
                                    << " owner=" << ownCell
                                    << " componentFaces=" << component.size()
                                    << " oldBadFaces=" << oldBadFaces
                                    << " oldMaxSkew=" << oldMaxSkew
                                    << " virtualMergedSkew=" << virtualSkew
                                    << " oldVol=" << oldSignedVol
                                    << " virtualVol=" << virtualSignedVol
                                    << " relativeVolumeChange="
                                    << Foam::mag(virtualSignedVol-oldSignedVol)
                                      /(Foam::mag(oldSignedVol)+VSMALL)
                                    << " centreShift=" << centreShift
                                    << " planeError=" << maxPlaneError
                                    << " planeTol=" << planeTol
                                    << " minNormalCos=" << minNormalCos
                                    << " proof=passed"
                                    << " staging=yes"
                                    << endl;
                            }

                            if( v11bProbeComponent )
                            {
                                Info
                                    << "CFMITCH V11B NORMAL_REJECT_PROBE:"
                                    << " patch=" << bp.patchName()
                                    << " owner=" << ownCell
                                    << " ownerFaces=" << v9cCells[ownCell].size()
                                    << " componentFaces=" << component.size()
                                    << " perimeterPoints=" << merged.size()
                                    << " oldBadFaces=" << oldBadFaces
                                    << " oldMaxSkew=" << oldMaxSkew
                                    << " virtualMergedSkew=" << virtualSkew
                                    << " oldVol=" << oldSignedVol
                                    << " virtualVol=" << virtualSignedVol
                                    << " centreShift=" << centreShift
                                    << " clusterScale=" << clusterScale
                                    << " planeError=" << maxPlaneError
                                    << " planeTol=" << planeTol
                                    << " planeErrorRatio="
                                    << maxPlaneError/(planeTol + VSMALL)
                                    << " minNormalCos=" << minNormalCos
                                    << " planeWouldPass="
                                    << (maxPlaneError <= planeTol ? "yes" : "no")
                                    << " volumeSignOK="
                                    << (volumeSignOK ? "yes" : "no")
                                    << " virtualSkewOK="
                                    << (virtualSkewOK ? "yes" : "no")
                                    << " improves="
                                    << (improves ? "yes" : "no")
                                    << " wouldPassVirtualProof="
                                    << (v11bWouldPassVirtualProof ? "yes" : "no")
                                    << " committed="
                                    << (v11cEscalatedEligible ? "yes" : "no")
                                    << endl;
                            }

                            if( eligible )
                            {
                                ++v9cEligibleComponents;

                                v9cEligibleOldBadFaces +=
                                    oldBadFaces;

                                v9cWorstEligibleMergedSkew =
                                    Foam::max
                                    (
                                        v9cWorstEligibleMergedSkew,
                                        virtualSkew
                                    );

                                // ----------------------------------------
                                // V9D physical staging.
                                //
                                // Components are disjoint because each
                                // boundary face has exactly one owner and
                                // the V9C traversal partitions each
                                // same-owner/same-patch group.
                                // ----------------------------------------

                                if( component.size() < 2 )
                                {
                                    FatalErrorIn
                                    (
                                        "CFMITCH V9D staging"
                                    )
                                        << "Eligible component unexpectedly "
                                        << "contains fewer than two faces"
                                        << abort(FatalError);
                                }

                                const label keeperFace =
                                    component[0];

                                if
                                (
                                    keeperFace < 0
                                 || keeperFace >= label(v9dRemoveFace.size())
                                )
                                {
                                    FatalErrorIn
                                    (
                                        "CFMITCH V9D staging"
                                    )
                                        << "Keeper face out of range: "
                                        << keeperFace
                                        << abort(FatalError);
                                }

                                if
                                (
                                    v9dReplacementFaces.find(keeperFace)
                                 != v9dReplacementFaces.end()
                                 || v9dRemoveFace[keeperFace]
                                )
                                {
                                    FatalErrorIn
                                    (
                                        "CFMITCH V9D staging"
                                    )
                                        << "Overlapping keeper face "
                                        << keeperFace
                                        << abort(FatalError);
                                }

                                v9dReplacementFaces.insert
                                (
                                    std::make_pair
                                    (
                                        keeperFace,
                                        merged
                                    )
                                );


                                for
                                (
                                    label ci=1;
                                    ci<label(component.size());
                                    ++ci
                                )
                                {
                                    const label removeFaceI =
                                        component[ci];

                                    if
                                    (
                                        removeFaceI < 0
                                     || removeFaceI
                                        >= label(v9dRemoveFace.size())
                                    )
                                    {
                                        FatalErrorIn
                                        (
                                            "CFMITCH V9D staging"
                                        )
                                            << "Removal face out of range: "
                                            << removeFaceI
                                            << abort(FatalError);
                                    }

                                    if
                                    (
                                        removeFaceI == keeperFace
                                     || v9dRemoveFace[removeFaceI]
                                     || v9dReplacementFaces.find(removeFaceI)
                                        != v9dReplacementFaces.end()
                                    )
                                    {
                                        FatalErrorIn
                                        (
                                            "CFMITCH V9D staging"
                                        )
                                            << "Overlapping V9D face "
                                            << removeFaceI
                                            << abort(FatalError);
                                    }

                                    v9dRemoveFace[removeFaceI] =
                                        true;

                                    ++v9dFacesToRemove;
                                }

                                ++v9dStoredComponents;

                                Info
                                    << "CFMITCH V9D STAGE:"
                                    << " patch="
                                    << bp.patchName()
                                    << " owner="
                                    << ownCell
                                    << " keeperFace="
                                    << keeperFace
                                    << " componentFaces="
                                    << component.size()
                                    << " removeFaces="
                                    << component.size()-1
                                    << " perimeterPoints="
                                    << merged.size()
                                    << " oldBadFaces="
                                    << oldBadFaces
                                    << " oldMaxSkew="
                                    << oldMaxSkew
                                    << " virtualMergedSkew="
                                    << virtualSkew
                                    << endl;
                            }
                            else if
                            (
                                !v11bProbeComponent
                             && (!virtualSkewOK || !improves)
                            )
                            {
                                ++v9cRejectedVirtualSkew;
                            }

                            Info
                                << "CFMITCH V9C VIRTUAL MERGE:"
                                << " patch="
                                << bp.patchName()
                                << " owner="
                                << ownCell
                                << " ownerFaces="
                                << v9cCells[ownCell].size()
                                << " componentFaces="
                                << component.size()
                                << " perimeterPoints="
                                << merged.size()
                                << " oldBadFaces="
                                << oldBadFaces
                                << " oldMaxSkew="
                                << oldMaxSkew
                                << " virtualMergedSkew="
                                << virtualSkew
                                << " oldVol="
                                << oldSignedVol
                                << " virtualVol="
                                << virtualSignedVol
                                << " centreShift="
                                << centreShift
                                << " planeError="
                                << maxPlaneError
                                << " planeTol="
                                << planeTol
                                << " minNormalCos="
                                << minNormalCos
                                << " eligible="
                                << (eligible ? "yes" : "no")
                                << " reason="
                                << (
                                       eligible
                                     ? "proven"
                                     : (
                                           !volumeSignOK
                                         ? "volume"
                                         : (
                                               !virtualSkewOK
                                             ? "mergedSkew"
                                             : "noImprovement"
                                           )
                                       )
                                   )
                                << endl;

                            if
                            (
                                oldMaxSkew
                              > scalar(7.0)
                             || virtualSkew
                              > scalar(4.0)
                            )
                            {
                                Info
                                    << "CFMITCH V9C PERIMETER:"
                                    << " patch="
                                    << bp.patchName()
                                    << " owner="
                                    << ownCell
                                    << " points=";

                                forAll(merged, mi)
                                {
                                    Info
                                        << (
                                               mi == 0
                                             ? "("
                                             : " "
                                           )
                                        << merged[mi];
                                }

                                Info << ")" << endl;
                            }
                        }
                    }
                }

                const label v9cPredictedTotalGt4 =
                    Foam::max
                    (
                        label(0),
                        v9cOFBefore.highSkewFaces
                      - v9cEligibleOldBadFaces
                    );

                Info
                    << "CFMITCH V9C SUMMARY:"
                    << " ownerGroups="
                    << v9cOwnerGroups
                    << " badOwnerGroups="
                    << v9cBadOwnerGroups
                    << " components="
                    << v9cComponents
                    << " badComponents="
                    << v9cBadComponents
                    << " periodicBadFacesSeen="
                    << v9cPeriodicBadFacesSeen
                    << " singletonBadComponents="
                    << v9cSingletonBadComponents
                    << " rejectedNormal="
                    << v9cRejectedNormal
                    << " rejectedPlane="
                    << v9cRejectedPlane
                    << " rejectedManifold="
                    << v9cRejectedManifold
                    << " rejectedPerimeter="
                    << v9cRejectedPerimeter
                    << " rejectedCellCentre="
                    << v9cRejectedCellCentre
                    << " rejectedVirtualSkew="
                    << v9cRejectedVirtualSkew
                    << " validVirtualComponents="
                    << v9cValidVirtualComponents
                    << " eligibleComponents="
                    << v9cEligibleComponents
                    << " eligibleOldBadFaces="
                    << v9cEligibleOldBadFaces
                    << " predictedTotalGt4="
                    << v9cPredictedTotalGt4
                    << " worstEligibleMergedSkew="
                    << v9cWorstEligibleMergedSkew
                    << " largestCentreShift="
                    << v9cLargestCentreShift
                    << " topologyChanged=no"
                    << endl;

                Info
                    << "CFMITCH V9C COMPLETE:"
                    << " virtual proof complete"
                    << endl;

                // ========================================================
                // CFMITCH V9D PHYSICAL COMMIT
                // ========================================================

                if
                (
                    v9dStoredComponents
                 != v9cEligibleComponents
                 || label(v9dReplacementFaces.size())
                    != v9cEligibleComponents
                )
                {
                    FatalErrorIn
                    (
                        "CFMITCH V9D physical commit"
                    )
                        << "Staging mismatch:"
                        << " eligibleComponents="
                        << v9cEligibleComponents
                        << " storedComponents="
                        << v9dStoredComponents
                        << " replacementFaces="
                        << v9dReplacementFaces.size()
                        << abort(FatalError);
                }

                Info
                    << "CFMITCH V9D PLAN:"
                    << " components="
                    << v9dStoredComponents
                    << " replacementFaces="
                    << v9dReplacementFaces.size()
                    << " facesToRemove="
                    << v9dFacesToRemove
                    << " exactGt4Before="
                    << v9cOFBefore.highSkewFaces
                    << " predictedGt4After="
                    << v9cPredictedTotalGt4
                    << " coordinatesMoved=no"
                    << endl;

                if( v9dStoredComponents > 0 )
                {

                    const meshStateSnapshot v9dSnapshot(mesh_);
                    polyMeshGenModifier v9dModifier(mesh_);

                    faceListPMG& v9dFacesAccess =
                        v9dModifier.facesAccess();

                    for
                    (
                        std::map<label,face>::const_iterator
                            repIter =
                                v9dReplacementFaces.begin();
                        repIter != v9dReplacementFaces.end();
                        ++repIter
                    )
                    {
                        const label keeperFace =
                            repIter->first;

                        if
                        (
                            keeperFace < 0
                         || keeperFace
                            >= label(v9dFacesAccess.size())
                        )
                        {
                            FatalErrorIn
                            (
                                "CFMITCH V9D physical commit"
                            )
                                << "Keeper face out of range during commit: "
                                << keeperFace
                                << abort(FatalError);
                        }

                        v9dFacesAccess[keeperFace] =
                            repIter->second;
                    }


                    Info
                        << "CFMITCH V9D COMMIT:"
                        << " rewrittenFaces="
                        << v9dReplacementFaces.size()
                        << " removingSiblingFaces="
                        << v9dFacesToRemove
                        << endl;

                    // Native polyMeshGenModifier machinery updates:
                    //   * boundary patch start/size
                    //   * cell face addressing
                    //   * face subsets
                    //   * topology-derived addressing


                    v9dModifier.removeFaces
                    (
                        v9dRemoveFace
                    );

                    // Interior fan-centre points which were referenced only
                    // by the removed fragments are now intentionally orphaned.
                    // Compact them; retained XYZ coordinates are unchanged.
                    v9dModifier.removeUnusedVertices();


                    v9dModifier.clearTopologyAddressing();

                    mesh_.clearAddressingData();

                    // ----------------------------------------------------
                    // Hard native topology/geometry checks.
                    // ----------------------------------------------------

                    const bool v9dUnusedPoints =
                        polyMeshGenChecks::checkPoints
                        (
                            mesh_,
                            false
                        );

                    labelHashSet v9dNegVol;
                    labelHashSet v9dBadPyr;
                    labelHashSet v9dOpenCells;

                    polyMeshGenChecks::checkCellVolumes
                    (
                        mesh_,
                        false,
                        &v9dNegVol
                    );

                    polyMeshGenChecks::checkFacePyramids
                    (
                        mesh_,
                        false,
                        -SMALL,
                        &v9dBadPyr
                    );

                    polyMeshGenChecks::checkClosedCells
                    (
                        mesh_,
                        false,
                        0.5,
                        &v9dOpenCells
                    );

                    // ----------------------------------------------------
                    // Exact Foundation/OpenFOAM post-commit evaluator.
                    // ----------------------------------------------------

                    CFMitchOFHardQuality v9dOFAfter;

                    evaluateOpenFOAMHardQuality
                    (
                        mesh_,
                        v9dOFAfter,
                        false,
                        nullptr,
                        true
                    );

                    printOpenFOAMCandidateQuality
                    (
                        "V9D_POST_COMMIT",
                        v9dOFAfter
                    );

                    const scalar v9dSkewTol =
                        scalar(1e-12)
                       *Foam::max
                        (
                            scalar(1),
                            Foam::mag
                            (
                                v9cOFBefore.maxSkew
                            )
                        );

                    const bool v9dHardClean =
                        v9dNegVol.size() == 0
                     && v9dBadPyr.size() == 0
                     && v9dOpenCells.size() == 0
                     && !v9dUnusedPoints
                     && v9dOFAfter.signedNegVolCells == 0
                     && v9dOFAfter.pyramidErrors == 0
                     && v9dOFAfter.errorNonOrthFaces.size() == 0
                     && v9dOFAfter.zeroFaceCells == 0
                     && v9dOFAfter.centreFallbackCells == 0;

                    const bool v9dSkewImproved =
                        v9dOFAfter.highSkewFaces
                          < v9cOFBefore.highSkewFaces
                     && v9dOFAfter.maxSkew
                          <= v9cOFBefore.maxSkew
                           + v9dSkewTol;

                    Info
                        << "CFMITCH V9D RESULT:"
                        << " hardClean="
                        << (v9dHardClean ? "yes" : "no")
                        << " negVol="
                        << v9dNegVol.size()
                        << " badPyramids="
                        << v9dBadPyr.size()
                        << " openCells="
                        << v9dOpenCells.size()
                        << " unusedPoints="
                        << (v9dUnusedPoints ? "bad" : "ok")
                        << " nonOrthErrors="
                        << v9dOFAfter.errorNonOrthFaces.size()
                        << " skewGt4="
                        << v9cOFBefore.highSkewFaces
                        << "->"
                        << v9dOFAfter.highSkewFaces
                        << " predicted="
                        << v9cPredictedTotalGt4
                        << " maxSkew="
                        << v9cOFBefore.maxSkew
                        << "->"
                        << v9dOFAfter.maxSkew
                        << " faces="
                        << v9cFaceCountBefore
                        << "->"
                        << mesh_.faces().size()
                        << " pointsAfter="
                        << mesh_.points().size()
                        << " coordinatesMoved=no"
                        << endl;

                    if
                    (
                        !v9dHardClean
                     || !v9dSkewImproved
                    )
                    {
                        // The merge made the mesh worse: undo it and continue.
                        WarningIn("cartesianMeshGenerator::generateMesh()")
                            << "Periodic face merge rejected (hardClean="
                            << v9dHardClean << ", skewImproved="
                            << v9dSkewImproved << "); restoring the mesh"
                            << " from before the merge" << endl;

                        if( !v9dSnapshot.restore(mesh_) )
                        {
                            FatalErrorIn("cartesianMeshGenerator::generateMesh()")
                                << "Could not restore the mesh after a rejected"
                                << " periodic face merge" << exit(FatalError);
                        }
                    }

                    if
                    (
                        !auditFinalAddressing
                        (
                            "V9D_POST_MERGE"
                        )
                    )
                    {
                        FatalErrorIn
                        (
                            "CFMITCH V9D physical commit"
                        )
                            << "Invalid addressing after V9D merge"
                            << abort(FatalError);
                    }

                    Info
                        << "CFMITCH V9D ACCEPTED:"
                        << " components="
                        << v9dStoredComponents
                        << " removedFaces="
                        << v9dFacesToRemove
                        << " skewGt4="
                        << v9cOFBefore.highSkewFaces
                        << "->"
                        << v9dOFAfter.highSkewFaces
                        << " maxSkew="
                        << v9cOFBefore.maxSkew
                        << "->"
                        << v9dOFAfter.maxSkew
                        << endl;
                }
                else
                {
                    Info
                        << "CFMITCH V9D:"
                        << " no proven components to commit"
                        << endl;
                }
            }
        }
}


// ---------------------------------------------------------------------------
// Renumber (bandwidth) and apply renameBoundary, rebuilding and auditing
// owner/neighbour addressing after each.
// ---------------------------------------------------------------------------
void cartesianMeshGenerator::renumberAndRenameBoundaries()
{
    scopeTimer timer_("cartesianMeshGenerator::renumberAndRenameBoundaries");



        sectionTimer part_;
        part_.next("rename: audit");
        polyMeshGenModifier(mesh_).clearTopologyAddressing();

        if( !auditFinalAddressing("PRE_RENUMBER_REBUILT") )
        {
            FatalErrorIn
            (
                "cartesianMeshGenerator final addressing"
            )
                << "Invalid addressing before renumberMesh"
                << abort(FatalError);
        }


        part_.next("rename: renumber");
        renumberMesh();

        part_.next("rename: audit");
        polyMeshGenModifier(mesh_).clearTopologyAddressing();

        if( !auditFinalAddressing("POST_RENUMBER_REBUILT") )
        {
            FatalErrorIn
            (
                "cartesianMeshGenerator final addressing"
            )
                << "Invalid addressing after renumberMesh"
                << abort(FatalError);
        }

        part_.next("rename: checkPoints");
        // Compact any points orphaned by renumbering before validation.
        {
            mesh_.clearAddressingData();
            const bool unusedAfterRenumber =
                Pstream::parRun()
              ? polyMeshGenChecks::checkPoints(mesh_, false)
              : hasUnusedPoints(mesh_);
            if( unusedAfterRenumber )
            {
                Info << "Post-renumber cleanup: removing unused vertices" << endl;
                polyMeshGenModifier(mesh_).removeUnusedVertices();
                mesh_.clearAddressingData();
                const bool unusedAfterCleanup =
                    polyMeshGenChecks::checkPoints(mesh_, false);
                Info << "Post-renumber cleanup: unusedPoints bad->"
                     << (unusedAfterCleanup ? "bad" : "ok") << endl;
            }
            else
            {
                Info << "Post-renumber cleanup: no unused vertices found" << endl;
            }
        }

        part_.next("rename: validate");
        // Validate immediately after renumbering (for the log alone; the faces and cells were counted by the audit above)
        mesh_.clearAddressingData();
        if( diagnosticLog::verbose() )
        {
            labelHashSet negAfterRenumber;
            labelHashSet pyrAfterRenumber;
            polyMeshGenChecks::checkCellVolumes(mesh_, false, &negAfterRenumber);
            polyMeshGenChecks::checkFacePyramids(mesh_, false, -SMALL, &pyrAfterRenumber);
            Info << "Post-renumber validation: negVol=" << negAfterRenumber.size()
                 << " badPyramids=" << pyrAfterRenumber.size() << endl;

            CFMitchOFHardQuality postRenumberOF;
            evaluateOpenFOAMHardQuality
            (
                mesh_, postRenumberOF, false
            );
            printOpenFOAMCandidateQuality("POST_RENUMBER", postRenumberOF);
        }

        part_.next("rename: replaceBoundaries");
        replaceBoundaries();
        part_.next("rename: audit");


        // Boundary replacement may invalidate face-classification caches.
        polyMeshGenModifier(mesh_).clearTopologyAddressing();

        if( !auditFinalAddressing("POST_REPLACE_REBUILT") )
        {
            FatalErrorIn
            (
                "cartesianMeshGenerator final addressing"
            )
                << "Invalid addressing after replaceBoundaries"
                << abort(FatalError);
        }
}


// ---------------------------------------------------------------------------
// Final validity count after renaming; optional local rescue of negative
// cells introduced late (meshDict postBLRescue*).
// ---------------------------------------------------------------------------
void cartesianMeshGenerator::postRenameNegativeCellRescue()
{
    scopeTimer timer_("finalise: postRenameNegativeCellRescue");

        // FINAL DEBUG:
        // Validate mesh immediately after boundary replacement/renaming.
        // This tells us whether final checkMesh failures are already present
        // in-memory before mesh_.write(), or appear only after write/read.
        {
            labelHashSet finalNegCells;
            labelHashSet finalBadPyrFaces;

            polyMeshGenChecks::checkCellVolumes(mesh_, false, &finalNegCells);
            polyMeshGenChecks::checkFacePyramids
            (
                mesh_,
                false,
                -SMALL,
                &finalBadPyrFaces
            );


            Info << "FINAL internal validation after replaceBoundaries: "
                 << "negVol=" << finalNegCells.size()
                 << " badPyramids=" << finalBadPyrFaces.size()
                 << endl;


            //- MESHHISTORY logged here -- after BL and replaceBoundaries
            //- so it reflects true final mesh state.
            if( finalNegCells.size() > 0
             && (
                    meshHistory_ == MeshHistory::CleanNatural
                 || meshHistory_ == MeshHistory::CleanPromoted
                )
            )
            {
                Info << "MESHHISTORY: final validation found "
                     << finalNegCells.size()
                     << " negVol cells after BL/replaceBoundaries -- demoting "
                     << meshHistoryName(meshHistory_)
                     << " to DirtyRecoverable" << endl;
                meshHistory_ = MeshHistory::DirtyRecoverable;
            }
            Info << "MESHHISTORY meshHistory="
                 << meshHistoryName(meshHistory_)
                 << endl;

            // Write final negative-volume cell centres for spatial diagnostics.

            // Defect atlas: bad pyramid face centroids with full patch
            // attribution (direct + nearest boundary for internal faces).
            // Mirrors negVol dump strategy so both CSVs are joinable.


        }
}


// ---------------------------------------------------------------------------
// Report how much of each layered wall received its boundary layers.
// ---------------------------------------------------------------------------
void cartesianMeshGenerator::reportLayerCoverage()
{
    scopeTimer timer_("finalise: reportLayerCoverage");

        // BL effective coverage report
        if( blLayerScale_.size() > 0 )
        {
            const meshSurfaceEngine mse(mesh_);
            const labelList& bPoints = mse.boundaryPoints();
            const VRWGraph& pointFaces = mse.pointFaces();
            const labelList& facePatch = mse.boundaryFacePatches();
            const PtrList<boundaryPatch>& boundaries = mesh_.boundaries();

            labelList patchTotal(boundaries.size(), 0);
            labelList patchBL(boundaries.size(), 0);

            forAll(bPoints, bpI)
            {
                const bool hasBL =
                    bpI < label(blLayerScale_.size())
                 && blLayerScale_[bpI] >= 0.01;

                labelHashSet countedPatches;
                forAllRow(pointFaces, bpI, pfI)
                {
                    const label pI = facePatch[pointFaces(bpI, pfI)];
                    if( pI < 0 || pI >= label(boundaries.size()) ) continue;
                    if( countedPatches.found(pI) ) continue;
                    countedPatches.insert(pI);
                    ++patchTotal[pI];
                    if( hasBL ) ++patchBL[pI];
                }
            }

            Info << "BL effective coverage per patch:" << endl;
            forAll(boundaries, patchI)
            {
                const scalar pct =
                    patchTotal[patchI] > 0
                  ? 100.0 * patchBL[patchI] / patchTotal[patchI]
                  : 0.0;
                Info << "  " << boundaries[patchI].patchName()
                     << ": " << patchBL[patchI] << "/" << patchTotal[patchI]
                     << " (" << pct << "%)" << endl;
                runSummary::coverage
                (
                    boundaries[patchI].patchName(), patchBL[patchI], patchTotal[patchI]
                );
            }
        }


}


} // End namespace Foam
