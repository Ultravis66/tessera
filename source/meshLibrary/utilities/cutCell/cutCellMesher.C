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
    cutCellMesher: clip the cartesian mesh by the surface (see cutCellMesher.H)

    cut() at the end of this file calls the stages in order; each stage is a
    member function in its own file, included below (cutSurfaceData.H,
    cutDistanceField.H, cutClipCells.H, cutLinePoints.H, cutFaceSplits.H,
    cutCloseCells.H, cutEdgeCells.H, cutPlanesAndRepair.H, cutLayerFans.H,
    cutLayerColumns.H), and the data they hand on are the structs of
    cutCellStages.H: surfaceData (the surface and the queries on it), gridData
    (the grid being cut and its distance field), cutMeshData (the new mesh),
    cutLineData (the points put into the cut lines) and layerFanData.
\*---------------------------------------------------------------------------*/

#include <fstream>
#include "cutCellMesher.H"
#include "OSspecific.H"
#include "primitivePatch.H"
#include "PatchTools.H"
#include "meshOctree.H"
#include "triSurf.H"
#include "polyMeshGenModifier.H"
#include "polyMeshGenAddressing.H"
#include "threadBudget.H"
#include "scopeTimer.H"
#include "layerCellRows.H"
#include <chrono>
#include <array>
# ifdef USE_OMP
#include <omp.h>
# endif
#include "OStringStream.H"

#include <algorithm>
#include <cmath>
#include <functional>
#include <string>
#include <map>
#include <numeric>
#include <unordered_map>
#include <unordered_set>
#include <vector>

namespace Foam
{

namespace
{

#include "cutCellGeometry.H"

#include "cutCellRepair.H"

#include "cutCellWriteMesh.H"

} // End anonymous namespace


void cutCellMesher::assignPatches(polyMeshGen& mesh, const meshOctree& octree)
{
    const triSurf& surf = octree.surface();
    const label nInt = mesh.nInternalFaces();
    const faceListPMG& faces = mesh.faces();
    const labelList& own = mesh.owner();
    const pointFieldPMG& pts = mesh.points();
    const label nBnd = faces.size() - nInt;
    std::vector<point> P(pts.begin(), pts.end());
    std::vector<label> patchOf(nBnd, 0);
    # ifdef USE_OMP
    # pragma omp parallel for num_threads(threadBudget::requested()) schedule(dynamic, 256)
    # endif
    for( label k = 0; k < nBnd; ++k )
    {
        const face& f = faces[nInt + k];
        poly pf(f.begin(), f.end());
        vector a; point ctr;
        polyGeometry(pf, P, a, ctr);
        point nr; scalar d2; label tri, region;
        octree.findNearestSurfacePoint(nr, d2, tri, region, ctr);
        // (not found: region stays -1; the triangle label does not go negative)
        patchOf[k] = region >= 0 ? region : 0;
    }
    wordList patchNames(surf.patches().size());
    forAll(surf.patches(), pI) patchNames[pI] = surf.patches()[pI].name();
    VRWGraph bFaces;
    labelLongList bOwner, bPatch;
    for( label k = 0; k < nBnd; ++k )
    {
        labelLongList row;
        forAll(faces[nInt + k], i) row.append(faces[nInt + k][i]);
        bFaces.appendList(row);
        bOwner.append(own[nInt + k]);
        bPatch.append(patchOf[k]);
    }
    polyMeshGenModifier(mesh).replaceBoundary(patchNames, bFaces, bOwner, bPatch);
    polyMeshGenModifier(mesh).clearAll();
}


bool cutCellMesher::enabled(const dictionary& meshDict)
{
    if( offsetLayers(meshDict) ) return true;
    if( !meshDict.isDict("cutCell") ) return false;
    const dictionary& cutDict = meshDict.subDict("cutCell");
    return cutDict.lookupOrDefault<bool>("enabled", false);
}


bool cutCellMesher::offsetLayers(const dictionary& meshDict)
{
    if( !meshDict.isDict("boundaryLayers") ) return false;
    const dictionary& bl = meshDict.subDict("boundaryLayers");
    return bl.lookupOrDefault<word>("boundaryLayerArchitecture", "legacyEnhanced") == "offsetLayers";
}


scalar cutCellMesher::layerSpec::total() const
{
    if( n <= 0 || first <= 0 ) return 0;
    return mag(ratio - 1) < 1e-9 ? n*first : first*(std::pow(ratio, n) - 1)/(ratio - 1);
}


// schema-path: bl = /boundaryLayers
std::vector<cutCellMesher::layerSpec> cutCellMesher::readLayers
(
    const dictionary& meshDict,
    const triSurf& surf,
    const bool report
)
{
    std::vector<layerSpec> layers(surf.patches().size(), layerSpec());
    if( !meshDict.isDict("boundaryLayers") ) return std::vector<layerSpec>();
    const dictionary& bl = meshDict.subDict("boundaryLayers");

    layerSpec global;
    global.n = bl.lookupOrDefault<label>("nLayers", 0);
    global.ratio = bl.lookupOrDefault<scalar>("thicknessRatio", 1.2);
    global.first = bl.lookupOrDefault<scalar>("maxFirstLayerThickness", 0);
    global.target = bl.lookupOrDefault<scalar>("targetLayerThickness", 0);

    wordHashSet noLayers;
    for( const word& key : {word("excludedPatches"), word("terminationPatches")} )
        if( bl.found(key) )
        {
            const wordList names(bl.lookup(key));
            forAll(names, i) noLayers.insert(names[i]);
        }

    forAll(surf.patches(), pI)
    {
        const word name = surf.patches()[pI].name();
        layerSpec spec = global;
        if( bl.isDict("patchBoundaryLayers") )
        {
            const dictionary& pbl = bl.subDict("patchBoundaryLayers");
            if( pbl.isDict(name) )
            {
                const dictionary& d = pbl.subDict(name);
                spec.n = d.lookupOrDefault<label>("nLayers", spec.n);
                spec.ratio = d.lookupOrDefault<scalar>("thicknessRatio", spec.ratio);
                spec.first = d.lookupOrDefault<scalar>("maxFirstLayerThickness", spec.first);
                spec.target = d.lookupOrDefault<scalar>("targetLayerThickness", spec.target);
            }
        }
        if( noLayers.found(name) ) spec.n = 0;
        if( !std::isfinite(spec.target) || spec.target < 0 )
            FatalErrorInFunction
                << "targetLayerThickness must be finite and nonnegative on patch " << name
                << exit(FatalError);
        if( spec.n <= 0 ) spec.target = 0;
        layers[pI] = spec;
    }

    // ---- a total thickness asked for (targetLayerThickness, as in the sheet
    // methods): the stack of n layers is that thick. The columns of two
    // patches meet layer by layer, so the growth ratio is one number for all
    // layered patches; the first cell follows from it, patch by patch:
    //   - with a first cell height given (maxFirstLayerThickness) the ratio
    //     that reaches the thickness from that first cell in n layers is
    //     found per patch, and the largest of them is used: every first cell
    //     is then at or below the height given for its patch;
    //   - without one, thicknessRatio stays and gives the first cell.
    // Layered patches without a target keep their first cell and take the
    // common ratio.
    {
        bool anyTarget = false;
        scalar ratio = 0;
        for( const layerSpec& spec : layers )
        {
            if( spec.n <= 0 || spec.target <= 0 ) continue;
            anyTarget = true;
            scalar r = max(spec.ratio, scalar(1));
            if( spec.first > 0 )
                r = layerCellRows::patchSizing::growthRatio(spec.target, spec.n, spec.first);
            ratio = max(ratio, r);
        }
        if( anyTarget )
        {
            forAll(surf.patches(), pI)
            {
                layerSpec& spec = layers[pI];
                if( spec.n <= 0 ) continue;
                const scalar asked = spec.ratio;
                spec.ratio = ratio;
                if( spec.target > 0 )
                {
                    spec.first = mag(ratio - 1) < 1e-9
                        ? spec.target/spec.n
                        : spec.target*(ratio - 1)/(std::pow(ratio, spec.n) - 1);
                    if( report )
                        Info<< "Offset layers: patch " << surf.patches()[pI].name()
                            << ": total thickness " << spec.target << " asked: " << spec.n
                            << " layers at ratio " << ratio << " from a first cell of "
                            << spec.first << endl;
                }
                else if( report && mag(asked - ratio) > 1e-9 )
                    Info<< "Offset layers: patch " << surf.patches()[pI].name()
                        << " has no total thickness asked: it keeps its first cell " << spec.first
                        << " and takes the common ratio " << ratio << " (asked: " << asked << ")" << endl;
            }
        }
    }

    label nSame = -1; scalar ratioSame = 0;
    forAll(surf.patches(), pI)
    {
        const word name = surf.patches()[pI].name();
        layerSpec spec = layers[pI];
        if( spec.n > 0 && spec.first <= 0 )
        {
            if( report ) WarningInFunction
                << "offsetLayers: patch " << name << " asks for " << spec.n
                << " layers but has no maxFirstLayerThickness (the first cell height);"
                << " no layers there" << endl;
            spec.n = 0;
        }
        if( spec.n > 0 )
        {
            if( nSame < 0 ) { nSame = spec.n; ratioSame = spec.ratio; }
            else if( spec.n != nSame || mag(spec.ratio - ratioSame) > 1e-9 )
                FatalErrorInFunction
                    << "offsetLayers needs the same nLayers and thicknessRatio on every"
                    << " layered patch (the first cell height may differ): patch " << name
                    << " has " << spec.n << " layers at ratio " << spec.ratio
                    << ", another has " << nSame << " at " << ratioSame << exit(FatalError);
            if( report ) Info<< "Offset layers: patch " << name << ": " << spec.n << " layers, first cell "
                << spec.first << ", ratio " << spec.ratio << ", total thickness " << spec.total() << endl;
        }
        layers[pI] = spec;
    }
    if( nSame < 0 )
    {
        if( report ) Info<< "Offset layers: no patch asks for layers" << endl;
        layers.clear();
        return layers;
    }

    // A stack the domain cannot hold: 40 layers at ratio 1.3 from a first
    // cell of 5 mm are 600 m. The cut at the layers' outer edge then leaves
    // nothing, and the mesh came out with no cells in a fifth of a second,
    // without a word (what-if runs, 2026-11-28). The number of layers (one
    // number for all patches) is taken down until every stack is within a
    // quarter of the middle one of the surface's three extents (a pipe's
    // layers stay within half its radius) and within half the distance from
    // the layered walls' box to the domain's (a body in a box).
    {
        point lo(GREAT, GREAT, GREAT), hi(-GREAT, -GREAT, -GREAT);
        point wlo(lo), whi(hi);                 // the layered walls alone
        const pointField& sp = surf.points();
        forAll(sp, i) { lo = min(lo, sp[i]); hi = max(hi, sp[i]); }
        forAll(surf, t)
        {
            const label r = surf[t].region();
            if( r < 0 || r >= label(layers.size()) || layers[r].n <= 0 ) continue;
            for( label k = 0; k < 3; ++k ) { wlo = min(wlo, sp[surf[t][k]]); whi = max(whi, sp[surf[t][k]]); }
        }
        scalar ext[3] = {hi.x() - lo.x(), hi.y() - lo.y(), hi.z() - lo.z()};
        // (a body inside the domain: half the smallest distance from its
        // box to the domain's, where there is one)
        scalar gap = GREAT;
        for( direction d = 0; d < 3; ++d )
            for( const scalar g : {wlo[d] - lo[d], hi[d] - whi[d]} )
                if( g > 1e-6*ext[d] ) gap = min(gap, g);
        std::sort(ext, ext + 3);
        const scalar room = min(0.25*ext[1], 0.5*gap);
        label n = nSame;
        auto thickest = [&](const label nl)
        {
            scalar t = 0;
            for( layerSpec spec : layers )
                if( spec.n > 0 ) { spec.n = nl; t = max(t, spec.total()); }
            return t;
        };
        const scalar asked = thickest(nSame);
        while( n > 1 && thickest(n) > room ) --n;
        if( n < nSame )
        {
            for( layerSpec& spec : layers ) if( spec.n > 0 ) spec.n = n;
            if( report )
                Info<< "Offset layers: " << nSame << " layers at ratio " << ratioSame
                    << " make a stack of " << asked << ", more than the domain can hold (room for "
                    << room << ": a quarter of its middle extent, or half the distance from the layered"
                    << " walls to the domain's box): " << n << " layers are made, a stack of "
                    << thickest(n) << endl;
        }
    }
    return layers;
}


label cutCellMesher::offsetLayerCount(const dictionary& meshDict, const triSurf& surf, const word& patch)
{
    if( !offsetLayers(meshDict) ) return 0;
    const std::vector<layerSpec> layers = readLayers(meshDict, surf, false);
    forAll(surf.patches(), pI)
        if( surf.patches()[pI].name() == patch ) return pI < label(layers.size()) ? layers[pI].n : 0;
    return 0;
}


scalar cutCellMesher::offsetLayerThickness(const dictionary& meshDict, const triSurf& surf, const word& patch)
{
    if( !offsetLayers(meshDict) ) return 0;
    const std::vector<layerSpec> layers = readLayers(meshDict, surf, false);
    forAll(surf.patches(), pI)
        if( surf.patches()[pI].name() == patch )
            return (pI < label(layers.size()) && layers[pI].n > 0) ? layers[pI].total() : 0;
    return 0;
}


scalar cutCellMesher::offsetLayerGapShare(const dictionary& meshDict)
{
    if( !meshDict.isDict("boundaryLayers") ) return 0;
    return meshDict.subDict("boundaryLayers").lookupOrDefault<scalar>("maxGapFraction", 1.0/3.0);
}


// schema-path: bl = /boundaryLayers
void cutCellMesher::setSheetLayers(const dictionary& meshDict)
{
    const triSurf& surf = octree_.surface();
    sheetLayered_.assign(surf.patches().size(), 0);
    if( !meshDict.isDict("boundaryLayers") ) return;
    const dictionary& bl = meshDict.subDict("boundaryLayers");
    const label nGlobal = bl.lookupOrDefault<label>("nLayers", 0);
    wordHashSet noLayers;
    for( const word& key : {word("excludedPatches"), word("terminationPatches")} )
        if( bl.found(key) )
        {
            const wordList names(bl.lookup(key));
            forAll(names, i) noLayers.insert(names[i]);
        }
    forAll(surf.patches(), pI)
    {
        const word name = surf.patches()[pI].name();
        label n = nGlobal;
        if( bl.isDict("patchBoundaryLayers") )
        {
            const dictionary& pbl = bl.subDict("patchBoundaryLayers");
            if( pbl.isDict(name) ) n = pbl.subDict(name).lookupOrDefault<label>("nLayers", n);
        }
        sheetLayered_[pI] = n > 0 && !noLayers.found(name);
    }
}


void cutCellMesher::setOffsetLayers(const dictionary& meshDict)
{
    // Offset layers cut the outside of the stack. Preserve their existing
    // point-merge policy when the user has not requested edge recovery.
    if( !meshDict.subOrEmptyDict("cutCell").found("recoverSharpEdges") )
        recoverSharpEdges_ = false;
    layers_ = readLayers(meshDict, octree_.surface(), true);
    // schema-path: bl = /boundaryLayers
    const dictionary& bl = meshDict.subDict("boundaryLayers");
    layerGapShare_ = bl.lookupOrDefault<scalar>("maxGapFraction", 1.0/3.0);
    if( layerGapShare_ < 0 || layerGapShare_ >= 1 )
        FatalErrorInFunction << "boundaryLayers/maxGapFraction must be at least 0 and below 1 (it is "
            << layerGapShare_ << ")" << exit(FatalError);
    layerEdgeThickness_ = bl.lookupOrDefault<scalar>("knifeEdgeThickness", 0);
    layerEdgeThinFrom_ = bl.lookupOrDefault<scalar>("knifeEdgeThinFrom", 2);
    layerEdgeSlope_ = bl.lookupOrDefault<scalar>("knifeEdgeSlope", 0.5);
    layerRimClear_ = bl.lookupOrDefault<scalar>("rimClearCells", 1.75);
    if( layerRimClear_ < 0 )
        FatalErrorInFunction << "boundaryLayers/rimClearCells must not be negative (it is "
            << layerRimClear_ << ")" << exit(FatalError);
    layerEdgeAngleDeg_ = bl.lookupOrDefault<scalar>("knifeEdgeAngle", 70);
    layerEdgeFans_ = bl.lookupOrDefault<bool>("knifeEdgeFans", true);
    layerEdgeFansOblique_ = layerEdgeFans_ && bl.lookupOrDefault<bool>("knifeEdgeFansOblique", false);
    layerEdgeFansFrom_ = bl.lookupOrDefault<scalar>("knifeEdgeFansFrom", 1.2);
    layerFanSideFraction_ = bl.lookupOrDefault<scalar>("knifeEdgeFanSideFraction", 0.5);
    layerMaxSkewDeg_ = bl.lookupOrDefault<scalar>("maxLayerSkewAngle", 45);
    layerTallColumn_ = bl.lookupOrDefault<scalar>("tallLayerColumn", 3);
    layerMinColumnFraction_ = bl.lookupOrDefault<scalar>("minColumnAreaFraction", 0.1);
    layerOuterCellFraction_ = bl.lookupOrDefault<scalar>("minOuterCellFraction", 0.05);
    if( layerOuterCellFraction_ < 0 || layerOuterCellFraction_ > 0.5 )
        FatalErrorInFunction << "boundaryLayers/minOuterCellFraction must lie between 0 and 0.5 (it is "
            << layerOuterCellFraction_ << ")" << exit(FatalError);
    layerFootSweeps_ = bl.lookupOrDefault<label>("footSmoothingSweeps", 20);
    layerFootMaxTurn_ = bl.lookupOrDefault<scalar>("footSmoothingMaxTurn", 0.3);
    layerOpenFailedColumns_ = bl.lookupOrDefault<bool>("openFailedColumns", false);
    // (retreatClear: where the layers fail again next to a place they were thinned at, or a face without a
    // column stands lower than thinning to a tenth reaches, they are thinned to a fiftieth within three
    // quarters of a cell of the place, and the rounds go on until the wall check finds nothing off the
    // surface on or near the walls with layers. Those take more rounds than thinning to a tenth alone:
    // 6 by default with it, 2 without it as before.)
    layerRetreatClear() = bl.lookupOrDefault<bool>("retreatClear", true);
    layerRetreatSlope() = layerEdgeSlope_;
    layerRetreatRounds() = bl.lookupOrDefault<label>("retreatFromFailedColumns", layerRetreatClear() ? 6 : 2);
    if( layerRetreatRounds() < 0 || layerRetreatRounds() > 12 )
        FatalErrorInFunction << "boundaryLayers/retreatFromFailedColumns must lie between 0 and 12 (it is "
            << layerRetreatRounds() << ")" << exit(FatalError);
    layerRetreatRefine() = bl.lookupOrDefault<bool>("retreatRefinement", true);
    layerCapByPoints_ = bl.lookupOrDefault<bool>("outerEdgeFacesByPoints", true);
    // (also with the fans in blocks, except right beside a block: see cutLayerColumns.H)
    layerJoinFailedColumns_ = bl.lookupOrDefault<bool>("joinFailedColumns", true);
    layerJunctionCells_ = bl.lookupOrDefault<bool>("junctionCells", true);
    layerCornerCells_ = bl.lookupOrDefault<bool>("cornerCells", true);
    layerConcaveEdges_ = bl.lookupOrDefault<bool>("followConcaveEdges", true);
    layerConcaveAngleDeg_ = bl.lookupOrDefault<scalar>("concaveEdgeAngle", 60);
    layerSeamReach_ = bl.lookupOrDefault<scalar>("concaveSeamReach", 0.3);
}


// schema-path: settings = /cutCell
cutCellMesher::cutCellMesher
(
    polyMeshGen& mesh,
    const meshOctree& octree,
    const dictionary& settings
)
:
    mesh_(mesh),
    octree_(octree),
    snapFraction_(settings.lookupOrDefault<scalar>("snapFraction", 0.2)),
    repair_(readRepair(settings)),
    splitAtJunctions_(settings.lookupOrDefault<bool>("splitAtPatchJunctions", true)),
    exactFlatBoundaries_(settings.lookupOrDefault<bool>("exactFlatBoundaries", true)),
    cutThinParts_(settings.lookupOrDefault<bool>("cutThinParts", false)),
    recoverSharpEdges_(settings.lookupOrDefault<bool>("recoverSharpEdges", true)),
    keepDisconnectedRegions_(settings.lookupOrDefault<bool>("keepDisconnectedRegions", false)),
    layerGapShare_(1.0/3.0),
    layerEdgeThickness_(0),
    layerEdgeThinFrom_(2),
    layerEdgeSlope_(0.5),
    layerEdgeAngleDeg_(70),
    layerRimClear_(1.75),
    layerEdgeFans_(false),
    layerEdgeFansOblique_(false),
    layerEdgeFansFrom_(1.2),
    layerMaxSkewDeg_(45),
    layerTallColumn_(3),
    layerMinColumnFraction_(0.1)
{}


// schema-path: settings = /cutCell
cutCellMesher::repairSettings cutCellMesher::readRepair(const dictionary& settings)
{
    repairSettings rs
    {
        settings.lookupOrDefault<scalar>("repairMaxSkewness", 3.5),
        settings.lookupOrDefault<scalar>("repairMaxNonOrtho", 80),
        settings.lookupOrDefault<scalar>("dropFraction", 0.1),
        settings.lookupOrDefault<scalar>("absorbFraction", 0.25),
        settings.lookupOrDefault<scalar>("absorbInvalidFraction", 1.0),
        settings.lookupOrDefault<scalar>("repairMaxAspectRatio", 900),
        settings.lookupOrDefault<label>("repairRounds", 30),
        settings.lookupOrDefault<bool>("repairMoves", true),
        settings.lookupOrDefault<bool>("repairGroupMerges", true),
        true,
        settings.lookupOrDefault<scalar>("minCellVolumeFraction", 0.0),
        {}
    };
    rs.maxWallRepairDistance = settings.lookupOrDefault<scalar>("maxWallRepairDistance", 0);
    if( !std::isfinite(rs.maxWallRepairDistance) || rs.maxWallRepairDistance < 0 )
        FatalErrorInFunction << "maxWallRepairDistance must be finite and non-negative"
            << exit(FatalError);
    return rs;
}


#include "cutCellFinalRepair.H"


#include "cutCellPlaneClip.H"


// ---- the stages of cut() and the data they hand on
#include "cutCellStages.H"

cutCellMesher::gridData::gridData(polyMeshGen& mesh)
:
    points(polyMeshGenModifier(mesh).pointsAccess()),
    faces(mesh.faces()),
    cells(mesh.cells()),
    own(mesh.owner()),
    nPoints(points.size()),
    nFaces(faces.size()),
    nCells(cells.size())
{}

#include "cutSurfaceData.H"
#include "cutDistanceField.H"
#include "cutClipCells.H"
#include "cutLinePoints.H"
#include "cutFaceSplits.H"
#include "cutCloseCells.H"
#include "cutEdgeCells.H"
#include "cutPlanesAndRepair.H"
#include "cutLayerFans.H"
#include "cutLayerColumns.H"


std::vector<cutCellMesher::layerRetreat>& cutCellMesher::failedLayerSpots()
{
    static std::vector<layerRetreat> spots;
    return spots;
}

std::vector<cutCellMesher::layerRetreat>& cutCellMesher::layerRetreatSpots()
{
    static std::vector<layerRetreat> spots;
    return spots;
}

std::vector<cutCellMesher::layerRetreat>& cutCellMesher::layerRefineSpots()
{
    static std::vector<layerRetreat> spots;
    return spots;
}

std::vector<std::pair<point, point>>& cutCellMesher::lastKnifeEdges()
{
    static std::vector<std::pair<point, point>> edges;
    return edges;
}

bool& cutCellMesher::layerRetreatRefine()
{
    static bool refine = true;
    return refine;
}

bool& cutCellMesher::layerRetreatClear()
{
    static bool clear = true;
    return clear;
}

scalar& cutCellMesher::layerRetreatSlope()
{
    static scalar slope = 0.5;
    return slope;
}

label& cutCellMesher::layerRetreatRounds()
{
    static label rounds = 1;
    return rounds;
}

label& cutCellMesher::layerRetreatLeft()
{
    static label left = 0;
    return left;
}

label& cutCellMesher::layerRetreatKeepRounds()
{
    static label n = -1;
    return n;
}

std::pair<label, scalar>& cutCellMesher::lastWallCheck()
{
    static std::pair<label, scalar> check(0, 0);
    return check;
}

bool& cutCellMesher::layerRetreatUndone()
{
    static bool undone = false;
    return undone;
}

List<bool>& cutCellMesher::lastCutRegions()
{
    static List<bool> regions;
    return regions;
}

wordList& cutCellMesher::lastPatchesPastBoundary()
{
    static wordList names;
    return names;
}

label cutCellMesher::nextLayerRetreat()
{
    // A place is taken unless the layers are at their thinnest there already
    // (a lump of the tenth of the asked thickness they keep: nothing more to
    // gain), or a place taken before lies within half the lump's own height.
    // (The rule was "within half the height of either", and then "a lump
    // under a fifth of the asked thickness": on a propeller a face without a
    // column 0.8 mm high, 3 mm from a place first noted with 2.5 mm and on
    // the slope of its thinning, was passed over both times and its lump
    // stayed.)
    //
    // Thinning is not the answer everywhere. At a sharp convex edge the
    // layers keep half a cell (thinner, the grid cuts the edge off), so
    // where they are that thin already the next mesh comes out as this one
    // did: the same face without a column, the same cell absorbed, the same
    // lump half a cell high. The cells are too coarse for the edge there,
    // and the caller refines them one level instead (layerRefineSpots), as
    // the quality loop does at a skewed face: the lump can then be half as
    // high at most, and the cut meets the edge with other cells. (Rotor 37,
    // layers on every wall, a leading edge 0.14 mm thick in cells of
    // 0.25 mm: two places 0.125 mm off the wall left after two rounds of
    // thinning, none above 0.063 mm with the cells refined there.)
    // A place that fails again although the layers were thinned towards it
    // is refined as well, but only while a round is left after that one:
    // finer cells meet the wall anew, and what fails in them for the first
    // time needs a round of thinning. (The same mesh, a trailing edge
    // 0.27 mm thick in cells of 1 mm where it runs into the hub at a
    // periodic side: refined in the last round, new faces without a column
    // stood 0.43 mm off, where the lump had been 0.27 mm.)
    //
    // A round that made the wall worse is taken back. Thinning removes
    // lumps where the surface is what the mesher takes it for; where it is
    // not, thinning can do the opposite. (A sphere that sticks out through a
    // flat boundary of the domain, the two surfaces crossing each other
    // untrimmed: the layers' offset closed the ring where they cross, and the
    // hollow the surface sign leaves inside the sphere was a region of its
    // own, removed. With the layers thinned to nothing at that ring the flow
    // region ran into the hollow and into a shell round the sphere's far
    // side: 68 faces off the wall by up to 19 mm became 1454 by up to 75 mm
    // after one round and 1796 by up to 109 mm after three, the sphere
    // meshed inside, on a mesh that passes the mesh check.) So what the wall
    // check found on the first mesh after a round is compared with what it
    // found on the mesh the round started from: over three times the faces
    // off a wall with layers, and 20 more, with the farthest wall point over
    // twice as far off the surface, and the round is undone. Its places are
    // dropped, the caller drops its refinement, no further round is tried,
    // and the mesh is made once more as it was. (Every other case with
    // rounds so far had fewer such faces after a round, or about as many
    // with the farthest point no farther.)
    //
    // Thinning is not the answer everywhere either, and a lump that stays is
    // the fault this retreat is for (boundaryLayers/retreatClear, the
    // default). Where a place fails within the reach of a place thinned in a
    // round before (its own radius and a cell), the layers are thinned to a
    // fiftieth at the new place: within three quarters of a cell of it,
    // growing by knifeEdgeSlope beyond. So the layers give way where the
    // failures are, a cell or so at a time, not in a growing disc round the
    // first place. A face without a column or an absorbed column lower than
    // the layers thinned to a tenth is thinned to a fiftieth at once (its lump
    // is as high as the layers there: a tenth cannot lower it); a lump of the
    // wall check that low is thinned to a tenth first. What still fails there
    // leaves a lump of a fiftieth of the layers. Not none: without layers the
    // cut meets the wall itself, and along a junction with a wall without
    // layers and at sharp edges the cut alone stands off the surface by up to
    // a cell, where the layers' columns stand on it. Every face without a
    // column and every column absorbed by the final repair counts, however
    // low; of the wall check's faces those off the surface by a twentieth of
    // their size and of the layers' thickness, also on a patch without layers
    // next to a wall with them (noted at the nearest point of the layered
    // wall); the first two are handled first. Where the wall check finds a
    // lump as high as before at a place the layers were thinned at, the
    // layers do not put the wall there (the cut does: a seam, a corner the
    // grid cuts off): they are given back there and the place is remembered.
    // Where it finds a lump higher than the layers themselves that the mesh
    // before did not have, within the reach of places the last round thinned
    // the layers at towards lower lumps, that thinning made it (the cut does
    // not follow the layers into so narrow a dip): those places are given
    // back and remembered too, and none within its reach is thinned at again.
    // The rounds stop when the wall check finds nothing or a round changed
    // nothing (the same places noted after it as before), and if the last mesh
    // is worse than one before (more faces off the surface farther than the
    // layers are thick, or as many and more faces off the surface, or as many
    // and the farthest point farther), the best is made once more. (The first
    // ways took the layers away, none at all, in a radius from the lump's
    // height, growing by doubling or by a cell, every failure on the slope
    // counted for the place: on twelve meshes of a sphere cap or a bar
    // through a curved far field, stacks of 12 layers two to three cells
    // thick, every lump went, and with them up to nine tenths of the layers,
    // round the ring where the body meets the far field. Taken away three
    // quarters of a cell round each failure, the ring then stood off the
    // surface where the cut alone met it, up to 23 mm on cells of 45 mm, and
    // the rounds went on after a clean mesh.)
    static label roundsDone = 0;
    static bool afterRound = false;                             // the mesh just made is the first after a round
    static std::vector<layerRetreat> spotsBeforeRound;          // layerRetreatSpots() before that round
    static std::pair<label, scalar> checkBeforeRound(0, 0);     // lastWallCheck() of the mesh that round started from
    std::vector<layerRetreat>& failed = failedLayerSpots();
    std::vector<layerRetreat>& spots = layerRetreatSpots();
    std::vector<layerRetreat>& refine = layerRefineSpots();
    refine.clear();
    const bool clearing = layerRetreatClear();
    const std::pair<label, scalar> check = lastWallCheck();
    layerRetreatUndone() = false;
    layerRetreatKeepRounds() = -1;
    // (retreatClear) the best mesh of the rounds, and whether it is being made once more. The best has the
    // fewest faces of the wall check off the surface farther than the layers are thick (no failure of the
    // layers leaves such a lump: see below), then the fewest faces off the surface on or near the walls with
    // layers, then the nearest farthest point.
    static std::vector<layerRetreat> bestSpots;
    static std::pair<label, scalar> bestCheck(-1, 0);
    static label bestRound = -1, bestHigh = -1;
    static bool remaking = false, remade = false;
    label nHigh = 0;
    for( const layerRetreat& f : failed ) if( f.src == 0 && f.full > 0 && f.depth > 1.25*f.full ) ++nHigh;
    auto worseThanBest = [&]() -> bool
    {
        return nHigh != bestHigh ? nHigh > bestHigh
             : check.first != bestCheck.first ? check.first > bestCheck.first : check.second > bestCheck.second;
    };
    // (retreatClear) what the places noted on a mesh add up to: where they are the same after a round as
    // before it, the round changed nothing on the walls, and the next would do no more. (Rotor 37 with
    // layers on every wall: faces without a column a fiftieth of the layers high at a leading edge in cells
    // of 0.125 mm, each thinned towards once more in every round, and the last three rounds made the same
    // mesh.)
    static label nFailedBeforeRound = -1;
    static scalar sumBeforeRound = 0;
    scalar sumNow = 0;
    for( const layerRetreat& f : failed ) sumNow += f.depth + mag(f.at);
    const label nFailedNow = label(failed.size());
    bool unchanged = false;
    if( afterRound )
    {
        afterRound = false;
        unchanged = clearing && nFailedNow == nFailedBeforeRound && check == checkBeforeRound
                 && mag(sumNow - sumBeforeRound) <= 1e-9*max(mag(sumNow), VSMALL);
        // (with retreatClear the wall check counts every face off the surface near the layers, and a round
        // that takes layers away can leave as many as it removes: only far more counts as worse)
        const bool worse = clearing
            ? check.first > 5*checkBeforeRound.first + 200 && check.second > 2*checkBeforeRound.second
            : check.first > 3*checkBeforeRound.first + 20 && check.second > 2*checkBeforeRound.second;
        if( worse )
        {
            Info<< "Offset layers: thinning the layers made the wall worse: " << check.first << " faces stand off "
                << (clearing ? "the surface on or near walls with layers" : "a wall with layers by more than 0.15 of the layers' thickness")
                << " and the farthest wall point " << check.second
                << " m off the surface, where it was " << checkBeforeRound.first << " faces and " << checkBeforeRound.second
                << " m before that round. The round is taken back: the mesh is made once more as it was, and the layers"
                << " stay as they are where they could not be kept (the surface is not what the mesher takes it for"
                << " there: surfaces that cross each other untrimmed do this)" << endl;
            spots = spotsBeforeRound;
            failed.clear();
            roundsDone = layerRetreatRounds();
            layerRetreatUndone() = true;
            return 1;
        }
    }
    if( clearing && remaking )
    {
        // the best mesh made once more: no further round
        remaking = false;
        remade = true;
        roundsDone = layerRetreatRounds();
    }
    else if( clearing && check.first >= 0 )
    {
        if( bestCheck.first < 0 || (!worseThanBest() && (nHigh != bestHigh || check != bestCheck)) )
        {
            bestCheck = check;
            bestHigh = nHigh;
            bestSpots = spots;
            bestRound = roundsDone;
        }
        if( check.first == 0 )
        {
            if( roundsDone > 0 )
                Info<< "Offset layers: nothing stands off the surface on or near the walls with layers any more" << endl;
            failed.clear();
            layerRetreatLeft() = 0;
            return 0;
        }
    }
    const std::vector<std::pair<point, point>>& edges = lastKnifeEdges();
    auto atSharpEdge = [&](const point& x, const scalar tol) -> bool
    {
        for( const auto& e : edges )
        {
            const vector ab = e.second - e.first;
            const scalar u = max(scalar(0), min(scalar(1), ((x - e.first) & ab)/max(ab & ab, VSMALL)));
            if( magSqr(x - (e.first + u*ab)) < tol*tol ) return true;
        }
        return false;
    };
    const bool dbg = std::getenv("CFMESH_ABSORB_DEBUG");
    const bool roundLeft = roundsDone < layerRetreatRounds() && !unchanged;
    if( unchanged )
        Info<< "Offset layers: the last round changed nothing on the walls (the same places as on the mesh before it):"
            << " no further round (boundaryLayers/retreatClear)" << endl;
    const size_t nBefore = spots.size();
    const std::vector<layerRetreat> before(spots);
    std::vector<layerRetreat> left;
    label nNew = 0, nCleared = 0, nInside = 0, nBack = 0, nWorse = 0, nByMade = 0;
    // (retreatClear) the places of a round before where the wall check finds a lump as high as before
    // although the layers were taken away there, or thinned to a tenth: not the layers' doing. They are
    // given back, and remembered (the places where a lump is known not to be the layers').
    static std::vector<layerRetreat> notTheLayers;
    // (retreatClear) the lumps of the wall check on the mesh before this one that stood higher than the
    // layers asked for there, and those of this mesh; and the lumps found to be made by the thinning, of the
    // meshes before this one and of this one
    static std::vector<layerRetreat> highBefore, madeLumps;
    std::vector<layerRetreat> highNow, madeNow;
    std::vector<char> futile(nBefore, 0);
    if( clearing )
        std::stable_sort(failed.begin(), failed.end(),
                         [](const layerRetreat& a, const layerRetreat& b) { return (a.src != 0) > (b.src != 0); });
    std::vector<char> done(failed.size(), 0);
    if( clearing )
        for( size_t k = 0; k < failed.size(); ++k )
        {
            const layerRetreat& f = failed[k];
            // A lump of the wall check higher than the layers asked for there is not the layers failing:
            // a face without a column stands as high as the layers at most. Where the mesh before had no
            // such lump, and it stands within the reach of places the last round thinned the layers at
            // towards lumps under half its height, that thinning made it: the cut cannot follow the
            // layers' outer edge into so narrow a dip. Those places are given back, and remembered as
            // places not to thin at, and no place is thinned at within reach of the lump from then on.
            // Where such a lump stays, every place within its reach is given back, of whichever round.
            // (Rotor 37 with layers on every wall, 0.45 mm thick in cells of 1 mm: thinned to a tenth
            // towards three lumps of the wall check 0.03 mm high where the blade runs towards the hub,
            // the next mesh stood 0.94 mm off the surface there, and kept that lump through five more
            // rounds, 0.29 mm before the strict wall check.)
            if( f.src == 0 && f.full > 0 && f.depth > 1.25*f.full )
            {
                highNow.push_back(f);
                const scalar hf = f.h > 0 ? f.h : f.depth;
                auto near = [&](const layerRetreat& b) { return mag(b.at - f.at) < max(0.5*max(b.depth, f.depth), max(b.h, hf)); };
                bool known = false, madeBefore = false;
                for( const layerRetreat& b : highBefore ) if( near(b) ) { known = true; break; }
                for( const layerRetreat& b : madeLumps ) if( near(b) ) { madeBefore = true; break; }
                bool made = false;
                for( size_t i = 0; i < nBefore && (!known || madeBefore); ++i )
                {
                    const layerRetreat& s = spots[i];
                    if( s.round < 0 || s.depth >= 0.5*f.depth || (!madeBefore && s.round != roundsDone - 1) ) continue;
                    // (how far its thinning reaches: its own radius, the slope back to the full layers, half a cell)
                    const scalar T0 = s.full > 0 ? s.full : f.full;
                    const scalar reach = (s.clear > 0 ? s.clear : s.depth) + 0.98*T0/max(layerRetreatSlope(), scalar(0.05))
                                       + 0.5*max(s.h, hf);
                    if( mag(s.at - f.at) < reach ) { futile[i] = 1; made = true; }
                }
                if( made )
                {
                    done[k] = 1;
                    ++nWorse;
                    madeNow.push_back(f);
                    if( dbg ) Info<< "RETREAT made by thinning " << f.at << " depth " << f.depth << " full " << f.full
                                  << (madeBefore ? " (again)" : "") << endl;
                    continue;
                }
            }
            for( const layerRetreat& n : notTheLayers )
                if( mag(n.at - f.at) < n.clear ) { done[k] = 1; break; }
            if( f.src == 0 )
            {
                const scalar hf = f.h > 0 ? f.h : f.depth;
                for( size_t i = 0; i < nBefore && !done[k]; ++i )
                {
                    const layerRetreat& s = spots[i];
                    const scalar dist = mag(s.at - f.at);
                    const scalar h = max(s.h, hf);
                    const bool atPlace = s.clear > 0 ? dist < s.clear - 0.25*h
                                       : s.full > 0 && s.depth > 0.2*s.full && dist < max(0.5*s.depth, 0.5*h);
                    if( atPlace && f.depth > 0.5*s.depth ) { futile[i] = 1; done[k] = 1; }
                }
            }
            if( done[k] )
            {
                ++nInside;
                if( dbg ) Info<< "RETREAT not the layers " << f.at << " depth " << f.depth << " full " << f.full << endl;
            }
        }
    madeLumps.insert(madeLumps.end(), madeNow.begin(), madeNow.end());
    for( size_t k = 0; k < failed.size(); ++k )
    {
        if( done[k] ) continue;
        const layerRetreat& f = failed[k];
        if( !clearing && f.full > 0 && f.depth <= 0.15*f.full )
        {
            if( dbg ) Info<< "RETREAT floor " << f.at << " depth " << f.depth << " full " << f.full << endl;
            continue;
        }
        const scalar hf = f.h > 0 ? f.h : f.depth;
        // thinned towards already when this mesh was made / taken in this round; and (retreatClear) the
        // nearest place of a round before whose thinning or taking away reaches this one (its own reach
        // and a cell), and whether a place found not to be the layers' doing does
        bool had = false, have = false, nearNot = false;
        label zone = -1; scalar zoneDist = GREAT;
        for( size_t i = 0; i < spots.size(); ++i )
        {
            const layerRetreat& s = spots[i];
            const scalar dist = mag(s.at - f.at);
            if( dist < 0.5*f.depth ) { (i < nBefore ? had : have) = true; }
            if( !clearing ) continue;
            if( i >= nBefore )
            {
                if( s.clear > 0 ? dist < s.clear : dist < 0.5*max(s.depth, f.depth) ) have = true;
                continue;
            }
            if( dist >= max(s.clear, min(s.depth, s.full > 0 ? s.full : s.depth)) + max(s.h, hf) ) continue;
            if( futile[i] ) nearNot = true;
            else if( dist < zoneDist ) { zone = label(i); zoneDist = dist; }
        }
        const bool thinnest = f.h > 0 && f.depth <= 0.6*f.h && atSharpEdge(f.at, f.depth + f.h);
        // (retreatClear) a face without a column or a column absorbed, lower than the layers thinned to a tenth:
        // its lump is as high as the layers there, and thinning to a tenth cannot lower it. Not a lump of the wall
        // check: that one is as high as whatever puts the wall there, and thinning to a tenth lowers it with the
        // layers. (On a swept wing's knife trailing edge, 15 layers 75 mm thick in cells of 7.8 mm, two lumps of
        // the wall check 3.8 mm high thinned to a fiftieth at once left the wall standing 2.7 mm beyond the edge,
        // where thinning them to a tenth had left nothing off the surface.)
        const bool low = clearing && f.src != 0 && f.full > 0 && f.depth <= 0.15*f.full;
        // (retreatClear) no place where the thinning would reach a lump that thinning made (see above)
        if( clearing && !have && !madeLumps.empty() )
        {
            const scalar reachNew = max(0.75*hf, f.depth) + 0.98*(f.full > 0 ? f.full : f.depth)/max(layerRetreatSlope(), scalar(0.05))
                                  + 0.5*hf;
            bool nearMade = false;
            for( const layerRetreat& m : madeLumps ) if( mag(m.at - f.at) < reachNew ) { nearMade = true; break; }
            if( nearMade )
            {
                ++nByMade;
                if( dbg ) Info<< "RETREAT by a lump made by thinning " << f.at << " depth " << f.depth << " full " << f.full << " src " << f.src << endl;
                continue;
            }
        }
        const bool blocked = clearing && !have && f.src == 0 && nearNot && zone < 0;
        const bool takeAway = clearing && !have && !blocked && (zone >= 0 || (!thinnest && (low || had)));
        if( dbg )
            Info<< "RETREAT " << (clearing && have ? "have " : takeAway ? "take " : blocked ? "by-not-layers " : had ? "again " : have ? "have " : "new ")
                << f.at << " depth " << f.depth << " full " << f.full << " h " << f.h << " src " << f.src
                << (thinnest ? " (as thin as the cells allow)" : "") << (low ? " (low)" : "")
                << (zone >= 0 ? " place at " + Foam::name(zoneDist) + " taken away " + Foam::name(spots[zone].clear) : std::string()).c_str()
                << endl;
        bool taken = false;
        if( clearing && have ) taken = true;
        else if( blocked )
        {
            ++nInside;
            continue;
        }
        else if( takeAway )
        {
            // thinned to a fiftieth within three quarters of a cell of the place that failed
            if( roundLeft )
            {
                layerRetreat c = f;
                c.h = hf;
                c.clear = 0.75*hf;
                c.round = roundsDone;
                spots.push_back(c);
                ++nCleared;
                taken = true;
            }
        }
        else
        {
            if( (thinnest || (!clearing && had && roundsDone + 1 < layerRetreatRounds())) && layerRetreatRefine() && f.h > 0 && roundLeft )
            {
                bool near = false;
                for( const layerRetreat& r : refine ) if( mag(r.at - f.at) < 2*max(r.h, f.h) ) { near = true; break; }
                if( !near ) refine.push_back(f);
                taken = true;
            }
            if( !had && !have )
            {
                if( roundLeft ) { layerRetreat c = f; c.round = roundsDone; spots.push_back(c); ++nNew; taken = true; }
            }
            else if( have ) taken = true;
        }
        if( !taken )
        {
            bool near = false;
            for( const layerRetreat& l : left ) if( mag(l.at - f.at) < max(f.depth, l.depth) ) { near = true; break; }
            if( !near ) left.push_back(f);
        }
    }
    failed.clear();
    // (retreatClear) given back where taking the layers away or thinning them did not move the wall
    if( clearing && roundLeft )
    {
        std::vector<layerRetreat> kept;
        kept.reserve(spots.size());
        for( size_t i = 0; i < spots.size(); ++i )
        {
            if( i < nBefore && futile[i] )
            {
                layerRetreat n = spots[i];
                const scalar hh = n.h > 0 ? n.h : n.depth;
                n.clear = max(n.clear, max(0.5*n.depth, 0.5*hh)) + 0.25*hh;
                notTheLayers.push_back(n);
                ++nBack;
            }
            else kept.push_back(spots[i]);
        }
        spots.swap(kept);
    }
    if( clearing ) highBefore.swap(highNow);
    layerRetreatLeft() = unchanged ? 0 : label(left.size());
    if( nWorse )
        Info<< "Offset layers: " << nWorse << " faces of this mesh stand off the surface farther than the layers are thick,"
            << " where the mesh before the thinning had no such lump, next to places the layers were thinned at: that"
            << " thinning made them (the cut cannot follow the layers into so narrow a dip). The layers are given back"
            << " at those places, and not thinned within reach of such a lump again (boundaryLayers/retreatClear)" << endl;
    if( nByMade )
        Info<< "Offset layers: " << nByMade << " faces of this mesh stand off the surface within reach of a lump that"
            << " thinning the layers made: the layers are not thinned towards them (boundaryLayers/retreatClear)" << endl;
    if( nInside )
        Info<< "Offset layers: " << nInside << " faces of this mesh stand off the surface as far as before where the layers"
            << " were taken away or thinned to a tenth: the layers do not put the wall there (the cut alone does)" << endl;
    if( nBack )
        Info<< "Offset layers: the layers are given back at " << nBack << " places where taking them away or thinning them"
            << " did not move the wall (boundaryLayers/retreatClear)" << endl;
    if( nCleared )
        Info<< "Offset layers: at " << nCleared << " places the layers failed next to a place where they had been thinned or"
            << " taken away, or the lump is lower than thinning to a tenth reaches: they are thinned to a fiftieth there,"
            << " within three quarters of a cell of the place (boundaryLayers/retreatClear no only thins them to a tenth)" << endl;
    if( nNew || nCleared || nBack || !refine.empty() )
    {
        ++roundsDone;
        afterRound = true;
        spotsBeforeRound = before;
        checkBeforeRound = check;
        nFailedBeforeRound = nFailedNow;
        sumBeforeRound = sumNow;
    }
    else if( clearing && !remade && bestRound >= 0 && bestRound != roundsDone && check.first >= 0 && worseThanBest() )
    {
        Info<< "Offset layers: the mesh of round " << bestRound << " was the best (" << bestCheck.first << " faces off the"
            << " surface on or near the walls with layers, " << bestHigh << " of them farther than the layers are thick,"
            << " the farthest " << bestCheck.second << " m), this one has " << check.first << " (" << nHigh << ", "
            << check.second << " m): that mesh is made once more" << endl;
        spots = bestSpots;
        layerRetreatKeepRounds() = bestRound;
        layerRetreatUndone() = true;
        remaking = true;
        return 1;
    }
    return nNew + nCleared + nBack + label(refine.size());
}

void cutCellMesher::cut(const bool physicalCoordinates)
{
    failedLayerSpots().clear();
    lastKnifeEdges().clear();
    lastWallCheck() = std::pair<label, scalar>(-1, 0);
    lastPatchesPastBoundary().clear();
    if( Pstream::parRun() )
        FatalErrorInFunction
            << "cut cells run in serial (OpenMP) only; run cartesianMesh without mpirun"
            << exit(FatalError);

    // the data the stages hand on to each other (cutCellStages.H)
    surfaceData surface(*this);
    gridData grid(mesh_);
    cutMeshData cutMesh;
    cutLineData cutLines(surface, grid, cutMesh);

    // (CFMESH_TIMINGS=1 lists the time of each part of the cut)
    sectionTimer cutPart_;
    cutPart_.next("cut cells: surface data");
    cutSurfaceData(surface, grid);
    lastCutRegions() = surface.cutRegion;

    cutPart_.next("cut cells: distance field");
    cutDistanceField(surface, grid);
    surface.findRegionsPastBoundary();
    {
        DynamicList<word> past;
        forAll(surface.pastRegion, r)
            if( surface.pastRegion[r] ) past.append(surface.surf.patches()[r].name());
        lastPatchesPastBoundary() = past;
    }

    cutPart_.next("cut cells: clip cells");
    cutClipCells(surface, grid, cutMesh);
    cutPart_.next("cut cells: line points");
    cutLinePoints(surface, grid, cutMesh, cutLines);
    // (the face splits, cutFaceSplits.H, are member functions of cutLineData
    // that the closing of the cells calls)
    cutPart_.next("cut cells: close cells");
    cutCloseCells(grid, cutMesh, cutLines);
    cutPart_.next("cut cells: edge cells");
    cutEdgeCells(cutLines, cutMesh);

    cutPart_.next("cut cells: planes and repair");
    cutPlanesAndRepair(surface, grid, cutMesh, cutLines, physicalCoordinates);
    cutPart_.next("cut cells: layer columns");

    // ---- offset layers: every face on the layers' outer edge is extruded
    // back to the wall and split. Each of its points is sent to its nearest
    // point on the layered walls (its "hair"); the face and its image are
    // the two ends of a column of layer cells. The cut mesh is not changed:
    // its boundary face becomes the internal face under the column.
    const bool offsetLayers = surface.offsetLayers;
    if( offsetLayers )
    {
        // (the cells of the cut; the columns' cells follow them)
        const label nCutCells = cutMesh.nNewCells;
        cutLayerColumns(surface, cutMesh);

        // ---- the small cells outside the layers. Where the layers' outer
        // edge crosses a grid cell near a corner, the cut leaves a
        // tetrahedron (or a wedge along an edge) of a hundredth to a
        // thousandth of the cell, between neighbours of full size: faces
        // with a volume ratio under 0.01 and an interpolation weight under
        // 0.05, which checkMesh -allGeometry counts and its standard check
        // does not. On a surface that follows no grid direction there are
        // thousands (propeller, 4 million cells: 25 000 such faces, all at
        // the outer edge of the layers; an airfoil extruded along a grid
        // direction: none). Each is merged with the neighbouring cell
        // outside the layers that gives the best merged cell: one under a
        // hundredth of its largest neighbour (a fifth of the limit) whenever
        // the result is valid and within the repair's targets, its faces'
        // angles up to 85 degrees; a larger one, which does a solver no harm
        // as it is, only where the result is as good as the two cells are
        // now, or within half the targets. Now, with the columns standing:
        // the faces under the two cells stay two faces of two columns, and
        // no layer cell is changed. (Before the columns, the faces they
        // stand on were fused: see cartesianMeshGenerator.C on
        // minCellVolumeFraction.) Measured, with and without: Rotor 37
        // (840 000 cells) 12 846 faces of a volume ratio under 0.01 to 901,
        // its largest non-orthogonality 82.6 to 80.0; the propeller above
        // 25 048 to 385, and its flow solution, which blew up at a blade
        // root after 400 to 650 iterations, runs to a steady state; a pipe
        // along the grid no merge or two; a tenth to a fifth more meshing
        // time where there are thousands of such cells.
        if( layerOuterCellFraction_ > 0 )
        {
            cutPart_.next("cut cells: small cells outside the layers");
            // who takes part: the cells of the cut (marked by a reference
            // volume, their grid cell's; each is judged against its largest
            // neighbour among them, a neighbour counting for no more than
            // its grid cell), not the layer cells of the columns, which are
            // thin on purpose. A column made as one cell without layers is
            // no layer cell. It is judged against the volume it would have
            // as thick as the layers asked for its wall, on its largest face
            // (or the grid cell of the cell that stands on it, where that is
            // smaller), and against that alone: as thick as the layers
            // beside it, it is a cell like theirs, however thin against the
            // grid; a small share of that thickness, it is a flake. (Where
            // the layers' outer edge all but touches the side of a leaning
            // column next to it, such a cell is a sheet between that column
            // and the cell above: propeller, blade roots on the hub, one of
            // 0.45 mm2 and 0.0085 mm thick under layers of 2.2 mm, where the
            // flow solution blew up. Its largest face, not the face its
            // column stands on: that sheet stands on 0.013 mm2 and lies
            // against the column beside it; by the face it stands on it has
            // 0.14 of a full stack, by its largest 0.004. Judged against the
            // grid cell, every column without layers of a stack thin against
            // the grid joined the cell above it: the same propeller with a
            // stack of 0.18 mm on 6 mm cells.)
            std::vector<scalar> ref(cutMesh.nNewCells, 0);
            for( label c = 0; c < nCutCells && c < label(cutMesh.refVol.size()); ++c ) ref[c] = cutMesh.refVol[c];
            // (the largest face of each such cell)
            std::vector<label> singleOf(cutMesh.nNewCells, -1);
            for( size_t i = 0; i < cutMesh.singleColumns.size(); ++i )
                if( cutMesh.singleColumns[i].first >= 0 && cutMesh.singleColumns[i].first < cutMesh.nNewCells )
                    singleOf[cutMesh.singleColumns[i].first] = label(i);
            std::vector<scalar> largestFace(cutMesh.singleColumns.size(), 0);
            for( size_t f = 0; f < cutMesh.nf.size(); ++f )
            {
                if( cutMesh.nf[f].size() < 3 ) continue;
                const label o = cutMesh.nfOwn[f], n = cutMesh.nfBoundary[f] ? label(-1) : cutMesh.nfNei[f];
                const label io = (o >= 0 && o < cutMesh.nNewCells) ? singleOf[o] : label(-1);
                const label in = (n >= 0 && n < cutMesh.nNewCells) ? singleOf[n] : label(-1);
                if( io < 0 && in < 0 ) continue;
                vector a; point ctr;
                polyGeometry(cutMesh.nf[f], cutMesh.P, a, ctr);
                if( io >= 0 ) largestFace[io] = max(largestFace[io], mag(a));
                if( in >= 0 ) largestFace[in] = max(largestFace[in], mag(a));
            }
            // (a negative value: judged against it alone, see cutCellRepair.H)
            for( size_t i = 0; i < cutMesh.singleColumns.size(); ++i )
            {
                const auto& sc = cutMesh.singleColumns[i];
                if( sc.first < cutMesh.nNewCells && sc.second >= 0 && sc.second < nCutCells && sc.second < label(cutMesh.refVol.size()) )
                {
                    const scalar full = (i < cutMesh.singleColumnThickness.size() ? cutMesh.singleColumnThickness[i] : scalar(0))*largestFace[i];
                    ref[sc.first] = -(full > 0 ? min(cutMesh.refVol[sc.second], full) : cutMesh.refVol[sc.second]);
                }
            }
            repairSettings rs(repair_);
            rs.minVolumeFraction = layerOuterCellFraction_;
            rs.smallCellsOnly = true;
            rs.moves = false;
            rs.groupMerges = false;
            rs.dropFraction = 0;
            rs.absorbFraction = 0;
            rs.absorbInvalidFraction = 0;
            rs.keepSharpEdges = false;
            rs.maxWallRepairDistance = 0;
            rs.withinWallDistance = {};
            const std::vector<scalar> maxMove(cutMesh.P.size(), 0);
            const std::vector<char> absorbInto(surface.nSurfPatches + 1, 0);
            repairStats st;
            repairCutMeshLocal
            (
                cutMesh.P, cutMesh.nf, cutMesh.nfOwn, cutMesh.nfNei, cutMesh.nfBoundary, cutMesh.nNewCells,
                maxMove, rs, st, &cutMesh.nfPatch, nullptr, &absorbInto, &ref
            );
            Info<< "Offset layers: " << st.merges << " merges of a cell outside the layers that the cut left under "
                << layerOuterCellFraction_ << " of its largest neighbour with a neighbouring cell ("
                << st.rounds << " rounds, " << st.combined << " faces combined with a coplanar neighbour); "
                << st.smallLeft << " such cells stay as they are, a merge would give worse faces than they have ("
                << st.smallTinyLeft << " of them under " << 0.2*layerOuterCellFraction_
                << " of a neighbour: no merge with a cell outside the layers is valid or within 85 degrees there)"
                << endl;
        }
    }
    cutPart_.next("cut cells: patches and their check");

    // what the rest of cut() uses: the patches, the new mesh
    const triSurf& surf = surface.surf;
    const pointField& sp = surface.sp;
    const label nTri = surface.nTri;
    const label nSurfPatches = surface.nSurfPatches;
    const boolList& layeredRegion = surface.layeredRegion;
    const std::vector<char>& flatRegion = surface.flatRegion;
    const std::vector<point>& flatPoint = surface.flatPoint;
    const std::vector<vector>& flatNormal = surface.flatNormal;
    const std::vector<scalar>& flatResidual = surface.flatResidual;
    const std::vector<point>& P = cutMesh.P;
    const std::vector<poly>& nf = cutMesh.nf;
    const std::vector<label>& nfOwn = cutMesh.nfOwn;
    const std::vector<label>& nfNei = cutMesh.nfNei;
    const std::vector<char>& nfBoundary = cutMesh.nfBoundary;
    std::vector<label>& nfPatch = cutMesh.nfPatch;
    const label nNewCells = cutMesh.nNewCells;
    const wordList& patchNames = cutMesh.patchNames;
    label nNewPoints = 0, nInternal = 0, nBnd = 0;
    // last word on flat patches: whatever step made or kept a face, a face
    // of a flat patch with a point off its plane goes to the nearest patch
    // that is not flat (the wall the corner belongs to)
    {
        label nMoved = 0;
        for( label f = 0; f < label(nf.size()); ++f )
        {
            if( !nfBoundary[f] ) continue;
            const label r = nfPatch[f];
            if( r < 0 || r >= nSurfPatches || !flatRegion[r] ) continue;
            // (a flat wall with layers: the faces at its layers' outer edge and in
            // their stack lie off its plane by right and stay on its patch)
            if( offsetLayers && layeredRegion[r] ) continue;
            vector a; point ctr;
            polyGeometry(nf[f], P, a, ctr);
            const scalar tolF = max(1e-3*std::sqrt(max(mag(a), VSMALL)), 10*flatResidual[r]);
            scalar worst = tolF; label vWorst = -1;
            for( const label v : nf[f] )
            {
                const scalar d = mag((P[v] - flatPoint[r]) & flatNormal[r]);
                if( d > worst ) { worst = d; vWorst = v; }
            }
            if( vWorst < 0 ) continue;
            scalar best = GREAT; label rBest = -1;
            for( label q = 0; q < nSurfPatches; ++q )
            {
                if( q == r || flatRegion[q] ) continue;
                point pw; scalar dd; label tt;
                octree_.findNearestSurfacePointInRegion(pw, dd, tt, q, P[vWorst]);
                if( tt >= 0 && dd < best ) { best = dd; rBest = q; }
            }
            if( rBest >= 0 ) { nfPatch[f] = rBest; ++nMoved; }
        }
        if( nMoved )
            Info<< "Cut cells: " << nMoved << " faces of flat patches with a point off the plane given to the wall next to them" << endl;
    }
    // ---- is every patch there? The area of each patch in the mesh
    // against the area of its triangles. A mesh that has lost a part
    // passes checkMesh like any other (a plate a fifth of a cell thick:
    // gone without a trace, the volume 0.1 % off).
    {
        std::vector<scalar> areaMesh(nSurfPatches, 0), areaSurf(nSurfPatches, 0);
        for( label t = 0; t < nTri; ++t )
        {
            const label r = surf[t].region();
            if( r >= 0 && r < nSurfPatches )
                areaSurf[r] += 0.5*mag((sp[surf[t][1]] - sp[surf[t][0]]) ^ (sp[surf[t][2]] - sp[surf[t][0]]));
        }
        for( label f = 0; f < label(nf.size()); ++f )
        {
            if( !nfBoundary[f] || nfPatch[f] < 0 || nfPatch[f] >= nSurfPatches ) continue;
            vector a; point c;
            polyGeometry(nf[f], P, a, c);
            areaMesh[nfPatch[f]] += mag(a);
        }
        for( label r = 0; r < nSurfPatches; ++r )
        {
            if( areaSurf[r] <= VSMALL || areaMesh[r] >= 0.5*areaSurf[r] ) continue;
            Info<< "Cut cells: WARNING: patch " << surf.patches()[r].name() << " has " << 100*areaMesh[r]/areaSurf[r]
                << " % of its surface's area in the mesh (" << areaMesh[r] << " of " << areaSurf[r] << "): ";
            if( areaMesh[r] <= VSMALL ) Info<< "the part is NOT IN THE MESH. ";
            else Info<< "most of the part is missing. ";
            Info<< "The usual causes: a part thinner than the cells (refine there, or set cutCell/cutThinParts yes), a part"
                << " that lies inside another body or outside the domain, or cells far larger than the part." << endl;
        }
        // and the other way round, for walls with offset layers: more area in the
        // mesh than on the surface means faces at the layers' outer edge or in
        // their stack that were left as boundary faces (no column, or a column
        // that does not match its neighbour). They are walls of that patch, but
        // the wall stands a layer's thickness out there. Seen round a plate 2.4
        // cells thick with layers 0.6 of a cell thick: 5.6 % too much area.
        if( offsetLayers )
        {
            scalar meshL = 0, surfL = 0;
            for( label r = 0; r < nSurfPatches; ++r )
                if( layeredRegion[r] ) { meshL += areaMesh[r]; surfL += areaSurf[r]; }
            if( surfL > VSMALL && meshL > 1.03*surfL )
                Info<< "Offset layers: WARNING: the walls with layers have " << 100*(meshL/surfL - 1) << " % more area in the mesh"
                    << " than on the surface (" << meshL << " against " << surfL << "): faces at the layers' outer edge or inside"
                    << " their stack were left without a matching column and are walls there. The usual cause: cells larger"
                    << " than the layers' whole thickness round a thin part or a sharp corner; refine those walls to about"
                    << " the layer thickness." << endl;
        }
    }
    cutPart_.next("cut cells: writing the mesh");
    writeMesh(mesh_, P, nf, nfOwn, nfNei, nfBoundary, nfPatch, nNewCells, patchNames,
              nNewPoints, nInternal, nBnd);
    // patch types of the surface (wall, patch, ...), as the standard path
    // sets them when it extracts the patches
    {
        PtrList<boundaryPatch>& bnd = polyMeshGenModifier(mesh_).boundariesAccess();
        forAll(bnd, pI)
        {
            if( pI >= surf.patches().size() ) continue;
            // Untyped surface formats have already been normalized at input.
            // Native surfaces can explicitly declare an empty patch.
            const word type = surf.patches()[pI].geometricType();
            if( type.size() ) bnd[pI].patchType() = type;
        }
    }

    Info<< "Cut cells: " << cutMesh.nLineFaces << " clipped faces left with no area removed" << endl;
    if( cutThinParts_ )
        Info<< "Cut cells: thin parts: " << cutMesh.nThinEdges << " grid edges pass through the solid between two fluid ends ("
            << cutMesh.nThinOdd << " more cross the surface an odd number of times and were left); "
            << cutMesh.nThinFaces << " faces cut in two by a part thinner than the cell" << endl;
    if( recoverSharpEdges_ )
        Info<< "Cut cells: sharp edges: " << cutLines.nTraced << " cut lines followed along the triangles, "
            << cutLines.nTraceCorners << " points put in where they cross a sharp edge (" << cutLines.nTraceFailed
            << " lines could not be followed and stay straight); " << cutLines.nFeatureSplits
            << " cut faces split along the sharp edges inside their cell, using " << cutLines.nFeatureVertices
            << " corner points of the surface (" << cutLines.nFeatureKept << " kept whole); " << cutMesh.nReflexSplits
            << " cells that turn a sharp edge of the solid split in two along it (" << cutMesh.nReflexKept
            << " more have a sharp edge between two wall faces: the fluid does not turn in there, or no cut was found), "
            << cutMesh.nEdgePointsMade << " of the cuts to a new point on a grid edge" << endl;
    Info<< "Cut cells: " << cutLines.nJunctionPoints << " patch-junction points (" << cutLines.nJunctionRecovered
        << " moved onto the sharp edge between the patches); " << cutLines.nJunctionSplits
        << " cut faces split along a patch junction (" << cutLines.nJunctionKept
        << " with other than two junction points kept whole), " << cutLines.nJunctionCorners
        << " split in three at a corner of three surfaces" << endl;
    if( cutLines.nJunctionPoints > cutLines.nJunctionRecovered )
        Info<< "Cut cells: junction points left on the straight cut line: " << cutLines.nJNotOnSurface
            << " with an end off its surface, " << cutLines.nJParallel << " where the surfaces are nearly parallel or lie in the grid face, "
            << cutLines.nJTooFar << " that would move more than the cut line's length, " << cutLines.nJOutsideFace
            << " that would leave the grid face, " << cutLines.nJNoPlane << " without a surface found; "
            << cutLines.nJOntoWall << " of them, between the layers' outer edge and a wall without layers, put onto that wall ("
            << cutLines.nJNearRim << " beside the line where the two meet, which passes outside the grid face there)" << endl;
    if( cutLines.nJRimOutside || cutLines.nJMerged || cutLines.nJCrossed )
        Info<< "Cut cells: where the layers' outer edge meets a wall without layers: " << cutLines.nJRimOutside
            << " junction points taken on the line where the two meet although it passes outside the grid face there (within the"
            << " distance grid points are pushed off the surface), " << cutLines.nJMerged
            << " made one point with another of the same cell (the piece of that cell's cut face between the two had no area, was turned over or lay outside the cell), "
            << cutLines.nJCrossed << " found again inside their grid face (two of one cell, outside their faces across the edge the two share, had passed each other)" << endl;
    Info<< "Cut cells: " << cutMesh.nClampedCuts << " edge cuts kept away from the edge ends" << endl;
    Info<< "Cut cells: " << cutMesh.nCutFaces << " faces clipped, " << cutMesh.nCut << " cells cut, "
        << cutMesh.nSplit << " split into pieces, " << cutMesh.nPinched << " pinched (dropped), "
        << cutMesh.nDropped << " empty (dropped); mesh "
        << nNewCells << " cells, " << nNewPoints << " points, " << nInternal
        << " internal and " << nBnd << " boundary faces" << endl;
}

} // End namespace Foam
