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
    cartesianMeshGenerator: quality measures and targeted repairs

    Used by the quality loop (executables/cartesianMesh, meshQuality in
    meshDict) and by the boundary-layer step:

      measures      domainSummary, surfaceGapSize, distanceToOpenSeam, octreeCellSizeAt,
                    hardErrorCount, cellIsOpen, maxSkewness, faceTetFailures,
                    skewSites
      layers        generateBoundaryLayersSafely, layeredPatches,
                    splitFacesAtSharpEdges
      repairs       reduceSkewness, repairFaceTets, splitFoldedColumns

    Every repair is a transaction: it evaluates the cells it touches and is
    undone, or the offending part left out, if a validity measure worsens.
    See docs/ARCHITECTURE.md (Quality loop).
\*---------------------------------------------------------------------------*/

#include <cstdint>
#include <algorithm>
#include <unordered_map>
#include "columnsToWall.H"
#include "scopeTimer.H"
#include "threadBudget.H"
#include <stdexcept>
#include <string>
#include <cstdlib>
#include "boundaryContacts.H"
#include "flatFaces.H"
#include "cartesianMeshGeneratorHelpers.H"
#include "cutCellMesher.H"
#include "skewnessSmoother.H"
#include "meshQualitySettings.H"
#include "sharpEdgeFaceSplitter.H"
#include "decomposeFaces.H"
#include "cellReplacer.H"
#include "triSurfModifier.H"
#include <sstream>
#include <chrono>
#include <cstdio>
#include "triSurf.H"
#include "nearestOfRegions.H"
#include "layerColumnWalk.H"
#include "meshPart.H"

namespace Foam
{

void cartesianMeshGenerator::domainSummary
(
    scalar& volume,
    labelList& patchSizes
) const
{
    volume = sum(mesh_.addressingData().cellVolumes());
    const PtrList<boundaryPatch>& patches = mesh_.boundaries();
    patchSizes.setSize(patches.size());
    forAll(patches, patchI)
        patchSizes[patchI] = patches[patchI].patchSize();
}


std::vector<cartesianMeshGenerator::sheetPatch>
cartesianMeshGenerator::sheetPatches() const
{
    std::vector<sheetPatch> result;
    if( !meshDict_.isDict("boundaryLayers") ) return result;
    const dictionary& bl=meshDict_.subDict("boundaryLayers");
    const label global=bl.lookupOrDefault<label>("nLayers",0);
    const scalar cap=bl.lookupOrDefault<scalar>("maxFirstLayerThickness",0);
    const auto& patches=mesh_.boundaries();
    const auto& fa=mesh_.addressingData().faceAreas();
    const auto& cv=mesh_.addressingData().cellVolumes();
    const auto& faces=mesh_.faces();
    const auto& cells=mesh_.cells();
    const auto& owner=mesh_.owner();
    const auto& nei=mesh_.neighbour();
    const label internal=mesh_.nInternalFaces();
    const auto area=[&](label f){ return mag(fa[f]); };
    const auto volume=[&](label c){ return cv[c]; };

    // The feature splitter expands wing_upper to e.g. wing_upper_6 in
    // meshDict. The written mesh may already have merged those source
    // patches back into wing_upper. Use the real destinations, never a
    // suffix guess. A merged patch with conflicting requests is ambiguous.
    // Match refineBoundaryLayers::readSettings. Exclusion leaves an
    // unsplit row, and a specific nLayers entry can override it. Do not
    // turn an unlayered patch into a measured wall through exclusion.
    wordHashSet excluded;
    if( bl.found("excludedPatches") )
    {
        const wordList names(bl.lookup("excludedPatches"));
        for( const word& name : names ) excluded.insert(name);
    }
    std::map<word,std::pair<label,scalar>> requests;
    forAllConstIter(HashTable<word>,patchDestinations_,it)
    {
        const word& name=it.key();
        label layers=global>0 && excluded.found(name) ? 1 : global;
        scalar firstCap=cap;
        if( bl.isDict("patchBoundaryLayers") )
        {
            const dictionary& pbl=bl.subDict("patchBoundaryLayers");
            if( pbl.isDict(name) )
            {
                const dictionary& patch=pbl.subDict(name);
                layers=patch.lookupOrDefault<label>("nLayers",layers);
                firstCap=patch.lookupOrDefault<scalar>("maxFirstLayerThickness",firstCap);
            }
        }
        if( layers<=0 ) continue;
        const auto request=std::make_pair(layers,firstCap);
        const auto added=requests.emplace(it(),request);
        if( !finalLayerNames_.found(it()) || (!added.second && added.first->second!=request) )
        {
            Info<< "Sheet comparison unavailable: conflicting or missing layer policy on "
                << it() << " from " << name << endl;
            return {};
        }
    }
    if( requests.empty() )
    {
        Info<< "Sheet comparison unavailable: no requested layers on mapped patches" << endl;
        return {};
    }
    forAll(patches,p)
    {
        const word& name=patches[p].patchName();
        const auto match=requests.find(name);
        if( match==requests.end() ) continue;
        const label layers=match->second.first;
        const scalar firstCap=match->second.second;
        sheetPatch m;
        m.name=name;
        std::vector<std::pair<scalar,scalar>> heights;
        const label start=patches[p].patchStart();
        for(label i=0; i<patches[p].patchSize(); ++i)
        {
            const label wall=start+i;
            const scalar a=area(wall);
            if( !(a>0) )
            {
                Info<< "Sheet comparison unavailable: zero area on " << name << " face " << wall << endl;
                return {};
            }
            m.area+=a;
            const auto col=layerColumnWalk::measure
            (
                wall,layers,internal,faces,cells,owner,nei,area,volume
            );
            if( col.count<0 )
            {
                Info<< "Sheet comparison unavailable: invalid column on " << name << " face " << wall << endl;
                return {};
            }
            if( !col.count ) continue;
            m.covered+=a;
            if( col.count>=layers ) m.full+=a;
            if( firstCap>0 && col.first>1.001*firstCap ) m.overCap+=a;
            heights.emplace_back(col.first,a);
        }
        if( !(m.area>0) )
        {
            Info<< "Sheet comparison unavailable: empty wall " << name << endl;
            return {};
        }
        std::sort(heights.begin(),heights.end());
        scalar sumArea=0;
        for( const auto& h : heights )
        {
            sumArea+=h.second;
            if( !m.h05 && sumArea>=0.05*m.covered ) m.h05=h.first;
            if( !m.h50 && sumArea>=0.50*m.covered ) m.h50=h.first;
            if( !m.h95 && sumArea>=0.95*m.covered ) m.h95=h.first;
        }
        m.covered/=m.area;
        m.full/=m.area;
        m.overCap/=m.area;
        result.push_back(m);
    }
    if( requests.size()!=result.size() )
    {
        Info<< "Sheet comparison unavailable: a mapped wall is missing" << endl;
        return {};
    }
    return result;
}


scalar cartesianMeshGenerator::distanceToOpenSeam(const point& p) const
{
    const triSurf& surf = *surfacePtr_;
    const pointField& pts = surf.points();
    const edgeLongList& edges = surf.edges();
    const VRWGraph& edgeFacets = surf.edgeFacets();

    scalar d = GREAT;
    forAll(edges, eI)
    {
        if( edgeFacets.sizeOfRow(eI) != 1 )
            continue;
        const point& a = pts[edges[eI].start()];
        const vector ab = pts[edges[eI].end()] - a;
        const scalar t = Foam::min(1.0, Foam::max(0.0, ((p - a) & ab)/(magSqr(ab) + VSMALL)));
        d = Foam::min(d, mag(p - (a + t*ab)));
    }
    return d;
}


scalar cartesianMeshGenerator::octreeCellSizeAt(const point& p) const
{
    // (with anisotropic sources the octree is made anew in other coordinates)
    if( !octreePtr_ || meshDict_.found("anisotropicSources") )
        return 0;
    const boundBox& rootBox = octreePtr_->rootBox();
    if( !rootBox.contains(p) )
        return 0;
    const label leaf = octreePtr_->findLeafContainingVertex(p);
    if( leaf < 0 || leaf >= octreePtr_->numberOfLeaves() )
        return 0;
    return octreePtr_->returnLeaf(leaf).size(rootBox);
}


scalar cartesianMeshGenerator::surfaceGapSize() const
{
    const triSurf& surf = *surfacePtr_;
    const pointField& pts = surf.points();
    const edgeLongList& edges = surf.edges();
    const VRWGraph& edgeFacets = surf.edgeFacets();

    labelLongList openEdges;
    forAll(edges, eI)
        if( edgeFacets.sizeOfRow(eI) == 1 )
            openEdges.append(eI);

    auto distanceToEdge = [&](const point& p, const edge& e)
    {
        const vector ab = pts[e.end()] - pts[e.start()];
        const scalar t =
            Foam::min(1.0, Foam::max(0.0, ((p - pts[e.start()]) & ab)/(magSqr(ab) + VSMALL)));
        return mag(p - (pts[e.start()] + t*ab));
    };

    // For each open edge, the distance to the nearest open edge of another patch.
    scalar gap = 0;
    forAll(openEdges, i)
    {
        const edge& e = edges[openEdges[i]];
        const label region = surf[edgeFacets(openEdges[i], 0)].region();
        scalar nearest = GREAT;
        forAll(openEdges, j)
        {
            if( surf[edgeFacets(openEdges[j], 0)].region() == region )
                continue;
            const edge& other = edges[openEdges[j]];
            nearest = Foam::min
            (
                nearest,
                Foam::min
                (
                    Foam::min(distanceToEdge(pts[e.start()], other), distanceToEdge(pts[e.end()], other)),
                    distanceToEdge(e.centre(pts), other)
                )
            );
        }
        if( nearest < GREAT )
            gap = Foam::max(gap, nearest);
    }

    return gap;
}


// (every member that the steps from the layers to their split write by the numbers of the mesh's points and faces)
#define LAYER_STATE(X) \
    X(blblJunctionPoints_) \
    X(blblAcuteCornerPoints_) \
    X(blRampSeedPoints_) \
    X(vtFaceRing_) \
    X(blGapActionPoints_) \
    X(blNeutralLayerScaleAtMeshPoint_) \
    X(blNeutralBaseMeshPoints_) \
    X(blNeutralBaseWallPatchAtMeshPoint_) \
    X(blMacroTopForBaseMeshPoint_) \
    X(blLayerScaleAtWallPoint_) \
    X(blScaledForSharpEdge_) \
    X(blNoBlEdgePoints_) \
    X(blNoBlPointPatch_) \
    X(blNeutralEdgePoints_) \
    X(blNeutralPointPatch_) \
    X(blPoints_) \
    X(postOptBadFaces_) \
    X(postOptimizerReprojBlockedPts_) \
    X(leftOffWall_) \
    X(meshHistory_) \
    X(finalUntangleRejected_) \
    X(reprojUnsafe_) \
    X(blGenerationFailed_) \
    X(nPointsBeforeBL_) \
    X(blLayerScale_)

struct cartesianMeshGenerator::layerState
{
    #define KEEP(name) decltype(cartesianMeshGenerator::name) name;
    meshStateSnapshot mesh;
    LAYER_STATE(KEEP)
    #undef KEEP

    explicit layerState(cartesianMeshGenerator& g)
    :
        #define KEEP(name) , name(g.name)
        mesh(g.mesh_)
        LAYER_STATE(KEEP)
        #undef KEEP
    {}

    bool restore(cartesianMeshGenerator& g) const
    {
        if( !mesh.restore(g.mesh_) ) return false;
        #define KEEP(name) g.name = name;
        LAYER_STATE(KEEP)
        #undef KEEP
        return true;
    }
};

#undef LAYER_STATE


void cartesianMeshGenerator::generateBoundaryLayersSafely()
{
    // Boundary layers are the riskiest stage. Try them after splitting faces
    // at sharp edges; if the layer topology cannot be built, try again
    // without the split; if that fails too, finish without layers rather
    // than producing no mesh.
    std::shared_ptr<layerState> before(new layerState(*this));
    auto restoreState = [&]()
    {
        if( !before->restore(*this) )
        {
            FatalError.dontThrowExceptions();
            FatalErrorIn("cartesianMeshGenerator::generateBoundaryLayersSafely()")
                << "Could not restore the mesh after failed boundary-layer"
                << " generation" << exit(FatalError);
        }
    };

    // Layer generation gains nothing from threads (13.4 s serial vs 12.3 s
    // on 16 threads, coarse Rotor37) and its topology audit failed at random
    // when threaded, so it runs on one thread.
    const singleThreadedScope serial("layerGeneration");
    FatalError.throwExceptions();

    // Crease split, then layers. If the layers' topology audit fails, put
    // back the split faces next to the points it names (or half of them if
    // none match) and try again, up to three times; then without the split.
    labelHashSet excludeCells;
    std::vector<std::pair<label, labelList>> record;
    const auto noLayersAtBareSpots = [&]()
    {
        blRetrySuppressPoints_.clear();
        if( !cutCellMesher::sheetBareSpots().size() ) return;
        const auto& bare = cutCellMesher::sheetBareSpots();
        boolList near(mesh_.points().size(), false);
        // (asked for here: the first to ask makes the addressing, which the threads may not)
        const label start = mesh_.nInternalFaces(), nFaces = mesh_.faces().size();
        # ifdef USE_OMP
        # pragma omp parallel for num_threads(threadBudget::requested()) schedule(static)
        # endif
        for( label f = start; f < nFaces; ++f )
            for( const label v : mesh_.faces()[f] )
                for( const auto& s : bare )
                    if( magSqr(mesh_.points()[v] - s.at) < sqr(bareReach(s)) )
                    {
                        # ifdef USE_OMP
                        # pragma omp atomic write
                        # endif
                        near[v] = true;
                        break;
                    }
        forAll(near, v) if( near[v] ) blRetrySuppressPoints_.insert(v);
    };
    noLayersAtBareSpots();
    label suppressRetries = 0, cutRetries = 0, wallRetries = 0;
    for(label attempt = 0; attempt < 4; ++attempt)
    {
        const bool split =
            attempt < 3 && splitFacesAtSharpEdges(excludeCells, record) > 0;
        try
        {
            generateBoundaryLayers();
            FatalError.dontThrowExceptions();
            if( !cutCellMesher::enabled(meshDict_) ) beforeLayers_ = before;
            return;
        }
        catch (const Foam::error& err)
        {
            const std::string msg = err.message();
            WarningIn("cartesianMeshGenerator::generateBoundaryLayersSafely()")
                << "Boundary-layer generation failed: " << msg.substr(0, 160)
                << nl << "    "
                << (split ? "Retrying with fewer sharp-edge face splits."
                          : "Trying a fallback.")
                << endl;
            restoreState();
            // snapped meshes: where the wall touches itself along an edge no layers can be built, whatever is done to the
            // splits or to the layers. That is mended first, and all begins again with the mended mesh
            bool mended = false;
            if( !cutCellMesher::enabled(meshDict_) && wallRetries < 3 && msg.find("badPoints=(") != std::string::npos )
            {
                try { mended = mendTouchingWallsForLayers(); }
                catch (const Foam::error&) { restoreState(); }
            }
            if( mended )
            {
                ++wallRetries;
                before.reset(new layerState(*this));
                excludeCells.clear();
                record.clear();
                noLayersAtBareSpots();
                attempt = -1;
                continue;
            }
            if( !split )
            {
                // cut cells: remove the cells at the points the audit names
                // (a patch junction or thin spot inside one cut cell) and
                // try again, up to three times
                const std::size_t atCut = msg.find("badPoints=(");
                if( cutCellMesher::enabled(meshDict_) && atCut != std::string::npos && cutRetries < 3 )
                {
                    std::istringstream is(msg.substr(atCut + 11, msg.find(')', atCut) - atCut - 11));
                    long p;
                    const label nP = mesh_.points().size();
                    const VRWGraph& pc = mesh_.addressingData().pointCells();
                    boolList removeCell(mesh_.cells().size(), false);
                    label nRemove = 0;
                    while( is >> p )
                    {
                        if( p < 0 || p >= nP ) continue;
                        forAllRow(pc, p, k)
                            if( !removeCell[pc(p, k)] ) { removeCell[pc(p, k)] = true; ++nRemove; }
                    }
                    if( nRemove )
                    {
                        polyMeshGenModifier(mesh_).removeCells(removeCell);
                        cutCellMesher::assignPatches(mesh_, *octreePtr_);
                        mesh_.clearAddressingData();
                        before->mesh = meshStateSnapshot(mesh_);
                        ++cutRetries;
                        Info<< "Boundary layers (cut cells): removed " << nRemove
                            << " cells at the failing points; retrying" << endl;
                        --attempt;
                        continue;
                    }
                }
                // no splits left to undo: switch layers off at the points the
                // audit names (and their neighbours) and try again, up to
                // three times, before finishing without layers
                const std::size_t at2 = msg.find("badPoints=(");
                if( at2 != std::string::npos && suppressRetries < 3 )
                {
                    std::istringstream is(msg.substr(at2 + 11, msg.find(')', at2) - at2 - 11));
                    long p;
                    label nNew = 0;
                    const label nP = mesh_.points().size();
                    const VRWGraph& pp = mesh_.addressingData().pointPoints();
                    while( is >> p )
                    {
                        if( p < 0 || p >= nP ) continue;          // points of the failed layers
                        if( blRetrySuppressPoints_.insert(label(p)) ) ++nNew;
                        forAllRow(pp, p, k)
                            if( blRetrySuppressPoints_.insert(pp(p, k)) ) ++nNew;
                    }
                    if( nNew )
                    {
                        ++suppressRetries;
                        Info<< "Boundary layers: retrying with layers switched off at "
                            << nNew << " more points (" << blRetrySuppressPoints_.size()
                            << " in total)" << endl;
                        --attempt;          // same split setting again
                        continue;
                    }
                }
                break;
            }

            // points named by the audit
            labelHashSet bad;
            const std::size_t at = msg.find("badPoints=(");
            if( at != std::string::npos )
            {
                std::istringstream is(msg.substr(at + 11, msg.find(')', at) - at - 11));
                long p;
                while( is >> p )
                    bad.insert(label(p));
            }
            label nMatched = 0;
            for(const auto& sf : record)
            {
                bool touches = false;
                forAll(sf.second, i)
                    if( bad.found(sf.second[i]) )
                        touches = true;
                if( touches )
                {
                    excludeCells.insert(sf.first);
                    ++nMatched;
                }
            }
            if( nMatched == 0 )
            {
                // none named: drop half of the splits
                for(std::size_t i = 0; i < record.size(); i += 2)
                    excludeCells.insert(record[i].first);
            }
            Info<< "Sharp-edge face split: audit named " << bad.size()
                << " points; leaving " << (nMatched ? nMatched : label((record.size() + 1)/2))
                << " of " << label(record.size()) << " splits out" << endl;
        }
    }

    FatalError.dontThrowExceptions();
    Info<< "    The mesh is completed WITHOUT boundary layers." << endl;
    blGenerationFailed_ = true;
}


void cartesianMeshGenerator::snapBeforeLayerSplit()
{
    if( finalUntangleRejected_ )
        Info << "Pre-BL snap: skipped -- mesh state unsafe" << endl;
    else if( reprojUnsafe_ )
        Info << "Pre-BL snap: skipped -- re-projection marked unsafe" << endl;
    else
        snapSurfaceBeforeBLRefinement();
}


// The centres of the wall faces that have layers, while these are one cell thick yet
void cartesianMeshGenerator::noteWallWithLayers()
{
    layeredWall_.clear();
    layeredWallKnown_ = bool(beforeLayers_);
    if( !beforeLayers_ ) return;
    // (the cells of the layers were added after those of the grid)
    const label nGrid = beforeLayers_->mesh.cells.size(), start = mesh_.nInternalFaces();
    const labelList& owner = mesh_.owner();
    const faceListPMG& faces = mesh_.faces();
    const pointField& points = mesh_.points();
    const scalarField& volume = mesh_.addressingData().cellVolumes();
    gatherInOrder<point>(faces.size() - start, layeredWall_, [&](const label i, std::vector<point>& mine)
    {
        const label c = owner[start + i];
        if( c < nGrid ) return;
        const scalar area = mag(faces[start + i].area(points));
        if( volume[c] > 1e-3*area*Foam::sqrt(area) ) mine.push_back(faces[start + i].centre(points));
    });
}


// Whether there are layers to leave out at the places added last to sheetBareSpots: without any the same mesh comes out again.
// (Half of the meshes the quality loop ordered without layers at some places had none there, and never was one of these better.)
bool cartesianMeshGenerator::layersAtBareSpots(const label round) const
{
    if( layeredPatches().empty() ) return false;
    if( !layeredWallKnown_ ) return true;
    const label n = layeredWall_.size();
    for( const auto& s : cutCellMesher::sheetBareSpots() )
    {
        if( s.round != round ) continue;
        const scalar reach = sqr(bareReach(s));
        bool found = false;
        # ifdef USE_OMP
        # pragma omp parallel for num_threads(listThreads(n)) schedule(static) reduction(|| : found)
        # endif
        for( label i = 0; i < n; ++i ) found = found || magSqr(layeredWall_[i] - s.at) < reach;
        if( found ) return true;
    }
    return false;
}


// The sheet of layers stands between the wall and the grid: in a narrow corner no point goes on to the surface with it there.
// Such places were found by the quality loop, which made the whole mesh again without layers there, after all the work on one
// that was to be thrown away. (A propeller: 15 million cells of which 13 are layers, three minutes for each mesh, 50 seconds of
// them up to here.)
void cartesianMeshGenerator::withoutLayersWhereWallIsOff()
{
    const label mostFaces = 1000;   // (more: corners and gaps all over that the cells do not fill, with layers or without)
    if
    (
        !beforeLayers_ || blGenerationFailed_ || Pstream::parRun() || !meshQualitySettings(meshDict_).active
     || !meshDict_.subOrEmptyDict("boundaryLayers").lookupOrDefault<bool>("layerFallback", true)
    ) return;
    scopeTimer timer("cartesianMeshGenerator::withoutLayersWhereWallIsOff");
    std::vector<cutCellMesher::layerRetreat>& bare = cutCellMesher::sheetBareSpots();
    for( label again = 0; again < 2; ++again )
    {
        const cutCellMesher::wallDamage was(cutCellMesher::lastWallDamage());
        // (a patch that is lost altogether needs cells that fit there first: the quality loop)
        if( !was.faces || was.faces > mostFaces || !was.lost.empty() ) return;
        const std::vector<cutCellMesher::layerRetreat> bareWas(bare);
        noteWallWithLayers();
        label round = -2;
        for( const auto& b : bare ) round = Foam::min(round, b.round - 1);
        const label n = cutCellMesher::leaveBare(was, round);
        if( !n || !layersAtBareSpots(round) )
        {
            bare = bareWas;
            return;
        }
        const layerState with(*this);
        if( !beforeLayers_->restore(*this) )
        {
            bare = bareWas;
            return;
        }
        generateBoundaryLayersSafely();
        meshOptimisationStep();
        snapBeforeLayerSplit();
        mendSnappedWalls();
        const label nNow = cutCellMesher::lastWallDamage().faces;
        const bool better = !blGenerationFailed_ && nNow < was.faces;
        Info<< "Layers: none at " << n << " places where the wall was not right with them, " << was.faces << " -> " << nNow
            << " wall faces that stand off" << (better ? "" : ": that did not help, and they are there again") << endl;
        if( better ) continue;
        with.restore(*this);
        bare = bareWas;
        cutCellMesher::lastWallDamage() = was;
        return;
    }
    noteWallWithLayers();
}


labelHashSet cartesianMeshGenerator::layeredPatches() const
{
    labelHashSet layered;
    if( !meshDict_.isDict("boundaryLayers") )
        return layered;
    const dictionary& bl = meshDict_.subDict("boundaryLayers");
    const label globalLayers = bl.lookupOrDefault<label>("nLayers", 0);
    forAll(mesh_.boundaries(), patchI)
    {
        const word& name = mesh_.boundaries()[patchI].patchName();
        label n = globalLayers;
        if( bl.isDict("patchBoundaryLayers") )
        {
            const dictionary& pbl = bl.subDict("patchBoundaryLayers");
            if( pbl.isDict(name) )
                n = pbl.subDict(name).lookupOrDefault<label>("nLayers", n);
        }
        if( n > 0 )
            layered.insert(patchI);
    }
    return layered;
}


label cartesianMeshGenerator::splitFacesAtSharpEdges
(
    const labelHashSet& excludeCells,
    std::vector<std::pair<label, labelList>>& record
)
{
    record.clear();
    // Part of the quality strategy (on unless meshQuality { enabled false; });
    // see sharpEdgeFaceSplitter
    const meshQualitySettings quality(meshDict_);
    if( !quality.active || !meshDict_.isDict("boundaryLayers") )
        return 0;
    const scalar target = quality.targetMaxSkewness;

    const labelHashSet layered = layeredPatches();
    if( layered.empty() )
        return 0;

    // The BL/no-BL and BL/neutral transition sets are keyed by boundary
    // point index, which the split renumbers: carry them by mesh point.
    labelHashSet noBl, neutral;
    Map<label> noBlPatch, neutralPatch;
    {
        const meshSurfaceEngine mse(mesh_);
        const labelList& bPoints = mse.boundaryPoints();
        forAllConstIter(labelHashSet, blNoBlEdgePoints_, it)
            noBl.insert(bPoints[it.key()]);
        forAllConstIter(labelHashSet, blNeutralEdgePoints_, it)
            neutral.insert(bPoints[it.key()]);
        forAllConstIter(Map<label>, blNoBlPointPatch_, it)
            noBlPatch.insert(bPoints[it.key()], it());
        forAllConstIter(Map<label>, blNeutralPointPatch_, it)
            neutralPatch.insert(bPoints[it.key()], it());
    }

    // Split; where a cell gains a pyramid or volume error, undo and split
    // again without that cell's faces (cell labels survive the split).
    // Targeted: only cells using one of the new points can change, so only
    // they are measured (after the split; before it only if needed).
    const meshStateSnapshot before(mesh_);
    const label nPointsBefore = mesh_.points().size();
    auto changedCells = [&]()
    {
        labelHashSet cells;
        const faceListPMG& faces = mesh_.faces();
        const labelList& owner = mesh_.owner();
        const labelList& neighbour = mesh_.neighbour();
        std::vector<label> with;
        gatherInOrder<label>(faces.size(), with, [&](const label faceI, std::vector<label>& mine)
        {
            for(const label v : faces[faceI])
                if( v >= nPointsBefore ) { mine.push_back(faceI); break; }
        });
        for(const label faceI : with)
        {
            cells.insert(owner[faceI]);
            if( neighbour[faceI] >= 0 )
                cells.insert(neighbour[faceI]);
        }
        return cells;
    };

    labelHashSet excluded(excludeCells);
    label nSplit = 0;
    bool valid = false;
    regionQuality qBefore, qAfter;
    // (the cells changed by the first attempt, and how they were: a later attempt changes some of these and no others, so it is
    // judged by them too, and that without the mesh as it was)
    labelHashSet region;
    std::map<label, regionQuality> perBefore;
    for(label attempt = 0; attempt < 3 && !valid; ++attempt)
    {
        sharpEdgeFaceSplitter splitter(mesh_, *octreePtr_);
        nSplit = splitter.split(layered, target, excluded);
        record = splitter.splitFaces();
        if( nSplit == 0 )
            break;

        if( attempt == 0 )
            region = changedCells();
        std::map<label, regionQuality> perAfter;
        qAfter = evaluateRegion(region, target, &perAfter);
        if
        (
            qAfter.negativeCells == 0
         && qAfter.pyramidFaces == 0
         && qAfter.errorNonOrth == 0
        )
        {
            valid = true;
            break;
        }
        const auto noWorse = [&]()
        {
            return qAfter.negativeCells <= qBefore.negativeCells
             && qAfter.pyramidFaces <= qBefore.pyramidFaces
             && qAfter.errorNonOrth <= qBefore.errorNonOrth;
        };
        if( attempt > 0 && noWorse() )
        {
            valid = true;
            break;
        }
        before.restore(mesh_);
        if( attempt == 0 )
            qBefore = evaluateRegion(region, target, &perBefore);
        valid = noWorse();
        if( valid )
        {
            // no worse than before: split again, same exclusions
            sharpEdgeFaceSplitter again(mesh_, *octreePtr_);
            nSplit = again.split(layered, target, excluded);
            record = again.splitFaces();
            break;
        }

        // exclude every cell whose inverted pyramids or volume got worse
        label nNew = 0;
        for(const auto& cc : perAfter)
        {
            const regionQuality& was = perBefore[cc.first];
            if
            (
                (
                    cc.second.pyramidFaces > was.pyramidFaces
                 || cc.second.negativeCells > 0
                )
             && !excluded.found(cc.first)
            )
            {
                excluded.insert(cc.first);
                ++nNew;
            }
        }
        if( nNew == 0 )
            break;
    }

    Info<< "Sharp-edge face split: " << (valid ? nSplit : 0)
        << " boundary faces split, " << excluded.size() << " cells excluded"
        << "; in the changed cells: negative cells " << qBefore.negativeCells
        << " -> " << (valid ? qAfter.negativeCells : qBefore.negativeCells)
        << ", pyramid faces " << qBefore.pyramidFaces << " -> "
        << (valid ? qAfter.pyramidFaces : qBefore.pyramidFaces) << endl;
    const label nKept = valid ? nSplit : 0;
    if( !valid )
        record.clear();

    {
        const meshSurfaceEngine mse(mesh_);
        const labelList& bp = mse.bp();
        auto bpOf = [&](const label pointI) { return bp[pointI]; };
        blNoBlEdgePoints_.clear();
        blNeutralEdgePoints_.clear();
        blNoBlPointPatch_.clear();
        blNeutralPointPatch_.clear();
        forAllConstIter(labelHashSet, noBl, it)
            if( bpOf(it.key()) >= 0 ) blNoBlEdgePoints_.insert(bpOf(it.key()));
        forAllConstIter(labelHashSet, neutral, it)
            if( bpOf(it.key()) >= 0 ) blNeutralEdgePoints_.insert(bpOf(it.key()));
        forAllConstIter(Map<label>, noBlPatch, it)
            if( bpOf(it.key()) >= 0 ) blNoBlPointPatch_.insert(bpOf(it.key()), it());
        forAllConstIter(Map<label>, neutralPatch, it)
            if( bpOf(it.key()) >= 0 ) blNeutralPointPatch_.insert(bpOf(it.key()), it());
    }
    return nKept;
}


bool cartesianMeshGenerator::cellIsOpen(const label cellI) const
{
    return cellIsOpen(mesh_, cellI);
}


bool cartesianMeshGenerator::cellIsOpen(const polyMeshGen& mesh, const label cellI)
{
    // checkMesh's openness: |sum of outward area vectors| / largest
    // component sum of face area magnitudes, open above 1e-6
    const cell& c = mesh.cells()[cellI];
    const faceListPMG& faces = mesh.faces();
    const pointFieldPMG& points = mesh.points();
    const labelList& owner = mesh.owner();
    vector sum = vector::zero, magSum = vector::zero;
    forAll(c, i)
    {
        const face& f = faces[c[i]];
        vector a = vector::zero;
        forAll(f, k)
            a += points[f[k]] ^ points[f.nextLabel(k)];
        a *= 0.5;
        sum += (owner[c[i]] == cellI) ? a : -a;
        magSum += cmptMag(a);
    }
    return cmptMax(cmptMag(sum)) > 1e-6*cmptMax(magSum);
}


label cartesianMeshGenerator::openCellCount() const
{
    // (a count: the same on the threads; the owners made first, as making
    // them on the threads is not safe)
    mesh_.owner();
    const label nCells = mesh_.cells().size();
    label open = 0;
    # ifdef USE_OMP
    # pragma omp parallel for num_threads(threadBudget::requested()) schedule(static, 4096) reduction(+ : open)
    # endif
    for(label cellI = 0; cellI < nCells; ++cellI)
        if( cellIsOpen(cellI) )
            ++open;
    return open;
}


label cartesianMeshGenerator::hardErrorCount() const
{
    scopeTimer timer_("cartesianMeshGenerator::hardErrorCount");

    CFMitchOFHardQuality q;
    evaluateOpenFOAMHardQuality(mesh_, q);
    const label open = openCellCount();
    return q.signedNegVolCells + q.pyramidErrors + label(q.errorNonOrthFaces.size()) + open;
}


scalar cartesianMeshGenerator::maxSkewness() const
{
    scopeTimer timer_("cartesianMeshGenerator::maxSkewness");

    CFMitchOFHardQuality q;
    evaluateOpenFOAMHardQuality(mesh_, q);
    return q.maxSkew;
}


label cartesianMeshGenerator::faceTetFailures() const
{
    scopeTimer timer_("cartesianMeshGenerator::faceTetFailures");

    CFMitchOFHardQuality q;
    evaluateOpenFOAMHardQuality(mesh_, q, true);
    return q.badFaceTetFaceSet.size();
}


namespace
{

//- Face of cell c, oriented outwards from c
face outwardFace(const polyMeshGen& mesh, const label faceI, const label cellI)
{
    const face& f = mesh.faces()[faceI];
    return (mesh.owner()[faceI] == cellI) ? f : f.reverseFace();
}

//- Points of polygon f from position i to position j (inclusive), forward
DynList<label> polyRange(const face& f, label i, const label j)
{
    DynList<label> r;
    for(;; i = f.fcIndex(i))
    {
        r.append(f[i]);
        if( i == j )
            break;
    }
    return r;
}

face toFace(const DynList<label>& l)
{
    face f(l.size());
    forAll(l, i)
        f[i] = l[i];
    return f;
}

} // End anonymous namespace


// A trace records the earliest observed failure of each *unchanged*
// polygon. It cannot establish parentage across a split or a point move.
// No additional assembly measurement is made outside diagnostic runs.
void cartesianMeshGenerator::traceQuads(const char* stage,const CFMitchOFHardQuality& q)
{
    if( !std::getenv("CFMESH_TRACE_QUADS") ) return;
    const bool initial=std::string(stage)=="assembled";
    const labelList ids=initial ? q.badFaceTetFaceSet.sortedToc() : q.badFaceTetFaceSet.toc();
    const auto& faces=mesh_.faces();
    const auto& pts=mesh_.points();
    const label internal=mesh_.nInternalFaces();
    std::vector<QuadKey> keys(ids.size());
    auto eligible=[&](label f){ return f<internal && faces[f].size()==4; };
    auto key=[&](label f,QuadKey& dest)
    {
        std::array<std::array<scalar,3>,4> corners;
        const face& g=faces[f];
        forAll(g,k) for( label d=0; d<3; ++d )
        {
            const scalar x=pts[g[k]][d];
            if( !std::isfinite(x) ) { dest[0]=x; return; }
            corners[k][d]=x;
        }
        std::sort(corners.begin(),corners.end());
        forAll(g,k) for( label d=0; d<3; ++d ) dest[3*k+d]=corners[k][d];
    };
    # ifdef USE_OMP
    # pragma omp parallel for num_threads(threadBudget::requested()) schedule(static) if(ids.size()>1024)
    # endif
    forAll(ids,i) if( eligible(ids[i]) ) key(ids[i],keys[i]);
    auto anchors=[](const QuadKey& quad,auto visit)
    {
        for( label skip=0; skip<4; ++skip )
        {
            Anchor a;
            std::copy_n(quad.begin(),3*skip,a.begin());
            std::copy(quad.begin()+3*(skip+1),quad.end(),a.begin()+3*skip);
            visit(a);
        }
    };
    if( initial )
    {
        quadAnchors_.clear();
        std::set<label> controls;
        auto remember=[&](const QuadKey& shape,label id)
        {
            if( !std::isfinite(shape[0]) ) return;
            anchors(shape,[&](const Anchor& k)
            {
                auto it=quadAnchors_.emplace(k,id);
                if( !it.second && it.first->second!=id ) it.first->second=0;
            });
        };
        const auto& owner=mesh_.owner();
        const auto& neighbour=mesh_.neighbour();
        const auto& cells=mesh_.cells();
        forAll(ids,i)
        {
            if( controls.size()>=4096 ) break;
            const label f=ids[i];
            if( !eligible(f) ) continue;
            label other=-1;
            for( label c:{owner[f],neighbour[f]} )
            {
                for( label h:cells[c] )
                    if( eligible(h) && !q.badFaceTetFaceSet.found(h) && controls.insert(h).second )
                    { other=h; break; }
                if( other>=0 ) break;
            }
            if( other<0 ) continue;
            QuadKey good{};
            key(other,good);
            remember(keys[i],f+1);
            remember(good,-1-other);
        }
        Info<< "Quad matched pairs at assembly " << label(controls.size()) << endl;
    }
    std::set<label> tracked,converted;
    std::map<std::string,label> origins;
    label n=0, fresh=0;
    forAll(ids,i) if( eligible(ids[i]) )
    {
        if( !std::all_of(keys[i].begin(),keys[i].end(),
              [](scalar x){return std::isfinite(x);}) ) continue;
        // Matching is diagnostic only. A split can reuse three corners
        // of a parent. Do not use the association for admission or repair.
        label match=0;
        bool ambiguous=false;
        anchors(keys[i],[&](const Anchor& k)
        {
            const auto it=quadAnchors_.find(k);
            if( it==quadAnchors_.end() || !it->second ) return;
            if( match && match!=it->second ) ambiguous=true;
            match=it->second;
        });
        if( match && !ambiguous ) (match>0 ? tracked : converted).insert(match);
        auto z=quadOrigin_.emplace(keys[i],stage);
        ++origins[z.first->second];
        fresh+=z.second;
        ++n;
    }
    Info<< "Quad trace " << stage << " failed " << n << " new " << fresh << " firstSeen";
    for( const auto& it:origins ) Info<< ' ' << it.first.c_str() << '=' << it.second;
    Info<< " matchedDamaged " << label(tracked.size())
        << " matchedControls " << label(converted.size());
    Info<< endl;
}

label cartesianMeshGenerator::splitFoldedColumns
(
    const scalar targetSkewness,
    const bool skewMode
)
{
    scopeTimer timer_("cartesianMeshGenerator::splitFoldedColumns");
    sectionTimer part_;
    part_.next("fold: evaluate");

    CFMitchOFHardQuality before;
    evaluateOpenFOAMHardQuality(mesh_, before, true, nullptr, true, targetSkewness);
    traceQuads(skewMode ? "smoothed" : "firstFans",before);
    // the faces the columns are built around
    labelList seedFaces;
    if( skewMode )
    {
        DynList<label> s;
        for(const auto& fs : before.fanSkewValues)
            if( fs.first < mesh_.nInternalFaces() )
                s.append(fs.first);
        seedFaces.setSize(s.size());
        forAll(s, i) seedFaces[i] = s[i];
    }
    else
        seedFaces = before.badFaceTetFaceSet.toc();
    Foam::sort(seedFaces);
    if( seedFaces.empty() )
        return 0;
    part_.next("fold: columns");
    labelHashSet layered = layeredPatches();
    const bool viaRename=layered.empty() && !finalLayerNames_.empty();
    if( viaRename )
    {
        // This repair runs after the source patches have been merged. The
        // dictionary can still name only the pieces (e.g. Propeller_0).
        // Reuse the actual rename destinations, excluding mixed-policy
        // walls. Preserve existing selections when the lookup succeeded.
        const auto& patches=mesh_.boundaries();
        forAll(patches,p)
            if( patches[p].patchSize() && finalLayerNames_.found(patches[p].patchName()) )
                layered.insert(p);
        if( !layered.empty() )
            Info<< (skewMode ? "Skew split" : "Fold split")
                << ": restored " << layered.size() << " layered patches after renaming" << endl;
    }
    if( layered.empty() )
        return 0;

    const faceListPMG& faces = mesh_.faces();
    const cellListPMG& cells = mesh_.cells();
    const pointFieldPMG& points = mesh_.points();
    const labelList& owner = mesh_.owner();
    const labelList& neighbour = mesh_.neighbour();
    const label nInternal = mesh_.nInternalFaces();

    auto area = [&](const label faceI)
    {
        const face& f = faces[faceI];
        vector a = vector::zero;
        forAll(f, i)
            a += points[f[i]] ^ points[f.nextLabel(i)];
        return 0.5*mag(a);
    };
    auto sharesPoint = [&](const label fa, const label fb)
    {
        const face& a = faces[fa];
        const face& b = faces[fb];
        forAll(a, i)
            forAll(b, j)
                if( a[i] == b[j] )
                    return true;
        return false;
    };

    // Column discovery only reads this mesh. Constructing the smoother scans
    // every boundary face, so share it across the entire column walk.
    const skewnessSmoother geometry(mesh_, skewnessSmoother::geometryOnly());

    // A thin cell has two large opposite faces (no shared point)
    auto bigFaces = [&](const label cellI, label& fA, label& fB) -> bool
    {
        const cell& c = cells[cellI];
        fA = fB = -1;
        scalar aA = 0, aB = 0;
        forAll(c, i)
        {
            const scalar a = area(c[i]);
            if( a > aA ) { fB = fA; aB = aA; fA = c[i]; aA = a; }
            else if( a > aB ) { fB = c[i]; aB = a; }
        }
        if( fA < 0 || fB < 0 || aB < 0.5*aA || sharesPoint(fA, fB) )
            return false;
        point cc; scalar v;
        geometry.cellCentreAndVolume(cellI, cc, v);
        return v > 0 && v/aA < 0.25*Foam::sqrt(aA);
    };
    auto across = [&](const label faceI, const label cellI)
    {
        return (owner[faceI] == cellI) ? neighbour[faceI] : owner[faceI];
    };

    // Columns: wall face, thin cells from the wall up, top face, core cell
    struct column
    {
        label wallFace;
        DynList<label> cellsUp;
        DynList<label> bottomFaces;   // bottom face of each thin cell
        label topFace;
        label core;
    };
    std::map<label, column> columns;      // by wall face
    labelHashSet inColumn, coreCells;

    auto buildColumn = [&](const label startCell)
    {
        label fA, fB;
        if( inColumn.found(startCell) || !bigFaces(startCell, fA, fB) )
            return;
        // walk from startCell through face 'via' while cells stay thin
        auto walk = [&](label via, DynList<label>& visited, DynList<label>& entry, label& endFace, label& endCell)
        {
            label cellI = startCell;
            endFace = via; endCell = -1;
            for(label k = 0; k < 200; ++k)
            {
                const label next = across(via, cellI);
                if( next < 0 ) { endCell = -1; endFace = via; return; }  // boundary
                label a, b;
                if( !bigFaces(next, a, b) || (a != via && b != via) )
                { endCell = next; endFace = via; return; }
                visited.append(next);
                entry.append(via);
                via = (a == via) ? b : a;
                cellI = next;
            }
        };
        DynList<label> upA, entA, upB, entB;
        label endFaceA, endCellA, endFaceB, endCellB;
        walk(fA, upA, entA, endFaceA, endCellA);
        walk(fB, upB, entB, endFaceB, endCellB);
        // one direction must end on a layered wall face, the other in a core cell
        const bool aIsWall = endCellA < 0 && endFaceA >= nInternal
            && layered.found(mesh_.faceIsInPatch(endFaceA));
        const bool bIsWall = endCellB < 0 && endFaceB >= nInternal
            && layered.found(mesh_.faceIsInPatch(endFaceB));
        if( aIsWall == bIsWall )
            return;
        const DynList<label>& down = aIsWall ? upA : upB;
        const DynList<label>& up = aIsWall ? upB : upA;
        const label wallFace = aIsWall ? endFaceA : endFaceB;
        const label core = aIsWall ? endCellB : endCellA;
        const label topFace = aIsWall ? endFaceB : endFaceA;
        const label corners = faces[wallFace].size();
        if( core < 0 || corners < 4 || corners > 8 || (skewMode && corners != 4)
         || columns.count(wallFace) )
            return;

        column col;
        col.wallFace = wallFace;
        col.core = core;
        col.topFace = topFace;
        // cells from the wall up: reverse of 'down', startCell, then 'up'
        for(label i = down.size() - 1; i >= 0; --i) col.cellsUp.append(down[i]);
        col.cellsUp.append(startCell);
        forAll(up, i) col.cellsUp.append(up[i]);
        // bottom face of each cell: the big face nearer the wall
        label below = wallFace;
        forAll(col.cellsUp, k)
        {
            const label cellI = col.cellsUp[k];
            label a, b;
            bigFaces(cellI, a, b);
            if( faces[a].size() != corners || faces[b].size() != corners )
                return;
            col.bottomFaces.append(below);
            below = (a == below) ? b : a;
        }
        if( below != topFace )
            return;
        // no cell may serve two columns (a core may cap several columns,
        // but may not be another column's thin cell)
        forAll(col.cellsUp, k)
            if( inColumn.found(col.cellsUp[k]) || coreCells.found(col.cellsUp[k]) )
                return;
        if( inColumn.found(core) )
            return;
        forAll(col.cellsUp, k)
            inColumn.insert(col.cellsUp[k]);
        coreCells.insert(core);
        columns.emplace(wallFace, col);
    };

    forAll(seedFaces, i)
    {
        buildColumn(owner[seedFaces[i]]);
        if( neighbour[seedFaces[i]] >= 0 )
            buildColumn(neighbour[seedFaces[i]]);
    }
    if( columns.empty() )
        return 0;

    // Points of each column, layer by layer, in wall-face order (layer 0 is
    // the wall face); empty if the column is not a clean stack of like polygons.
    auto stackOf = [&](const column& col)
    {
        std::vector<labelList> stack;
        const face& w0 = faces[col.wallFace];
        labelList b(w0.size());
        forAll(w0, i) b[i] = w0[i];
        stack.push_back(b);
        forAll(col.cellsUp, k)
        {
            const label cellI = col.cellsUp[k];
            const label bot = col.bottomFaces[k];
            const label top = (k + 1 < col.cellsUp.size()) ? col.bottomFaces[k + 1] : col.topFace;
            const face& topF = faces[top];
            labelList tp(b.size(), -1);
            forAll(cells[cellI], fi)
            {
                const label sf = cells[cellI][fi];
                if( sf == bot || sf == top ) continue;
                const face& s = faces[sf];
                forAll(b, i)
                {
                    const label pos = s.which(b[i]);
                    if( pos < 0 || tp[i] >= 0 ) continue;
                    for(const label dir : {1, -1})
                    {
                        label j = pos;
                        for(label n = 0; n < s.size(); ++n)
                        {
                            j = (dir > 0) ? s.fcIndex(j) : s.rcIndex(j);
                            if( topF.which(s[j]) >= 0 ) { if( tp[i] < 0 ) tp[i] = s[j]; break; }
                            bool isBottom = false;
                            forAll(b, q) if( b[q] == s[j] ) isBottom = true;
                            if( isBottom ) break;
                        }
                    }
                }
            }
            forAll(tp, i)
                if( tp[i] < 0 )
                    return std::vector<labelList>();
            if( tp.size() > 4 )
                forAll(tp, i)
                {
                    const label j = (i+1)%tp.size();
                    if( topF.which(tp[i]) < 0 || topF.which(tp[j]) < 0 ) return std::vector<labelList>();
                    const label x = topF.which(tp[i]), y = topF.which(tp[j]);
                    if( topF.fcIndex(x) != y && topF.rcIndex(x) != y ) return std::vector<labelList>();
                    for( label k = 0; k < i; ++k )
                        if( tp[i] == tp[k] ) return std::vector<labelList>();
                }
            stack.push_back(tp);
            b = tp;
        }
        return stack;
    };

    // Predicted worst signed distance (relative to the layer thickness) of
    // stacked prism centroids to the triangles between them, for diagonal d
    auto predicted = [&](const std::vector<labelList>& st, const label d)
    {
        const label a = d, m = (d + 1) % 4, c = (d + 2) % 4, m2 = (d + 3) % 4;
        scalar worst = GREAT;
        for(const FixedList<label, 3>& tri : {FixedList<label, 3>({a, m, c}), FixedList<label, 3>({c, m2, a})})
        {
            for(std::size_t k = 0; k + 1 < st.size(); ++k)
            {
                // triangle at layer k+1, prisms k (below) and k+1 (above)
                const point p0 = points[st[k+1][tri[0]]], p1 = points[st[k+1][tri[1]]], p2 = points[st[k+1][tri[2]]];
                vector n = (p1 - p0) ^ (p2 - p0);
                n /= mag(n) + VSMALL;
                auto centroid = [&](const std::size_t lo)
                {
                    point g = vector::zero;
                    for(label i = 0; i < 3; ++i)
                        g += points[st[lo][tri[i]]] + points[st[lo+1][tri[i]]];
                    return point(g/6.0);
                };
                const point gBelow = centroid(k);
                const scalar hBelow = mag(points[st[k+1][tri[0]]] - points[st[k][tri[0]]]) + VSMALL;
                scalar dBelow = (p0 - gBelow) & n;   // upwards normal: below is negative side
                // orientation of n unknown: make it point from layer k to k+1
                const vector up = points[st[k+1][tri[0]]] - points[st[k][tri[0]]];
                if( (n & up) < 0 ) { n = -n; dBelow = -dBelow; }
                worst = Foam::min(worst, ((p0 - gBelow) & n)/hBelow);
                if( k + 2 < st.size() )
                {
                    const point gAbove = centroid(k + 1);
                    const scalar hAbove = mag(points[st[k+2][tri[0]]] - points[st[k+1][tri[0]]]) + VSMALL;
                    worst = Foam::min(worst, ((gAbove - p0) & n)/hAbove);
                }
            }
        }
        return worst;
    };

    // Larger polygons have more than two candidate diagonals. The same
    // pair of hairs must divide every cap. For a new topology require
    // a one-to-one cyclic correspondence and complete sides at every
    // level. Columns with hanging or divided sides keep their topology
    // and remain eligible for the interior point repair below.
    auto polygonDiagonal = [&](const column& col, const std::vector<labelList>& st,
                               label& first, label& second)
    {
        const label n = st.front().size();
        forAll(col.cellsUp, k)
        {
            const label ci = col.cellsUp[k];
            const cell& c = cells[ci];
            const label bottom = col.bottomFaces[k];
            const label top = k + 1 < col.cellsUp.size() ? col.bottomFaces[k + 1] : col.topFace;
            if( c.size() != n + 2 ) return false;
            for( label i = 0; i < n; ++i )
            {
                const label j = (i+1)%n;
                bool matched = false;
                for( const label fi : c )
                {
                    if( fi == bottom || fi == top ) continue;
                    const face& side = faces[fi];
                    if( side.size() != 4 ) return false;
                    const label a = side.which(st[k][i]);
                    if( a < 0 ) continue;
                    const label b = side.which(st[k][j]);
                    const label u = side.which(st[k+1][i]);
                    const label v = side.which(st[k+1][j]);
                    if( b >= 0 && u >= 0 && v >= 0 && (a+2)%4 == v && (b+2)%4 == u )
                        matched = true;
                }
                if( !matched ) return false;
            }
        }
        scalar best = 0.05;
        first = second = -1;
        // Minimum signed height of either predicted centre above the
        // triangles of each partial cap. Normalise by local layer height.
        auto margin = [&](const label begin, const label end)
        {
            scalar result = GREAT;
            const label count = (end + n - begin)%n + 1;
            forAll(col.cellsUp, k)
            {
                point lo = Zero, hi = Zero;
                for( label i = 0; i < count; ++i )
                {
                    const label m = (begin+i)%n;
                    lo += points[st[k][m]];
                    hi += points[st[k+1][m]];
                }
                lo /= scalar(count); hi /= scalar(count);
                const point mid = 0.5*(lo+hi);
                const scalar h = mag(hi-lo);
                if( h <= VSMALL ) return scalar(-1);
                for( label lev = k; lev <= k+1; ++lev )
                {
                    face part(count);
                    for( label i = 0; i < count; ++i )
                        part[i] = st[lev][(begin+i)%n];
                    const point ctr = part.centre(static_cast<const pointField&>(points));
                    const vector inward = lev == k ? (ctr-mid) : (mid-ctr);
                    for( label i = 0; i < count; ++i )
                    {
                        const point& a = points[st[lev][(begin+i)%n]];
                        const point& b = points[st[lev][(begin+(i+1)%count)%n]];
                        const vector normal = (a-ctr) ^ (b-ctr);
                        const scalar area = mag(normal);
                        if( area <= VSMALL ) return scalar(-1);
                        result = Foam::min(result, (normal & inward)/(area*h));
                        if( result <= best ) return result;
                    }
                }
            }
            return result;
        };
        for( label a = 0; a < n-2; ++a )
            for( label b = a+2; b < n; ++b )
            {
                if( a == 0 && b == n-1 ) continue;
                const scalar left = margin(a,b);
                if( left <= best ) continue;
                const scalar score = Foam::min(left, margin(b,a));
                if( score > best ) { best = score; first = a; second = b; }
            }
        return first >= 0;
    };


    std::map<label, label> endOf;
    std::map<label, label> diagonalOf;   // wall face -> 0 (points 0-2) or 1 (1-3)
    if( skewMode )
    {
        std::vector<label> skip;
        for(const auto& c : columns)
            if( stackOf(c.second).empty() )
                skip.push_back(c.first);
        for(const label w : skip)
            columns.erase(w);
        if( columns.empty() )
            return 0;
    }
    else
    {
        std::vector<label> skip;
        for(const auto& c : columns)
        {
            const std::vector<labelList> st = stackOf(c.second);
            if( st.empty() ) { skip.push_back(c.first); continue; }
            if( st.front().size() > 4 )
            {
                label a, b;
                if( !polygonDiagonal(c.second, st, a, b) ) skip.push_back(c.first);
                else { diagonalOf[c.first] = a; endOf[c.first] = b; }
                continue;
            }
            const scalar m0 = predicted(st, 0), m1 = predicted(st, 1);
            const scalar best = Foam::max(m0, m1);
            if( best <= 0.05 ) { skip.push_back(c.first); continue; }
            diagonalOf[c.first] = (m0 >= m1) ? 0 : 1;
        }
        for(const label w : skip)
            columns.erase(w);
        if( columns.empty() )
            return 0;
    }

    // The rest is tried in the part of the mesh around the columns: from here on the labels are those of the part
    part_.next("fold: part");
    std::vector<label> columnCells;
    for(const auto& c : columns)
    {
        forAll(c.second.cellsUp, k) columnCells.push_back(c.second.cellsUp[k]);
        columnCells.push_back(c.second.core);
    }
    meshPart part(mesh_, columnCells);
    polyMeshGen& trialMesh = part.mesh();
    const faceListPMG& trialFaces = trialMesh.faces();
    const cellListPMG& trialCells = trialMesh.cells();
    const pointFieldPMG& trialPoints = trialMesh.points();
    {
        const auto faceHere = [&](std::map<label, label>& at)
        {
            std::map<label, label> here;
            for(const auto& e : at) if( columns.count(e.first) ) here[part.faceHere(e.first)] = e.second;
            at.swap(here);
        };
        faceHere(diagonalOf);
        faceHere(endOf);
        std::map<label, column> here;
        for(const auto& c : columns)
        {
            column col = c.second;
            col.wallFace = part.faceHere(col.wallFace);
            col.topFace = part.faceHere(col.topFace);
            col.core = part.cellHere(col.core);
            forAll(col.cellsUp, k)
            {
                col.cellsUp[k] = part.cellHere(col.cellsUp[k]);
                col.bottomFaces[k] = part.faceHere(col.bottomFaces[k]);
            }
            here.emplace(col.wallFace, col);
        }
        columns.swap(here);
    }

    // Build the replacement cells of every column
    auto makeCells = [&](const std::map<label, column>& use, boolList& remove,
                         LongList<faceList>& newCells, std::map<label, faceList>& bSplit,
                         DynList<label>& columnOfNewCell) -> void
    {
        remove = boolList(trialCells.size(), false);
        newCells.clear(); bSplit.clear(); columnOfNewCell.clear();
        std::map<label, std::map<label, faceList>> coreFaceSplit;  // core cell -> face -> triangles
        std::map<label, label> coreColumn;

        for(const auto& cEntry : use)
        {
            const column& col = cEntry.second;
            const label wallFace = cEntry.first;
            // bottom points of the current layer, in wall-face order
            const face& w0 = trialFaces[wallFace];
            labelList b(w0.size());
            forAll(w0, i) b[i] = w0[i];
            const label da = diagonalOf.at(wallFace);
            const label dc = b.size() == 4 ? (da + 2) % 4 : endOf.at(wallFace);

            forAll(col.cellsUp, k)
            {
                const label cellI = col.cellsUp[k];
                const label bot = col.bottomFaces[k];
                const label top = (k + 1 < col.cellsUp.size()) ? col.bottomFaces[k + 1] : col.topFace;
                const cell& c = trialCells[cellI];

                // vertical map: for each bottom point, the top point reached
                // along the side faces (with the chain of points in between)
                labelList tp(b.size(), -1);
                std::vector<DynList<label>> chainUp(b.size());
                const face& topF = trialFaces[top];
                forAll(c, fi)
                {
                    const label sf = c[fi];
                    if( sf == bot || sf == top ) continue;
                    const face& s = trialFaces[sf];
                    forAll(b, i)
                    {
                        const label pos = s.which(b[i]);
                        if( pos < 0 ) continue;
                        // walk both ways from b[i] to the first top point
                        for(const label dir : {1, -1})
                        {
                            DynList<label> chain;
                            label j = pos;
                            for(label n = 0; n < s.size(); ++n)
                            {
                                j = (dir > 0) ? s.fcIndex(j) : s.rcIndex(j);
                                const label p = s[j];
                                if( topF.which(p) >= 0 )
                                {
                                    if( tp[i] < 0 ) { tp[i] = p; chainUp[i] = chain; }
                                    break;
                                }
                                // stop at another bottom point: not vertical
                                bool isBottom = false;
                                forAll(b, q) if( b[q] == p ) isBottom = true;
                                if( isBottom ) break;
                                chain.append(p);
                            }
                        }
                    }
                }
                bool ok = true;
                forAll(tp, i) if( tp[i] < 0 ) ok = false;
                if( !ok ) return;

                // bottom/top faces outward from this cell, split on the diagonal
                const face botOut = outwardFace(trialMesh, bot, cellI);
                const face topOut = outwardFace(trialMesh, top, cellI);
                auto splitOn = [&](const face& f, const label p, const label q, const label marker,
                                   face& withMarker, face& other)
                {
                    const label ip = f.which(p), iq = f.which(q);
                    const face h1 = toFace(polyRange(f, ip, iq));
                    const face h2 = toFace(polyRange(f, iq, ip));
                    if( h1.which(marker) >= 0 ) { withMarker = h1; other = h2; }
                    else { withMarker = h2; other = h1; }
                };
                const label bMarkA = b[(da + 1) % b.size()];         // corner of part A
                const label tMarkA = tp[(da + 1) % b.size()];
                face botA, botB, topA, topB;
                splitOn(botOut, b[da], b[dc], bMarkA, botA, botB);
                splitOn(topOut, tp[da], tp[dc], tMarkA, topA, topB);

                // cut face: b[da] up its chain to tp[da], tp[dc], down to b[dc]
                DynList<label> cut;
                cut.append(b[da]);
                forAll(chainUp[da], i) cut.append(chainUp[da][i]);
                cut.append(tp[da]);
                cut.append(tp[dc]);
                for(label i = chainUp[dc].size() - 1; i >= 0; --i) cut.append(chainUp[dc][i]);
                cut.append(b[dc]);
                face cutF = toFace(cut);

                // orient the cut face outward from A (towards B's corner)
                const vector n = cutF.area(static_cast<const pointField&>(trialPoints));
                const vector toB = trialPoints[b[(dc + 1) % b.size()]] - trialPoints[b[da]];
                if( (n & toB) < 0 )
                    cutF = cutF.reverseFace();
                const vector nCut = cutF.area(static_cast<const pointField&>(trialPoints));
                const point pCut = trialPoints[b[da]];

                // side faces: on A's or B's side of the cut plane (robust to
                // side faces split by hanging nodes)
                DynList<face> sideA, sideB;
                forAll(c, fi)
                {
                    const label sf = c[fi];
                    if( sf == bot || sf == top ) continue;
                    const face s = outwardFace(trialMesh, sf, cellI);
                    if( b.size() > 4 )
                    {
                        // The two bottom endpoints identify the side, even
                        // when its geometric centre crosses the cut plane.
                        forAll(b, i)
                            if( s.which(b[i]) >= 0 && s.which(b[(i+1)%b.size()]) >= 0 )
                            {
                                (i >= da && i < dc ? sideA : sideB).append(s);
                                break;
                            }
                        continue;
                    }
                    point cs = vector::zero;
                    forAll(s, i) cs += trialPoints[s[i]];
                    cs /= s.size();
                    (((cs - pCut) & nCut) < 0 ? sideA : sideB).append(s);
                }

                faceList cellA(3 + sideA.size()), cellB(3 + sideB.size());
                label nA = 0, nB = 0;
                cellA[nA++] = botA; cellA[nA++] = topA; cellA[nA++] = cutF;
                forAll(sideA, i) cellA[nA++] = sideA[i];
                cellB[nB++] = botB; cellB[nB++] = topB; cellB[nB++] = cutF.reverseFace();
                forAll(sideB, i) cellB[nB++] = sideB[i];
                newCells.append(cellA); columnOfNewCell.append(wallFace);
                newCells.append(cellB); columnOfNewCell.append(wallFace);
                remove[cellI] = true;

                if( k == 0 )
                {
                    // the wall face (owned by this cell) becomes two triangles
                    faceList tris(2);
                    tris[0] = botA; tris[1] = botB;
                    bSplit[wallFace] = tris;
                }
                if( k + 1 == col.cellsUp.size() )
                {
                    // core cell: its face on top of the column splits too
                    const face coreOut = outwardFace(trialMesh, top, col.core);
                    face cA, cB;
                    splitOn(coreOut, tp[da], tp[dc], tMarkA, cA, cB);
                    faceList tris(2);
                    tris[0] = cA; tris[1] = cB;
                    coreFaceSplit[col.core][top] = tris;
                    coreColumn[col.core] = wallFace;
                }
                forAll(b, i) b[i] = tp[i];
            }
        }

        // core cells: same faces, with the column tops split
        for(const auto& cf : coreFaceSplit)
        {
            const label cellI = cf.first;
            DynList<face> fl;
            forAll(trialCells[cellI], i)
            {
                const label faceI = trialCells[cellI][i];
                const auto it = cf.second.find(faceI);
                if( it == cf.second.end() )
                    fl.append(outwardFace(trialMesh, faceI, cellI));
                else
                {
                    fl.append(it->second[0]);
                    fl.append(it->second[1]);
                }
            }
            faceList cellF(fl.size());
            forAll(fl, i) cellF[i] = fl[i];
            newCells.append(cellF);
            columnOfNewCell.append(coreColumn[cellI]);
            remove[cellI] = true;
        }
    };

    // The mesh knows a face by its points. Where columns are pinched together, two faces between different new cells can have
    // the same ones: that face would be in three or four cells, and the run ended there (a box with a pocket behind a mouth
    // of a cell, with planned layers). The columns with such a face stay whole. So do those with a face that lies on a wall
    // face of another cell (two walls back to back, where a part has no thickness), where the two would become one inner face,
    // or on a face between two other cells (the same box with larger cells: a triangle of a face divided before).
    std::vector<std::uint64_t> trialKeys;                           // (of the faces before the trials)
    auto makeSoundCells = [&](std::map<label, column>& use, boolList& remove, LongList<faceList>& newCells,
                              std::map<label, faceList>& bSplit, DynList<label>& columnOfNewCell) -> void
    {
        struct inCell { std::uint64_t key; label cell, at; };       // (cell: a new one, or -1 - a cell that stays)
        auto keyOf = [](const face& f)
        {
            std::uint64_t sum = f.size();
            forAll(f, i)
            {
                std::uint64_t x = std::uint64_t(f[i]) + 0x9e3779b97f4a7c15ull;
                x = (x ^ (x >> 30))*0xbf58476d1ce4e5b9ull;
                x = (x ^ (x >> 27))*0x94d049bb133111ebull;
                sum += x ^ (x >> 31);
            }
            return sum;
        };
        label nWhole = 0;
        while( true )
        {
            makeCells(use, remove, newCells, bSplit, columnOfNewCell);
            const label n = newCells.size();
            if( !n ) break;
            std::vector<inCell> all;
            for( label k = 0; k < n; ++k )
                forAll(newCells[k], i) all.push_back({keyOf(newCells[k][i]), k, i});
            const labelList& own = trialMesh.owner();
            const labelList& nbr = trialMesh.neighbour();
            forAll(remove, c)
            {
                if( !remove[c] ) continue;
                forAll(trialCells[c], i)
                {
                    const label f = trialCells[c][i], other = own[f] == c ? nbr[f] : own[f];
                    if( other >= 0 && !remove[other] ) all.push_back({keyOf(trialFaces[f]), -1 - other, f});
                }
            }
            std::sort(all.begin(), all.end(), [](const inCell& x, const inCell& y)
            {
                return x.key != y.key ? x.key < y.key : x.cell != y.cell ? x.cell < y.cell : x.at < y.at;
            });
            // The wall faces of the new cells, and the faces with the points of a new one that only cells that stay have
            std::vector<std::uint64_t> newWalls, besides;
            forAll(remove, c)
            {
                if( !remove[c] ) continue;
                forAll(trialCells[c], i)
                {
                    const label f = trialCells[c][i];
                    if( nbr[f] >= 0 ) continue;
                    const auto split = bSplit.find(f);
                    if( split == bSplit.end() ) newWalls.push_back(keyOf(trialFaces[f]));
                    else forAll(split->second, k) newWalls.push_back(keyOf(split->second[k]));
                }
            }
            std::sort(newWalls.begin(), newWalls.end());
            {
                size_t nBits = 65536;
                while( nBits < 16*all.size() ) nBits *= 2;
                std::vector<std::uint64_t> maybe(nBits/64, 0);      // (most wall faces are ruled out by one look)
                for( const inCell& x : all ) maybe[(x.key & (nBits - 1)) >> 6] |= std::uint64_t(1) << (x.key & 63);
                const label nFaces = trialFaces.size();
                const bool first = trialKeys.empty();
                if( first ) trialKeys.resize(nFaces);
                # ifdef USE_OMP
                # pragma omp parallel for num_threads(listThreads(nFaces)) schedule(static)
                # endif
                for( label f = 0; f < nFaces; ++f )
                {
                    if( first ) trialKeys[f] = keyOf(trialFaces[f]);
                    const std::uint64_t key = trialKeys[f];
                    if( !((maybe[(key & (nBits - 1)) >> 6] >> (key & 63)) & 1) || remove[own[f]] || (nbr[f] >= 0 && remove[nbr[f]]) ) continue;
                    # ifdef USE_OMP
                    # pragma omp critical(foldWalls)
                    # endif
                    besides.push_back(key);
                }
                std::sort(besides.begin(), besides.end());
            }
            auto faceOf = [&](const inCell& x) -> const face& { return x.cell < 0 ? trialFaces[x.at] : newCells[x.cell][x.at]; };
            std::vector<label> drop;
            for( size_t i = 0, e; i < all.size(); i = e )
            {
                for( e = i + 1; e < all.size() && all[e].key == all[i].key; ) ++e;
                if
                (
                    std::binary_search(besides.begin(), besides.end(), all[i].key)
                 || (e - i > 1 && std::binary_search(newWalls.begin(), newWalls.end(), all[i].key))
                )
                {
                    for( size_t j = i; j < e; ++j )
                        if( all[j].cell >= 0 ) drop.push_back(columnOfNewCell[all[j].cell]);
                    continue;
                }
                if( e - i < 2 || (e - i == 2 && all[i].cell != all[i + 1].cell) ) continue;
                for( size_t j = i; j < e; ++j )
                {
                    if( all[j].cell < 0 ) continue;
                    label same = 0;
                    bool twice = false;
                    for( size_t q = i; q < e; ++q )
                        if( q != j && faceOf(all[q]) == faceOf(all[j]) ) { ++same; twice = twice || all[q].cell == all[j].cell; }
                    if( same > 1 || twice ) drop.push_back(columnOfNewCell[all[j].cell]);
                }
            }
            if( drop.empty() ) break;
            const size_t before = use.size();
            for( const label w : drop ) use.erase(w);
            nWhole += before - use.size();
            if( use.size() == before ) { newCells.clear(); break; }
        }
        if( nWhole ) Info<< "Fold split: " << nWhole << " columns stay whole where a face would be in more than two cells, or lie on another one" << endl;
    };

    // Checked locally: the replaced cells and their face neighbours, before
    // (old labels) and after (new cells plus the same neighbours)
    auto withNeighbours = [&](const labelHashSet& set)
    {
        labelHashSet out(set);
        const labelList& own = trialMesh.owner();
        const labelList& nbr = trialMesh.neighbour();
        forAllConstIter(labelHashSet, set, it)
            forAll(trialMesh.cells()[it.key()], i)
            {
                const label faceI = trialMesh.cells()[it.key()][i];
                out.insert(own[faceI]);
                if( nbr[faceI] >= 0 ) out.insert(nbr[faceI]);
            }
        return out;
    };

    part_.next("fold: snapshot");
    const meshStateSnapshot snapshot(trialMesh);
    part_.next("fold: trials");
    std::map<label, column> use = columns;
    regionQuality regionBefore, regionAfter;
    bool valid = false;

    // skew mode: for each column alone, try both diagonals and keep the one
    // that lowers the local maximum skewness most without a validity problem
    if( skewMode )
    {
        std::vector<label> skip;

        // Each column on its own merits, but not one replace and
        // restore per column and diagonal: columns whose regions (their cells and the face
        // neighbours of those) do not overlap are tried together, one
        // replace and restore per colour and diagonal, and each is judged
        // by its own region.
        struct trial
        {
            label wallFace;
            const column* of;
            labelHashSet region;        // before: replaced cells + neighbours
            scalar beforeSkew, bestSkew;
            label bestD;
            regionQuality before;
            label colour;
        };
        std::vector<trial> trials;
        for(const auto& c : columns)
        {
            trial t;
            t.wallFace = c.first;
            t.of = &c.second;
            t.bestSkew = GREAT;
            t.bestD = -1;
            t.colour = -1;
            trials.push_back(t);
        }
        const label nTrials = trials.size();
        const int nThr = nTrials < 32 ? 1 : int(threadBudget::requested());
        trialMesh.owner();      // (made here, not by the threads)
        # ifdef USE_OMP
        # pragma omp parallel for num_threads(nThr) if( nThr > 1 ) schedule(dynamic, 1)
        # endif
        for(label k = 0; k < nTrials; ++k)
        {
            trial& t = trials[k];
            labelHashSet replaced;
            forAll(t.of->cellsUp, i) replaced.insert(t.of->cellsUp[i]);
            replaced.insert(t.of->core);
            t.region = withNeighbours(replaced);
            t.before = evaluateRegion(trialMesh, t.region, targetSkewness);
            t.beforeSkew = t.before.maxSkew;
        }

        // colours: the lowest one free on every cell of the region
        label nColours = 0;
        {
            std::map<label, unsigned long long> takenAt;
            for(trial& t : trials)
            {
                unsigned long long used = 0ull;
                forAllConstIter(labelHashSet, t.region, it)
                {
                    const auto f = takenAt.find(it.key());
                    if( f != takenAt.end() )
                        used |= f->second;
                }
                label colour = 0;
                while( colour < 63 && (used & (1ull << colour)) )
                    ++colour;
                // (beyond 63 overlapping columns: a colour of its own)
                if( colour >= 63 )
                    colour = Foam::max(label(64), nColours);
                else
                    forAllConstIter(labelHashSet, t.region, it)
                        takenAt[it.key()] |= (1ull << colour);
                t.colour = colour;
                nColours = Foam::max(nColours, colour + 1);
            }
        }

        for(label colour = 0; colour < nColours; ++colour)
        {
            std::map<label, column> batch;
            for(const trial& t : trials)
                if( t.colour == colour )
                    batch.emplace(t.wallFace, columns.at(t.wallFace));
            if( batch.empty() )
                continue;

            for(label d = 0; d < 2; ++d)
            {
                for(const auto& b : batch)
                    diagonalOf[b.first] = d;

                boolList remove;
                LongList<faceList> newCells;
                std::map<label, faceList> bSplit;
                DynList<label> columnOfNewCell;
                makeSoundCells(batch, remove, newCells, bSplit, columnOfNewCell);
                if( newCells.size() == 0 )
                    continue;

                part_.next("fold: replace");
                const label first = cellReplacer(trialMesh).replace(remove, newCells, bSplit);
                trialMesh.clearAddressingData();
                part_.next("fold: trials");

                // the new cells of each column
                std::map<label, labelHashSet> createdOf;
                forAll(columnOfNewCell, k)
                    createdOf[columnOfNewCell[k]].insert(first + k);

                std::vector<label> inBatch;
                for(label k = 0; k < nTrials; ++k)
                    if( trials[k].colour == colour )
                        inBatch.push_back(k);
                const label nBatch = inBatch.size();
                trialMesh.owner();
                # ifdef USE_OMP
                # pragma omp parallel for num_threads(nThr) if( nThr > 1 && nBatch >= 32 ) schedule(dynamic, 1)
                # endif
                for(label k = 0; k < nBatch; ++k)
                {
                    trial& t = trials[inBatch[k]];
                    const auto cIt = createdOf.find(t.wallFace);
                    if( cIt == createdOf.end() || cIt->second.empty() )
                        continue;
                    const regionQuality a =
                        evaluateRegion(trialMesh, withNeighbours(cIt->second), targetSkewness);
                    const regionQuality& b = t.before;
                    const bool ok =
                        a.negativeCells <= b.negativeCells && a.openCells <= b.openCells
                     && a.pyramidFaces <= b.pyramidFaces && a.errorNonOrth <= b.errorNonOrth;
                    if( ok && a.maxSkew < t.bestSkew )
                    {
                        t.bestSkew = a.maxSkew;
                        t.bestD = d;
                    }
                }

                part_.next("fold: restore");
                snapshot.restore(trialMesh);
                trialMesh.clearAddressingData();
                part_.next("fold: trials");
            }
        }

        for(const trial& t : trials)
        {
            if( t.bestD < 0 || t.bestSkew >= t.beforeSkew - 1e-6 )
                skip.push_back(t.wallFace);
            else
                diagonalOf[t.wallFace] = t.bestD;
        }
        for(const label w : skip)
            use.erase(w);
        Info<< "Skew split: " << label(columns.size()) << " candidate columns, "
            << label(use.size()) << " lower the local skewness" << endl;
    }
    for(label attempt = 0; attempt < 5 && !use.empty(); ++attempt)
    {
        boolList remove;
        LongList<faceList> newCells;
        std::map<label, faceList> bSplit;
        DynList<label> columnOfNewCell;
        makeSoundCells(use, remove, newCells, bSplit, columnOfNewCell);
        if( newCells.size() == 0 )
            break;

        labelHashSet replaced;
        forAll(remove, cellI)
            if( remove[cellI] )
                replaced.insert(cellI);
        regionBefore = evaluateRegion(trialMesh, withNeighbours(replaced), targetSkewness);

        part_.next("fold: replace");
        const label first = cellReplacer(trialMesh).replace(remove, newCells, bSplit);
        trialMesh.clearAddressingData();
        part_.next("fold: trials");

        labelHashSet created;
        for(label cellI = first; cellI < trialMesh.cells().size(); ++cellI)
            created.insert(cellI);
        std::map<label, regionQuality> cellAfter;
        regionAfter = evaluateRegion(trialMesh, withNeighbours(created), targetSkewness, &cellAfter);

        // skew mode: more faces above 70 degrees are accepted (they do not
        // fail checkMesh), but none may reach 90 and the largest angle may not
        // rise above max(before, 85); face tets may not increase
        valid = skewMode
          ? (
                regionAfter.negativeCells <= regionBefore.negativeCells
             && regionAfter.openCells <= regionBefore.openCells
             && regionAfter.pyramidFaces <= regionBefore.pyramidFaces
             && regionAfter.errorNonOrth <= regionBefore.errorNonOrth
             && regionAfter.maxNonOrtho
                 <= Foam::max(regionBefore.maxNonOrtho, scalar(85)) + 1e-9
             && regionAfter.faceTets <= regionBefore.faceTets
             && regionAfter.maxSkew
                 <= Foam::max(regionBefore.maxSkew, targetSkewness) + 1e-9
             && (
                    regionAfter.aboveTarget < regionBefore.aboveTarget
                 || regionAfter.maxSkew < regionBefore.maxSkew - 1e-9
                )
            )
          : (
                regionAfter.noWorseThan(regionBefore, targetSkewness)
             && regionAfter.faceTets < regionBefore.faceTets
            );

        // a column with any problem in its new cells is left whole
        labelHashSet drop, failedChildren;
        for(const auto& ca : cellAfter)
        {
            const label cellI = ca.first;
            if( cellI < first || cellI - first >= columnOfNewCell.size() )
                continue;
            const regionQuality& c = ca.second;
            const bool problem = skewMode
              ? (c.negativeCells || c.openCells || c.pyramidFaces || c.errorNonOrth)
              : (
                    c.negativeCells || c.openCells || c.pyramidFaces
                 || c.errorNonOrth || c.severeNonOrth || c.aboveTarget
                );
            // The additional post-rename search can span many source
            // patches on a merged wall. A net decrease in the region can
            // mask a new failure on a child of a different column.
            const label column=columnOfNewCell[cellI - first];
            if( viaRename && c.faceTets ) failedChildren.insert(column);
            if( problem || (viaRename && c.faceTets) ) drop.insert(column);
        }

        Info<< "Fold split attempt " << attempt << ": " << label(use.size())
            << " columns; in the region face-tet " << regionAfter.faceTets
            << "/" << regionBefore.faceTets << ", above target "
            << regionAfter.aboveTarget << "/" << regionBefore.aboveTarget
            << ", severe " << regionAfter.severeNonOrth << "/" << regionBefore.severeNonOrth
            << ", pyramids " << regionAfter.pyramidFaces << "/" << regionBefore.pyramidFaces
            << ", negative " << regionAfter.negativeCells << "/" << regionBefore.negativeCells
            << ", max non-ortho " << regionAfter.maxNonOrtho << "/" << regionBefore.maxNonOrtho
            << ", open " << regionAfter.openCells << "; " << label(drop.size())
            << " columns with a problem" << endl;
        // A good quad must not hide damage to another polygonal
        // column in the totals. Retry with the offending columns removed.
        if( !failedChildren.empty() )
            Info<< "Fold split: left " << failedChildren.size()
                << " mapped columns whole after child decomposition checks" << endl;
        if( (viaRename || !endOf.empty()) && !drop.empty() ) valid = false;
        if( valid )
        {
            // what was tried, now in the mesh
            boolList removeCell(mesh_.cells().size(), false);
            forAll(remove, c)
                if( remove[c] )
                    removeCell[part.cellOf(c)] = true;
            const auto inMesh = [&](faceList& fl)
            {
                forAll(fl, i) forAll(fl[i], j) fl[i][j] = part.pointOf(fl[i][j]);
            };
            forAll(newCells, k)
                inMesh(newCells[k]);
            std::map<label, faceList> wallSplit;
            for(const auto& e : bSplit)
            {
                faceList& two = wallSplit[part.faceOf(e.first)];
                two = e.second;
                inMesh(two);
            }
            part_.next("fold: replace");
            cellReplacer(mesh_).replace(removeCell, newCells, wallSplit);
            mesh_.clearAddressingData();
            break;
        }

        part_.next("fold: restore");
        snapshot.restore(trialMesh);
        trialMesh.clearAddressingData();
        part_.next("fold: trials");
        if( drop.empty() )
            break;
        forAllConstIter(labelHashSet, drop, it)
            use.erase(it.key());
    }

    // new cells and faces were appended: restore OpenFOAM's upper-triangular
    // face order (as at the end of meshing)
    part_.next("fold: renumber");
    if( valid )
    {
        polyMeshGenModifier(mesh_).renumberMesh();
        mesh_.clearAddressingData();
        label polygons = 0;
        for( const auto& e : use ) if( endOf.count(e.first) ) ++polygons;
        if( polygons ) Info<< "Fold split: " << polygons << " polygonal columns" << endl;
    }

    Info<< "Fold split: " << label(columns.size()) << " candidate columns, "
        << (valid ? label(use.size()) : 0) << " split; face-tet failures in the region "
        << regionBefore.faceTets << " -> "
        << (valid ? regionAfter.faceTets : regionBefore.faceTets) << endl;
    return valid ? label(use.size()) : 0;
}


std::vector<std::vector<label>> cartesianMeshGenerator::surfaceRegionsByPatch() const
{
    const triSurf& surf = octreePtr_->surface();
    // The pieces of the surface that make up each patch of the mesh. The surface the mesher works on
    // has a patch split at its sharp edges, each piece named <patch>_<number> (a cylinder: its side
    // and its two ends). Looked up by the patch's own name alone, no piece was found for such a
    // patch and the new point of a split wall face stayed in the middle of the flat face: off a
    // curved wall by the face's bulge (0.22 mm on a cylinder of radius 0.35 m with 25 mm cells).
    std::vector<std::vector<label>> regionsOfPatch(mesh_.boundaries().size());
    forAll(mesh_.boundaries(), patchI)
    {
        const word& pName = mesh_.boundaries()[patchI].patchName();
        forAll(surf.patches(), regionI)
        {
            const word& rName = surf.patches()[regionI].name();
            // Prefer the actual merge destination to an inferred name.
            // Before replacement the fallback also handles split labels.
            const auto dest=patchDestinations_.find(rName);
            if( dest!=patchDestinations_.end() )
            {
                if( dest()==pName ) regionsOfPatch[patchI].push_back(regionI);
                continue;
            }
            bool same = (rName == pName);
            if( !same && rName.size() > pName.size() + 1 && rName.compare(0, pName.size(), pName) == 0 && rName[pName.size()] == '_' )
            {
                same = true;
                for( std::size_t k = pName.size() + 1; k < rName.size(); ++k )
                    if( rName[k] < '0' || rName[k] > '9' ) { same = false; break; }
            }
            if( same )
                regionsOfPatch[patchI].push_back(regionI);
        }
    }

    return regionsOfPatch;
}


std::map<word, scalar> cartesianMeshGenerator::wallCellHeights() const
{
    const triSurf& surf = octreePtr_->surface();
    const faceListPMG& faces = mesh_.faces();
    const labelList& own = mesh_.owner();
    const pointFieldPMG& points = polyMeshGenModifier(const_cast<polyMeshGen&>(mesh_)).pointsAccess();
    const scalarField& volumes = mesh_.addressingData().cellVolumes();
    const label from = mesh_.nInternalFaces(), n = faces.size() - from;
    // (a middle value: some 200 000 faces give it as well as all)
    const label step = 1 + n/200000, m = n > 0 ? (n - 1)/step + 1 : 0;
    std::vector<scalar> height(m, 0);
    std::vector<label> patchOf(m, -1);
    # ifdef USE_OMP
    # pragma omp parallel for num_threads(listThreads(16*m)) schedule(dynamic, 256)
    # endif
    for( label k = 0; k < m; ++k )
    {
        const label f = from + k*step;
        const face& g = faces[f];
        point x(vector::zero);
        forAll(g, i) x += points[g[i]];
        x /= g.size();
        vector a(vector::zero);
        for( label i = 1; i + 1 < g.size(); ++i ) a += 0.5*((points[g[i]] - points[g[0]]) ^ (points[g[i + 1]] - points[g[0]]));
        if( volumes[own[f]] <= 0 || mag(a) <= VSMALL ) continue;
        point nearest; scalar distSq; label tri, region = -1;
        octreePtr_->findNearestSurfacePoint(nearest, distSq, tri, region, x);
        patchOf[k] = region;
        height[k] = volumes[own[f]]/mag(a);
    }
    std::vector<std::vector<scalar>> of(surf.patches().size() + 1);
    for( label k = 0; k < m; ++k )
        if( patchOf[k] >= 0 && patchOf[k] < surf.patches().size() )
            for( const size_t p : {size_t(patchOf[k]), of.size() - 1} ) of[p].push_back(height[k]);
    std::map<word, scalar> middle;
    for( size_t p = 0; p < of.size(); ++p )
    {
        if( of[p].empty() ) continue;
        std::nth_element(of[p].begin(), of[p].begin() + of[p].size()/2, of[p].end());
        middle[p + 1 < of.size() ? surf.patches()[p].name() : word()] = of[p][of[p].size()/2];
    }
    return middle;
}


label cartesianMeshGenerator::repairFaceTets
(
    const scalar targetSkewness,
    const bool last,
    const bool alone,
    const CFMitchOFHardQuality* measured
)
{
    scopeTimer timer_("cartesianMeshGenerator::repairFaceTets");
    sectionTimer part_;
    part_.next("faceTet: evaluate");
    CFMitchOFHardQuality local;
    if( !measured ) evaluateOpenFOAMHardQuality(mesh_, local, true, nullptr, true, targetSkewness);
    const auto& before = measured ? *measured : local;
    traceQuads(alone ? "lastFans" : last ? "cutRepair" : "columnSplit",before);
    if( before.badFaceTetFaceSet.empty() )
        return 0;

    part_.next("faceTet: candidates");
    // Split only internal layer faces: faces at least half as large as the
    // largest face of both cells. A fan around the middle of a thin side
    // sliver would make degenerate triangles.
    const faceListPMG& faces = mesh_.faces();
    const cellListPMG& cells = mesh_.cells();
    const pointFieldPMG& points = mesh_.points();
    const labelList& owner = mesh_.owner();
    const labelList& neighbour = mesh_.neighbour();
    auto faceArea = [&](const label faceI)
    {
        const face& f = faces[faceI];
        vector a = vector::zero;
        forAll(f, i)
            a += points[f[i]] ^ points[f.nextLabel(i)];
        return 0.5*mag(a);
    };
    auto largestFace = [&](const label cellI)
    {
        scalar m = 0;
        forAll(cells[cellI], i)
            m = Foam::max(m, faceArea(cells[cellI][i]));
        return m;
    };

    // Candidates: failing faces (internal or wall). Each becomes a triangle
    // fan around one new point. A triangle passes the face-tet test when the
    // owner centre lies behind its plane and the neighbour centre in front,
    // so the new point is placed to maximise the smallest such signed
    // distance; on a wall it is put on the surface (projected onto the face's
    // patch), keeping the wall spacing. A face is split only if every
    // triangle is predicted to pass.
    // Thin side slivers (a face under half the largest face of one of its
    // cells) are left out before the cut-cell repair, for fear of degenerate
    // triangles. They are most of what fails: on a wing with offset layers
    // 1584 of 2498 failing faces. In the last repair of a pass ('last') they
    // are candidates; what guards against poor triangles there is the
    // prediction below (no triangle more non-orthogonal than the face or 70
    // degrees, no more triangles above the skewness target than the face,
    // the new point kept off the face's edges) and, as before, the check of
    // the cells after the split, which undoes what made a cell worse.
    // Why the wider repair is the last step and not this one: the cut-cell
    // repair works on what it is handed, and with 55 faces split for 15
    // beside a shallow junction it stopped with a face at skewness 3.57 that
    // it had cured before, which cost a second quality pass. After it, a
    // split that leaves no cell worse leaves the mesh no worse.
    const skewnessSmoother geometry(mesh_, skewnessSmoother::geometryOnly());
    const auto regionsOfPatch=surfaceRegionsByPatch();
    const nearestOfRegions nearestOfPatch(*octreePtr_);

    std::map<label, point> fanCentre;
    boolList split(faces.size(), false);
    label nSplit = 0, nOffLine = 0, nSliver = 0, nNotAlone = 0, nOtherPoint = 0;

    // In the last repair a split may raise a cell's largest non-orthogonality
    // and skewness only up to what the mesh has somewhere already, and not
    // above the targets of the cut-cell repair. (Each triangle of a face at
    // 75 degrees allowed up to 89; with the cut-cell repair behind this step
    // it took up 104 such triangles above its 80 degrees, with 60 merges and
    // 29 point moves, and the largest skewness of the mesh rose.)
    const scalar repairNonOrtho =
        meshDict_.subOrEmptyDict("cutCell").lookupOrDefault<scalar>("repairMaxNonOrtho", 80);
    const scalar repairSkewness =
        meshDict_.subOrEmptyDict("cutCell").lookupOrDefault<scalar>("repairMaxSkewness", 3.5);
    const scalar orthoCap = Foam::min(before.maxNonOrth, repairNonOrtho);
    const scalar skewCap = Foam::min(before.maxSkew, Foam::min(targetSkewness, repairSkewness));

    // The second round of the last repair ('alone') takes the faces still
    // failing after the first and chooses each fan point with a look at the
    // split on its own: the two cells with the face made a fan around the
    // point, their new centres, and every face of the two, measured as the
    // check of the cells after the split measures them (evaluateRegion). Of
    // the points the search found, the first by margin whose split leaves
    // both cells no worse and with fewer face-tet failures is taken; a face
    // without one is left whole. In the first round a split that is bad on
    // its own (most often the point of largest margin) undoes the good
    // splits of its cells in the check; on Rotor 37, 470 faces had a point
    // other than that one whose split is good on its own.
    const scalar rootVSmallL = Foam::sqrt(VSMALL);
    const scalar cos70L = Foam::cos(70.0*M_PI/180.0);
    // the centre and area of a polygon, as OpenFOAM makes them
    auto polyCA = [](const point* P, const label nP, point& fc, vector& fa)
    {
        point pAvg = vector::zero;
        for(label i = 0; i < nP; ++i) pAvg += P[i];
        pAvg /= nP;
        if( nP == 3 )
        {
            fa = 0.5*((P[1] - P[0]) ^ (P[2] - P[0]));
            fc = pAvg;
            return;
        }
        vector sumA = vector::zero;
        for(label i = 0; i < nP; ++i) sumA += (P[(i + 1) % nP] - P[i]) ^ (pAvg - P[i]);
        const vector sumAHat = sumA/(mag(sumA) + VSMALL);
        scalar sumAn = 0; vector sumAnc = vector::zero;
        for(label i = 0; i < nP; ++i)
        {
            const point& p0 = P[i];
            const point& p1 = P[(i + 1) % nP];
            const scalar an = ((p1 - p0) ^ (pAvg - p0)) & sumAHat;
            sumAn += an; sumAnc += an*(p0 + p1 + pAvg);
        }
        fa = 0.5*sumA;
        fc = (sumAn > VSMALL) ? point(sumAnc/(3.0*sumAn)) : pAvg;
    };
    // one face as evaluateRegion measures it (cn unused for a boundary face)
    struct localFace { bool pyr, tet, err, sev; scalar nonOrth, skew; };
    auto measureFace = [&](const point* P, const label nP, const point& fc, const vector& fa,
                           const point& co, const point& cn, const bool internal)
    {
        auto tet = [](const point& a, const point& b, const point& c, const point& d)
        {
            return ((b - a) ^ (c - a)) & (d - a);
        };
        localFace r{false, false, false, false, 0, 0};
        r.pyr = (fa & (fc - co)) <= 0;
        for(label i = 0; i < nP; ++i)
            if( tet(P[i], P[(i + 1) % nP], fc, co) >= 0 ) r.tet = true;
        if( internal )
        {
            if( (fa & (cn - fc)) <= 0 ) r.pyr = true;
            for(label i = 0; i < nP; ++i)
                if( tet(P[i], P[(i + 1) % nP], fc, cn) <= 0 ) r.tet = true;
            bool base = false;
            for(label b = 0; b < nP && !base; ++b)
            {
                bool ok = true;
                for(label k = 1; k < nP - 1 && ok; ++k)
                {
                    const point& pa = P[(b + k) % nP];
                    const point& pb = P[(b + k + 1) % nP];
                    if( tet(co, P[b], pa, pb) <= 0 || tet(cn, P[b], pb, pa) <= 0 ) ok = false;
                }
                base = ok;
            }
            if( !base ) r.tet = true;
            const vector d = cn - co;
            const scalar ortho = (d & fa)/(mag(d)*mag(fa) + rootVSmallL);
            r.nonOrth = Foam::acos(Foam::min(scalar(1), Foam::max(scalar(-1), ortho)))*180.0/M_PI;
            if( ortho <= SMALL ) r.err = true;
            else if( ortho < cos70L ) r.sev = true;
            const vector Cpf = fc - co;
            const vector sv = Cpf - ((fa & Cpf)/((fa & d) + rootVSmallL))*d;
            const vector svHat = sv/(mag(sv) + rootVSmallL);
            scalar fd = 0.2*mag(d) + rootVSmallL;
            for(label i = 0; i < nP; ++i) fd = Foam::max(fd, mag(svHat & (P[i] - fc)));
            r.skew = mag(sv)/fd;
        }
        else
        {
            bool base = false;
            for(label b = 0; b < nP && !base; ++b)
            {
                bool ok = true;
                for(label k = 1; k < nP - 1 && ok; ++k)
                    if( tet(co, P[b], P[(b + k) % nP], P[(b + k + 1) % nP]) <= 0 ) ok = false;
                base = ok;
            }
            if( !base ) r.tet = true;
            const vector Cpf = fc - co;
            const vector nn = fa/(mag(fa) + rootVSmallL);
            const vector d = nn*(nn & Cpf);
            const vector sv = Cpf - ((fa & Cpf)/((fa & d) + rootVSmallL))*d;
            const vector svHat = sv/(mag(sv) + rootVSmallL);
            scalar fd = 0.4*mag(d) + rootVSmallL;
            for(label i = 0; i < nP; ++i) fd = Foam::max(fd, mag(svHat & (P[i] - fc)));
            r.skew = mag(sv)/fd;
        }
        return r;
    };
    // the centres of the cells next to the candidates (the mesh does not
    // change while the candidates are chosen; one store per thread, and a
    // centre is the same whichever thread makes it)
    auto centre = [&](std::map<label, point>& centreOf, const label cellI) -> const point&
    {
        auto it = centreOf.find(cellI);
        if( it != centreOf.end() ) return it->second;
        point c; scalar v;
        geometry.cellCentreAndVolume(cellI, c, v);
        return centreOf.emplace(cellI, c).first->second;
    };
    // does the split of faceI around c, alone, leave both its cells no worse
    // by the rules of the check after the split, with fewer face-tet failures?
    auto splitAloneGood = [&](const label faceI, const point& c, std::map<label, point>& centreOf)
    {
        const label o = owner[faceI];
        const label n = neighbour[faceI];
        const face& sf = faces[faceI];
        const label nS = sf.size();
        std::vector<point> tri(3*nS);
        std::vector<point> triC(nS);
        std::vector<vector> triA(nS);
        for(label i = 0; i < nS; ++i)
        {
            tri[3*i] = points[sf[i]];
            tri[3*i + 1] = points[sf.nextLabel(i)];
            tri[3*i + 2] = c;
            polyCA(&tri[3*i], 3, triC[i], triA[i]);
        }
        const label nCells = (n >= 0) ? 2 : 1;
        const label cellsAB[2] = {o, n};
        // the new centres
        point newC[2];
        for(label k = 0; k < nCells; ++k)
        {
            const label X = cellsAB[k];
            const cell& cf = cells[X];
            std::vector<point> fcs; std::vector<vector> fas;
            std::vector<point> P;
            for(const label g : cf)
            {
                if( g == faceI )
                {
                    for(label i = 0; i < nS; ++i)
                    {
                        fcs.push_back(triC[i]);
                        fas.push_back(owner[g] == X ? triA[i] : vector(-triA[i]));
                    }
                    continue;
                }
                const face& gf = faces[g];
                P.resize(gf.size());
                forAll(gf, i) P[i] = points[gf[i]];
                point fc; vector fa;
                polyCA(P.data(), gf.size(), fc, fa);
                fcs.push_back(fc);
                fas.push_back(owner[g] == X ? fa : vector(-fa));
            }
            point cEst = vector::zero;
            for(const point& p : fcs) cEst += p;
            cEst /= fcs.size();
            point cc = vector::zero; scalar vol3 = 0;
            forAll(fcs, i)
            {
                const scalar pyr3 = fas[i] & (fcs[i] - cEst);
                cc += pyr3*(0.75*fcs[i] + 0.25*cEst);
                vol3 += pyr3;
            }
            if( !(vol3 > VSMALL) ) return false;
            newC[k] = cc/vol3;
        }
        auto centreAfter = [&](const label X) -> point
        {
            for(label k = 0; k < nCells; ++k) if( cellsAB[k] == X ) return newC[k];
            return centre(centreOf, X);
        };
        label ftB = 0, ftA = 0;
        for(label k = 0; k < nCells; ++k)
        {
            const label X = cellsAB[k];
            label pB = 0, eB = 0, sB = 0, aB = 0, tB = 0, pA = 0, eA = 0, sA = 0, aA = 0, tA = 0;
            scalar mSB = 0, mSA = 0, mNB = 0, mNA = 0;
            std::vector<point> P;
            for(const label g : cells[X])
            {
                const label go = owner[g], gn = neighbour[g];
                const face& gf = faces[g];
                P.resize(gf.size());
                forAll(gf, i) P[i] = points[gf[i]];
                point fc; vector fa;
                polyCA(P.data(), gf.size(), fc, fa);
                const localFace b = measureFace(P.data(), gf.size(), fc, fa, centre(centreOf, go), gn >= 0 ? centre(centreOf, gn) : fc, gn >= 0);
                pB += b.pyr; eB += b.err; sB += b.sev; aB += (b.skew > targetSkewness); tB += b.tet;
                mSB = Foam::max(mSB, b.skew);
                if( gn >= 0 ) mNB = Foam::max(mNB, b.nonOrth);
                if( g == faceI )
                {
                    for(label i = 0; i < nS; ++i)
                    {
                        const localFace a = measureFace(&tri[3*i], 3, triC[i], triA[i], centreAfter(go), gn >= 0 ? centreAfter(gn) : triC[i], gn >= 0);
                        pA += a.pyr; eA += a.err; sA += a.sev; aA += (a.skew > targetSkewness); tA += a.tet;
                        mSA = Foam::max(mSA, a.skew);
                        if( gn >= 0 ) mNA = Foam::max(mNA, a.nonOrth);
                    }
                }
                else
                {
                    const localFace a = measureFace(P.data(), gf.size(), fc, fa, centreAfter(go), gn >= 0 ? centreAfter(gn) : fc, gn >= 0);
                    pA += a.pyr; eA += a.err; sA += a.sev; aA += (a.skew > targetSkewness); tA += a.tet;
                    mSA = Foam::max(mSA, a.skew);
                    if( gn >= 0 ) mNA = Foam::max(mNA, a.nonOrth);
                }
            }
            if
            (
                pA > pB || eA > eB || sA > sB || aA > aB || tA > tB
             || mSA > Foam::max(mSB, targetSkewness) + 1e-9
             || mNA > Foam::max(mNB, orthoCap) + 1e-9
             || mSA > Foam::max(mSB, skewCap) + 1e-9
            )
                return false;
            ftB += tB; ftA += tA;
        }
        return ftA < ftB;
    };
    // Each failing face is judged on the mesh as it is, apart from the other
    // faces: on the threads, into one outcome per face. The outcomes are then
    // taken one after another in the order of the set, as before.
    labelList candidates(before.badFaceTetFaceSet.size());
    {
        label k = 0;
        forAllConstIter(labelHashSet, before.badFaceTetFaceSet, it)
            candidates[k++] = it.key();
    }
    struct candidateOutcome
    {
        bool split, sliver, offLine, notAlone, otherPoint;
        point best;
    };
    std::vector<candidateOutcome> outcome
    (
        candidates.size(),
        candidateOutcome{false, false, false, false, false, vector::zero}
    );
    std::map<label, point> centreOf;
    # ifdef USE_OMP
    # pragma omp parallel for num_threads(threadBudget::requested()) schedule(dynamic, 16) private(centreOf)
    # endif
    for(label kc = 0; kc < candidates.size(); ++kc)
    {
        const label faceI = candidates[kc];
        candidateOutcome& res = outcome[kc];
        const label o = owner[faceI];
        const label n = neighbour[faceI];
        const scalar a = faceArea(faceI);
        const bool sliver = a < 0.5*largestFace(o) || (n >= 0 && a < 0.5*largestFace(n));
        if( sliver && !last )
            continue;

        const face& f = faces[faceI];
        point avg = vector::zero;
        forAll(f, i)
            avg += points[f[i]];
        avg /= f.size();
        vector nf = vector::zero;
        forAll(f, i)
            nf += points[f[i]] ^ points[f.nextLabel(i)];
        nf /= mag(nf) + VSMALL;

        point cO, cN = vector::zero;
        scalar v;
        geometry.cellCentreAndVolume(o, cO, v);
        if( n >= 0 )
            geometry.cellCentreAndVolume(n, cN, v);

        // smallest signed distance of the centres to the fan triangles
        auto marginRaw = [&](const point& c)
        {
            scalar m = GREAT;
            forAll(f, i)
            {
                const point& p0 = points[f[i]];
                const point& p1 = points[f.nextLabel(i)];
                vector nt = (p1 - p0) ^ (c - p0);
                const scalar mt = mag(nt);
                if( mt < VSMALL )
                    return -GREAT;
                nt /= mt;
                m = Foam::min(m, -((cO - c) & nt));
                if( n >= 0 )
                    m = Foam::min(m, (cN - c) & nt);
            }
            return m;
        };

        // Internal faces: a fan that the check of the cells would undo is no
        // candidate (and a cell that gets worse loses all its splits, the good
        // ones with the bad). Each triangle is measured as evaluateRegion
        // measures a face: one more face above 70 degrees, or above the
        // skewness target, than the face it replaces is worse. So no triangle
        // may be more non-orthogonal than the face or 70 degrees, at most one
        // may be above 70 if the face was and none if it was not, and the same
        // for the skewness target; nor may the largest skewness of the
        // triangles exceed the face's or the target. (On a wing with offset
        // layers 909 of 1047 cells undone were undone for their count above
        // 70 degrees, a face at 72 split into four triangles at 72.)
        const scalar rootVS = Foam::sqrt(VSMALL);
        const scalar cos70 = Foam::cos(70.0*M_PI/180.0);
        const vector dOC = cN - cO;
        auto skewOf = [&](const point& fcT, const vector& faT, const point* P, const label nP)
        {
            const vector Cpf = fcT - cO;
            const vector sv = Cpf - ((faT & Cpf)/((faT & dOC) + rootVS))*dOC;
            const vector svHat = sv/(mag(sv) + rootVS);
            scalar fd = 0.2*mag(dOC) + rootVS;
            for(label i = 0; i < nP; ++i)
                fd = Foam::max(fd, mag(svHat & (P[i] - fcT)));
            return mag(sv)/fd;
        };
        bool origSevere = false;
        scalar origSkew = 0, origCos = 1;
        if( n >= 0 )
        {
            // the face's centre and area as OpenFOAM (and evaluateRegion) make them
            point pAvg = vector::zero;
            forAll(f, i) pAvg += points[f[i]];
            pAvg /= f.size();
            vector sumA = vector::zero;
            forAll(f, i) sumA += (points[f.nextLabel(i)] - points[f[i]]) ^ (pAvg - points[f[i]]);
            const vector sumAHat = sumA/(mag(sumA) + VSMALL);
            scalar sumAn = 0;
            vector sumAnc = vector::zero;
            forAll(f, i)
            {
                const point& p0 = points[f[i]];
                const point& p1 = points[f.nextLabel(i)];
                const scalar an = ((p1 - p0) ^ (pAvg - p0)) & sumAHat;
                sumAn += an;
                sumAnc += an*(p0 + p1 + pAvg);
            }
            const vector faF = 0.5*sumA;
            const point fcF = (sumAn > VSMALL) ? point(sumAnc/(3.0*sumAn)) : pAvg;
            origCos = (dOC & faF)/(mag(dOC)*mag(faF) + rootVS);
            origSevere = origCos < cos70;
            std::vector<point> P(f.size());
            forAll(f, i) P[i] = points[f[i]];
            origSkew = skewOf(fcF, faF, P.data(), f.size());
        }
        auto admissible = [&](const point& c)
        {
            if( n < 0 ) return true;
            label nSevere = 0, nAbove = 0;
            scalar maxS = 0;
            forAll(f, i)
            {
                const point P[3] = {points[f[i]], points[f.nextLabel(i)], c};
                const vector faT = 0.5*((P[1] - P[0]) ^ (P[2] - P[0]));
                const point fcT = (P[0] + P[1] + P[2])/3.0;
                const scalar cosT = (dOC & faT)/(mag(dOC)*mag(faT) + rootVS);
                if( cosT < Foam::min(origCos, cos70) - 1e-12 ) return false;
                if( cosT < cos70 ) ++nSevere;
                const scalar sk = skewOf(fcT, faT, P, 3);
                if( sk > targetSkewness ) ++nAbove;
                maxS = Foam::max(maxS, sk);
            }
            return nSevere <= (origSevere ? 1 : 0)
                && nAbove <= (origSkew > targetSkewness ? 1 : 0)
                && maxS <= Foam::max(origSkew, targetSkewness) + 1e-9;
        };
        // Nor may the new point of an internal face come nearer to an edge of
        // the face than a quarter of the vertex average's distance to it: off
        // the normal line the search could otherwise end beside an edge or a
        // point (edges of 3e-6 on a propeller whose shortest was 1.3e-4, and
        // a smallest face fifty times smaller than before).
        std::vector<scalar> edgeClear(f.size(), 0);
        forAll(f, i)
        {
            const point& p0 = points[f[i]];
            const vector e = points[f.nextLabel(i)] - p0;
            edgeClear[i] = 0.25*mag((avg - p0) ^ e)/(mag(e) + VSMALL);
        }
        auto clear = [&](const point& c)
        {
            if( n < 0 ) return true;
            forAll(f, i)
            {
                const point& p0 = points[f[i]];
                const vector e = points[f.nextLabel(i)] - p0;
                if( mag((c - p0) ^ e)/(mag(e) + VSMALL) < edgeClear[i] ) return false;
            }
            return true;
        };
        // the margin of an inadmissible fan is far below any real one, but
        // above that of a degenerate fan, so the search below can leave it
        auto margin = [&](const point& c)
        {
            const scalar m = marginRaw(c);
            if( last && m > -GREAT && (!admissible(c) || !clear(c)) ) return -0.5*GREAT;
            return m;
        };

        scalar warp = 0;
        forAll(f, i)
            warp = Foam::max(warp, mag((points[f[i]] - avg) & nf));
        const scalar gap =
            Foam::min(mag((cO - avg) & nf), n >= 0 ? mag((cN - avg) & nf) : GREAT);

        point best = avg;
        scalar bestMargin = -GREAT;
        // (last repair) the points with a real margin, in the order found
        std::vector<std::pair<scalar, point>> good;
        const label patchI = (n < 0) ? mesh_.faceIsInPatch(faceI) : -1;
        if( patchI >= 0 )
        {
            // wall: the new point must lie on the surface
            // the nearest point of the patch's own surface (of whichever of its pieces is nearest)
            point q = avg;
            scalar nearest = GREAT;
            nearestOfPatch.find(regionsOfPatch[patchI], avg, q, nearest);
            best = q;
            bestMargin = margin(q);
            // At a hanging edge several collinear vertices can pull the
            // arithmetic mean outside the visible part of a wall polygon.
            // Try the true centroid first. If needed, project into each
            // edge's visible half-plane, keeping the candidate near this
            // wall and the existing off-surface and cell guards below.
            if( alone && last && !(bestMargin > 1e-3*gap) && f.size() <= 64 )
            {
                const scalar length = Foam::sqrt(a);
                const point centre = f.centre(static_cast<const pointField&>(points));
                for( const scalar inset : {scalar(0),scalar(0.035),scalar(0.01)} )
                {
                    point x = centre;
                    if( inset > 0 )
                    {
                        for( label sweep=0; sweep<8; ++sweep )
                            forAll(f,i)
                            {
                                const point& p = points[f[i]];
                                const vector e = points[f.nextLabel(i)] - p;
                                const vector grad = e ^ (cO-p);
                                const vector t = grad - (grad & nf)*nf;
                                const scalar deficit = inset*length*mag(t) - (grad & (x-p));
                                // (t no longer than the rounding of what it is made of has no direction: x went to 1e150)
                                if( deficit > 0 && magSqr(t) > max(VSMALL, 1e-16*magSqr(e)*magSqr(cO-p)) )
                                    x += (deficit/magSqr(t))*t;
                            }
                    }
                    if( mag(x-centre) > 0.5*length ) continue;
                    scalar distance;
                    point projected(x);
                    if( nearestOfPatch.find(regionsOfPatch[patchI],x,projected,distance) < 0
                     || distance > sqr(0.01*length) ) continue;
                    const scalar m = margin(projected);
                    if( !(m > 1e-3*gap) ) continue;
                    bool clear = true;
                    forAll(f,i)
                    {
                        const point& p = points[f[i]];
                        const vector e = points[f.nextLabel(i)] - p;
                        if( mag(e ^ (projected-p)) < 0.005*length*mag(e) ) clear = false;
                    }
                    if( !clear ) continue;
                    best = q = projected;
                    bestMargin = m;
                    break;
                }
            }
            // In the last repair a wall face is split only where every
            // triangle lies on the surface as the wall check measures it: no
            // point farther from the patch's surface than a twentieth of the
            // triangle's size. A face that stands off the surface stays one
            // face. (Split, each triangle that holds the point that is off
            // counts as a face off the surface, and a smaller face is off by
            // a smaller distance: four stress meshes counted 9 to 61 faces
            // off as 14 to 84 with no point moved.)
            if( last && bestMargin > -GREAT )
            {
                std::vector<scalar> off(f.size(), 0);
                forAll(f, i)
                {
                    scalar nearestSq = GREAT;
                    point onSurface;
                    nearestOfPatch.find(regionsOfPatch[patchI], points[f[i]], onSurface, nearestSq);
                    off[i] = nearestSq < GREAT ? Foam::sqrt(nearestSq) : scalar(0);
                }
                forAll(f, i)
                {
                    const label j = f.fcIndex(i);
                    const scalar size =
                        Foam::sqrt(0.5*mag((points[f[j]] - points[f[i]]) ^ (q - points[f[i]])));
                    if( Foam::max(off[i], off[j]) > 0.05*size )
                    {
                        bestMargin = -GREAT;
                        break;
                    }
                }
            }
        }
        else
        {
            // interior: search along the face normal through the average
            for(label k = -10; k <= 10; ++k)
            {
                const point c = avg + (0.1*k)*Foam::max(warp, 0.5*gap)*nf;
                const scalar m = margin(c);
                if( alone && m > 1e-3*gap ) good.emplace_back(m, c);
                if( m > bestMargin )
                {
                    bestMargin = m;
                    best = c;
                }
            }

            // Off the line: the point that works need not lie on the normal
            // through the vertex average (a warped quad at a wing's trailing
            // edge: -25 um on the line, +61 um a third of the way to a corner).
            // Seeds a third and two thirds of the way from the average to each
            // point and each edge middle, at five heights; then a compass
            // search from the best, in the face's plane and along its normal,
            // the step halved when no direction gains. Deterministic, and only
            // for faces the line does not cure.
            if( last && !(bestMargin > 1e-3*gap) )
            {
                scalar L = 0;
                forAll(f, i)
                    L = Foam::max(L, mag(points[f[i]] - avg));
                const scalar h = Foam::max(warp, 0.5*gap);
                forAll(f, i)
                {
                    const point& p = points[f[i]];
                    const point q = 0.5*(p + points[f.nextLabel(i)]);
                    for(label j = 1; j <= 2; ++j)
                        for(label s = 0; s < 2; ++s)
                        {
                            const point base = avg + (j/3.0)*((s == 0 ? p : q) - avg);
                            for(label k = -2; k <= 2; ++k)
                            {
                                const point c = base + (0.25*k)*h*nf;
                                const scalar m = margin(c);
                                if( alone && m > 1e-3*gap ) good.emplace_back(m, c);
                                if( m > bestMargin )
                                {
                                    bestMargin = m;
                                    best = c;
                                }
                            }
                        }
                }
                vector e1 = points[f[0]] - avg;
                e1 -= (e1 & nf)*nf;
                e1 /= mag(e1) + VSMALL;
                const vector e2 = nf ^ e1;
                const vector dirs[6] = {e1, -e1, e2, -e2, nf, -nf};
                scalar step = 0.25*L;
                label evals = 0;
                while( step > 1e-3*L && evals < 120 )
                {
                    bool moved = false;
                    for(label d = 0; d < 6; ++d)
                    {
                        const point c = best + step*dirs[d];
                        const scalar m = margin(c);
                        ++evals;
                        if( alone && m > 1e-3*gap ) good.emplace_back(m, c);
                        if( m > bestMargin )
                        {
                            bestMargin = m;
                            best = c;
                            moved = true;
                            break;
                        }
                    }
                    if( !moved )
                        step *= 0.5;
                }
                if( bestMargin > 1e-3*gap )
                    res.offLine = true;
            }
        }

        if( alone && bestMargin > 1e-3*gap )
        {
            if( patchI >= 0 )
                good.emplace_back(bestMargin, best);
            // largest margin first; equal margins in the order found
            std::stable_sort
            (
                good.begin(), good.end(),
                [](const std::pair<scalar, point>& a, const std::pair<scalar, point>& b)
                { return a.first > b.first; }
            );
            bool found = false;
            label tried = 0;
            forAll(good, k)
            {
                if( k > 0 && mag(good[k].second - good[k - 1].second) <= SMALL*(mag(good[k].second) + 1) )
                    continue;
                if( ++tried > 12 ) break;
                if( splitAloneGood(faceI, good[k].second, centreOf) )
                {
                    best = good[k].second;
                    bestMargin = good[k].first;
                    found = true;
                    break;
                }
            }
            // none good on its own: the face is left whole (the first round
            // has tried the point of largest margin)
            if( !found )
            {
                res.notAlone = true;
                continue;
            }
            if( mag(best - good[0].second) > 0 ) res.otherPoint = true;
        }
        if( bestMargin > 1e-3*gap )
        {
            res.split = true;
            res.sliver = sliver;
            res.best = best;
        }
    }
    forAll(candidates, kc)
    {
        const candidateOutcome& res = outcome[kc];
        nOffLine += res.offLine;
        nNotAlone += res.notAlone;
        nOtherPoint += res.otherPoint;
        if( res.split )
        {
            if( res.sliver ) ++nSliver;
            split[candidates[kc]] = true;
            fanCentre[candidates[kc]] = res.best;
            ++nSplit;
        }
    }
    if( alone )
    Info<< "Face-tet repair, second round: " << nSplit << " of " << label(before.badFaceTetFaceSet.size())
        << " failing faces split around a point whose split alone leaves their cells no worse ("
        << nOtherPoint << " not the point of largest margin), " << nNotAlone
        << " left whole without such a point" << endl;
    else if( last )
    Info<< "Face-tet repair candidates: " << nSplit << " of " << label(before.badFaceTetFaceSet.size())
        << " failing faces, " << nOffLine << " with a fan point off the normal line, " << nSliver
        << " smaller than half the largest face of a cell" << endl;
    if( nSplit == 0 )
        return 0;

    part_.next("faceTet: region before");
    // cell -> its faces selected for splitting (cell labels survive)
    std::multimap<label, label> splitFacesOfCell;
    std::unordered_map<label, std::pair<label, label>> cellsOfSplit;
    labelHashSet touched;
    forAll(split, faceI)
        if( split[faceI] )
        {
            splitFacesOfCell.emplace(owner[faceI], faceI);
            cellsOfSplit[faceI] = {owner[faceI], neighbour[faceI]};
            touched.insert(owner[faceI]);
            if( neighbour[faceI] >= 0 )
            {
                splitFacesOfCell.emplace(neighbour[faceI], faceI);
                touched.insert(neighbour[faceI]);
            }
        }

    // Checked locally: a split changes only the two cells' centres and
    // faces, so each touched cell is compared with itself before the split.
    // The attempts are judged without changing the mesh: each cell next to a
    // split face is measured as evaluateRegion measures it on the mesh with
    // the faces split (its centre, openness and every face, each fan's
    // triangles in the face's place), by the same formulas in the same order,
    // and the mesh is split once, with the faces of the attempt that passes.
    // (Each attempt split the whole mesh, measured and put it back from a
    // copy: on a propeller of 18.7 million cells 4.5 s an attempt, up to seven
    // a call.)
    // the face's centre and area as skewnessSmoother makes them (a triangle by
    // its own formula), from its points in order
    auto smootherCA = [](const point* P, const label n, point& c, vector& a)
    {
        if( n == 3 )
        {
            a = 0.5*((P[1] - P[0])^(P[2] - P[0]));
            c = (P[0] + P[1] + P[2])/3.0;
            return;
        }
        point pAvg = vector::zero;
        for(label pI = 0; pI < n; ++pI)
            pAvg += P[pI];
        pAvg /= n;
        vector sumA = vector::zero;
        for(label pI = 0; pI < n; ++pI)
            sumA += (P[(pI + 1) % n] - P[pI])^(pAvg - P[pI]);
        const vector sumAHat = sumA/(mag(sumA) + VSMALL);
        scalar sumAn = 0;
        vector sumAnc = vector::zero;
        for(label pI = 0; pI < n; ++pI)
        {
            const point& p0 = P[pI];
            const point& p1 = P[(pI + 1) % n];
            const scalar an = ((p1 - p0)^(pAvg - p0)) & sumAHat;
            sumAn += an;
            sumAnc += an*(p0 + p1 + pAvg);
        }
        a = 0.5*sumA;
        c = (sumAn > VSMALL) ? point(sumAnc/(3.0*sumAn)) : pAvg;
    };
    // the points of face g, or of the k-th triangle of its fan
    auto pointsOf = [&](const label g, DynList<point, 16>& P)
    {
        const face& f = faces[g];
        P.setSize(f.size());
        forAll(f, i)
            P[i] = points[f[i]];
    };
    auto triangleOf = [&](const label g, const label k, const point& m, point* P)
    {
        const face& f = faces[g];
        P[0] = points[f[k]];
        P[1] = points[f.nextLabel(k)];
        P[2] = m;
    };
    // skewnessSmoother::cellCentreAndVolume of cell X, with its split faces
    // as fans if withSplits
    auto cellCentreOf = [&](const label X, const bool withSplits, point& c, scalar& v)
    {
        DynList<point, 64> fcs;
        DynList<vector, 64> fas;
        DynList<point, 16> P;
        point Q[3];
        point cEst = vector::zero;
        for(const label g : cells[X])
        {
            const bool own = owner[g] == X;
            if( withSplits && split[g] )
            {
                const point& m = fanCentre.at(g);
                forAll(faces[g], k)
                {
                    triangleOf(g, k, m, Q);
                    point fc; vector fa;
                    smootherCA(Q, 3, fc, fa);
                    if( !own ) fa = -fa;
                    cEst += fc;
                    fcs.append(fc);
                    fas.append(fa);
                }
                continue;
            }
            pointsOf(g, P);
            point fc; vector fa;
            smootherCA(&P[0], P.size(), fc, fa);
            if( !own ) fa = -fa;
            cEst += fc;
            fcs.append(fc);
            fas.append(fa);
        }
        cEst /= fcs.size();
        c = vector::zero;
        scalar vol3 = 0;
        forAll(fcs, i)
        {
            const scalar pyr3Vol = fas[i] & (fcs[i] - cEst);
            c += pyr3Vol*(0.75*fcs[i] + 0.25*cEst);
            vol3 += pyr3Vol;
        }
        if( Foam::mag(vol3) > VSMALL )
            c /= vol3;
        else
            c = cEst;
        v = vol3/3.0;
    };
    // cellIsOpen of cell X, with its split faces as fans if withSplits
    auto openOf = [&](const label X, const bool withSplits)
    {
        vector sum = vector::zero, magSum = vector::zero;
        DynList<point, 16> P;
        point Q[3];
        auto add = [&](const point* R, const label n, const bool own)
        {
            vector a = vector::zero;
            for(label k = 0; k < n; ++k)
                a += R[k] ^ R[(k + 1) % n];
            a *= 0.5;
            sum += own ? a : -a;
            magSum += cmptMag(a);
        };
        for(const label g : cells[X])
        {
            const bool own = owner[g] == X;
            if( withSplits && split[g] )
            {
                const point& m = fanCentre.at(g);
                forAll(faces[g], k)
                {
                    triangleOf(g, k, m, Q);
                    add(Q, 3, own);
                }
                continue;
            }
            pointsOf(g, P);
            add(&P[0], P.size(), own);
        }
        return cmptMax(cmptMag(sum)) > 1e-6*cmptMax(magSum);
    };
    // one face as evaluateRegion measures it (cn null for a boundary face)
    struct regionFaceResult { bool pyr, tet; label err, sev; scalar nonOrth, skew; };
    const scalar rootVSmallR = Foam::sqrt(VSMALL);
    const scalar cos70R = Foam::cos(70.0*M_PI/180.0);
    auto regionFace = [&](const point* P, const label n, const point& co, const point* cn)
    {
        auto signedTet = [](const point& a, const point& b, const point& c, const point& d)
        {
            return ((b - a) ^ (c - a)) & (d - a);
        };
        point fc = vector::zero; vector fa = vector::zero;
        {
            point pAvg = vector::zero;
            for(label i = 0; i < n; ++i) pAvg += P[i];
            pAvg /= n;
            vector sumA = vector::zero;
            for(label i = 0; i < n; ++i) sumA += (P[(i + 1) % n] - P[i]) ^ (pAvg - P[i]);
            const vector sumAHat = sumA/(mag(sumA) + VSMALL);
            scalar sumAn = 0; vector sumAnc = vector::zero;
            for(label i = 0; i < n; ++i)
            {
                const point& p0 = P[i];
                const point& p1 = P[(i + 1) % n];
                const scalar an = ((p1 - p0) ^ (pAvg - p0)) & sumAHat;
                sumAn += an; sumAnc += an*(p0 + p1 + pAvg);
            }
            fa = 0.5*sumA;
            fc = (sumAn > VSMALL) ? point(sumAnc/(3.0*sumAn)) : pAvg;
        }
        regionFaceResult r{false, false, 0, 0, 0, 0};
        r.pyr = (fa & (fc - co)) <= 0;
        for(label i = 0; i < n; ++i)
            if( signedTet(P[i], P[(i + 1) % n], fc, co) >= 0 )
                r.tet = true;
        if( cn )
        {
            if( (fa & (*cn - fc)) <= 0 ) r.pyr = true;
            for(label i = 0; i < n; ++i)
                if( signedTet(P[i], P[(i + 1) % n], fc, *cn) <= 0 )
                    r.tet = true;
            bool base = false;
            for(label b = 0; b < n && !base; ++b)
            {
                bool ok = true;
                for(label k = 1; k < n - 1 && ok; ++k)
                {
                    const point& pa = P[(b + k) % n];
                    const point& pb = P[(b + k + 1) % n];
                    if( signedTet(co, P[b], pa, pb) <= 0
                     || signedTet(*cn, P[b], pb, pa) <= 0 )
                        ok = false;
                }
                base = ok;
            }
            if( !base ) r.tet = true;

            const vector d = *cn - co;
            const scalar ortho = (d & fa)/(mag(d)*mag(fa) + rootVSmallR);
            r.nonOrth = Foam::acos(Foam::min(scalar(1), Foam::max(scalar(-1), ortho)))*180.0/M_PI;
            if( ortho <= SMALL ) r.err = 1;
            else if( ortho < cos70R ) r.sev = 1;

            const vector Cpf = fc - co;
            const vector sv = Cpf - ((fa & Cpf)/((fa & d) + rootVSmallR))*d;
            const vector svHat = sv/(mag(sv) + rootVSmallR);
            scalar fd = 0.2*mag(d) + rootVSmallR;
            for(label i = 0; i < n; ++i) fd = Foam::max(fd, mag(svHat & (P[i] - fc)));
            r.skew = mag(sv)/fd;
        }
        else
        {
            bool base = false;
            for(label b = 0; b < n && !base; ++b)
            {
                bool ok = true;
                for(label k = 1; k < n - 1 && ok; ++k)
                    if( signedTet(co, P[b], P[(b + k) % n], P[(b + k + 1) % n]) <= 0 )
                        ok = false;
                base = ok;
            }
            if( !base ) r.tet = true;

            const vector Cpf = fc - co;
            const vector nn = fa/(mag(fa) + rootVSmallR);
            const vector d = nn*(nn & Cpf);
            const vector sv = Cpf - ((fa & Cpf)/((fa & d) + rootVSmallR))*d;
            const vector svHat = sv/(mag(sv) + rootVSmallR);
            scalar fd = 0.4*mag(d) + rootVSmallR;
            for(label i = 0; i < n; ++i) fd = Foam::max(fd, mag(svHat & (P[i] - fc)));
            r.skew = mag(sv)/fd;
        }
        return r;
    };
    // The cells of S (each once) as evaluateRegion(S, perCell) counts them,
    // into per (in the order of S); returns the face-tet failures of the
    // faces of S's cells, each face (each triangle of a fan) once.
    labelList slotOf(cells.size(), -1);
    std::vector<unsigned char> newFailure;
    auto measureCells = [&](const labelList& S, const bool withSplits, std::vector<regionQuality>& per)
    {
        const label nS = S.size();
        forAll(S, k)
            slotOf[S[k]] = k;
        std::vector<point> cc(nS);
        per.assign(nS, regionQuality());
        newFailure.assign(nS,0);
        # ifdef USE_OMP
        # pragma omp parallel for num_threads(threadBudget::requested()) schedule(dynamic, 64)
        # endif
        for(label k = 0; k < nS; ++k)
        {
            point c; scalar v;
            cellCentreOf(S[k], withSplits, c, v);
            cc[k] = c;
            per[k].negativeCells = !(v > 0);
            per[k].openCells = openOf(S[k], withSplits);
        }
        label nFaceTets = 0;
        # ifdef USE_OMP
        # pragma omp parallel for num_threads(threadBudget::requested()) schedule(dynamic, 64) reduction(+ : nFaceTets)
        # endif
        for(label k = 0; k < nS; ++k)
        {
            const label X = S[k];
            regionQuality& pc = per[k];
            DynList<point, 16> P;
            point Q[3];
            for(const label g : cells[X])
            {
                const label o = owner[g], n = neighbour[g];
                point co, cn;
                auto centreAt = [&](const label Y, point& out)
                {
                    if( slotOf[Y] >= 0 )
                        out = cc[slotOf[Y]];
                    else
                    {
                        scalar v;
                        cellCentreOf(Y, withSplits, out, v);
                    }
                };
                centreAt(o, co);
                if( n >= 0 ) centreAt(n, cn);
                // each face of the region counted once: by its owner if
                // that is in S
                const bool counted = (o == X) || slotOf[o] < 0;
                auto take = [&](const regionFaceResult& r)
                {
                    pc.pyramidFaces += r.pyr;
                    pc.faceTets += r.tet;
                    pc.aboveTarget += (r.skew > targetSkewness);
                    pc.maxSkew = Foam::max(pc.maxSkew, r.skew);
                    if( n >= 0 ) pc.maxNonOrtho = Foam::max(pc.maxNonOrtho, r.nonOrth);
                    pc.errorNonOrth += r.err;
                    pc.severeNonOrth += r.sev;
                    if( counted && r.tet ) ++nFaceTets;
                    // Aggregate counts can hide a new failure next to a
                    // healed fan. Reject that local choice on both sides
                    // and let the existing retry remove incident splits.
                    if( withSplits && r.tet && n>=0 && faces[g].size()==4
                     && !before.badFaceTetFaceSet.found(g) ) newFailure[k]=1;
                };
                if( withSplits && split[g] )
                {
                    const point& m = fanCentre.at(g);
                    forAll(faces[g], i)
                    {
                        triangleOf(g, i, m, Q);
                        take(regionFace(Q, 3, co, n >= 0 ? &cn : nullptr));
                    }
                    continue;
                }
                pointsOf(g, P);
                take(regionFace(&P[0], P.size(), co, n >= 0 ? &cn : nullptr));
            }
        }
        forAll(S, k)
            slotOf[S[k]] = -1;
        return nFaceTets;
    };

    labelList touchedCells(touched.toc());
    Foam::sort(touchedCells);
    std::vector<regionQuality> cellBefore;
    const label faceTetsBefore = measureCells(touchedCells, false, cellBefore);
    auto before0f = [&](const label cellI) -> const regionQuality&
    {
        const label* at = std::lower_bound(touchedCells.begin(), touchedCells.end(), cellI);
        return cellBefore[at - touchedCells.begin()];
    };

    label faceTetsAfter = 0;
    bool valid = false;
    for(label attempt = 0; attempt < 10 && nSplit > 0; ++attempt)
    {
        part_.next("faceTet: region after");
        // cells still next to a split face (in rising order)
        labelList active;
        {
            DynList<label> a;
            for(const auto& cf : splitFacesOfCell)
                if( split[cf.second] && (a.size() == 0 || a[a.size() - 1] != cf.first) )
                    a.append(cf.first);
            active.setSize(a.size());
            forAll(a, i)
                active[i] = a[i];
        }

        std::vector<regionQuality> cellAfter;
        faceTetsAfter = measureCells(active, true, cellAfter);

        // a cell whose own counts got worse keeps its faces whole
        labelHashSet worse;
        label activeBefore = 0;
        forAll(active, k)
        {
            const regionQuality& a = cellAfter[k];
            const regionQuality& b = before0f(active[k]);
            activeBefore += b.faceTets;
            if
            (
                newFailure[k] || !a.noWorseThan(b, targetSkewness) || a.faceTets > b.faceTets
             || (last && a.maxNonOrtho > Foam::max(b.maxNonOrtho, orthoCap) + 1e-9)
             || (last && a.maxSkew > Foam::max(b.maxSkew, skewCap) + 1e-9)
            )
                worse.insert(active[k]);
        }

        valid = worse.empty() && faceTetsAfter < activeBefore;
        Info<< "Face-tet repair attempt " << attempt << ": " << nSplit
            << " splits, " << label(active.size()) << " cells checked, "
            << label(worse.size()) << " got worse" << endl;
        if( valid )
            break;

        if( worse.empty() )
            break;
        // After six attempts the cells next to them keep theirs whole too, a ring more each time: a cell that
        // loses a split can make the next one worse, and such chains outlasted the attempts (70 cells left of
        // 320598 on a propeller, and all of its 260053 splits undone for them).
        for( label ring = 5; ring <= attempt; ++ring )
        {
            labelHashSet next;
            forAllConstIter(labelHashSet, worse, it)
            {
                const auto range = splitFacesOfCell.equal_range(it.key());
                for(auto r = range.first; r != range.second; ++r)
                {
                    if( !split[r->second] ) continue;
                    const std::pair<label, label>& two = cellsOfSplit[r->second];
                    next.insert(two.first);
                    if( two.second >= 0 ) next.insert(two.second);
                }
            }
            worse += next;
        }
        forAllConstIter(labelHashSet, worse, it)
        {
            const auto range = splitFacesOfCell.equal_range(it.key());
            for(auto r = range.first; r != range.second; ++r)
                if( split[r->second] )
                {
                    split[r->second] = false;
                    --nSplit;
                }
        }
    }

    if( valid )
    {
        part_.next("faceTet: decompose");
        decomposeFaces decomposer(mesh_);
        decomposer.decomposeMeshFaces(split);
        part_.next("faceTet: place and clear");
        {
            // place each new fan point (third vertex of the fan triangles)
            const VRWGraph& newFaces = decomposer.newFacesForFace();
            const faceListPMG& nfaces = mesh_.faces();
            pointFieldPMG& pts = mesh_.points();
            forAll(split, faceI)
                if( split[faceI] && newFaces.sizeOfRow(faceI) )
                    pts[nfaces[newFaces(faceI, 0)][2]] = fanCentre[faceI];
        }
        mesh_.clearAddressingData();
    }

    Info<< "Face-tet repair: split " << (valid ? nSplit : 0) << " faces; "
        << "face-tet failures in the touched cells "
        << faceTetsBefore << " -> "
        << (valid ? faceTetsAfter : faceTetsBefore) << endl;

    if( !valid )
        return 0;
    return nSplit;
}


label cartesianMeshGenerator::reduceSkewness
(
    const scalar threshold,
    const label maxSweeps
)
{
    // The smoother finds its targets itself (one scan, then only near
    // moved points). The result is checked on the cells around the moved
    // points only: as smoothed, and with the original positions put back.
    scopeTimer timer_("cartesianMeshGenerator::reduceSkewness");
    if( std::getenv("CFMESH_TRACE_QUADS") )
    {
        quadOrigin_.clear();
        CFMitchOFHardQuality initial;
        evaluateOpenFOAMHardQualityNow(mesh_,initial,true,nullptr,true,threshold);
        traceQuads("assembled",initial);
    }
    skewnessSmoother smoother(mesh_);
    // The snapped constraint planner can resolve a temporary bad quad
    // in bulk splitting. An earlier veto changed the refinement sites
    // and stranded a solvable layer. Enhanced snapped layers benefit
    // from checking both centres during the initial line search.
    // Keep the original legacy path unchanged at this stage.
    const bool protectQuads = cutCellMesher::enabled(meshDict_)
        || (meshDict_.isDict("boundaryLayers")
         && selectedBoundaryLayerArchitecture(meshDict_) == "legacyEnhanced");
    const label nMoved = smoother.smooth(threshold, maxSweeps, protectQuads);
    mesh_.clearAddressingData();
    if( nMoved == 0 )
        return 0;

    labelHashSet region;
    {
        const VRWGraph& pointCells = mesh_.addressingData().pointCells();
        for(const auto& po : smoother.originalPositions())
            for(label i = 0; i < pointCells.sizeOfRow(po.first); ++i)
                region.insert(pointCells(po.first, i));
    }

    pointFieldPMG& points = mesh_.points();
    const regionQuality after = evaluateRegion(region, threshold);
    std::vector<std::pair<label, point>> smoothed;
    for(const auto& po : smoother.originalPositions())
    {
        smoothed.emplace_back(po.first, points[po.first]);
        points[po.first] = po.second;
    }
    mesh_.clearAddressingData();
    const regionQuality before = evaluateRegion(region, threshold);

    auto errors = [](const regionQuality& r)
    {
        return r.negativeCells + r.pyramidFaces + r.errorNonOrth + r.openCells;
    };
    const label eB = errors(before), eA = errors(after);
    const bool valid =
        after.severeNonOrth <= before.severeNonOrth
     && (
            eA < eB
          ? after.maxSkew <= Foam::max(before.maxSkew, threshold)
          : (
                eA == eB
             && after.negativeCells <= before.negativeCells
             && after.pyramidFaces <= before.pyramidFaces
             && after.maxSkew <= before.maxSkew
            )
        );

    Info<< "Skewness smoothing: " << label(region.size()) << " cells around "
        << label(smoothed.size()) << " moved points; max skewness there "
        << before.maxSkew << " -> " << after.maxSkew << ", faces above "
        << threshold << ": " << before.aboveTarget << " -> " << after.aboveTarget
        << ", validity errors " << eB << " -> " << eA
        << (valid ? " (kept)" : " (undone)") << endl;

    if( valid )
        for(const auto& ps : smoothed)
            points[ps.first] = ps.second;
    mesh_.clearAddressingData();
    return valid ? nMoved : 0;
}


cartesianMeshGenerator::regionQuality
cartesianMeshGenerator::evaluateRegion
(
    const labelHashSet& cells,
    const scalar targetSkewness,
    std::map<label, regionQuality>* perCell,
    trialMetrics* trial
) const
{
    return evaluateRegion(mesh_, cells, targetSkewness, perCell, trial);
}


cartesianMeshGenerator::regionQuality
cartesianMeshGenerator::evaluateRegion
(
    const polyMeshGen& mesh,
    const labelHashSet& cells,
    const scalar targetSkewness,
    std::map<label, regionQuality>* perCell,
    trialMetrics* trial
)
{
    // Same formulas as checkMesh (via skewnessSmoother's OpenFOAM-exact cell
    // centres), evaluated only on the given cells and every face they own;
    // neighbour cells outside the set contribute their centres only.
    // The centres and the result of each face are made on the threads into
    // lists; the counts, maxima and per-cell tables are then filled one cell
    // and one face after another in the order of the sets, as before (and
    // the centre of a neighbour cell outside the set is the same whenever it
    // is made: the mesh does not change in here).
    const skewnessSmoother geom(const_cast<polyMeshGen&>(mesh), skewnessSmoother::geometryOnly());
    const faceListPMG& faces = mesh.faces();
    const cellListPMG& cellList = mesh.cells();
    const pointFieldPMG& points = mesh.points();
    const labelList& owner = mesh.owner();
    const labelList& neighbour = mesh.neighbour();
    const scalar rootVSmall = Foam::sqrt(VSMALL);
    const scalar cos70 = Foam::cos(70.0*M_PI/180.0);
    const int nT = threadBudget::requested();

    regionQuality r;
    // Each cell's centre by its place in one list: the cells of the set
    // first, in its order, then the other cells next to their faces. A cell
    // finds its place through a hash map, once; the faces keep the places of
    // their two cells. (A std::map looked up for every face, here and for
    // the per-cell tables, was most of the time of this on a large region.)
    std::unordered_map<label, label> slot;

    // the cells of the set, in its order
    labelList cellsOf(cells.size());
    {
        label k = 0;
        forAllConstIter(labelHashSet, cells, it)
            cellsOf[k++] = it.key();
    }
    const label nSetCells = cellsOf.size();
    if( trial ) trial->volumes.setSize(nSetCells);
    List<point> setCentre(nSetCells);
    List<char> setNeg(nSetCells), setOpen(nSetCells);
    # ifdef USE_OMP
    # pragma omp parallel for num_threads(nT) schedule(dynamic, 64) if(nSetCells >= 128)
    # endif
    for(label k = 0; k < nSetCells; ++k)
    {
        point c; scalar v;
        geom.cellCentreAndVolume(cellsOf[k], c, v);
        setCentre[k] = c;
        if( trial ) trial->volumes[k] = v;
        setNeg[k] = !(v > 0);
        setOpen[k] = cellIsOpen(mesh, cellsOf[k]);
    }

    labelHashSet regionFaces;
    slot.reserve(4*nSetCells + 16);
    // (each cell's table, for the faces below)
    std::vector<regionQuality*> pcOf(perCell ? nSetCells : 0, nullptr);
    for(label k = 0; k < nSetCells; ++k)
    {
        const label cellI = cellsOf[k];
        slot.emplace(cellI, k);
        const bool neg = setNeg[k], open = setOpen[k];
        if( neg ) ++r.negativeCells;
        if( open ) ++r.openCells;
        if( perCell )
        {
            regionQuality& pc = (*perCell)[cellI];
            pc.negativeCells += neg;
            pc.openCells += open;
            pcOf[k] = &pc;
        }
        forAll(cellList[cellI], i)
            regionFaces.insert(cellList[cellI][i]);
    }

    // the faces, in the order of their set; the centres of the cells next
    // to them that are not in the set yet
    labelList facesOf(regionFaces.size());
    {
        label k = 0;
        forAllConstIter(labelHashSet, regionFaces, it)
            facesOf[k++] = it.key();
    }
    const label nRegionFaces = facesOf.size();
    // the places of each face's owner and neighbour (-1: none)
    labelList fOwnSlot(nRegionFaces), fNeiSlot(nRegionFaces);
    List<point> centre;
    {
        DynList<label> outside;
        forAll(facesOf, k)
        {
            label* at[2] = {&fOwnSlot[k], &fNeiSlot[k]};
            const label both[2] = {owner[facesOf[k]], neighbour[facesOf[k]]};
            for(label j = 0; j < 2; ++j)
            {
                const label cellI = both[j];
                if( cellI < 0 ) { *at[j] = -1; continue; }
                const auto it = slot.emplace(cellI, nSetCells + outside.size());
                if( it.second )
                    outside.append(cellI);
                *at[j] = it.first->second;
            }
        }
        centre.setSize(nSetCells + outside.size());
        for(label k = 0; k < nSetCells; ++k)
            centre[k] = setCentre[k];
        # ifdef USE_OMP
        # pragma omp parallel for num_threads(nT) schedule(dynamic, 64) if(nSetCells >= 128)
        # endif
        for(label k = 0; k < outside.size(); ++k)
        {
            scalar v;
            geom.cellCentreAndVolume(outside[k], centre[nSetCells + k], v);
        }
    }

    auto signedTet = [&](const point& a, const point& b, const point& c, const point& d)
    {
        return ((b - a) ^ (c - a)) & (d - a);
    };

    List<char> fBadPyr(nRegionFaces), fBadTet(nRegionFaces);
    List<char> fErrorNonOrth(nRegionFaces), fSevereNonOrth(nRegionFaces);
    List<scalar> fNonOrth(nRegionFaces), fSkew(nRegionFaces);
    if( trial ) trial->weights.setSize(nRegionFaces, scalar(0.5));

    # ifdef USE_OMP
    # pragma omp parallel for num_threads(nT) schedule(dynamic, 64) if(nSetCells >= 128)
    # endif
    for(label kf = 0; kf < nRegionFaces; ++kf)
    {
        const label faceI = facesOf[kf];
        const face& f = faces[faceI];
        // OpenFOAM face centre/area
        point fc = vector::zero; vector fa = vector::zero;
        {
            point pAvg = vector::zero;
            forAll(f, i) pAvg += points[f[i]];
            pAvg /= f.size();
            vector sumA = vector::zero;
            forAll(f, i) sumA += (points[f.nextLabel(i)] - points[f[i]]) ^ (pAvg - points[f[i]]);
            const vector sumAHat = sumA/(mag(sumA) + VSMALL);
            scalar sumAn = 0; vector sumAnc = vector::zero;
            forAll(f, i)
            {
                const point& p0 = points[f[i]];
                const point& p1 = points[f.nextLabel(i)];
                const scalar an = ((p1 - p0) ^ (pAvg - p0)) & sumAHat;
                sumAn += an; sumAnc += an*(p0 + p1 + pAvg);
            }
            fa = 0.5*sumA;
            fc = (sumAn > VSMALL) ? point(sumAnc/(3.0*sumAn)) : pAvg;
        }
        const label n = neighbour[faceI];
        const point& co = centre[fOwnSlot[kf]];
        char lastErrorNonOrth = 0, lastSevereNonOrth = 0;
        scalar nonOrth = 0;

        // pyramids
        bool badPyr = (fa & (fc - co)) <= 0;
        // face tets: owner fan with the face centre, neighbour fan, base point
        bool badTet = false;
        forAll(f, i)
            if( signedTet(points[f[i]], points[f.nextLabel(i)], fc, co) >= 0 )
                badTet = true;

        scalar skew;
        if( n >= 0 )
        {
            const point& cn = centre[fNeiSlot[kf]];
            if( (fa & (cn - fc)) <= 0 ) badPyr = true;
            if( trial )
            {
                const scalar a = mag(fa & (fc - co)), b = mag(fa & (cn - fc));
                trial->weights[kf] = Foam::min(a, b)/Foam::max(a + b, VSMALL);
            }
            forAll(f, i)
                if( signedTet(points[f[i]], points[f.nextLabel(i)], fc, cn) <= 0 )
                    badTet = true;
            bool base = false;
            for(label b = 0; b < f.size() && !base; ++b)
            {
                bool ok = true;
                for(label k = 1; k < f.size() - 1 && ok; ++k)
                {
                    const point& pa = points[f[(b + k) % f.size()]];
                    const point& pb = points[f[(b + k + 1) % f.size()]];
                    if( signedTet(co, points[f[b]], pa, pb) <= 0
                     || signedTet(cn, points[f[b]], pb, pa) <= 0 )
                        ok = false;
                }
                base = ok;
            }
            if( !base ) badTet = true;

            const vector d = cn - co;
            const scalar ortho = (d & fa)/(mag(d)*mag(fa) + rootVSmall);
            nonOrth = Foam::acos(Foam::min(scalar(1), Foam::max(scalar(-1), ortho)))*180.0/M_PI;
            if( ortho <= SMALL ) lastErrorNonOrth = 1;
            else if( ortho < cos70 ) lastSevereNonOrth = 1;

            const vector Cpf = fc - co;
            const vector sv = Cpf - ((fa & Cpf)/((fa & d) + rootVSmall))*d;
            const vector svHat = sv/(mag(sv) + rootVSmall);
            scalar fd = 0.2*mag(d) + rootVSmall;
            forAll(f, i) fd = Foam::max(fd, mag(svHat & (points[f[i]] - fc)));
            skew = mag(sv)/fd;
        }
        else
        {
            bool base = false;
            for(label b = 0; b < f.size() && !base; ++b)
            {
                bool ok = true;
                for(label k = 1; k < f.size() - 1 && ok; ++k)
                    if( signedTet(co, points[f[b]], points[f[(b + k) % f.size()]], points[f[(b + k + 1) % f.size()]]) <= 0 )
                        ok = false;
                base = ok;
            }
            if( !base ) badTet = true;

            const vector Cpf = fc - co;
            const vector nn = fa/(mag(fa) + rootVSmall);
            const vector d = nn*(nn & Cpf);
            const vector sv = Cpf - ((fa & Cpf)/((fa & d) + rootVSmall))*d;
            const vector svHat = sv/(mag(sv) + rootVSmall);
            scalar fd = 0.4*mag(d) + rootVSmall;
            forAll(f, i) fd = Foam::max(fd, mag(svHat & (points[f[i]] - fc)));
            skew = mag(sv)/fd;
        }
        fBadPyr[kf] = badPyr;
        fBadTet[kf] = badTet;
        fErrorNonOrth[kf] = lastErrorNonOrth;
        fSevereNonOrth[kf] = lastSevereNonOrth;
        fNonOrth[kf] = nonOrth;
        fSkew[kf] = skew;
    }

    for(label k = 0; k < nRegionFaces; ++k)
    {
        const label faceI = facesOf[k];
        const label n = neighbour[faceI];
        const bool badPyr = fBadPyr[k], badTet = fBadTet[k];
        const label lastErrorNonOrth = fErrorNonOrth[k], lastSevereNonOrth = fSevereNonOrth[k];
        const scalar skew = fSkew[k];
        if( n >= 0 )
        {
            r.maxNonOrtho = Foam::max(r.maxNonOrtho, fNonOrth[k]);
            if( lastErrorNonOrth ) ++r.errorNonOrth;
            else if( lastSevereNonOrth ) ++r.severeNonOrth;
        }
        if( badPyr ) ++r.pyramidFaces;
        if( badTet ) ++r.faceTets;
        if( trial )
        {
            if( badTet ) trial->bad.insert(faceI);
            if( n >= 0 )
            {
                if( trial->weights[k] < 0.05 ) ++trial->lowWeights;
                trial->minWeight = Foam::min(trial->weights[k], trial->minWeight);
            }
        }
        if( skew > targetSkewness ) ++r.aboveTarget;
        r.maxSkew = Foam::max(r.maxSkew, skew);
        if( perCell )
        {
            // face problems count for each of its cells in the set
            for(const label at : {fOwnSlot[k], fNeiSlot[k]})
            {
                if( at < 0 || at >= nSetCells ) continue;
                regionQuality& pc = *pcOf[at];
                pc.pyramidFaces += badPyr;
                pc.faceTets += badTet;
                pc.aboveTarget += (skew > targetSkewness);
                pc.maxSkew = Foam::max(pc.maxSkew, skew);
                if( n >= 0 ) pc.maxNonOrtho = Foam::max(pc.maxNonOrtho, fNonOrth[k]);
                pc.errorNonOrth += lastErrorNonOrth;
                pc.severeNonOrth += lastSevereNonOrth;
            }
        }
    }
    return r;
}


// The shape of a cap can be wrong even when its whole pyramid is
// positive on both sides. Move only free vertices, and only after
// checking all the incident cells on their actual, possibly split, sides.
label cartesianMeshGenerator::relaxWarpedCaps
(
    labelHashSet& failed, const scalar target
)
{
    if( failed.empty() ) return 0;
    const auto& faces = mesh_.faces();
    const auto& own = mesh_.owner();
    const auto& nei = mesh_.neighbour();
    pointFieldPMG& pts = mesh_.points();
    const label nInt = mesh_.nInternalFaces();
    std::vector<char> free(pts.size(), 0);
    labelList ordered(failed.toc());
    Foam::sort(ordered);
    for( const label f : ordered )
        if( f < nInt && faces[f].size() >= 4 )
            for( const label v : faces[f] ) free[v] = 1;
    for( label f = nInt; f < faces.size(); ++f )
        for( const label v : faces[f] ) free[v] = 0;

    // Gather only the adjacency required for the trial, instead of
    // building and retaining a whole second copy of the connectivity.
    std::unordered_map<label, labelHashSet> incident;
    for( label f = 0; f < nInt; ++f )
        for( const label v : faces[f] )
            if( free[v] )
            {
                auto& star = incident[v];
                star.insert(own[f]);
                star.insert(nei[f]);
            }

    const skewnessSmoother geom(mesh_, skewnessSmoother::geometryOnly());
    label kept = 0, solved = 0, projected = 0;
    // Give normal moves first choice of the available vertices. An
    // earlier projection can otherwise obstruct a simpler neighbouring fix.
    for( const bool useProjection : {false, true} )
    {
        label tried = 0;
        for( const label f : ordered )
        {
            if( f >= nInt || faces[f].size() < 4 || faces[f].size() > 16 ) continue;
            const face& cap = faces[f];
            bool movable = false;
            for( const label v : cap ) if( free[v] ) { movable = true; break; }
            if( !movable ) continue;
            const vector normal = cap.area(static_cast<const pointField&>(pts));
            const scalar area = mag(normal);
            if( area < VSMALL ) continue;
            const vector axis = normal/area;
            const point middle = cap.centre(static_cast<const pointField&>(pts));
            point a, b;
            scalar va, vb;
            geom.cellCentreAndVolume(own[f], a, va);
            geom.cellCentreAndVolume(nei[f], b, vb);
            if( va <= 0 || vb <= 0 ) continue;
            const scalar h = Foam::min(va, vb)/area;
            // Bound displacement by the thinner cell and by the footprint.
            const scalar step = 0.25*Foam::min(h, Foam::sqrt(area));
            if( step < VSMALL ) continue;
            std::vector<label> vertices;
            std::vector<point> original;
            std::vector<scalar> shift;
            labelHashSet cells;
            scalar warp = 0;
            for( const label v : cap )
                if( free[v] )
                {
                    const scalar delta = (middle - pts[v]) & axis;
                    warp = Foam::max(warp, mag(delta));
                    vertices.push_back(v);
                    original.push_back(pts[v]);
                    shift.push_back(Foam::max(-step, Foam::min(step, delta)));
                    cells += incident.at(v);
                }
            if( !useProjection && warp < 1e-6*step ) continue;
            if( ++tried > 12000 ) break;
            trialMetrics old;
            const regionQuality before = evaluateRegion(cells, target, nullptr, &old);
            if( !old.bad.found(f) || before.negativeCells || before.pyramidFaces
             || before.openCells || before.errorNonOrth ) continue;
            auto acceptMove = [&]() -> bool
            {
                trialMetrics now;
                const regionQuality after = evaluateRegion(cells, target, nullptr, &now);
                if( !after.noWorseThan(before, target) || after.faceTets >= before.faceTets
                 || now.bad.found(f) || now.lowWeights > old.lowWeights
                 || now.minWeight + 1e-12 < Foam::min(old.minWeight, scalar(0.05))
                 || after.maxNonOrtho > Foam::max(before.maxNonOrtho, scalar(70)) + 1e-9 ) return false;
                bool safe = true;
                forAll(now.weights, k)
                    if( now.weights[k] + 1e-12 < Foam::min(old.weights[k], scalar(0.05)) )
                        safe = false;
                forAllConstIter(labelHashSet, now.bad, it)
                    if( !old.bad.found(it.key()) ) safe = false;
                forAll(now.volumes, k)
                    if( !(now.volumes[k] >= 0.8*old.volumes[k] && now.volumes[k] <= 1.2*old.volumes[k]) )
                        safe = false;
                if( !safe ) return false;
                // Keep the work list current. Accepted moves cannot add
                // failures and never change a face label.
                forAllConstIter(labelHashSet, old.bad, it)
                    if( !now.bad.found(it.key()) ) failed.erase(it.key());
                solved += before.faceTets - after.faceTets;
                ++kept;
                return true;
            };
            bool valid = false;
            if( !useProjection )
            {
                for( const scalar fraction : {scalar(1), scalar(0.5), scalar(0.25)} )
                {
                    for( size_t j = 0; j < vertices.size(); ++j )
                        pts[vertices[j]] = original[j] + (fraction*shift[j])*axis;
                    if( acceptMove() ) { valid = true; break; }
                }
            }
            // A nearly planar concave polygon can have no common base.
            // For each possible base project onto the signed volume constraints
            // of its triangles. The centres are frozen here only to propose a
            // small displacement. Acceptance recomputes them on the full star.
            else
            {
                const label n = cap.size();
                scalar best = GREAT;
                std::vector<point> proposal, x(n+1);
                x[n] = middle;
                for( label base = 0; base < n; ++base )
                {
                    forAll(cap, i) x[i] = pts[cap[i]];
                    const auto project = [&](const label u, const label v, const label w,
                                             const point& c, const scalar sign, const bool check)
                    {
                        const vector a0 = x[u]-c, a1 = x[v]-c, a2 = x[w]-c;
                        const vector grad[3] = {a1 ^ a2, a2 ^ a0, a0 ^ a1};
                        const scalar volume = sign*(a0 & grad[0]);
                        if( check ) return volume > VSMALL;
                        const scalar margin = 0.02*step*mag((x[v]-x[u]) ^ (x[w]-x[u]));
                        if( volume >= margin ) return true;
                        const label ids[3] = {u,v,w};
                        scalar norm2 = 0;
                        for( label i = 0; i < 3; ++i )
                            if( ids[i] < n && free[cap[ids[i]]] ) norm2 += magSqr(grad[i]);
                        if( norm2 <= VSMALL ) return volume > VSMALL;
                        for( label i = 0; i < 3; ++i )
                        {
                            const label j = ids[i];
                            if( j == n || !free[cap[j]] ) continue;
                            const point& p = pts[cap[j]];
                            vector d = x[j] - p + (sign*(margin-volume)/norm2)*grad[i];
                            const scalar len = mag(d);
                            if( len > step ) d *= step/len;
                            x[j] = p + d;
                        }
                        return true;
                    };
                    bool possible = true;
                    for( label sweep = 0; sweep <= 5 && possible; ++sweep )
                    {
                        const bool check = sweep == 5;
                        const auto both = [&](const label u, const label v, const label w)
                        {
                            return project(u,v,w,a,1,check) && project(u,v,w,b,-1,check);
                        };
                        for( label i = 0; i < n && possible; ++i )
                            possible = both(i,(i+1)%n,n);
                        for( label i = 1; i+1 < n && possible; ++i )
                            possible = both(base,(base+i)%n,(base+i+1)%n);
                    }
                    if( !possible ) continue;
                    scalar cost = 0;
                    forAll(cap, i) cost += magSqr(x[i] - pts[cap[i]]);
                    if( cost < best && cost > VSMALL )
                    {
                        best = cost;
                        proposal = x;
                    }
                }
                if( !proposal.empty() )
                {
                    forAll(cap, i) if( free[cap[i]] ) pts[cap[i]] = proposal[i];
                    valid = acceptMove();
                    if( valid ) ++projected;
                }
            }

            if( !valid )
                for( size_t j = 0; j < vertices.size(); ++j ) pts[vertices[j]] = original[j];
            else
                for( const label v : vertices ) free[v] = 0;
        }
    }
    if( kept ) mesh_.clearAddressingData();
    Info<< "Warped caps: " << kept << " accepted, " << solved
        << " fewer failing faces, all boundary points fixed, " << projected << " by projection" << endl;
    return kept;
}


// The final rescue operates on a reread mesh, after pass ranking.
// Refresh the face list and keep the rescued coordinates as a rollback.
label cartesianMeshGenerator::finishValidityRepair(polyMeshGen& mesh, scalar target)
{
    if( Pstream::parRun() || mesh.procBoundaries().size() || mesh.cells().size()>=1000000 )
        return 0;
    auto valid=[](const CFMitchOFHardQuality& q)
    {
        return !q.signedNegVolCells && !q.pyramidErrors && q.errorNonOrthFaces.empty()
            && q.maxSkew<4;
    };
    CFMitchOFHardQuality before;
    evaluateOpenFOAMHardQualityNow(mesh,before,true,nullptr,true,target);
    if( !valid(before) || before.badFaceTetFaceSet.empty() ) return 0;
    const pointField saved(mesh.points().snapshot());
    const label fits=refitRescuedCells(mesh,before.badFaceTetFaceSet,target);
    if( !fits ) return 0;
    CFMitchOFHardQuality after;
    evaluateOpenFOAMHardQualityNow(mesh,after,true,nullptr,true,target);
    if( valid(after) && after.badFaceTetFaceSet.size()<before.badFaceTetFaceSet.size()
     && after.maxSkew<=Foam::max(target,before.maxSkew)+1e-9
     && after.maxNonOrth<=Foam::max(scalar(70),before.maxNonOrth)+1e-8 )
    {
        Info<< "Validity gate: interior adjustments " << fits
            << ", face-tet failures " << before.badFaceTetFaceSet.size()
            << " -> " << after.badFaceTetFaceSet.size() << endl;
        return fits;
    }
    forAll(saved,i) mesh.points()[i]=saved[i];
    mesh.clearAddressingData();
    return 0;
}


void cartesianMeshGenerator::wallPointsBackAtLast
(
    const scalar maxSkew, const scalar maxNonOrtho, const label faceTets, const label nDamaged
)
{
    std::vector<std::pair<point, point>> left;
    left.swap(leftOffWall_);
    if( left.empty() || Pstream::parRun() || mesh_.procBoundaries().size() ) return;
    scopeTimer timer("cartesianMeshGenerator::wallPointsBackAtLast");
    // (no face gets worse than the mesh has them already: what was measured of it stays true)
    columnsToWall back(mesh_, std::move(left), Foam::min(scalar(3), maxSkew), Foam::min(scalar(70), maxNonOrtho));
    if( back.moved.empty() ) return;
    pointFieldPMG& points = polyMeshGenModifier(mesh_).pointsAccess();
    const label nWent = label(back.moved.size());
    const auto undo = [&](const std::vector<char>* at)
    {
        auto keep = back.moved.begin();
        for( auto& m : back.moved )
        {
            if( at && !(*at)[m.wallPoint] ) { if( &*keep != &m ) *keep = std::move(m); ++keep; continue; }
            for( const auto& p : m.was ) points[p.first] = p.second;
        }
        back.moved.erase(keep, back.moved.end());
        mesh_.clearAddressingData();
    };
    // (a face with one point on the wall now and the others where they were can lean more than before)
    measureSnappedWalls(false);
    for( label round = 0; round < 4 && cutCellMesher::lastWallDamage().faces > nDamaged && back.moved.size(); ++round )
    {
        std::vector<char> at(points.size(), 0);
        for( const label f : cutCellMesher::lastWallDamage().standing ) for( const label p : mesh_.faces()[f] ) at[p] = 1;
        const size_t n = back.moved.size();
        undo(round < 3 ? &at : nullptr);
        if( back.moved.size() == n ) undo(nullptr);
        measureSnappedWalls(false);
    }
    symmetryPlanes_.apply(mesh_, true);
    CFMitchOFHardQuality now;
    evaluateOpenFOAMHardQuality(mesh_, now, true, nullptr, true, scalar(3.5));
    const bool good = !passFromQuality(now).errors && now.maxSkew <= maxSkew*(1 + 1e-6)
        && label(now.badFaceTetFaceSet.size()) <= faceTets;
    Info<< "Back to the wall at last: of " << back.nAsked << " points still off it " << back.nBack << " could go all the way and "
        << back.nPart << " a part of it";
    if( label(back.moved.size()) < nWent ) Info<< "; " << nWent - label(back.moved.size()) << " beside faces that stand off stayed";
    Info<< (good ? "" : "; the mesh got worse by it, and all are back where they were") << endl;
    if( good ) return;
    undo(nullptr);
    symmetryPlanes_.apply(mesh_, true);
}

// The marks that the smoothing of a snapped mesh sets for a look at them, long before the layers are split. (A part of the mesh
// has no lists of cells, faces or points: with these two in it every repair at the end went over all of a snapped mesh.)
static void dropSmoothingMarks(polyMeshGen& mesh)
{
    const label p = mesh.pointSubsetIndex("invertedBoundaryPoints"), f = mesh.faceSubsetIndex("badFaces");
    if( p >= 0 ) mesh.removePointSubset(p);
    if( f >= 0 ) mesh.removeFaceSubset(f);
}


static labelHashSet failingFaces(const CFMitchOFHardQuality& q)
{
    labelHashSet all(q.badFaceTetFaceSet);
    for( const labelHashSet* more : {&q.badPyramidFaces, &q.errorNonOrthFaces, &q.fanSkewFaces} )
        forAllConstIter(labelHashSet, *more, it) all.insert(it.key());
    return all;
}


bool cartesianMeshGenerator::startOnPart(const scalar target)
{
    static const bool inParts = !std::getenv("CFMESH_REPAIR_WHOLE");
    if( !inParts || rest_ || Pstream::parRun() || mesh_.procBoundaries().size() ) return false;
    dropSmoothingMarks(mesh_);
    if( mesh_.hasSubsets() ) return false;
    CFMitchOFHardQuality now;
    evaluateOpenFOAMHardQuality(mesh_, now, true, nullptr, true, target);
    const labelHashSet failed(failingFaces(now));
    if( failed.empty() ) return false;
    std::vector<char> in = cellsRound(failed, 3, 2);
    label n = 0;
    for( const char c : in ) n += c;
    const label all = mesh_.cells().size();
    const bool worth = n < 0.5*all;
    Info<< "Repairs of this pass: " << n << " cells round " << failed.size() << " faces, of " << all
        << (worth ? "; on these by themselves" : ": on the whole mesh") << endl;
    if( worth ) rest_ = takePart(std::move(in));
    return worth;
}


void cartesianMeshGenerator::leavePart()
{
    if( !rest_ ) return;
    putPartBack(*rest_, false);
    rest_.reset();
}


cartesianMeshGenerator::passQuality
cartesianMeshGenerator::finishQuality(const scalar target)
{
    std::unique_ptr<restOfMesh> rest(std::move(rest_));
    const bool early = bool(rest);
    partFitted_ = true;
    joinWallSlivers(target);

    // The final fan search needs the same measurement as pass selection.
    // Reuse it only if geometry and addressing have not changed.
    CFMitchOFHardQuality measured;
    evaluateOpenFOAMHardQuality(mesh_, measured, true, nullptr, true, target);

    // What the local repairs are given: the faces OpenFOAM's face-tet test fails, and with them those that checkMesh
    // rejects and those above the skewness aimed at. (Given the first alone, they passed by the one face that cost
    // a mesh of 1.4 million cells another whole pass.)
    label nHard = 0;
    const auto failing = [&]()
    {
        const labelHashSet all(failingFaces(measured));
        nHard = Foam::max(nHard, all.size() - measured.badFaceTetFaceSet.size());
        return all;
    };

    // What each step cost and what it left, one line at the end.
    OStringStream steps;
    auto since = std::chrono::steady_clock::now();
    const auto mark = [&](const char* name)
    {
        const auto now = std::chrono::steady_clock::now();
        const scalar s = std::chrono::duration<double>(now - since).count();
        since = now;
        if( s >= 0.05 )
        {
            char took[32];
            std::snprintf(took, sizeof(took), " %.1f s (", double(s));
            steps << ", " << name << took << measured.badFaceTetFaceSet.size() << ')';
        }
        if( rest )
        {
            // (which step breaks the rim of the part?)
            static const bool look = std::getenv("CFMESH_TRACE_PART");
            std::vector<label> a, b;
            if( look ) rimFits(*rest, a, b, (std::string("after ") + name).c_str());
            return;
        }
        traceContacts(name);
        traceWalls(name);
    };
    mark("measuring");

    // On a large mesh the local repairs get the cells round the faces that fail, by themselves (see restOfMesh).
    topologyStats stats;
    bool trimmed = false, distributed = false, refilled = false, constrained = false, regenerated = false;
    const auto separate = [&]()
    {
        stats.separatedEdges=separateBoundarySectors(target);
        separateTouchingPoints(false);
        return stats.separatedEdges>0;
    };
    const auto ontoPlanes = [&]()
    {
    // A join can turn several warped panels into the sides of one
    // cell. Retest the resulting wall row using the new cell labels.
    const bool straightened=measured.maxSkew<4
        && straightenSymmetryRows(measured.badFaceTetFaceSet,target,stats);
    // The exact projection used to run after ranking. Even a change
    // within round-off can collapse an edge and invalidate every
    // incident face. Score the coordinates that will actually be written.
    const bool projected=symmetryPlanes_.apply(mesh_,true);
    if( projected || straightened )
    {
        measured=CFMitchOFHardQuality();
        evaluateOpenFOAMHardQualityNow(mesh_,measured,true,nullptr,true,target);
    }
    const bool welded=projected && measured.maxSkew<4
        && repairProjectedSeams(measured.badFaceTetFaceSet,target,stats);
    if( welded )
    {
        measured=CFMitchOFHardQuality();
        evaluateOpenFOAMHardQuality(mesh_,measured,true,nullptr,true,target);
    }
    mark("symmetry planes");
    };
    const auto localRepairs = [&]()
    {
    const bool split = repairFaceTets(target, true, true, &measured) > 0;
    if( split )
    {
        if( !rest ) constrainSymmetryPlanes();
        measured = CFMitchOFHardQuality();
        evaluateOpenFOAMHardQuality(mesh_, measured, true, nullptr, true, target);
    }
    traceQuads("lastSplit",measured);
    mark("splits");
    // Point trials update the remaining face IDs. Reconstruction rechecks
    // their actual geometry, so one global scan after both steps suffices.
    const bool moved = relaxWarpedCaps(measured.badFaceTetFaceSet, target) > 0;
    stats = reconstructLocalTopology(failing(), target);
    if( moved || stats.divided || stats.joined || stats.contracted )
    {
        measured = CFMitchOFHardQuality();
        evaluateOpenFOAMHardQuality(mesh_, measured, true, nullptr, true, target);
    }
    traceQuads("localTopology",measured);
    mark("caps and local topology");
    rebuildLayerStacks(failing(), target, stats);
    if( stats.stacks )
    {
        measured = CFMitchOFHardQuality();
        evaluateOpenFOAMHardQuality(mesh_, measured, true, nullptr, true, target);
    }
    traceQuads("stacks",measured);
    mark("layer stacks");
    // Preserve refinement sites on passes already beyond the OpenFOAM
    // skew limit. A snapped pass between the requested limit and 4 can
    // still benefit from repairs before the final validity gate. The
    // configured acceptance threshold continues to apply to the result.
    const bool rebuilt=measured.maxSkew<4
        && rebuildNeighbours(failing(),target,stats);
    // (where walls touch, and the symmetry planes, are looked at in the whole mesh)
    const bool separated=!rest && separate();
    if( rebuilt || separated )
    {
        measured=CFMitchOFHardQuality();
        evaluateOpenFOAMHardQuality(mesh_,measured,true,nullptr,true,target);
    }
    traceQuads("neighbours",measured);
    mark("neighbouring columns");
    // Cell joins and sector separation can change labels. Start only
    // from the current set of failures on a pass within the skew limit.
    if( measured.maxSkew<4 )
        restoreCollapsedColumns(failing(),target,stats);
    if( stats.restoredColumns )
    {
        measured=CFMitchOFHardQuality();
        evaluateOpenFOAMHardQuality(mesh_,measured,true,nullptr,true,target);
    }
    mark("collapsed columns");
    const bool changed=measured.maxSkew<4
        && rebuildIrregularRegions(failing(),target,stats);
    if( changed )
    {
        measured=CFMitchOFHardQuality();
        evaluateOpenFOAMHardQuality(mesh_,measured,true,nullptr,true,target);
    }
    mark("irregular regions");
    if( !rest ) ontoPlanes();
    // Revisit the written topology after joins and exact projection.
    // Remove a subdivision only when its full incident edge is straight.
    trimmed=measured.maxSkew<4
        && trimStraightEdges(failing(),target,stats);
    distributed=measured.badFaceTetFaceSet.size()>32;
    if( trimmed )
    {
        measured=CFMitchOFHardQuality();
        evaluateOpenFOAMHardQuality(mesh_,measured,true,nullptr,true,target);
    }
    traceQuads("straightEdges",measured);
    mark("straight edges");
    refilled=measured.maxSkew<4
        && refillCavities(failing(),target,stats);
    if( refilled )
    {
        measured=CFMitchOFHardQuality();
        evaluateOpenFOAMHardQuality(mesh_,measured,true,nullptr,true,target);
    }
    // Refill changes cell and face labels. Only current failures and
    // recomputed centres can seed the constrained surface and layer fit.
    traceQuads("cavities",measured);
    mark("cavities");
    constrained=measured.maxSkew<4
        && constrainedRepair(failing(),target,stats);
    // Never reuse the pre-fit face labels or centres. The regional and
    // hybrid trials share one snapshot and reserve each other's neighbours.
    if( constrained )
    {
        measured=CFMitchOFHardQuality();
        evaluateOpenFOAMHardQuality(mesh_,measured,true,nullptr,true,target);
    }
    traceQuads("surface",measured);
    mark("walls and layers together");
    regenerated=measured.maxSkew<4
        && regenerateLayers(failing(),target,stats);
    if( regenerated )
    {
        measured=CFMitchOFHardQuality();
        evaluateOpenFOAMHardQuality(mesh_,measured,true,nullptr,true,target);
    }
    traceQuads("final",measured);
    mark("layer regeneration");
    };
    // The cells that checkMesh rejects, and those above the skewness aimed at. (True: the wall may have changed)
    const auto rejectedCells = [&]()
    {
        bool wall = false;
        for( const bool toLimit : {false, true} )
        {
            const label errors = passFromQuality(measured).errors;
            const scalar most = toLimit ? cutCellMesher::acceptedSkewness() : Foam::min(target, cutCellMesher::acceptedSkewness());
            if( toLimit ? errors || measured.maxSkew <= most : !errors && measured.maxSkew <= most ) continue;
            if( !repairSnappedCells(errors, measured.maxSkew, measured.maxNonOrth, toLimit, bool(rest)) ) continue;
            wall = wall || !toLimit;
            if( !rest ) symmetryPlanes_.apply(mesh_, true);
            measured = CFMitchOFHardQuality();
            evaluateOpenFOAMHardQuality(mesh_, measured, true, nullptr, true, target);
            mark("cells the mesh check rejects");
        }
        return wall;
    };
    static const bool inParts = !std::getenv("CFMESH_REPAIR_WHOLE");
    if( !cutCellMesher::enabled(meshDict_) ) dropSmoothingMarks(mesh_);
    // (Snapped meshes: the cells that checkMesh rejects first. As long as one is left, most of the local repairs are not tried)
    bool wallChanged = false;
    const auto repairs = [&]()
    {
        if( !cutCellMesher::enabled(meshDict_) && (measured.maxSkew >= 4 || passFromQuality(measured).errors) )
            wallChanged = rejectedCells();
        localRepairs();
    };
    // (Snapped: wall points that had to stay off the surface while the cells were untangled are tried once more, and that before
    // the repairs that join and divide cells: a body smaller than a cell had its points off the wall for good after a join)
    if( !early && leftOffWall_.size() && !cutCellMesher::enabled(meshDict_) && measured.maxSkew < 4 && !passFromQuality(measured).errors )
    {
        wallPointsBackAtLast(measured.maxSkew, measured.maxNonOrth, measured.badFaceTetFaceSet.size(), cutCellMesher::lastWallDamage().faces);
        measured = CFMitchOFHardQuality();
        evaluateOpenFOAMHardQuality(mesh_, measured, true, nullptr, true, target);
        mark("wall points back");
    }
    if( early )
    {
        bool whole = true;
        try { repairs(); if( rejectedCells() ) wallChanged = true; }
        catch( const std::exception& e )
        {
            whole = false;
            Info<< "Repairs of this pass: stopped on the part (" << e.what() << ")" << endl;
        }
        partFitted_ = putPartBack(*rest, whole);
        rest.reset();
        if( !partFitted_ )
        {
            Info<< "Repairs of this pass: the part does not fit any more; again on the whole mesh" << endl;
            return passQuality();
        }
        if( wallChanged ) mendSnappedWalls();
        separate();
        measured = CFMitchOFHardQuality();
        evaluateOpenFOAMHardQuality(mesh_, measured, true, nullptr, true, target);
        mark("the part put back");
        ontoPlanes();
    }
    else if( inParts && mesh_.cells().size() >= 200000 && !Pstream::parRun() && !mesh_.procBoundaries().size() )
    {
        const labelHashSet failed(failing());
        std::vector<char> in;
        label n = 0;
        if( failed.size() && !mesh_.hasSubsets() )
        {
            in = cellsRound(failed, 3, 2);
            for( const char c : in ) n += c;
        }
        // (taking it out and putting it back costs about what two of the steps cost on the whole)
        if( n && n < 0.6*mesh_.cells().size() )
        {
            Info<< "Last local repairs: on " << n << " cells round " << failed.size() << " faces, of " << mesh_.cells().size() << endl;
            const CFMitchOFHardQuality before(measured);
            rest = takePart(std::move(in));
            measured = CFMitchOFHardQuality();
            evaluateOpenFOAMHardQuality(mesh_, measured, true, nullptr, true, target);
            mark("a part taken out");
            bool whole = true;
            try { repairs(); }
            catch( const std::exception& e )
            {
                whole = false;
                Info<< "Last local repairs: stopped on the part (" << e.what() << ")" << endl;
            }
            const bool fits = putPartBack(*rest, whole);
            rest.reset();
            if( fits )
            {
                if( wallChanged ) mendSnappedWalls();
                separate();
                measured = CFMitchOFHardQuality();
                evaluateOpenFOAMHardQuality(mesh_, measured, true, nullptr, true, target);
                mark("the part put back");
                ontoPlanes();
            }
            else
            {
                Info<< "Last local repairs: the part does not fit any more; again on the whole mesh" << endl;
                measured = before;
                repairs();
            }
        }
        else repairs();
    }
    else repairs();
    if( flattenWallSpikes(measured.badPyramidFaces) )
    {
        measured=CFMitchOFHardQuality();
        evaluateOpenFOAMHardQuality(mesh_,measured,true,nullptr,true,target);
        mark("wall spikes");
    }
    rejectedCells();
    // (Snapped: what no join of cells could mend. The points round these cells are moved a little, one by one, those of the
    // walls along them, and what is left then is offered for joining once more. The coarse Rotor 37 with offset layers ended
    // with eleven faces that checkMesh rejects, and every other mesh of it was worse)
    if( !cutCellMesher::enabled(meshDict_) && !Pstream::parRun() && !mesh_.procBoundaries().size() )
    {
        const scalar most = Foam::min(target, cutCellMesher::acceptedSkewness());
        for( label round = 0; round < 2; ++round )
        {
            const label errors = passFromQuality(measured).errors;
            if( !errors && measured.maxSkew <= most ) break;
            labelHashSet bad(measured.fanNegativeCells), badFaces(measured.badPyramidFaces);
            badFaces += measured.errorNonOrthFaces;
            for( const auto& s : measured.fanSkewValues ) if( s.second > most ) badFaces.insert(s.first);
            const labelList& own = mesh_.owner();
            const labelList& nei = mesh_.neighbour();
            forAllConstIter(labelHashSet, badFaces, it)
            {
                bad.insert(own[it.key()]);
                if( it.key() < mesh_.nInternalFaces() ) bad.insert(nei[it.key()]);
            }
            if( bad.empty() || bad.size() > 1000 ) break;
            const scalar skewWas = measured.maxSkew;
            polishCells(bad, most);
            measured = CFMitchOFHardQuality();
            evaluateOpenFOAMHardQuality(mesh_, measured, true, nullptr, true, target);
            mark("points of the cells left");
            if( passFromQuality(measured).errors >= errors && measured.maxSkew >= skewWas ) break;
            rejectedCells();
        }
    }
    // Faces squashed to a line and edges without length, whichever step they are from, go last: some of the steps above
    // give a layer its height back there, which is better than its points made one (foldFlatFaces.C)
    if( flatFaces::fold(mesh_, "the last local repairs", target, false) )
    {
        symmetryPlanes_.apply(mesh_, true);
        measured = CFMitchOFHardQuality();
        evaluateOpenFOAMHardQuality(mesh_, measured, true, nullptr, true, target);
        mark("squashed faces");
    }
    Info<< "Last local repairs, time (faces left)" << steps.str().c_str() << endl;
    if( nHard )
        Info<< "Last local repairs: up to " << nHard << " faces that checkMesh rejects or above the skewness aimed at were among"
            << " them; " << label(failing().size() - measured.badFaceTetFaceSet.size()) << " are left" << endl;
    auto pq=passFromQuality(measured);
    // Keep the previous limit on refinement for distributed damage.
    // Cleaning up a long straight edge can clear many failures at
    // once. Avoid opening a much wider remesh just because the count
    // crossed 32. Still try a small residual cluster or a junction.
    if( (trimmed || refilled || constrained || regenerated) && distributed && pq.tetSites.size()>8 )
    {
        Info<< "Quality loop: defects were distributed before straight-edge repair,"
            << " retaining local changes without another refinement" << endl;
        pq.tetSites.clear();
    }
    // A closed edge can still end at two disconnected rings at a
    // vertex. Re-mesh across the narrow feature. Duplicating a vertex
    // alone can leave the incident fluid cells joined across a pinch.
    if( !Pstream::parRun() && !mesh_.procBoundaries().size() && !pq.errors && pq.maxSkew<4 )
    {
        // Across all patches an oriented boundary point has one
        // successor per incoming edge and exactly one closed cycle.
        if( closePinches(min(target,cutCellMesher::acceptedSkewness())) )
        {
            measured=CFMitchOFHardQuality();
            evaluateOpenFOAMHardQuality(mesh_,measured,true,nullptr,true,target);
            pq=passFromQuality(measured);
        }
        const boundaryContacts found(mesh_);
        pq.badLinks=label(found.points.size());
        for( size_t i=0; i<found.points.size() && i<32; ++i )
            pq.contactSites.push_back(mesh_.points()[found.points[i]]);
    }
    if( pq.badLinks>0 )
        Info<< "Boundary vertices with an invalid link: " << pq.badLinks << endl;
    // Squashed faces left here, and by the last step too, which goes further (writeMesh): the cells there are not sound, and only
    // look so by the centre of such a face, which can be anywhere. That takes another mesh, with finer cells at that place
    if( !Pstream::parRun() && !mesh_.procBoundaries().size() )
    {
        const auto left = [&]() { return flatFaces::find(mesh_.points(), mesh_.faces().size(), [&](const label f) -> const face& { return mesh_.faces()[f]; }); };
        if( left().size() )
        {
            const meshStateSnapshot now(mesh_);
            flatFaces::fold(mesh_, "a trial of the last step", target);
            for( const label f : left() )
            {
                const face& g = mesh_.faces()[f];
                point x(vector::zero);
                forAll(g, i) x += mesh_.points()[g[i]]/scalar(g.size());
                pq.squashedSites.push_back(skewSite{f, x, octreeCellSizeAt(x), GREAT});
            }
            now.restore(mesh_);
        }
    }
    pq.topology = stats;
    return pq;
}



cartesianMeshGenerator::passQuality
cartesianMeshGenerator::evaluatePass(const scalar targetSkewness) const
{
    CFMitchOFHardQuality q;
    evaluateOpenFOAMHardQuality(mesh_, q, true, nullptr, true, targetSkewness);
    return passFromQuality(q);
}


cartesianMeshGenerator::passQuality
cartesianMeshGenerator::passFromQuality(const CFMitchOFHardQuality& q) const
{
    passQuality pq;
    pq.sites = sitesFrom(q);

    // validity errors are refinement sites too: the loop must not stop with
    // errors just because no face is above the skewness target
    {
        const vectorField& faceCentres = mesh_.addressingData().faceCentres();
        const pointFieldPMG& points = mesh_.points();
        const faceListPMG& faces = mesh_.faces();
        labelHashSet errorFaces(q.badPyramidFaces);
        forAllConstIter(labelHashSet, q.errorNonOrthFaces, it)
            errorFaces.insert(it.key());
        forAllConstIter(labelHashSet, q.fanNegativeCells, it)
        {
            const cell& c = mesh_.cells()[it.key()];
            if( c.size() )
                errorFaces.insert(c[0]);
        }
        labelList sorted = errorFaces.toc();
        Foam::sort(sorted);
        for(const label faceI : sorted)
        {
            const face& f = faces[faceI];
            scalar size = 0;
            forAll(f, pI)
                size = Foam::max(size, mag(points[f.nextLabel(pI)] - points[f[pI]]));
            pq.errorSites.push_back(skewSite{faceI, faceCentres[faceI], size, GREAT});
        }
    }
    // Cells with next to no volume. A cell with every point on one flat wall
    // passes for a valid one as long as its volume is not negative: one of the
    // saw came out at 1e-17 where its size asks for 1e-6, and checkMesh fails
    // it for its aspect ratio. Here it is an error like the others, so the next
    // pass has finer cells there. This is the volume part of that test at the
    // same limit. The other part, the ratio of the face areas along the axes,
    // is the shape of a layer: it counts only for a cell with less volume than
    // a layer cell has at that limit, by a factor of five (a compressor kept a
    // sliver with a ratio of 1084 after four passes and failed the mesh check).
    std::vector<label> flatCells;
    {
        const polyMeshGenAddressing& addr = mesh_.addressingData();
        const vectorField& fa = addr.faceAreas();
        const vectorField& fc = addr.faceCentres();
        const labelList& own = mesh_.owner();
        const cellListPMG& cells = mesh_.cells();
        # ifdef USE_OMP
        # pragma omp parallel for num_threads(threadBudget::requested()) schedule(static, 1024)
        # endif
        for( label cellI = 0; cellI < cells.size(); ++cellI )
        {
            const cell& c = cells[cellI];
            if( c.empty() ) continue;
            // the signed volume: that of the addressing is never negative
            vector middle(vector::zero);
            forAll(c, i) middle += fc[c[i]];
            middle /= c.size();
            scalar volume = 0;
            vector sides(vector::zero);
            forAll(c, i)
            {
                const scalar pyramid = fa[c[i]] & (fc[c[i]] - middle);
                volume += own[c[i]] == cellI ? pyramid : -pyramid;
                sides += cmptMag(fa[c[i]]);
            }
            volume /= 3;
            if( volume < 0 ) continue;      // counted with the negative ones
            const scalar flat = cmptSum(sides)/6/Foam::pow(Foam::max(volume, Foam::sqrt(VSMALL)), 2.0/3.0);
            if( flat > 1000 || (flat > 100 && cmptMax(sides) > 1000*cmptMin(sides)) )
            {
                # ifdef USE_OMP
                # pragma omp critical(flatCells)
                # endif
                flatCells.push_back(cellI);
            }
        }
        std::sort(flatCells.begin(), flatCells.end());
        for( const label cellI : flatCells )
        {
            const cell& c = cells[cellI];
            label largest = c[0];
            scalar size = 0;
            forAll(c, i)
            {
                if( mag(fa[c[i]]) > mag(fa[largest]) ) largest = c[i];
                const face& f = mesh_.faces()[c[i]];
                forAll(f, pI)
                    size = Foam::max(size, mag(mesh_.points()[f.nextLabel(pI)] - mesh_.points()[f[pI]]));
            }
            pq.errorSites.push_back(skewSite{largest, fc[largest], size, GREAT});
        }
        if( flatCells.size() )
            Info<< "Cells with next to no volume: " << label(flatCells.size()) << ", the first at "
                << fc[mesh_.cells()[flatCells[0]][0]] << endl;
    }
    const label open = openCellCount();
    pq.maxSkew = q.maxSkew;
    pq.maxNonOrtho = q.maxNonOrth;
    pq.errors =
        q.signedNegVolCells + q.pyramidErrors
      + label(q.errorNonOrthFaces.size()) + open + label(flatCells.size());
    if( pq.errors )
    {
        // what is wrong and where: the count alone does not say which step to look at
        Info<< "Validity errors: " << q.signedNegVolCells << " cells of negative volume, " << q.pyramidErrors
            << " inverted pyramids, " << label(q.errorNonOrthFaces.size()) << " faces at 90 degrees or more, " << open
            << " cells that do not close, " << label(flatCells.size()) << " cells with next to no volume; at";
        for( size_t i = 0; i < pq.errorSites.size() && i < 8; ++i )
            Info<< " " << pq.errorSites[i].centre << " (face " << pq.errorSites[i].face << ")";
        label nOpen = 0;
        if( open )
            for( label cellI = 0; cellI < mesh_.cells().size() && nOpen < 8; ++cellI )
                if( cellIsOpen(cellI) )
                {
                    ++nOpen;
                    const cell& c = mesh_.cells()[cellI];
                    Info<< " open cell " << cellI << " of " << c.size() << " faces";
                    if( c.size() ) Info<< " at " << mesh_.addressingData().faceCentres()[c[0]];
                }
        Info<< endl;
    }
    pq.faceTets = q.badFaceTetFaceSet.size();
    if( pq.faceTets>0 && pq.faceTets<=32 )
    {
        const auto& centres=mesh_.addressingData().faceCentres();
        labelList ids=q.badFaceTetFaceSet.toc();
        Foam::sort(ids);
        for( label f : ids ) pq.tetSites.push_back(centres[f]);
        // Where a layer meets the end of a wall, a finer octree can
        // reproduce the same twisted end. Distinguish a shared patch
        // edge from mere proximity to a corner. Ignore coupled patches.
        if( ids.size()<=8 && mesh_.cells().size()<200000
         && cutCellMesher::offsetLayers(meshDict()) )
        {
            const auto& faces=mesh_.faces();
            const auto& patches=mesh_.boundaries();
            auto ordinary=[&](label p)
            {
                if( p<0 ) return false;
                const auto& t=patches[p].patchType();
                return t=="patch" || t=="wall" || t=="symmetry" || t=="symmetryPlane";
            };
            std::map<std::pair<label,label>,label> sides;
            for( label f : ids )
            {
                if( f<mesh_.nInternalFaces() ) continue;
                const label p=mesh_.faceIsInPatch(f);
                if( !ordinary(p) ) continue;
                const face& a=faces[f];
                forAll(a,i) sides.emplace(std::make_pair(a[i],a.nextLabel(i)),p);
            }
            if( !sides.empty() ) forAll(patches,p)
            {
                if( !ordinary(p) ) continue;
                const label start=patches[p].patchStart();
                const label end=start+patches[p].patchSize();
                for( label f=start; f<end && !pq.tetAtJunction; ++f )
                {
                    const face& a=faces[f];
                    forAll(a,i)
                    {
                        const auto e=sides.find({a.nextLabel(i),a[i]});
                        if( e!=sides.end() && e->second!=p )
                        { pq.tetAtJunction=true; break; }
                    }
                }
                if( pq.tetAtJunction ) break;
            }
        }
    }
    // Abrupt changes of cell size. Not the layers' own flatness: a layer cell
    // a hundred times wider than thick lies between cells like itself, and
    // every weight across its faces is near a half. A face with a weight
    // under 0.05 has a cell twenty times smaller on one side than on the
    // other, measured along the face's normal. (A propeller whose layers a
    // retreat had squeezed to a fiftieth: 1268 such faces where the same
    // mesh without that had 184, and the solver diverged at them.)
    {
        const polyMeshGenAddressing& addr = mesh_.addressingData();
        const vectorField& fc = addr.faceCentres();
        const vectorField& cc = addr.cellCentres();
        const vectorField& fa = addr.faceAreas();
        const labelList& own = mesh_.owner();
        const labelList& nei = mesh_.neighbour();
        const label nInternal = mesh_.nInternalFaces();
        label nLow = 0;
        scalar wMin = 0.5;
        # ifdef USE_OMP
        # pragma omp parallel for num_threads(threadBudget::requested()) schedule(static) reduction(+ : nLow) reduction(min : wMin)
        # endif
        for( label faceI = 0; faceI < nInternal; ++faceI )
        {
            const scalar dOwn = mag(fa[faceI] & (fc[faceI] - cc[own[faceI]]));
            const scalar dNei = mag(fa[faceI] & (cc[nei[faceI]] - fc[faceI]));
            const scalar w = min(dOwn, dNei)/max(dOwn + dNei, VSMALL);
            if( w < 0.05 ) ++nLow;
            wMin = min(wMin, w);
        }
        pq.lowWeightFaces = nLow;
        pq.minWeight = wMin;
    }
    return pq;
}


std::vector<cartesianMeshGenerator::skewSite>
cartesianMeshGenerator::skewSites(const scalar threshold) const
{
    CFMitchOFHardQuality quality;
    evaluateOpenFOAMHardQuality(mesh_, quality, false, nullptr, true, threshold);
    return sitesFrom(quality);
}


std::vector<cartesianMeshGenerator::skewSite>
cartesianMeshGenerator::sitesFrom(const CFMitchOFHardQuality& quality) const
{
    const vectorField& faceCentres = mesh_.addressingData().faceCentres();
    const pointFieldPMG& points = mesh_.points();
    const faceListPMG& faces = mesh_.faces();

    std::vector<skewSite> sites;
    for(const auto& faceSkew : quality.fanSkewValues)
    {
        // Local cell size = longest edge of the face. Boundary-layer cells are
        // thin, so their volume would badly underestimate the octree size.
        const face& f = faces[faceSkew.first];
        scalar size = 0;
        forAll(f, pI)
            size = Foam::max(size, mag(points[f.nextLabel(pI)] - points[f[pI]]));

        sites.push_back(skewSite{faceSkew.first, faceCentres[faceSkew.first], size, faceSkew.second});
    }

    return sites;
}


} // End namespace Foam
