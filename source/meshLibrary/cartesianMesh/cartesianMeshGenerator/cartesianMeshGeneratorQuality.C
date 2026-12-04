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

#include "scopeTimer.H"
#include <stdexcept>
#include <string>
#include <cstdlib>
#include "cartesianMeshGeneratorHelpers.H"
#include "cutCellMesher.H"
#include "skewnessSmoother.H"
#include "meshQualitySettings.H"
#include "sharpEdgeFaceSplitter.H"
#include "decomposeFaces.H"
#include "cellReplacer.H"
#include "triSurfModifier.H"
#include <sstream>
#include "triSurf.H"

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


void cartesianMeshGenerator::generateBoundaryLayersSafely()
{
    // Boundary layers are the riskiest stage. Try them after splitting faces
    // at sharp edges; if the layer topology cannot be built, try again
    // without the split; if that fails too, finish without layers rather
    // than producing no mesh.
    meshStateSnapshot preBLState(mesh_);
    const auto saved_blblJunctionPoints_ = blblJunctionPoints_;
    const auto saved_blblAcuteCornerPoints_ = blblAcuteCornerPoints_;
    const auto saved_blRampSeedPoints_ = blRampSeedPoints_;
    const auto saved_vtFaceRing_ = vtFaceRing_;
    const auto saved_blGapActionPoints_ = blGapActionPoints_;
    const auto saved_blNeutralLayerScaleAtMeshPoint_ = blNeutralLayerScaleAtMeshPoint_;
    const auto saved_blNeutralBaseMeshPoints_ = blNeutralBaseMeshPoints_;
    const auto saved_blNeutralBaseWallPatchAtMeshPoint_ = blNeutralBaseWallPatchAtMeshPoint_;
    const auto saved_blMacroTopForBaseMeshPoint_ = blMacroTopForBaseMeshPoint_;
    const auto saved_blLayerScaleAtWallPoint_ = blLayerScaleAtWallPoint_;
    const auto saved_blNoBlEdgePoints_ = blNoBlEdgePoints_;
    const auto saved_blNoBlPointPatch_ = blNoBlPointPatch_;
    const auto saved_blNeutralEdgePoints_ = blNeutralEdgePoints_;
    const auto saved_blNeutralPointPatch_ = blNeutralPointPatch_;
    const auto saved_blPoints_ = blPoints_;
    auto restoreState = [&]()
    {
        if( !preBLState.restore(mesh_) )
        {
            FatalError.dontThrowExceptions();
            FatalErrorIn("cartesianMeshGenerator::generateBoundaryLayersSafely()")
                << "Could not restore the mesh after failed boundary-layer"
                << " generation" << exit(FatalError);
        }
        blblJunctionPoints_ = saved_blblJunctionPoints_;
        blblAcuteCornerPoints_ = saved_blblAcuteCornerPoints_;
        blRampSeedPoints_ = saved_blRampSeedPoints_;
        vtFaceRing_ = saved_vtFaceRing_;
        blGapActionPoints_ = saved_blGapActionPoints_;
        blNeutralLayerScaleAtMeshPoint_ = saved_blNeutralLayerScaleAtMeshPoint_;
        blNeutralBaseMeshPoints_ = saved_blNeutralBaseMeshPoints_;
        blNeutralBaseWallPatchAtMeshPoint_ = saved_blNeutralBaseWallPatchAtMeshPoint_;
        blMacroTopForBaseMeshPoint_ = saved_blMacroTopForBaseMeshPoint_;
        blLayerScaleAtWallPoint_ = saved_blLayerScaleAtWallPoint_;
        blNoBlEdgePoints_ = saved_blNoBlEdgePoints_;
        blNoBlPointPatch_ = saved_blNoBlPointPatch_;
        blNeutralEdgePoints_ = saved_blNeutralEdgePoints_;
        blNeutralPointPatch_ = saved_blNeutralPointPatch_;
        blPoints_ = saved_blPoints_;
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
    blRetrySuppressPoints_.clear();
    label suppressRetries = 0, cutRetries = 0;
    for(label attempt = 0; attempt < 4; ++attempt)
    {
        const bool split =
            attempt < 3 && splitFacesAtSharpEdges(excludeCells, record) > 0;
        try
        {
            generateBoundaryLayers();
            FatalError.dontThrowExceptions();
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
                        preBLState = meshStateSnapshot(mesh_);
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
        forAll(faces, faceI)
        {
            const face& f = faces[faceI];
            forAll(f, i)
                if( f[i] >= nPointsBefore )
                {
                    cells.insert(owner[faceI]);
                    if( neighbour[faceI] >= 0 )
                        cells.insert(neighbour[faceI]);
                    break;
                }
        }
        return cells;
    };

    labelHashSet excluded(excludeCells);
    label nSplit = 0;
    bool valid = false;
    regionQuality qBefore, qAfter;
    for(label attempt = 0; attempt < 3 && !valid; ++attempt)
    {
        sharpEdgeFaceSplitter splitter(mesh_, *octreePtr_);
        nSplit = splitter.split(layered, target, excluded);
        record = splitter.splitFaces();
        if( nSplit == 0 )
            break;

        const labelHashSet region = changedCells();
        std::map<label, regionQuality> perAfter, perBefore;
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
        before.restore(mesh_);
        qBefore = evaluateRegion(region, target, &perBefore);
        valid =
            qAfter.negativeCells <= qBefore.negativeCells
         && qAfter.pyramidFaces <= qBefore.pyramidFaces
         && qAfter.errorNonOrth <= qBefore.errorNonOrth;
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
    // checkMesh's openness: |sum of outward area vectors| / largest
    // component sum of face area magnitudes, open above 1e-6
    const cell& c = mesh_.cells()[cellI];
    const faceListPMG& faces = mesh_.faces();
    const pointFieldPMG& points = mesh_.points();
    const labelList& owner = mesh_.owner();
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


label cartesianMeshGenerator::hardErrorCount() const
{
    scopeTimer timer_("cartesianMeshGenerator::hardErrorCount");

    CFMitchOFHardQuality q;
    evaluateOpenFOAMHardQuality(mesh_, q);
    label open = 0;
    forAll(mesh_.cells(), cellI)
        if( cellIsOpen(cellI) )
            ++open;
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


label cartesianMeshGenerator::splitFoldedColumns
(
    const scalar targetSkewness,
    const bool skewMode
)
{
    scopeTimer timer_("cartesianMeshGenerator::splitFoldedColumns");

    CFMitchOFHardQuality before;
    evaluateOpenFOAMHardQuality(mesh_, before, true, nullptr, true, targetSkewness);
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
    const labelHashSet layered = layeredPatches();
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
    const skewnessSmoother geometry(mesh_);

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
        if( core < 0 || faces[wallFace].size() != 4 || columns.count(wallFace) )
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
            if( faces[a].size() != 4 || faces[b].size() != 4 )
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
    // the wall face); empty if the column is not a clean stack of quads.
    auto stackOf = [&](const column& col)
    {
        std::vector<FixedList<label, 4>> stack;
        FixedList<label, 4> b;
        const face& w0 = faces[col.wallFace];
        forAll(w0, i) b[i] = w0[i];
        stack.push_back(b);
        forAll(col.cellsUp, k)
        {
            const label cellI = col.cellsUp[k];
            const label bot = col.bottomFaces[k];
            const label top = (k + 1 < col.cellsUp.size()) ? col.bottomFaces[k + 1] : col.topFace;
            const face& topF = faces[top];
            FixedList<label, 4> tp(label(-1));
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
                    return std::vector<FixedList<label, 4>>();
            stack.push_back(tp);
            b = tp;
        }
        return stack;
    };

    // Predicted worst signed distance (relative to the layer thickness) of
    // stacked prism centroids to the triangles between them, for diagonal d
    auto predicted = [&](const std::vector<FixedList<label, 4>>& st, const label d)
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
            const std::vector<FixedList<label, 4>> st = stackOf(c.second);
            if( st.empty() ) { skip.push_back(c.first); continue; }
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

    // Build the replacement cells of every column
    auto makeCells = [&](const std::map<label, column>& use, boolList& remove,
                         LongList<faceList>& newCells, std::map<label, faceList>& bSplit,
                         DynList<label>& columnOfNewCell) -> void
    {
        remove = boolList(cells.size(), false);
        newCells.clear(); bSplit.clear(); columnOfNewCell.clear();
        std::map<label, std::map<label, faceList>> coreFaceSplit;  // core cell -> face -> triangles
        std::map<label, label> coreColumn;

        for(const auto& cEntry : use)
        {
            const column& col = cEntry.second;
            const label wallFace = cEntry.first;
            // bottom points of the current layer, in wall-face order
            const face& w0 = faces[wallFace];
            FixedList<label, 4> b;
            forAll(w0, i) b[i] = w0[i];
            const label da = diagonalOf.at(wallFace);
            const label dc = (da + 2) % 4;

            forAll(col.cellsUp, k)
            {
                const label cellI = col.cellsUp[k];
                const label bot = col.bottomFaces[k];
                const label top = (k + 1 < col.cellsUp.size()) ? col.bottomFaces[k + 1] : col.topFace;
                const cell& c = cells[cellI];

                // vertical map: for each bottom point, the top point reached
                // along the side faces (with the chain of points in between)
                FixedList<label, 4> tp(label(-1));
                FixedList<DynList<label>, 4> chainUp;
                const face& topF = faces[top];
                forAll(c, fi)
                {
                    const label sf = c[fi];
                    if( sf == bot || sf == top ) continue;
                    const face& s = faces[sf];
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
                const face botOut = outwardFace(mesh_, bot, cellI);
                const face topOut = outwardFace(mesh_, top, cellI);
                auto splitOn = [&](const face& f, const label p, const label q, const label marker,
                                   face& withMarker, face& other)
                {
                    const label ip = f.which(p), iq = f.which(q);
                    const face h1 = toFace(polyRange(f, ip, iq));
                    const face h2 = toFace(polyRange(f, iq, ip));
                    if( h1.which(marker) >= 0 ) { withMarker = h1; other = h2; }
                    else { withMarker = h2; other = h1; }
                };
                const label bMarkA = b[(da + 1) % 4];         // corner of prism A
                const label tMarkA = tp[(da + 1) % 4];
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
                const vector n = cutF.area(static_cast<const pointField&>(points));
                const vector toB = points[b[(dc + 1) % 4]] - points[b[da]];
                if( (n & toB) < 0 )
                    cutF = cutF.reverseFace();
                const vector nCut = cutF.area(static_cast<const pointField&>(points));
                const point pCut = points[b[da]];

                // side faces: on A's or B's side of the cut plane (robust to
                // side faces split by hanging nodes)
                DynList<face> sideA, sideB;
                forAll(c, fi)
                {
                    const label sf = c[fi];
                    if( sf == bot || sf == top ) continue;
                    const face s = outwardFace(mesh_, sf, cellI);
                    point cs = vector::zero;
                    forAll(s, i) cs += points[s[i]];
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
                    const face coreOut = outwardFace(mesh_, top, col.core);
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
            forAll(cells[cellI], i)
            {
                const label faceI = cells[cellI][i];
                const auto it = cf.second.find(faceI);
                if( it == cf.second.end() )
                    fl.append(outwardFace(mesh_, faceI, cellI));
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

    // Checked locally: the replaced cells and their face neighbours, before
    // (old labels) and after (new cells plus the same neighbours)
    auto withNeighbours = [&](const labelHashSet& set)
    {
        labelHashSet out(set);
        const labelList& own = mesh_.owner();
        const labelList& nbr = mesh_.neighbour();
        forAllConstIter(labelHashSet, set, it)
            forAll(mesh_.cells()[it.key()], i)
            {
                const label faceI = mesh_.cells()[it.key()][i];
                out.insert(own[faceI]);
                if( nbr[faceI] >= 0 ) out.insert(nbr[faceI]);
            }
        return out;
    };

    const meshStateSnapshot snapshot(mesh_);
    std::map<label, column> use = columns;
    regionQuality regionBefore, regionAfter;
    bool valid = false;

    // skew mode: for each column alone, try both diagonals and keep the one
    // that lowers the local maximum skewness most without a validity problem
    if( skewMode )
    {
        std::vector<label> skip;

        // Each column on its own merits, but not one whole-mesh replace and
        // restore per column and diagonal (that was most of the time of
        // this step): columns whose regions (their cells and the face
        // neighbours of those) do not overlap are tried together, one
        // replace and restore per colour and diagonal, and each is judged
        // by its own region.
        struct trial
        {
            label wallFace;
            labelHashSet region;        // before: replaced cells + neighbours
            scalar beforeSkew, bestSkew;
            label bestD;
            regionQuality before;
            label colour;
        };
        std::vector<trial> trials;
        for(const auto& c : columns)
        {
            std::map<label, column> one;
            one.emplace(c.first, c.second);
            diagonalOf[c.first] = 0;
            boolList remove;
            LongList<faceList> newCells;
            std::map<label, faceList> bSplit;
            DynList<label> columnOfNewCell;
            makeCells(one, remove, newCells, bSplit, columnOfNewCell);

            trial t;
            t.wallFace = c.first;
            t.beforeSkew = GREAT;
            t.bestSkew = GREAT;
            t.bestD = -1;
            t.colour = -1;
            labelHashSet replaced;
            forAll(remove, cellI)
                if( remove[cellI] )
                    replaced.insert(cellI);
            if( newCells.size() != 0 && replaced.size() )
            {
                t.region = withNeighbours(replaced);
                t.before = evaluateRegion(t.region, targetSkewness);
                t.beforeSkew = t.before.maxSkew;
            }
            trials.push_back(t);
        }

        // colours: the lowest one free on every cell of the region
        label nColours = 0;
        {
            std::map<label, unsigned long long> takenAt;
            for(trial& t : trials)
            {
                if( t.region.empty() )
                    continue;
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
                makeCells(batch, remove, newCells, bSplit, columnOfNewCell);
                if( newCells.size() == 0 )
                    continue;

                const label first = cellReplacer(mesh_).replace(remove, newCells, bSplit);
                mesh_.clearAddressingData();

                // the new cells of each column
                std::map<label, labelHashSet> createdOf;
                forAll(columnOfNewCell, k)
                    createdOf[columnOfNewCell[k]].insert(first + k);

                for(trial& t : trials)
                {
                    if( t.colour != colour )
                        continue;
                    const auto cIt = createdOf.find(t.wallFace);
                    if( cIt == createdOf.end() || cIt->second.empty() )
                        continue;
                    const regionQuality a =
                        evaluateRegion(withNeighbours(cIt->second), targetSkewness);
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

                snapshot.restore(mesh_);
                mesh_.clearAddressingData();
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
        makeCells(use, remove, newCells, bSplit, columnOfNewCell);
        if( newCells.size() == 0 )
            break;

        labelHashSet replaced;
        forAll(remove, cellI)
            if( remove[cellI] )
                replaced.insert(cellI);
        regionBefore = evaluateRegion(withNeighbours(replaced), targetSkewness);

        const label first = cellReplacer(mesh_).replace(remove, newCells, bSplit);
        mesh_.clearAddressingData();

        labelHashSet created;
        for(label cellI = first; cellI < mesh_.cells().size(); ++cellI)
            created.insert(cellI);
        std::map<label, regionQuality> cellAfter;
        regionAfter = evaluateRegion(withNeighbours(created), targetSkewness, &cellAfter);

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
        labelHashSet drop;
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
            if( problem )
                drop.insert(columnOfNewCell[cellI - first]);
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
        if( valid )
            break;

        snapshot.restore(mesh_);
        mesh_.clearAddressingData();
        if( drop.empty() )
            break;
        forAllConstIter(labelHashSet, drop, it)
            use.erase(it.key());
    }

    // new cells and faces were appended: restore OpenFOAM's upper-triangular
    // face order (as at the end of meshing)
    if( valid )
    {
        polyMeshGenModifier(mesh_).renumberMesh();
        mesh_.clearAddressingData();
    }

    Info<< "Fold split: " << label(columns.size()) << " candidate columns, "
        << (valid ? label(use.size()) : 0) << " split; face-tet failures in the region "
        << regionBefore.faceTets << " -> "
        << (valid ? regionAfter.faceTets : regionBefore.faceTets) << endl;
    return valid ? label(use.size()) : 0;
}


label cartesianMeshGenerator::repairFaceTets(const scalar targetSkewness)
{
    CFMitchOFHardQuality before;
    evaluateOpenFOAMHardQuality(mesh_, before, true, nullptr, true, targetSkewness);
    if( before.badFaceTetFaceSet.empty() )
        return 0;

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

    // Candidates: failing faces that are not thin slivers (internal or wall).
    // Each becomes a triangle fan around one new point. A triangle passes
    // the face-tet test when the owner centre lies behind its plane and the
    // neighbour centre in front, so the new point is placed to maximise the
    // smallest such signed distance; on a wall it is put on the surface
    // (projected onto the face's patch), keeping the wall spacing. A face is
    // split only if every triangle is predicted to pass.
    const skewnessSmoother geometry(mesh_);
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

    std::map<label, point> fanCentre;
    boolList split(faces.size(), false);
    label nSplit = 0;
    forAllConstIter(labelHashSet, before.badFaceTetFaceSet, it)
    {
        const label faceI = it.key();
        const label o = owner[faceI];
        const label n = neighbour[faceI];
        const scalar a = faceArea(faceI);
        if( a < 0.5*largestFace(o) || (n >= 0 && a < 0.5*largestFace(n)) )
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
        auto margin = [&](const point& c)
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

        scalar warp = 0;
        forAll(f, i)
            warp = Foam::max(warp, mag((points[f[i]] - avg) & nf));
        const scalar gap =
            Foam::min(mag((cO - avg) & nf), n >= 0 ? mag((cN - avg) & nf) : GREAT);

        point best = avg;
        scalar bestMargin = -GREAT;
        const label patchI = (n < 0) ? mesh_.faceIsInPatch(faceI) : -1;
        if( patchI >= 0 )
        {
            // wall: the new point must lie on the surface
            // the nearest point of the patch's own surface (of whichever of its pieces is nearest)
            point q = avg;
            scalar nearest = GREAT;
            for( const label region : regionsOfPatch[patchI] )
            {
                point qr;
                scalar dSq;
                label tri = -1;
                octreePtr_->findNearestSurfacePointInRegion(qr, dSq, tri, region, avg);
                if( tri >= 0 && dSq < nearest )
                {
                    nearest = dSq;
                    q = qr;
                }
            }
            best = q;
            bestMargin = margin(q);
        }
        else
        {
            // interior: search along the face normal through the average
            for(label k = -10; k <= 10; ++k)
            {
                const point c = avg + (0.1*k)*Foam::max(warp, 0.5*gap)*nf;
                const scalar m = margin(c);
                if( m > bestMargin )
                {
                    bestMargin = m;
                    best = c;
                }
            }
        }

        if( bestMargin > 1e-3*gap )
        {
            split[faceI] = true;
            fanCentre[faceI] = best;
            ++nSplit;
        }
    }
    if( nSplit == 0 )
        return 0;

    // cell -> its faces selected for splitting (cell labels survive)
    std::multimap<label, label> splitFacesOfCell;
    labelHashSet touched;
    forAll(split, faceI)
        if( split[faceI] )
        {
            splitFacesOfCell.emplace(owner[faceI], faceI);
            touched.insert(owner[faceI]);
            if( neighbour[faceI] >= 0 )
            {
                splitFacesOfCell.emplace(neighbour[faceI], faceI);
                touched.insert(neighbour[faceI]);
            }
        }

    // Checked locally: a split changes only the two cells' centres and
    // faces, so each touched cell is compared with itself before the split
    std::map<label, regionQuality> cellBefore;
    const regionQuality regionBefore =
        evaluateRegion(touched, targetSkewness, &cellBefore);

    const meshStateSnapshot snapshot(mesh_);
    regionQuality regionAfter;
    bool valid = false;
    for(label attempt = 0; attempt < 6 && nSplit > 0; ++attempt)
    {
        decomposeFaces decomposer(mesh_);
        decomposer.decomposeMeshFaces(split);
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

        // cells still next to a split face
        labelHashSet active;
        for(const auto& cf : splitFacesOfCell)
            if( split[cf.second] )
                active.insert(cf.first);

        std::map<label, regionQuality> cellAfter;
        regionAfter = evaluateRegion(active, targetSkewness, &cellAfter);

        // a cell whose own counts got worse keeps its faces whole
        labelHashSet worse;
        for(const auto& ca : cellAfter)
        {
            const regionQuality& b = cellBefore[ca.first];
            if( !ca.second.noWorseThan(b, targetSkewness) || ca.second.faceTets > b.faceTets )
                worse.insert(ca.first);
        }

        regionQuality activeBefore;
        forAllConstIter(labelHashSet, active, it)
        {
            const regionQuality& b = cellBefore[it.key()];
            activeBefore.faceTets += b.faceTets;
        }
        valid = worse.empty() && regionAfter.faceTets < activeBefore.faceTets;
        Info<< "Face-tet repair attempt " << attempt << ": " << nSplit
            << " splits, " << label(active.size()) << " cells checked, "
            << label(worse.size()) << " got worse" << endl;
        if( valid )
            break;

        snapshot.restore(mesh_);
        mesh_.clearAddressingData();
        if( worse.empty() )
            break;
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

    Info<< "Face-tet repair: split " << (valid ? nSplit : 0) << " faces; "
        << "face-tet failures in the touched cells "
        << regionBefore.faceTets << " -> "
        << (valid ? regionAfter.faceTets : regionBefore.faceTets) << endl;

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
    skewnessSmoother smoother(mesh_);
    const label nMoved = smoother.smooth(threshold, maxSweeps);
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
    std::map<label, regionQuality>* perCell
) const
{
    // Same formulas as checkMesh (via skewnessSmoother's OpenFOAM-exact cell
    // centres), evaluated only on the given cells and every face they own;
    // neighbour cells outside the set contribute their centres only.
    const skewnessSmoother geom(const_cast<polyMeshGen&>(mesh_));
    const faceListPMG& faces = mesh_.faces();
    const cellListPMG& cellList = mesh_.cells();
    const pointFieldPMG& points = mesh_.points();
    const labelList& owner = mesh_.owner();
    const labelList& neighbour = mesh_.neighbour();
    const scalar rootVSmall = Foam::sqrt(VSMALL);
    const scalar cos70 = Foam::cos(70.0*M_PI/180.0);

    regionQuality r;
    std::map<label, point> centre;
    auto centreOf = [&](const label cellI) -> const point&
    {
        auto it = centre.find(cellI);
        if( it == centre.end() )
        {
            point c; scalar v;
            geom.cellCentreAndVolume(cellI, c, v);
            it = centre.emplace(cellI, c).first;
        }
        return it->second;
    };

    labelHashSet regionFaces;
    forAllConstIter(labelHashSet, cells, it)
    {
        const label cellI = it.key();
        point c; scalar v;
        geom.cellCentreAndVolume(cellI, c, v);
        centre[cellI] = c;
        const bool neg = !(v > 0), open = cellIsOpen(cellI);
        if( neg ) ++r.negativeCells;
        if( open ) ++r.openCells;
        if( perCell )
        {
            regionQuality& pc = (*perCell)[cellI];
            pc.negativeCells += neg;
            pc.openCells += open;
        }
        forAll(cellList[cellI], i)
            regionFaces.insert(cellList[cellI][i]);
    }

    auto signedTet = [&](const point& a, const point& b, const point& c, const point& d)
    {
        return ((b - a) ^ (c - a)) & (d - a);
    };

    forAllConstIter(labelHashSet, regionFaces, it)
    {
        const label faceI = it.key();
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
        const label o = owner[faceI], n = neighbour[faceI];
        const point& co = centreOf(o);
        label lastErrorNonOrth = 0, lastSevereNonOrth = 0;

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
            const point& cn = centreOf(n);
            if( (fa & (cn - fc)) <= 0 ) badPyr = true;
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
            r.maxNonOrtho = Foam::max
            (
                r.maxNonOrtho,
                Foam::acos(Foam::min(scalar(1), Foam::max(scalar(-1), ortho)))*180.0/M_PI
            );
            if( ortho <= SMALL ) { ++r.errorNonOrth; lastErrorNonOrth = 1; }
            else if( ortho < cos70 ) { ++r.severeNonOrth; lastSevereNonOrth = 1; }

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
        if( badPyr ) ++r.pyramidFaces;
        if( badTet ) ++r.faceTets;
        if( skew > targetSkewness ) ++r.aboveTarget;
        r.maxSkew = Foam::max(r.maxSkew, skew);
        if( perCell )
        {
            // face problems count for each of its cells in the set
            for(const label cellI : {o, n})
            {
                if( cellI < 0 || !cells.found(cellI) ) continue;
                regionQuality& pc = (*perCell)[cellI];
                pc.pyramidFaces += badPyr;
                pc.faceTets += badTet;
                pc.aboveTarget += (skew > targetSkewness);
                pc.maxSkew = Foam::max(pc.maxSkew, skew);
                pc.errorNonOrth += lastErrorNonOrth;
                pc.severeNonOrth += lastSevereNonOrth;
            }
        }
    }
    return r;
}


cartesianMeshGenerator::passQuality
cartesianMeshGenerator::evaluatePass(const scalar targetSkewness) const
{
    passQuality pq;
    CFMitchOFHardQuality q;
    evaluateOpenFOAMHardQuality(mesh_, q, true, nullptr, true, targetSkewness);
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
    label open = 0;
    forAll(mesh_.cells(), cellI)
        if( cellIsOpen(cellI) )
            ++open;
    pq.maxSkew = q.maxSkew;
    pq.maxNonOrtho = q.maxNonOrth;
    pq.errors =
        q.signedNegVolCells + q.pyramidErrors
      + label(q.errorNonOrthFaces.size()) + open;
    pq.faceTets = q.badFaceTetFaceSet.size();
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
