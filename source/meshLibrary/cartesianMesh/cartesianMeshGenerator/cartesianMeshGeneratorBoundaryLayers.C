#include "patchKinds.H"
#include "layerCellRows.H"
#include "scopeTimer.H"
#include "diagnosticLog.H"
#include "threadBudget.H"
#include <vector>
#include <stdexcept>
#include <string>
#include <cstdlib>
/*---------------------------------------------------------------------------*\
  =========                 |
  \\      /  F ield         | cfMesh: A library for mesh generation
   \\    /   O peration     |
    \\  /    A nd           | Author: Franjo Juretic (franjo.juretic@c-fields.com)
     \\/     M anipulation  | Copyright (C) Creative Fields, Ltd.
-------------------------------------------------------------------------------
License
    This file is part of cfMesh.

    cfMesh is free software; you can redistribute it and/or modify it
    under the terms of the GNU General Public License as published by the
    Free Software Foundation; either version 3 of the License, or (at your
    option) any later version.

    cfMesh is distributed in the hope that it will be useful, but WITHOUT
    ANY WARRANTY; without even the implied warranty of MERCHANTABILITY or
    FITNESS FOR A PARTICULAR PURPOSE.  See the GNU General Public License
    for more details.

    You should have received a copy of the GNU General Public License
    along with cfMesh.  If not, see <http://www.gnu.org/licenses/>.

Description
    Boundary-layer generation: gap and triple-junction detection, layer creation

\*---------------------------------------------------------------------------*/

#include "cartesianMeshGeneratorHelpers.H"
#include "gapFill.H"
#include "cutCellMesher.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{


void cartesianMeshGenerator::detectGapPoints
(
    boundaryLayers& bl
)
{
    if( !meshDict_.isDict("boundaryLayers") )
        return;
    const dictionary& bndL = meshDict_.subDict("boundaryLayers");

    // On a snapped gap both sheets are capped. With layersInGap the
    // first patch may split its sheet toward the requested total.
    // With cut cells the grid supplies the cells across a gapFill gap (the cut-cell stage refines for
    // it), so the layers do not have to give the gap up: each wall's sheet takes at most half its
    // smallest wall edge there, as everywhere. Giving up meant sheets of zero height on both walls
    // (Rotor 37's tip gap: 45 000 collapsed cells that the untangling could not open).
    const List<gapFill::entry> fills =
        cutCellMesher::enabled(meshDict_)
      ? List<gapFill::entry>() : gapFill::read(meshDict_);
    const bool detectOn =
        bndL.found("detectGaps") && Switch(bndL.lookup("detectGaps"))
     && bndL.found("gapPatchPairs");
    if( !detectOn && fills.empty() )
        return;

    const scalar gapThreshold =
        bndL.found("gapThreshold") ?
        readScalar(bndL.lookup("gapThreshold")) : 5e-4;

    // Read explicit patch pairs
    const List<Pair<word>> pairList =
        detectOn ? List<Pair<word>>(bndL.lookup("gapPatchPairs"))
                 : List<Pair<word>>();

    Info << "Gap detection: threshold=" << gapThreshold
         << " m, " << pairList.size() << " patch pairs" << endl;

    if( !octreePtr_ )
    {
        Info << "Gap detection: octreePtr_ is null, skipping" << endl;
        return;
    }

    const triSurf& surf = octreePtr_->surface();
    // The suppression and ring maps are indexed by the current mesh
    // boundary, which can be ordered differently from the source patches.
    const PtrList<boundaryPatch>& patches = mesh_.boundaries();
    wordList pNames(patches.size());
    HashTable<label> nameToIdx;
    forAll(patches, pi)
    {
        pNames[pi] = patches[pi].patchName();
        nameToIdx.insert(pNames[pi], pi);
    }

    // Build set of pairs as index pairs
    List<Pair<label>> idxPairs;
    forAll(pairList, pI)
    {
        const word& nameA = pairList[pI].first();
        const word& nameB = pairList[pI].second();
        if( nameA == nameB )
        {
            Warning << "Gap detection: use two distinct patches for layer control on "
                    << nameA << ", skipping pair" << endl;
            continue;
        }
        if( !nameToIdx.found(nameA) )
        {
            Info << "Gap detection: patch " << nameA << " not found, skipping pair" << endl;
            continue;
        }
        if( !nameToIdx.found(nameB) )
        {
            Info << "Gap detection: patch " << nameB << " not found, skipping pair" << endl;
            continue;
        }
        idxPairs.append(Pair<label>(nameToIdx[nameA], nameToIdx[nameB]));
        Info << "Gap pair: " << nameA << " <-> " << nameB << endl;
    }
    DynamicList<scalar> pairThreshold(idxPairs.size(), gapThreshold);
    pairThreshold.setSize(idxPairs.size(), gapThreshold);
    const label firstFillPair = idxPairs.size();
    DynamicList<bool> fillKeepsLayers;
    const scalar searchRadius = readScalar(meshDict_.lookup("maxCellSize"));
    for (const gapFill::entry& e : fills)
    {
        if( e.from == e.to )
        {
            Warning << "gapFill " << e.name << ": octree refinement only. "
                    << "Use distinct patch names for layer control." << endl;
            continue;
        }
        if( !nameToIdx.found(e.from) || !nameToIdx.found(e.to) )
        {
            Warning << "gapFill " << e.name << ": patch "
                << (nameToIdx.found(e.from) ? e.to : e.from)
                << " not in the mesh boundary, skipped" << endl;
            continue;
        }
        scalarField g;
        const scalar limit = gapFill::resolve(surf, e, searchRadius, g);
        if( limit <= 0 )
            continue;
        idxPairs.append(Pair<label>(nameToIdx[e.from], nameToIdx[e.to]));
        pairThreshold.append(limit);
        fillKeepsLayers.append(e.layersInGap);
        Info << "Gap pair (gapFill " << e.name << "): " << e.from << " <-> "
             << e.to << ", threshold " << limit << ", ";
        if( e.layersInGap )
            Info << e.to << " gives up its layers in the gap" << endl;
        else
            Info << "both give up their layers in the gap" << endl;
    }

    if( idxPairs.empty() )
    {
        Info << "Gap detection: no valid patch pairs, skipping" << endl;
        return;
    }

    // Gap conflict arbitration: determine loser side for each pair BEFORE scan:
    // the patch with the higher requested total BL thickness gives way. The
    // same loser set controls both gap-point seeding and ring1 suppression.

    const layerCellRows::patchSizing sizing(mesh_, bndL);
    // Helper: compute requested total BL thickness for a named patch from meshDict.
    // total = maxFirstLayerThickness * (1 - ratio^nLayers) / (1 - ratio)
    auto requestedThickness = [&](const word& pName) -> scalar
    {
        if( sizing.hasTargets )
            forAll(sizing.target, patchI)
                if( mesh_.getPatchName(patchI) == pName )
                {
                    if( sizing.splitCount[patchI] <= 1 )
                        return 0;
                    if( sizing.target[patchI] > 0 )
                        return sizing.target[patchI];
                    break;
                }
        scalar firstT = 1e-4;
        scalar ratio  = 1.3;
        label  nL     = 0;
        if( bndL.found("maxFirstLayerThickness") )
            firstT = readScalar(bndL.lookup("maxFirstLayerThickness"));
        if( bndL.found("thicknessRatio") )
            ratio = readScalar(bndL.lookup("thicknessRatio"));
        if( bndL.found("nLayers") )
            nL = readLabel(bndL.lookup("nLayers"));
        if( bndL.isDict("patchBoundaryLayers") )
        {
            const dictionary& pbl = bndL.subDict("patchBoundaryLayers");
            if( pbl.isDict(pName) )
            {
                const dictionary& pd = pbl.subDict(pName);
                if( pd.found("maxFirstLayerThickness") )
                    firstT = readScalar(pd.lookup("maxFirstLayerThickness"));
                if( pd.found("thicknessRatio") )
                    ratio = readScalar(pd.lookup("thicknessRatio"));
                if( pd.found("nLayers") )
                    nL = readLabel(pd.lookup("nLayers"));
            }
        }
        if( nL <= 0 ) return 0.0;
        if( mag(ratio - 1.0) < SMALL )
            return firstT * scalar(nL);
        return firstT * (1.0 - Foam::pow(ratio, scalar(nL))) / (1.0 - ratio);
    };

    labelHashSet loserPatches;
    DynList<word> loserPatchNamesDyn;
    {
        // autoThickness: loser = higher requested BL thickness per pair.
        // Uses idxPairs (already validated) -> pNames, not pairList, to avoid
        // index mismatch when pairs are skipped during validation.
        forAll(idxPairs, pI)
        {
            if( pI >= firstFillPair )
                continue;
            const label idxA = idxPairs[pI].first();
            const label idxB = idxPairs[pI].second();
            if( idxA < 0 || idxA >= label(pNames.size()) ) continue;
            if( idxB < 0 || idxB >= label(pNames.size()) ) continue;
            const word& nameA = pNames[idxA];
            const word& nameB = pNames[idxB];
            const scalar tA = requestedThickness(nameA);
            const scalar tB = requestedThickness(nameB);
            if( tA <= SMALL && tB <= SMALL )
            {
                Info << "Gap conflict arbitration: pair (" << nameA
                     << " <-> " << nameB
                     << ") zero BL thickness both sides; skipping" << endl;
                continue;
            }
            const label loserIdx  = (tA >= tB) ? idxA  : idxB;
            const word& loserName = (tA >= tB) ? nameA : nameB;
            loserPatches.insert(loserIdx);
            loserPatchNamesDyn.appendIfNotIn(loserName);
            Info << "Gap conflict arbitration: pair (" << nameA
                 << " <-> " << nameB
                 << ") thickness=(" << tA << " " << tB << ")"
                 << " loser=" << loserName
                 << " [autoThickness]" << endl;
        }
        if( loserPatches.size() == 0 && firstFillPair == idxPairs.size() )
            Info << "Gap conflict arbitration: WARNING no losers found"
                 << " -- gap points will not be loser-side gated" << endl;
    }

    // gapFill: the second patch always loses; the first loses too unless
    // layersInGap (then it keeps its sheet, which refBoundaryLayers splits)
    for( label pI = firstFillPair; pI < idxPairs.size(); ++pI )
    {
        loserPatches.insert(idxPairs[pI].second());
        if( !fillKeepsLayers[pI - firstFillPair] )
            loserPatches.insert(idxPairs[pI].first());
    }
    for( label pI = firstFillPair; pI < idxPairs.size(); ++pI )
    {
        const label idxFrom = idxPairs[pI].first();
        if( fillKeepsLayers[pI - firstFillPair] && loserPatches.found(idxFrom) )
        {
            loserPatches.erase(idxFrom);
            Info << "Gap conflict: " << pNames[idxFrom]
                 << " keeps its layers (gapFill with layersInGap)" << endl;
        }
    }
    // the name list follows the final loser set (rebuilt, not edited in place)
    loserPatchNamesDyn.clear();
    forAll(pNames, pI)
        if( loserPatches.found(pI) )
            loserPatchNamesDyn.append(pNames[pI]);

    labelHashSet gapPoints, loserGapPoints;
    // Explicit layer conflict pairs protect contact too. If the base
    // mesh already closes a gap there can be no walk through the fluid.
    // Test these points against the original surface, using source region
    // indices for the octree and mesh patch indices for layer actions.
    if( firstFillPair && gapThreshold>0 )
    {
        meshSurfaceEngine mse(mesh_);
        const meshSurfacePartitioner mPart(mse);
        const auto& pPatches=mPart.pointPatches();
        const auto& bPoints=mse.boundaryPoints();
        const auto& points=mesh_.points();
        const auto regions=surfaceRegionsByPatch();
        std::vector<char> contact(bPoints.size(),0);
        # ifdef USE_OMP
        # pragma omp parallel for num_threads(threadBudget::requested()) schedule(dynamic,256) if(bPoints.size()>1024)
        # endif
        forAll(bPoints, bpI)
        {
            for( label pairI=0; pairI<firstFillPair && !contact[bpI]; ++pairI )
            {
                const label a=idxPairs[pairI].first(), b=idxPairs[pairI].second();
                bool onA=false, onB=false;
                forAllRow(pPatches,bpI,i)
                {
                    onA |= pPatches(bpI,i)==a;
                    onB |= pPatches(bpI,i)==b;
                }
                if( !onA && !onB ) continue;
                for( const label r:regions[onA ? b : a] )
                    if( octreePtr_->regionWithinDistance(points[bPoints[bpI]],r,gapThreshold) )
                    {
                        contact[bpI]=1;
                        break;
                    }
            }
        }
        forAll(bPoints,bpI)
        {
            if( !contact[bpI] ) continue;
            gapPoints.insert(bPoints[bpI]);
            forAllRow(pPatches,bpI,i)
                if( loserPatches.empty() || loserPatches.found(pPatches(bpI,i)) )
                {
                    loserGapPoints.insert(bPoints[bpI]);
                    break;
                }
        }
        Info << "Gap detection: " << gapPoints.size()
             << " points in explicit layer conflict zones" << endl;
    }

    // gapFill instead requires an open passage. Walk the existing volume
    // in both directions. A tangential seam or intervening part alone
    // cannot trigger the cap. Only successful faces supply points.
    label nScanned = 0, nGapHits = 0;
    auto seed = [&](const label a, const label b, const scalar reach)
    {
        const labelList across =
            gapFill::cellsAcross(mesh_, pNames[a], pNames[b], reach);
        const label first = patches[a].patchStart();
        const bool suppress = loserPatches.empty() || loserPatches.found(a);
        nScanned += across.size();
        forAll(across, i)
        {
            if( across[i] < 0 ) continue;
            ++nGapHits;
            const face& f = mesh_.faces()[first+i];
            forAll(f, j)
            {
                gapPoints.insert(f[j]);
                if( suppress ) loserGapPoints.insert(f[j]);
            }
        }
    };
    for( label pairI=firstFillPair; pairI<idxPairs.size(); ++pairI )
    {
        const label a = idxPairs[pairI].first(), b = idxPairs[pairI].second();
        seed(a, b, pairThreshold[pairI]);
        seed(b, a, pairThreshold[pairI]);
    }

    if( nScanned )
        Info << "Gap sizing: scanned " << nScanned << " candidate faces, found "
             << nGapHits << " opposed crossings" << endl;
    if( gapPoints.size() ) bl.setGapZonePoints(gapPoints);
    if( loserGapPoints.size() ) bl.setGapPoints(loserGapPoints);
    Info << "Gap action points: " << loserGapPoints.size()
         << " loser-side of " << gapPoints.size() << " zone points" << endl;

    if( loserPatches.size() > 0 )
    {
        bl.setGapLoserPatches(loserPatches);
        // Pass names built at detection time -- avoids STL/polyMesh index mismatch.
        wordList loserPatchNames(loserPatchNamesDyn.size());
        forAll(loserPatchNamesDyn, i)
            loserPatchNames[i] = loserPatchNamesDyn[i];
        bl.setGapLoserPatchNames(loserPatchNames);
        Info << "Gap loser patch names: " << loserPatchNames << endl;
    }
}

void cartesianMeshGenerator::detectTripleJunctions
(
    boundaryLayers& bl
)
{
    if( !meshDict_.isDict("boundaryLayers") )
        return;
    const dictionary& bndL = meshDict_.subDict("boundaryLayers");

    // ================================================================
    // CFMITCH AUTO_BOUNDARY_JUNCTIONS V1
    //
    // Generic topology-driven junction discovery.
    //
    // Patch names and OpenFOAM patch types do NOT decide whether a
    // patch is BL-active.  The authoritative decision is the already
    // resolved boundaryLayers nLayersForPatch_: N > 0 means BL.
    //
    // Every OpenFOAM/custom boundary type therefore participates in
    // exactly the same incidence graph.
    // ================================================================
    bool autoDetectBoundaryJunctions = false;

    if( bndL.found("autoDetectBoundaryJunctions") )
    {
        autoDetectBoundaryJunctions =
            Switch(bndL.lookup("autoDetectBoundaryJunctions"));
    }

    if( autoDetectBoundaryJunctions )
    {
        meshSurfaceEngine mse(mesh_);
        const labelList& bPoints = mse.boundaryPoints();
        const meshSurfacePartitioner mPart(mse);
        const VRWGraph& pPatches = mPart.pointPatches();
        const PtrList<boundaryPatch>& boundaries = mesh_.boundaries();

        labelHashSet autoTriplePoints;

        label nMultiPatch = 0;
        label nAllBL = 0;
        label nBLBLNeutral = 0;
        label nBLNeutralNeutral = 0;
        label nAllNeutral = 0;
        label nMixedOther = 0;

        // ------------------------------------------------------------
        // Optional legacy parity audit.
        // These lists affect NOTHING when auto mode is enabled.
        // They are retained temporarily only so Rotor37 can prove that
        // automatic topology reproduces the known-good legacy seeds.
        // ------------------------------------------------------------
        const bool legacyConfigured =
            bndL.found("tripleJunctionSuppressPatches")
         && bndL.found("tripleJunctionWallPatches")
         && bndL.found("tripleJunctionNeutralPatches");

        labelHashSet legacySuppressIds;
        labelHashSet legacyWallIds;
        labelHashSet legacyNeutralIds;
        labelHashSet legacyTriplePoints;

        if( legacyConfigured )
        {
            const wordList namesSuppress
            (
                bndL.lookup("tripleJunctionSuppressPatches")
            );
            const wordList namesWall
            (
                bndL.lookup("tripleJunctionWallPatches")
            );
            const wordList namesNeutral
            (
                bndL.lookup("tripleJunctionNeutralPatches")
            );

            forAll(namesSuppress, nameI)
            {
                const label patchI = mesh_.getPatchID(namesSuppress[nameI]);
                if( patchI >= 0 ) legacySuppressIds.insert(patchI);
            }

            forAll(namesWall, nameI)
            {
                const label patchI = mesh_.getPatchID(namesWall[nameI]);
                if( patchI >= 0 ) legacyWallIds.insert(patchI);
            }

            forAll(namesNeutral, nameI)
            {
                const label patchI = mesh_.getPatchID(namesNeutral[nameI]);
                if( patchI >= 0 ) legacyNeutralIds.insert(patchI);
            }
        }

        forAll(bPoints, bpI)
        {
            const label nPatches = pPatches.sizeOfRow(bpI);

            if( nPatches < 3 )
                continue;

            ++nMultiPatch;

            label nBL = 0;
            label nNeutral = 0;

            bool legacySuppress = false;
            bool legacyWall = false;
            bool legacyNeutral = false;

            forAllRow(pPatches, bpI, pI)
            {
                const label patchI = pPatches(bpI, pI);

                if
                (
                    patchI < 0
                 || patchI >= label(boundaries.size())
                )
                    continue;

                if( bl.patchHasBoundaryLayers(patchI) )
                    ++nBL;
                else
                    ++nNeutral;

                if( legacyConfigured )
                {
                    if( legacySuppressIds.found(patchI) )
                        legacySuppress = true;
                    if( legacyWallIds.found(patchI) )
                        legacyWall = true;
                    if( legacyNeutralIds.found(patchI) )
                        legacyNeutral = true;
                }
            }

            word classification("MIXED_OTHER");

            if( nBL == nPatches )
            {
                classification = "ALL_BL";
                ++nAllBL;
            }
            else if( nBL == 0 )
            {
                classification = "ALL_NEUTRAL";
                ++nAllNeutral;
            }
            else if( nBL >= 2 && nNeutral >= 1 )
            {
                classification = "BL_BL_NEUTRAL";
                ++nBLBLNeutral;

                // Existing triple-junction machinery is specifically
                // the BL+BL+neutral protection mechanism.
                autoTriplePoints.insert(bPoints[bpI]);
            }
            else if( nBL == 1 && nNeutral >= 2 )
            {
                classification = "BL_NEUTRAL_NEUTRAL";
                ++nBLNeutralNeutral;
            }
            else
            {
                ++nMixedOther;
            }

            if
            (
                legacyConfigured
             && legacySuppress
             && legacyWall
             && legacyNeutral
            )
            {
                legacyTriplePoints.insert(bPoints[bpI]);
            }

            DiagInfo
                << "CFMITCH AUTO_BOUNDARY_JUNCTION:"
                << " meshPoint=" << bPoints[bpI]
                << " patchCount=" << nPatches
                << " blCount=" << nBL
                << " neutralCount=" << nNeutral
                << " classification=" << classification
                << " patches=(";

            forAllRow(pPatches, bpI, pI)
            {
                const label patchI = pPatches(bpI, pI);

                if( pI ) Info << " ";

                if
                (
                    patchI >= 0
                 && patchI < label(boundaries.size())
                )
                {
                    Info
                        << boundaries[patchI].patchName()
                        << ":"
                        << boundaries[patchI].patchType()
                        << ":N"
                        << bl.numberOfLayersForPatch(patchI);
                }
                else
                {
                    Info << "INVALID_PATCH_" << patchI;
                }
            }

            Info << ")" << endl;
        }

        DiagInfo
            << "CFMITCH AUTO_BOUNDARY_JUNCTION_SUMMARY:"
            << " multiPatchPoints=" << nMultiPatch
            << " allBL=" << nAllBL
            << " blblNeutral=" << nBLBLNeutral
            << " blNeutralNeutral=" << nBLNeutralNeutral
            << " allNeutral=" << nAllNeutral
            << " mixedOther=" << nMixedOther
            << " selectedTriplePoints=" << autoTriplePoints.size()
            << endl;

        if( legacyConfigured )
        {
            label nBoth = 0;
            label nAutoOnly = 0;
            label nLegacyOnly = 0;

            forAllConstIter(labelHashSet, autoTriplePoints, it)
            {
                if( legacyTriplePoints.found(it.key()) )
                    ++nBoth;
                else
                    ++nAutoOnly;
            }

            forAllConstIter(labelHashSet, legacyTriplePoints, it)
            {
                if( !autoTriplePoints.found(it.key()) )
                    ++nLegacyOnly;
            }

            DiagInfo
                << "CFMITCH AUTO_BOUNDARY_JUNCTION_LEGACY_PARITY:"
                << " auto=" << autoTriplePoints.size()
                << " legacy=" << legacyTriplePoints.size()
                << " both=" << nBoth
                << " autoOnly=" << nAutoOnly
                << " legacyOnly=" << nLegacyOnly
                << " exact="
                <<
                (
                    nAutoOnly == 0 && nLegacyOnly == 0
                  ? "yes" : "no"
                )
                << endl;
        }

        // Feed only the semantically equivalent BL+BL+neutral class
        // into the established triple-junction planner machinery.
        bl.addTripleJunctionPoints(autoTriplePoints);

        DiagInfo
            << "CFMITCH AUTO_BOUNDARY_JUNCTION_APPLIED:"
            << " points=" << autoTriplePoints.size()
            << " source=topology+nLayers"
            << " patchNamesRequired=no"
            << " patchTypesRestricted=no"
            << endl;

        return;
    }
    if( !bndL.found("tripleJunctionSuppressPatches") )
        return;
    if( !bndL.found("tripleJunctionWallPatches") )
        return;
    if( !bndL.found("tripleJunctionNeutralPatches") )
        return;

    const wordList suppressNames(bndL.lookup("tripleJunctionSuppressPatches"));
    const wordList wallNames(bndL.lookup("tripleJunctionWallPatches"));
    const wordList neutralNames(bndL.lookup("tripleJunctionNeutralPatches"));

    if( suppressNames.empty() || wallNames.empty() || neutralNames.empty() )
        return;

    if( !octreePtr_ )
    {
        Info << "Triple-junction detection: octreePtr_ null, skipping" << endl;
        return;
    }

    const triSurf& surf = octreePtr_->surface();
    const wordList pNames = surf.patchNames();

    HashTable<label> nameToIdx;
    forAll(pNames, pi)
        nameToIdx.insert(pNames[pi], pi);

    labelHashSet suppressIdx;
    forAll(suppressNames, si)
        if( nameToIdx.found(suppressNames[si]) )
            suppressIdx.insert(nameToIdx[suppressNames[si]]);

    labelHashSet wallIdx;
    forAll(wallNames, wi)
        if( nameToIdx.found(wallNames[wi]) )
            wallIdx.insert(nameToIdx[wallNames[wi]]);

    labelHashSet neutralIdx;
    forAll(neutralNames, ni)
        if( nameToIdx.found(neutralNames[ni]) )
            neutralIdx.insert(nameToIdx[neutralNames[ni]]);

    if( suppressIdx.empty() || wallIdx.empty() || neutralIdx.empty() )
    {
        Info << "Triple-junction detection: one or more patch sets not found "
             << "in surface -- skipping" << endl;
        return;
    }

    meshSurfaceEngine mse(mesh_);
    const labelList& bPoints = mse.boundaryPoints();
    const meshSurfacePartitioner mPart(mse);
    const VRWGraph& pPatches = mPart.pointPatches();

    labelHashSet triplePoints;

    forAll(bPoints, bpI)
    {
        if( pPatches.sizeOfRow(bpI) < 3 ) continue;

        bool onSuppress = false;
        bool onWall     = false;
        bool onNeutral  = false;

        forAllRow(pPatches, bpI, pI)
        {
            const label pIdx = pPatches(bpI, pI);
            if( suppressIdx.found(pIdx) ) onSuppress = true;
            if( wallIdx.found(pIdx) )     onWall     = true;
            if( neutralIdx.found(pIdx) )  onNeutral  = true;
        }

        if( onSuppress && onWall && onNeutral )
            triplePoints.insert(bPoints[bpI]);
    }

    Info << "Triple-junction detection: found " << triplePoints.size()
         << " triple-junction points"
         << " (suppress=" << suppressNames
         << " wall=" << wallNames
         << " neutral=" << neutralNames << ")" << endl;

    // Store triple-junction seeds in boundaryLayers for planner + gated exclusion
    bl.addTripleJunctionPoints(triplePoints);
}

labelHashSet cartesianMeshGenerator::traceToSeedFaces
(
    const labelHashSet& badFaces,
    const label nRings
)
{
    const labelList& owner     = mesh_.owner();
    const labelList& neighbour = mesh_.neighbour();
    const cellListPMG& cells   = mesh_.cells();
    const label nInternalFaces = mesh_.nInternalFaces();
    const label nFaces         = mesh_.faces().size();
    const label nCells         = mesh_.cells().size();
    const label nBndFaces      = nFaces - nInternalFaces;

    // Seed cells from bad internal faces
    labelHashSet seedCells;
    forAllConstIter(labelHashSet, badFaces, it)
    {
        const label faceI = it.key();
        if( faceI < 0 || faceI >= label(owner.size()) ) continue;
        const label ownC = owner[faceI];
        if( ownC >= 0 && ownC < nCells ) seedCells.insert(ownC);
        if( faceI < label(neighbour.size()) )
        {
            const label neiC = neighbour[faceI];
            if( neiC >= 0 && neiC < nCells ) seedCells.insert(neiC);
        }
    }

    // N-ring expansion
    for( label ring = 0; ring < nRings; ++ring )
    {
        labelHashSet ringCells;
        forAllConstIter(labelHashSet, seedCells, cit)
        {
            const cell& c = cells[cit.key()];
            forAll(c, fI)
            {
                const label faceI = c[fI];
                if( faceI < 0 || faceI >= nFaces ) continue;
                if( faceI < label(owner.size()) )
                {
                    const label oc = owner[faceI];
                    if( oc >= 0 && oc < nCells ) ringCells.insert(oc);
                }
                if( faceI < label(neighbour.size()) )
                {
                    const label nc = neighbour[faceI];
                    if( nc >= 0 && nc < nCells ) ringCells.insert(nc);
                }
            }
        }
        forAllConstIter(labelHashSet, ringCells, it)
            seedCells.insert(it.key());
    }

    // Collect boundary-local bfI from seed cells
    labelHashSet seedBfI;
    forAllConstIter(labelHashSet, seedCells, cit)
    {
        const cell& c = cells[cit.key()];
        forAll(c, fI)
        {
            const label faceI = c[fI];
            if( faceI >= nInternalFaces && faceI < nFaces )
            {
                const label bfI = faceI - nInternalFaces;
                if( bfI >= 0 && bfI < nBndFaces )
                    seedBfI.insert(bfI);
            }
        }
    }

    Info << "traceToSeedFaces: badFaces=" << badFaces.size()
         << " seedCells=" << seedCells.size()
         << " nRings=" << nRings
         << " seedBndFaces(bfI)=" << seedBfI.size()
         << endl;

    return seedBfI;
}


void cartesianMeshGenerator::generateBoundaryLayers()
{
    scopeTimer timer_("cartesianMeshGenerator::generateBoundaryLayers");

    const word architecture =
        selectedBoundaryLayerArchitecture(meshDict_);


    // Cut cells and boundaryLayers/nLayers (layers on EVERY patch): the flat
    // patches on the domain's box that are not walls (inlets, outlets, far
    // field, symmetry planes) get no layers. With them the layers of the box's
    // sides meet in its edges and corners over cells cut exactly by the
    // planes; the mesh came out with 2000 invalid cells and the mesher
    // stopped with an arithmetic error after minutes (what-if runs,
    // 2026-11-28). A patch named under patchBoundaryLayers keeps what it asks
    // for; a patch whose type is not known (an STL without types) is left
    // alone.
    if
    (
        cutCellMesher::enabled(meshDict_)
     && meshDict_.isDict("boundaryLayers")
     && meshDict_.subDict("boundaryLayers").lookupOrDefault<label>("nLayers", 0) > 0
    )
    {
        dictionary& blDict = meshDict_.subDict("boundaryLayers");
        const fileName surfaceFile(meshDict_.lookup("surfaceFile"));
        const bool typedSurface =
            surfaceFile.ext() == "fms" || surfaceFile.ext() == "ftr";
        // schema-path: renamed = /renameBoundary/newPatchNames
        const dictionary renamed = newPatchNamesAsked(meshDict_);
        // schema-path: renameDict = /renameBoundary
        const dictionary renameDict = meshDict_.subOrEmptyDict("renameBoundary");
        const PtrList<boundaryPatch>& patches = mesh_.boundaries();
        const faceListPMG& faces = mesh_.faces();
        const pointFieldPMG& pts = mesh_.points();
        point lo(GREAT, GREAT, GREAT), hi(-GREAT, -GREAT, -GREAT);
        forAll(patches, patchI)
        {
            const label start = patches[patchI].patchStart();
            for(label fI=start;fI<start+patches[patchI].patchSize();++fI)
                forAll(faces[fI], k)
                {
                    lo = min(lo, pts[faces[fI][k]]);
                    hi = max(hi, pts[faces[fI][k]]);
                }
        }
        const scalar tol = 1e-6*mag(hi - lo);
        wordList dropped;
        forAll(patches, patchI)
        {
            const word& name = patches[patchI].patchName();
            if
            (
                blDict.isDict("patchBoundaryLayers")
             && blDict.subDict("patchBoundaryLayers").found(name)
            )
                continue;
            word type(patches[patchI].patchType());
            bool known = typedSurface;
            // (as renameBoundaryPatches gives them out)
            if( renamed.isDict(name) )
            {
                type = renamed.subDict(name).lookupOrDefault<word>("type", "wall");
                known = true;
            }
            else if( renameDict.found("defaultName") || (renameDict.found("defaultType") && type == "patch") )
            {
                type = renameDict.lookupOrDefault<word>("defaultType", "wall");
                known = true;
            }
            if( !known || type == "wall" || patches[patchI].patchSize() == 0 )
                continue;
            // all its points on one side of the domain's box
            bool onSide = false;
            for(direction d=0;d<3 && !onSide;++d)
                for(label side=0;side<2 && !onSide;++side)
                {
                    const scalar at = side == 0 ? lo[d] : hi[d];
                    bool all = true;
                    const label start = patches[patchI].patchStart();
                    for(label fI=start;fI<start+patches[patchI].patchSize() && all;++fI)
                        forAll(faces[fI], k)
                            if( mag(pts[faces[fI][k]][d] - at) > tol )
                            {
                                all = false;
                                break;
                            }
                    onSide = all;
                }
            if( !onSide )
                continue;
            if( !blDict.isDict("patchBoundaryLayers") )
                blDict.add("patchBoundaryLayers", dictionary());
            dictionary none;
            none.add("nLayers", label(0));
            blDict.subDict("patchBoundaryLayers").add(name, none);
            dropped.setSize(dropped.size() + 1);
            dropped[dropped.size() - 1] = name;
        }
        if( dropped.size() )
            Info<< "Boundary layers: nLayers asks for layers on every patch;"
                << " with cut cells the flat patches on the domain's box that"
                << " are not walls get none: " << dropped << ". Name a patch"
                << " under patchBoundaryLayers to give it layers all the same."
                << endl;
    }

    //- Enhanced/CFMitch boundary-layer generation.
    //- Existing implementation below remains behaviorally unchanged.
    boundaryLayers bl(mesh_, meshDict_);

    // CFMitch v2 pre-cell height planning.
    // legacyEnhanced remains completely unchanged.
    bl.setCFMitchHeightDiagnostics
    (
        architecture == "constraintPlanner"
    );

    bool cfmitchHeightEnabled = false;
    scalar cfmitchHeightMaxEdgeRatio = 1.5;
    scalar cfmitchHeightMaxMoveFraction = 0.05;
    label cfmitchHeightIterations = 1;

    // CFMitch v2.8 diagnostic-driven BL/neutral birth-height guard.
    // Zero is behaviorally disabled and preserves legacyEnhanced.
    scalar cfmitchNeutralProjectionFloor = 0.0;

    if( architecture == "constraintPlanner" )
    {
        const dictionary& bndLayers =
            meshDict_.subDict("boundaryLayers");

        if( bndLayers.isDict("constraintPlanner") )
        {
            const dictionary& plannerDict =
                bndLayers.subDict("constraintPlanner");

            if( plannerDict.found("neutralProjectionFloor") )
            {
                cfmitchNeutralProjectionFloor =
                    readScalar
                    (
                        plannerDict.lookup("neutralProjectionFloor")
                    );

                cfmitchNeutralProjectionFloor =
                    Foam::max
                    (
                        scalar(0),
                        Foam::min
                        (
                            scalar(1),
                            cfmitchNeutralProjectionFloor
                        )
                    );
            }

            if( plannerDict.isDict("heightPlanner") )
            {
                const dictionary& heightDict =
                    plannerDict.subDict("heightPlanner");

                if( heightDict.found("enabled") )
                    cfmitchHeightEnabled =
                        bool(Switch(heightDict.lookup("enabled")));

                if( heightDict.found("maxEdgeRatio") )
                    cfmitchHeightMaxEdgeRatio =
                        readScalar
                        (
                            heightDict.lookup("maxEdgeRatio")
                        );

                if( heightDict.found("maxMoveFraction") )
                    cfmitchHeightMaxMoveFraction =
                        readScalar
                        (
                            heightDict.lookup("maxMoveFraction")
                        );

                if( heightDict.found("iterations") )
                    cfmitchHeightIterations =
                        readLabel
                        (
                            heightDict.lookup("iterations")
                        );
            }
        }
    }

    bl.setCFMitchNeutralProjectionFloor
    (
        cfmitchNeutralProjectionFloor
    );

    if( architecture == "constraintPlanner" )
    {
        Info
            << "CFMITCH V2.8 NEUTRAL PROJECTION CONFIG:"
            << " floor="
            << cfmitchNeutralProjectionFloor
            << endl;
    }

    bl.setCFMitchHeightSmoothing
    (
        cfmitchHeightEnabled,
        cfmitchHeightMaxEdgeRatio,
        cfmitchHeightMaxMoveFraction,
        cfmitchHeightIterations
    );

    Info
        << "CFMITCH V2.3 HEIGHT CONFIG:"
        << " enabled=" << cfmitchHeightEnabled
        << " maxEdgeRatio="
        << cfmitchHeightMaxEdgeRatio
        << " maxMoveFraction="
        << cfmitchHeightMaxMoveFraction
        << " iterations="
        << cfmitchHeightIterations
        << endl;

    bl.terminateLayersAtConcaveEdges();

    // Gap/proximity closure: detect tight BL/BL patch proximity and suppress
    // BL locally before createNewVertices builds the prism graph.
    detectGapPoints(bl);
    // points where an earlier attempt's layer topology failed: no layers
    // there (generateBoundaryLayersSafely retries with them)
    if( blRetrySuppressPoints_.size() )
    {
        labelHashSet pts(bl.gapPoints());
        forAllConstIter(labelHashSet, blRetrySuppressPoints_, it)
            if( it.key() < mesh_.points().size() )
                pts.insert(it.key());
        bl.setGapPoints(pts);
        Info<< "Boundary layers: switched off at " << blRetrySuppressPoints_.size()
            << " points where an earlier attempt failed, or a wall was not right with them" << endl;
    }
    detectTripleJunctions(bl);
    bl.reportBLTransitionSeeds();
    bl.buildBLTransitionPlan();

    // Preserve the PRE-extrusion boundary-point index space.
    // Neutral-edge classification is populated later, during BL creation,
    // so do not attempt to filter neutral points here.
    labelList blScaleMeshPointForBp;
    boolList blScaleSimpleTwoPatchBp;

    {
        meshSurfaceEngine mseScale(mesh_);

        blScaleMeshPointForBp =
            mseScale.boundaryPoints();

        blScaleSimpleTwoPatchBp.setSize
        (
            blScaleMeshPointForBp.size(),
            false
        );

        const VRWGraph& scalePointFaces =
            mseScale.pointFaces();

        const labelList& scaleFacePatch =
            mseScale.boundaryFacePatches();

        forAll(blScaleMeshPointForBp, bpI)
        {
            labelHashSet pointPatches;

            forAllRow(scalePointFaces, bpI, pfI)
            {
                const label bfI =
                    scalePointFaces(bpI, pfI);

                if
                (
                    bfI < 0
                 || bfI >= label(scaleFacePatch.size())
                )
                    continue;

                const label patchI =
                    scaleFacePatch[bfI];

                if( patchI >= 0 )
                    pointPatches.insert(patchI);
            }

            if( pointPatches.size() == 2 )
                blScaleSimpleTwoPatchBp[bpI] = true;
        }
    }

    bl.addLayerForAllPatches();

    // ============================================================
    // CFMITCH STABLE MACRO HAIR LINEAGE V7B
    //
    // blNeutralEdgePoints() is keyed by the PRE-extrusion bpI
    // space.  It must NOT be consumed later as a bpI after BL
    // topology creation.
    //
    // We already preserved:
    //
    //     bpI -> old stable mesh-point label
    //
    // in blScaleMeshPointForBp.
    //
    // boundaryLayers also owns:
    //
    //     old mesh-point -> newly created point
    //
    // in newLabelForVertex_.
    //
    // Because createNewVertices swaps their coordinates:
    //
    //     old label = macro/top point
    //     new label = physical wall/base point
    //
    // Capture that exact global-label lineage now.
    // ============================================================

    blNeutralBaseMeshPoints_.clear();
    blNeutralBaseWallPatchAtMeshPoint_.clear();
    blMacroTopForBaseMeshPoint_.clear();

    const labelLongList& blNewLabelForVertex =
        bl.newLabelForVertexMap();


    label nMacroPairs = 0;
    label nMacroPairMissing = 0;

    forAll(blScaleMeshPointForBp, bpI)
    {
        const label topMeshPt =
            blScaleMeshPointForBp[bpI];

        if
        (
            topMeshPt < 0
         || topMeshPt >= label(blNewLabelForVertex.size())
        )
        {
            ++nMacroPairMissing;
            continue;
        }

        const label baseMeshPt =
            blNewLabelForVertex[topMeshPt];

        if
        (
            baseMeshPt < 0
         || baseMeshPt >= label(mesh_.points().size())
        )
        {
            ++nMacroPairMissing;
            continue;
        }

        blMacroTopForBaseMeshPoint_.insert
        (
            baseMeshPt,
            topMeshPt
        );

        ++nMacroPairs;
    }


    const labelHashSet& stableNeutralBp =
        bl.blNeutralEdgePoints();

    const Map<label>& stableNeutralWallPatch =
        bl.blNeutralPointPatch();

    label nStableNeutral = 0;
    label nStableNeutralMissing = 0;


    forAllConstIter
    (
        labelHashSet,
        stableNeutralBp,
        it
    )
    {
        const label bpI =
            it.key();

        if
        (
            bpI < 0
         || bpI >= label(blScaleMeshPointForBp.size())
        )
        {
            ++nStableNeutralMissing;
            continue;
        }


        const label topMeshPt =
            blScaleMeshPointForBp[bpI];

        if
        (
            topMeshPt < 0
         || topMeshPt >= label(blNewLabelForVertex.size())
        )
        {
            ++nStableNeutralMissing;
            continue;
        }


        const label baseMeshPt =
            blNewLabelForVertex[topMeshPt];

        if
        (
            baseMeshPt < 0
         || baseMeshPt >= label(mesh_.points().size())
        )
        {
            ++nStableNeutralMissing;
            continue;
        }


        if( !stableNeutralWallPatch.found(bpI) )
        {
            ++nStableNeutralMissing;
            continue;
        }


        blNeutralBaseMeshPoints_.insert
        (
            baseMeshPt
        );

        blNeutralBaseWallPatchAtMeshPoint_.insert
        (
            baseMeshPt,
            stableNeutralWallPatch[bpI]
        );

        ++nStableNeutral;
    }


    Info
        << "CFMITCH V7B STABLE_LINEAGE:"
        << " neutralBp="
        << stableNeutralBp.size()
        << " stableNeutralBases="
        << blNeutralBaseMeshPoints_.size()
        << " neutralMapped="
        << nStableNeutral
        << " neutralMissing="
        << nStableNeutralMissing
        << " macroPairs="
        << nMacroPairs
        << " macroPairMissing="
        << nMacroPairMissing
        << " inverseMap="
        << blMacroTopForBaseMeshPoint_.size()
        << endl;


    // Capture FINAL layerScale after all BL taper systems have acted.
    blLayerScale_ = bl.layerScale();

    // layerCellRows: how far the sheet was taken down at every wall point
    // (the ends of the layers, gaps, junctions), by the wall point's label
    blLayerScaleAtWallPoint_.clear();
    blScaledForSharpEdge_.clear();
    forAll(blScaleMeshPointForBp, bpI)
    {
        const label topMeshPt = blScaleMeshPointForBp[bpI];
        if( topMeshPt < 0 || topMeshPt >= label(blNewLabelForVertex.size()) )
            continue;
        const label baseMeshPt = blNewLabelForVertex[topMeshPt];
        if( baseMeshPt < 0 || bpI >= label(blLayerScale_.size()) )
            continue;
        blLayerScaleAtWallPoint_.insert(baseMeshPt, blLayerScale_[bpI]);
        if( bl.scaledForSharpEdge(bpI) )
            blScaledForSharpEdge_.insert(baseMeshPt);
    }

    // Neutral-edge classification now exists. Convert reduced, simple
    // BL/neutral points from boundary-point space into stable mesh-point
    // labels for refineBoundaryLayers.
    blNeutralLayerScaleAtMeshPoint_.clear();

    const labelHashSet& neutralBp =
        bl.blNeutralEdgePoints();

    label nNeutralSimple = 0;
    label nNeutralReduced = 0;
    label nNeutralNonSimple = 0;

    forAllConstIter(labelHashSet, neutralBp, it)
    {
        const label bpI = it.key();

        if
        (
            bpI < 0
         || bpI >= label(blScaleMeshPointForBp.size())
         || bpI >= label(blScaleSimpleTwoPatchBp.size())
         || bpI >= label(blLayerScale_.size())
        )
            continue;

        if( !blScaleSimpleTwoPatchBp[bpI] )
        {
            ++nNeutralNonSimple;
            continue;
        }

        ++nNeutralSimple;

        const scalar scale =
            Foam::max
            (
                scalar(0),
                Foam::min
                (
                    scalar(1),
                    blLayerScale_[bpI]
                )
            );

        if( scale >= scalar(1) - SMALL )
            continue;

        const label meshPtI =
            blScaleMeshPointForBp[bpI];

        if( meshPtI < 0 )
            continue;

        blNeutralLayerScaleAtMeshPoint_.insert
        (
            meshPtI,
            scale
        );

        ++nNeutralReduced;
    }

    Info << "BL/neutral stable scale handoff:"
         << " totalNeutral=" << neutralBp.size()
         << " simplePoints=" << nNeutralSimple
         << " reducedPoints=" << nNeutralReduced
         << " nonSimple=" << nNeutralNonSimple
         << " mapSize="
         << blNeutralLayerScaleAtMeshPoint_.size()
         << endl;


    // Capture junction points for handoff to refineBoundaryLayers
    blblJunctionPoints_ = bl.junctionEdgePoints();
    blblAcuteCornerPoints_ = bl.blblAcuteCornerPoints();
    blRampSeedPoints_ = bl.rampSeedPoints();
    vtFaceRing_ = bl.vtFaceRing();
    blGapActionPoints_    = bl.gapPoints();
    blGapLoserPatchNames_ = bl.gapLoserPatchNames();
    Info << "Acute BL+BL+neutral corners captured: "
         << blblAcuteCornerPoints_.size() << endl;

    // Capture BL/no-BL transition edge points (boundary-point indices)
    // for handoff to post-BL mapper instances
    blNoBlEdgePoints_ = bl.blNoBlEdgePoints();
    blNeutralEdgePoints_ = bl.blNeutralEdgePoints();
    blNeutralPointPatch_ = bl.blNeutralPointPatch();
    blNoBlPointPatch_ = bl.blNoBlPointPatch();
    Info << "BL/no-BL edge points captured for mapper exclusion: "
         << blNoBlEdgePoints_.size() << endl;
}

} // End namespace Foam

// ************************************************************************* //
