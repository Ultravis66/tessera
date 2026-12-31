#include "scopeTimer.H"
#include "diagnosticLog.H"
#include <stdexcept>
#include <string>
#include <cstdlib>
#include <cstring>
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
    Free helpers shared by the cartesianMeshGenerator stage files
    (quality evaluation, octree refinement constraints).

\*---------------------------------------------------------------------------*/

#ifndef cartesianMeshGeneratorHelpers_H
#define cartesianMeshGeneratorHelpers_H


#include "cartesianMeshGenerator.H"
#include "threadBudget.H"
#include "parallelLists.H"
#include "pyramidPointFaceRef.H"
#include "tetPointRef.H"
#include "tetSide.H"
#include "triSurf.H"
#include "triSurfacePatchManipulator.H"
#include "triSurfaceDetectFeatureEdges.H"
#include "demandDrivenData.H"
#include "meshOctreeCreator.H"
#include "cartesianMeshExtractor.H"
#include "meshOctreeCubeCoordinates.H"
#include "meshSurfaceEngine.H"
#include "meshSurfaceEngineModifier.H"
#include "polyMeshGenAddressing.H"
#include "boundaryLayers.H"
#include "meshSurfaceMapper.H"
#include "edgeExtractor.H"
#include "meshSurfaceEdgeExtractorNonTopo.H"
#include "meshOptimizer.H"

# ifdef USE_OMP
#include <omp.h>
# endif
#include "meshSurfaceOptimizer.H"
#include "boundaryLayerOptimisation.H"
#include "topologicalCleaner.H"
#include "boundaryLayers.H"
#include "refineBoundaryLayers.H"
#include "detectBoundaryLayers.H"
#include "meshSurfacePartitioner.H"
#include "BLJunctionClassifier.H"
#include "PatchRoleMap.H"
#include "renameBoundaryPatches.H"
#include "checkMeshDict.H"
#include "checkCellConnectionsOverFaces.H"
#include "checkIrregularSurfaceConnections.H"
#include "checkNonMappableCellConnections.H"
#include "OFstream.H"
#include "IFstream.H"
#include "checkBoundaryFacesSharingTwoEdges.H"
#include "triSurfaceMetaData.H"
#include "polyMeshGenChecks.H"
#include "triSurfaceCleanupDuplicates.H"
#include "polyMeshGenGeometryModification.H"
#include "surfaceMeshGeometryModification.H"

//#define DEBUG

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

#include <limits>
#include <cmath>
#include <map>
#include <set>
#include <vector>
#include <algorithm>
#include <sstream>
#include "decomposeFaces.H"
#include "decomposeCells.H"

namespace Foam
{


// * * * * * * * * * * * * Private member functions  * * * * * * * * * * * * //

//- Resolve the selected boundary-layer architecture at generator level.
inline word selectedBoundaryLayerArchitecture
(
    const dictionary& meshDict
)
{
    word architecture("legacyEnhanced");

    if( meshDict.isDict("boundaryLayers") )
    {
        const dictionary& bndLayers =
            meshDict.subDict("boundaryLayers");

        if( bndLayers.found("boundaryLayerArchitecture") )
        {
            bndLayers.lookup("boundaryLayerArchitecture")
                >> architecture;
        }
    }

    if
    (
        architecture != "legacy"
     && architecture != "legacyEnhanced"
     && architecture != "constraintPlanner"
     && architecture != "offsetLayers"
    )
    {
        FatalErrorIn
        (
            "selectedBoundaryLayerArchitecture(const dictionary&)"
        )
            << "Unknown boundaryLayers.boundaryLayerArchitecture '"
            << architecture << "'" << nl
            << "Valid values are:" << nl
            << "    legacy" << nl
            << "    legacyEnhanced" << nl
            << "    constraintPlanner" << nl
            << "    offsetLayers"
            << exit(FatalError);
    }

    return architecture;
}


//- Raw signed volume of one cell, using the same unclamped
//- construction as rawCellVolumeStats() and checkCellVolumes().
inline scalar rawSignedCellVolume
(
    const polyMeshGen& mesh,
    const label cellI
)
{
    const vectorField& fCtrs  = mesh.addressingData().faceCentres();
    const vectorField& fAreas = mesh.addressingData().faceAreas();
    const labelList& own      = mesh.owner();
    const cellListPMG& cells  = mesh.cells();

    if( cellI < 0 || cellI >= label(cells.size()) )
        return scalar(0.0);

    const cell& c = cells[cellI];

    if( c.size() == 0 )
        return scalar(0.0);

    vector cEst(vector::zero);

    forAll(c, fI)
        cEst += fCtrs[c[fI]];

    cEst /= c.size();

    scalar cellVol(0.0);

    forAll(c, fI)
    {
        scalar pyr3Vol =
            fAreas[c[fI]] & (fCtrs[c[fI]] - cEst);

        if( own[c[fI]] != cellI )
            pyr3Vol *= -1.0;

        cellVol += pyr3Vol;
    }

    return cellVol / scalar(3.0);
}


//- Raw signed cell-volume statistics.
//
//  MUST NOT use mesh.addressingData().cellVolumes(): that cache stores
//  CLAMPED (always positive) volumes for optimizer safety, so summing its
//  negative entries always yields zero. This reproduces the signed volume
//  computation performed inside polyMeshGenChecks::checkCellVolumes() so
//  that severity metrics and the negVol count describe the same geometry.
//
//  negMag   -- sum of |volume| over cells with cellVol < 0 (true inversions)
//  minVol   -- true signed minimum over all cells
//  nNeg     -- count of cells with cellVol < 0
//  nBelowVS -- count of cells with cellVol < VSMALL; this is the population
//              checkCellVolumes() reports, i.e. inversions PLUS zero/
//              near-zero slivers. Kept separate so the two can be compared.
inline void rawCellVolumeStats
(
    const polyMeshGen& mesh,
    scalar& negMag,
    scalar& minVol,
    label& nNeg,
    label& nBelowVS
)
{
    negMag = 0.0;
    minVol = GREAT;
    nNeg = 0;
    nBelowVS = 0;

    const vectorField& fCtrs  = mesh.addressingData().faceCentres();
    const vectorField& fAreas = mesh.addressingData().faceAreas();
    const labelList&   own    = mesh.owner();
    const cellListPMG& cells  = mesh.cells();

    struct volumes { scalar least = GREAT, negative = 0; label nNegative = 0, nSmall = 0; };
    std::vector<volumes> all;
    sumByGroup
    (
        cells.size(), 1, all, volumes(),
        [&](const label cellI, std::vector<volumes>& sums)
        {
            const cell& c = cells[cellI];
            if( c.size() == 0 ) return;

            vector cEst(vector::zero);
            forAll(c, fI)
                cEst += fCtrs[c[fI]];
            cEst /= c.size();

            scalar cellVol(0.0);
            forAll(c, fI)
            {
                scalar pyr3Vol = fAreas[c[fI]] & (fCtrs[c[fI]] - cEst);
                if( own[c[fI]] != cellI )
                    pyr3Vol *= -1.0;
                cellVol += pyr3Vol;
            }
            cellVol /= 3.0;

            volumes& v = sums[0];
            if( cellVol < v.least ) v.least = cellVol;
            if( cellVol < 0 )       { ++v.nNegative; v.negative -= cellVol; }
            if( cellVol < VSMALL )  ++v.nSmall;
        },
        [](volumes& a, const volumes& b)
        {
            a.least = Foam::min(a.least, b.least);
            a.negative += b.negative;
            a.nNegative += b.nNegative;
            a.nSmall += b.nSmall;
        }
    );
    minVol = Foam::min(minVol, all[0].least);
    negMag += all[0].negative;
    nNeg += all[0].nNegative;
    nBelowVS += all[0].nSmall;
}


//- Exact OpenFOAM Foundation 13 checkConcaveCells geometry.
//  checkMesh -allGeometry calls this logic with planarCosAngle=1.0e-6.
//  Keep this independent of cfMesh's face-concavity test: one reports
//  concave cells using face planes; the other reports concave polygon faces.
struct CFMitchConcaveCellWitness
{
    label faceI;
    label otherFaceI;
    scalar cosine;

    CFMitchConcaveCellWitness()
    :
        faceI(-1),
        otherFaceI(-1),
        cosine(-GREAT)
    {}

    CFMitchConcaveCellWitness
    (
        const label f,
        const label other,
        const scalar c
    )
    :
        faceI(f),
        otherFaceI(other),
        cosine(c)
    {}
};


// V5.1x assembled-topology attribution.  Keys are sorted global point-label
// signatures, which survive deterministic mesh renumbering because V5.1w
// adds no points and changes only faces/cells.
struct CFMitchV51xLineage
{
    label column;
    label layer;
    label role;

    CFMitchV51xLineage()
    :
        column(-1), layer(-1), role(0)
    {}

    CFMitchV51xLineage(const label c, const label l, const label r)
    :
        column(c), layer(l), role(r)
    {}
};


inline void cfmitchStockConcaveCells
(
    const polyMeshGen& mesh,
    labelHashSet& concaveCells,
    std::map<label, CFMitchConcaveCellWitness>* witnesses = nullptr
)
{
    const scalar planarCosAngle = 1.0e-6;

    concaveCells.clear();
    if( witnesses ) witnesses->clear();

    // Do not use polyMeshGen addressing caches here.  Foundation checkMesh
    // constructs primitiveMesh::faceAreas()/faceCentres() with
    // face::areaAndCentre(), whose polygon centre is area-weighted.  The
    // cfMesh cache uses different construction geometry and gave a 3475 vs
    // 3620 baseline mismatch in V5.1u.
    const faceListPMG& faces = mesh.faces();
    const pointFieldPMG& points = mesh.points();
    vectorField faceAreas(faces.size(), vector::zero);
    vectorField faceCentres(faces.size(), vector::zero);

    forAll(faces, faceI)
    {
        const face& f = faces[faceI];
        const label nPoints = f.size();

        if( nPoints == 3 )
        {
            const point& p0 = points[f[0]];
            const point& p1 = points[f[1]];
            const point& p2 = points[f[2]];
            faceAreas[faceI] =
                (1.0/2.0)*((p1-p0)^(p2-p0));
            faceCentres[faceI] =
                (1.0/3.0)*(p0+p1+p2);
        }
        else
        {
            point pAvg = point::zero;
            forAll(f, fpI) pAvg += points[f[fpI]];
            if( nPoints ) pAvg /= nPoints;

            vector sumA = vector::zero;
            forAll(f, fpI)
            {
                const point& p0 = points[f[fpI]];
                const point& p1 = points[f.nextLabel(fpI)];
                sumA += (p1-p0)^(pAvg-p0);
            }

            const vector sumAHat = normalised(sumA);
            scalar sumAn = 0.0;
            vector sumAnc = vector::zero;
            forAll(f, fpI)
            {
                const point& p0 = points[f[fpI]];
                const point& p1 = points[f.nextLabel(fpI)];
                const vector a = (p1-p0)^(pAvg-p0);
                const scalar an = a & sumAHat;
                sumAn += an;
                sumAnc += an*(p0+p1+pAvg);
            }

            faceAreas[faceI] = (1.0/2.0)*sumA;
            faceCentres[faceI] = sumAn > vSmall
                ? point((1.0/3.0)*sumAnc/sumAn) : pAvg;
        }
    }
    const cellListPMG& cells = mesh.cells();
    const labelList& owner = mesh.owner();

    forAll(cells, cellI)
    {
        const cell& cFaces = cells[cellI];
        bool concave = false;

        forAll(cFaces, i)
        {
            if( concave ) break;

            const label faceI = cFaces[i];
            const point& faceCentre = faceCentres[faceI];
            vector faceNormal = faceAreas[faceI];
            faceNormal /= Foam::max(mag(faceNormal), scalar(vSmall));

            if( owner[faceI] != cellI ) faceNormal *= -1.0;

            forAll(cFaces, j)
            {
                if( j == i ) continue;

                const label otherFaceI = cFaces[j];
                vector direction = faceCentres[otherFaceI]-faceCentre;
                direction /= Foam::max(mag(direction), scalar(vSmall));
                const scalar cosine = direction & faceNormal;

                if( cosine > -planarCosAngle )
                {
                    concaveCells.insert(cellI);
                    if( witnesses )
                    {
                        (*witnesses)[cellI] =
                            CFMitchConcaveCellWitness
                            (
                                faceI, otherFaceI, cosine
                            );
                    }
                    concave = true;
                    break;
                }
            }
        }
    }
}


//- OpenFOAM-equivalent hard geometry used by the CFMitch recovery
//- controller.  This is intentionally separate from cfMesh construction
//- geometry, whose positive surrogate cell-centre weights remain necessary
//- for robustness while intermediate topology is being generated.
struct CFMitchOFHardQuality
{
    labelHashSet badPyramidFaces;
    labelHashSet errorNonOrthFaces;

    // CFMitch V5.1c -- OpenFOAM Foundation face-tet parity.
    labelHashSet badFaceTetFaceSet;
    // CFMitch V5.1e: independent audit populations, not legacy gates.
    labelHashSet fanNegativeCells, fanSkewFaces;
    // the skewness of the faces of fanSkewFaces (only with collectFanData)
    std::map<label, scalar> fanSkewValues;
    label fanNonFinite = 0;

    label pyramidErrors;
    label signedNegVolCells;
    label severeNonOrthFaces;
    label zeroFaceCells;
    label centreFallbackCells;
    label highSkewFaces;

    // CFMitch V5.1a -- OpenFOAM advanced finite-volume telemetry.
    // These are observational only.  They do not participate in any
    // acceptance/rejection decision in V5.1a.
    label smallWeightFaces;
    label smallVolRatioFaces;
    label smallDeterminantCells;

    // checkFaceTets() counts failure EVENTS.  One face may contribute
    // owner-tet, neighbour-tet and shared-base failures.
    bool faceTetEvaluated;
    label faceTetErrorEvents;

    scalar minSignedVol;
    scalar maxNonOrth;
    scalar maxSkew;

    scalar minFaceWeight;
    scalar minVolRatio;
    scalar minDeterminant;

    CFMitchOFHardQuality()
    :
        pyramidErrors(0),
        signedNegVolCells(0),
        severeNonOrthFaces(0),
        zeroFaceCells(0),
        centreFallbackCells(0),
        highSkewFaces(0),
        smallWeightFaces(0),
        smallVolRatioFaces(0),
        smallDeterminantCells(0),
        faceTetEvaluated(false),
        faceTetErrorEvents(0),
        minSignedVol(GREAT),
        maxNonOrth(0.0),
        maxSkew(0.0),
        minFaceWeight(1.0),
        minVolRatio(1.0),
        minDeterminant(GREAT)
    {}
};


// CFMitch V5.1d: references to the already-held Q0 snapshot and Q1
// refinement metadata. No additional whole-mesh copy is made.
struct CFMitchQ1FaceTetProbe
{
    const refineBoundaryLayers& layers;
    const labelList& basePatches;
    const pointField& q0Points;
    const faceList& q0Faces;
    const label q0BoundaryStart;
};


//- The i in [0, n) where pred(i) holds, in rising order. Each thread takes
//  one stretch of the range (schedule static: the stretches in the order of
//  the threads), so the lists joined in that order are in rising order.
template<class Pred>
inline void qualityCollectInOrder
(
    const label n,
    const int nT,
    const Pred& pred,
    std::vector<label>& out
)
{
    out.clear();
    std::vector<std::vector<label>> part;
    # ifdef USE_OMP
    # pragma omp parallel num_threads(nT)
    # endif
    {
        # ifdef USE_OMP
        # pragma omp single
        part.resize(omp_get_num_threads());
        const int t = omp_get_thread_num();
        # pragma omp for schedule(static)
        # else
        part.resize(1);
        const int t = 0;
        # endif
        for(label i = 0; i < n; ++i)
            if( pred(i) )
                part[t].push_back(i);
    }
    for(const std::vector<label>& p : part)
        out.insert(out.end(), p.begin(), p.end());
}

//- r = op(r, value(i)) for i rising from 0, r starting at 'init', as one
//  loop makes it. On the threads, each its stretch, the stretches then taken
//  in order: the same value, as min and max are associative (with their own
//  rule for equal values) as long as no value is not a number. If one is
//  not, the loop runs as one loop (the order decides the result there).
template<class Value, class Op>
inline scalar qualityFoldInOrder
(
    const scalar init,
    const label n,
    const int nT,
    const Value& value,
    const Op& op
)
{
    std::vector<scalar> partVal;
    std::vector<char> partHas;
    bool nan = false;
    # ifdef USE_OMP
    # pragma omp parallel num_threads(nT) reduction(||: nan)
    # endif
    {
        # ifdef USE_OMP
        # pragma omp single
        {
            partVal.assign(omp_get_num_threads(), 0);
            partHas.assign(omp_get_num_threads(), 0);
        }
        const int t = omp_get_thread_num();
        # else
        partVal.assign(1, 0);
        partHas.assign(1, 0);
        const int t = 0;
        # endif
        scalar acc = 0;
        bool has = false;
        # ifdef USE_OMP
        # pragma omp for schedule(static)
        # endif
        for(label i = 0; i < n; ++i)
        {
            const scalar v = value(i);
            if( v != v )
                nan = true;
            else if( has )
                acc = op(acc, v);
            else
            {
                acc = v;
                has = true;
            }
        }
        partVal[t] = acc;
        partHas[t] = has;
    }
    scalar r = init;
    if( nan )
    {
        for(label i = 0; i < n; ++i)
            r = op(r, value(i));
        return r;
    }
    forAll(partVal, t)
        if( partHas[t] )
            r = op(r, partVal[t]);
    return r;
}


inline void evaluateOpenFOAMHardQualityNow
(
    const polyMeshGen& mesh,
    CFMitchOFHardQuality& result,
    const bool evaluateFaceTets,
    const CFMitchQ1FaceTetProbe* q1Probe,
    const bool collectFanData,
    const scalar skewThreshold
)
{
    scopeTimer timer_(evaluateFaceTets ? "evaluateOpenFOAMHardQuality(+faceTets)" : "evaluateOpenFOAMHardQuality");

    result.badPyramidFaces.clear();
    result.errorNonOrthFaces.clear();
    result.badFaceTetFaceSet.clear();
    result.fanNegativeCells.clear();
    result.fanSkewValues.clear();
    result.fanSkewFaces.clear();
    result.fanNonFinite = 0;

    result.pyramidErrors = 0;
    result.signedNegVolCells = 0;
    result.severeNonOrthFaces = 0;
    result.zeroFaceCells = 0;
    result.centreFallbackCells = 0;
    result.highSkewFaces = 0;
    result.smallWeightFaces = 0;
    result.smallVolRatioFaces = 0;
    result.smallDeterminantCells = 0;

    result.faceTetEvaluated = false;
    result.faceTetErrorEvents = 0;

    result.minSignedVol = GREAT;
    result.maxNonOrth = 0.0;
    result.maxSkew = 0.0;
    result.minFaceWeight = 1.0;
    result.minVolRatio = 1.0;
    result.minDeterminant = GREAT;

    sectionTimer part_;
    part_.next("eval: owner");
    const labelList& own = mesh.owner();
    const labelList& nei = mesh.neighbour();

    const faceListPMG& faces = mesh.faces();
    const pointFieldPMG& points = mesh.points();

    const label nCells = mesh.cells().size();
    const label nInternalFaces = mesh.nInternalFaces();
    // (every entry is written below, on the threads)
    part_.next("eval: face geometry");

    // OpenFOAM 13 face::areaAndCentre().
    // (not set to zero first: every entry is written below, on the threads)
    vectorField faceCtrs(faces.size());
    vectorField faceAreas(faces.size());
    const int nEvalThreads = threadBudget::requested();

    // one result per face: exact in parallel
    # ifdef USE_OMP
    # pragma omp parallel for num_threads(nEvalThreads) schedule(static, 4096)
    # endif
    forAll(faces, faceI)
    {
        const face& f = faces[faceI];
        const label nPoints = f.size();

        if( nPoints == 3 )
        {
            const point& p0 = points[f[0]];
            const point& p1 = points[f[1]];
            const point& p2 = points[f[2]];

            faceAreas[faceI] =
                (1.0/2.0)*((p1 - p0)^(p2 - p0));

            faceCtrs[faceI] =
                (1.0/3.0)*(p0 + p1 + p2);
        }
        else
        {
            point pAvg = vector::zero;

            for(label pointI=0; pointI<nPoints; ++pointI)
                pAvg += points[f[pointI]];

            pAvg /= nPoints;

            vector sumA = vector::zero;

            for(label pointI=0; pointI<nPoints; ++pointI)
            {
                const point& p0 = points[f[pointI]];
                const point& p1 = points[f.nextLabel(pointI)];

                const vector a = (p1 - p0)^(pAvg - p0);
                sumA += a;
            }

            const vector sumAHat = normalised(sumA);

            scalar sumAn = 0.0;
            vector sumAnc = vector::zero;

            for(label pointI=0; pointI<nPoints; ++pointI)
            {
                const point& p0 = points[f[pointI]];
                const point& p1 = points[f.nextLabel(pointI)];

                const vector a = (p1 - p0)^(pAvg - p0);
                const vector c = p0 + p1 + pAvg;
                const scalar an = a & sumAHat;

                sumAn += an;
                sumAnc += an*c;
            }

            faceAreas[faceI] = (1.0/2.0)*sumA;

            if( sumAn > vSmall )
                faceCtrs[faceI] = (1.0/3.0)*sumAnc/sumAn;
            else
                faceCtrs[faceI] = pAvg;
        }
    }

    if( collectFanData )
    {
        // (a count: the same in any order)
        label nNonFinite = 0;
        # ifdef USE_OMP
        # pragma omp parallel for num_threads(nEvalThreads) schedule(static, 4096)             reduction(+ : nNonFinite)
        # endif
        for(label i = 0; i < faceCtrs.size(); ++i)
            for(label k=0; k<3; ++k)
                if( !std::isfinite(faceCtrs[i][k])
                 || !std::isfinite(faceAreas[i][k]) )
                    ++nNonFinite;
        result.fanNonFinite += nNonFinite;
    }

    part_.next("eval: cell faces");
    // OpenFOAM primitiveMesh::makeCellCentresAndVols().
    vectorField cEst(nCells);
    labelList nCellFaces(nCells);

    // The faces of every cell, the ones it owns first, each group in rising
    // face order. The sums below were once made face by face (first all
    // owners, then all neighbours); cell by cell in this order they add the
    // same numbers in the same order, so the result is the same to the last
    // bit, and the cells can be done in parallel.
    // (counted and filled in parallel, each cell's two groups then put in rising
    // order: the same lists as made face by face, one after the other)
    // (the lists set to zero on the threads, not in one loop each)
    labelList cfStart(nCells + 1);
    labelList cfOwned(nCells);
    {
        labelList cfNei(nCells);
        # ifdef USE_OMP
        # pragma omp parallel for num_threads(nEvalThreads) schedule(static, 4096)
        # endif
        for(label cellI=0; cellI<nCells; ++cellI)
        {
            cfOwned[cellI] = 0;
            cfNei[cellI] = 0;
        }
        cfStart[0] = 0;
        const label nOwnFaces = own.size();
        # ifdef USE_OMP
        # pragma omp parallel for num_threads(nEvalThreads) schedule(static, 4096)
        # endif
        for(label faceI=0; faceI<nOwnFaces; ++faceI)
        {
            # ifdef USE_OMP
            # pragma omp atomic
            # endif
            ++cfOwned[own[faceI]];
            if( faceI < nInternalFaces )
            {
                # ifdef USE_OMP
                # pragma omp atomic
                # endif
                ++cfNei[nei[faceI]];
            }
        }
        for(label cellI=0; cellI<nCells; ++cellI)
            cfStart[cellI + 1] = cfStart[cellI] + cfOwned[cellI] + cfNei[cellI];
    }
    labelList cfFaces(cfStart[nCells]);
    {
        labelList nextOwned(nCells), nextNei(nCells);
        # ifdef USE_OMP
        # pragma omp parallel for num_threads(nEvalThreads) schedule(static, 4096)
        # endif
        for(label cellI=0; cellI<nCells; ++cellI)
        {
            nextOwned[cellI] = cfStart[cellI];
            nextNei[cellI] = cfStart[cellI] + cfOwned[cellI];
        }
        const label nOwnFaces = own.size();
        # ifdef USE_OMP
        # pragma omp parallel for num_threads(nEvalThreads) schedule(static, 4096)
        # endif
        for(label faceI=0; faceI<nOwnFaces; ++faceI)
        {
            label k;
            # ifdef USE_OMP
            # pragma omp atomic capture
            # endif
            k = nextOwned[own[faceI]]++;
            cfFaces[k] = faceI;
            if( faceI < nInternalFaces )
            {
                # ifdef USE_OMP
                # pragma omp atomic capture
                # endif
                k = nextNei[nei[faceI]]++;
                cfFaces[k] = faceI;
            }
        }
        # ifdef USE_OMP
        # pragma omp parallel for num_threads(nEvalThreads) schedule(static, 4096)
        # endif
        for(label cellI=0; cellI<nCells; ++cellI)
        {
            label* b = cfFaces.begin() + cfStart[cellI];
            std::sort(b, b + cfOwned[cellI]);
            std::sort(b + cfOwned[cellI], cfFaces.begin() + cfStart[cellI + 1]);
        }
    }

    // (the average in the same loop: each cell's own)
    label nZeroFaceCells = 0;
    # ifdef USE_OMP
    # pragma omp parallel for num_threads(nEvalThreads) schedule(static, 4096) reduction(+ : nZeroFaceCells)
    # endif
    for(label cellI=0; cellI<nCells; ++cellI)
    {
        vector sum = vector::zero;
        for(label k=cfStart[cellI]; k<cfStart[cellI + 1]; ++k)
            sum += faceCtrs[cfFaces[k]];
        cEst[cellI] = sum;
        nCellFaces[cellI] = cfStart[cellI + 1] - cfStart[cellI];
        if( nCellFaces[cellI] > 0 )
            cEst[cellI] /= nCellFaces[cellI];
        else
            ++nZeroFaceCells;
    }
    result.zeroFaceCells += nZeroFaceCells;

    part_.next("eval: cell centres");
    vectorField cellCtrs(nCells);
    scalarField cellVol3(nCells);

    # ifdef USE_OMP
    # pragma omp parallel for num_threads(nEvalThreads) schedule(static, 4096)
    # endif
    for(label cellI=0; cellI<nCells; ++cellI)
    {
        vector ctr = vector::zero;
        scalar vol3 = 0.0;
        const label ownedEnd = cfStart[cellI] + cfOwned[cellI];

        for(label k=cfStart[cellI]; k<cfStart[cellI + 1]; ++k)
        {
            const label faceI = cfFaces[k];

            const scalar pyr3Vol =
                (k < ownedEnd)
              ? (faceAreas[faceI] & (faceCtrs[faceI] - cEst[cellI]))
              : (faceAreas[faceI] & (cEst[cellI] - faceCtrs[faceI]));

            const vector pc =
                (3.0/4.0)*faceCtrs[faceI]
              + (1.0/4.0)*cEst[cellI];

            ctr += pyr3Vol*pc;
            vol3 += pyr3Vol;
        }

        cellCtrs[cellI] = ctr;
        cellVol3[cellI] = vol3;
    }

    // Each cell's own entries on the threads; the counts are the same in any
    // order, the smallest volume is taken in order (qualityFoldInOrder) and
    // the inverted cells go into their set in rising order, as before.
    {
        label nFallback = 0, nNonFinite = 0;
        # ifdef USE_OMP
        # pragma omp parallel for num_threads(nEvalThreads) schedule(static, 4096) reduction(+ : nFallback, nNonFinite)
        # endif
        for(label cellI=0; cellI<nCells; ++cellI)
        {
            if( Foam::mag(cellVol3[cellI]) > VSMALL )
            {
                cellCtrs[cellI] /= cellVol3[cellI];
            }
            else
            {
                cellCtrs[cellI] = cEst[cellI];
                ++nFallback;
            }

            if( collectFanData )
            {
                const scalar cellVol = cellVol3[cellI]/3.0;
                if( !std::isfinite(cellVol) ) ++nNonFinite;
                for(label k=0; k<3; ++k)
                    if( !std::isfinite(cellCtrs[cellI][k]) )
                        ++nNonFinite;
            }
        }
        result.centreFallbackCells += nFallback;
        result.fanNonFinite += nNonFinite;

        result.minSignedVol = qualityFoldInOrder
        (
            result.minSignedVol, nCells, nEvalThreads,
            [&](const label cellI) { return cellVol3[cellI]/3.0; },
            [](const scalar a, const scalar b) { return Foam::min(a, b); }
        );

        std::vector<label> negative;
        qualityCollectInOrder
        (
            nCells, nEvalThreads,
            [&](const label cellI) { return cellVol3[cellI]/3.0 < 0.0; },
            negative
        );
        for(const label cellI : negative)
        {
            ++result.signedNegVolCells;
            result.fanNegativeCells.insert(cellI);
        }
    }

    part_.next("eval: pyramids");
    // Stock checkMesh pyramid-orientation formula.
    // (the volumes in parallel; the sets are filled in face order below)
    // (every entry written below: not set to zero first)
    List<unsigned char> badPyr(faces.size());
    # ifdef USE_OMP
    # pragma omp parallel for num_threads(nEvalThreads) schedule(static, 4096)
    # endif
    // pyramidPointFaceRef(face, apex).mag(points) is
    // (1/3)*(face.area(points) & (apex - face.centre(points))), and the face's
    // area and centre are those above (the same formulas, operation for
    // operation, as face::area and face::centre): taken from there, not made
    // again twice for every face.
    forAll(faces, faceI)
    {
        const scalar ownPyrVol =
            -((1.0/3.0)*(faceAreas[faceI] & (cellCtrs[own[faceI]] - faceCtrs[faceI])));

        unsigned char bad = 0;

        if( ownPyrVol < -SMALL )
            bad |= 1;

        if( faceI < nInternalFaces )
        {
            const scalar neiPyrVol =
                (1.0/3.0)*(faceAreas[faceI] & (cellCtrs[nei[faceI]] - faceCtrs[faceI]));

            if( neiPyrVol < -SMALL )
                bad |= 2;
        }

        badPyr[faceI] = bad;
    }

    std::vector<label> badPyrFaces;
    qualityCollectInOrder
    (
        faces.size(), nEvalThreads,
        [&](const label faceI) { return badPyr[faceI] != 0; },
        badPyrFaces
    );
    for(const label faceI : badPyrFaces)
    {
        if( badPyr[faceI] & 1 )
        {
            result.badPyramidFaces.insert(faceI);
            ++result.pyramidErrors;
        }

        if( badPyr[faceI] & 2 )
        {
            result.badPyramidFaces.insert(faceI);
            ++result.pyramidErrors;
        }
    }

    part_.next("eval: orthogonality");
    // Stock primitiveMesh internal-face orthogonality.
    const scalar rootVSmall = Foam::sqrt(VSMALL);
    const scalar nonOrthThreshold =
        Foam::cos(70.0*M_PI/180.0);

    scalar minOrtho = GREAT;

    List<scalar> orthoOf(nInternalFaces);
    # ifdef USE_OMP
    # pragma omp parallel for num_threads(nEvalThreads) schedule(static, 4096)
    # endif
    for(label faceI=0; faceI<nInternalFaces; ++faceI)
    {
        const vector d =
            cellCtrs[nei[faceI]]
          - cellCtrs[own[faceI]];

        const vector& sA = faceAreas[faceI];

        orthoOf[faceI] =
            (d & sA)
          / (mag(d)*mag(sA) + rootVSmall);
    }

    // (the count and the smallest value on the threads, the faces above 70
    // degrees one after the other in rising order, as before)
    if( collectFanData )
    {
        label nNonFinite = 0;
        # ifdef USE_OMP
        # pragma omp parallel for num_threads(nEvalThreads) schedule(static, 4096) reduction(+ : nNonFinite)
        # endif
        for(label faceI=0; faceI<nInternalFaces; ++faceI)
            if( !std::isfinite(orthoOf[faceI]) )
                ++nNonFinite;
        result.fanNonFinite += nNonFinite;
    }
    minOrtho = qualityFoldInOrder
    (
        minOrtho, nInternalFaces, nEvalThreads,
        [&](const label faceI) { return orthoOf[faceI]; },
        [](const scalar a, const scalar b) { return Foam::min(a, b); }
    );
    std::vector<label> nonOrthFaces;
    qualityCollectInOrder
    (
        nInternalFaces, nEvalThreads,
        [&](const label faceI) { return orthoOf[faceI] < nonOrthThreshold; },
        nonOrthFaces
    );
    for(const label faceI : nonOrthFaces)
    {
        const scalar ortho = orthoOf[faceI];
        {
            if( ortho > SMALL )
            {
                ++result.severeNonOrthFaces;
            }
            else
            {
                result.errorNonOrthFaces.insert(faceI);
            }
        }
    }

    if( nInternalFaces > 0 )
    {
        const scalar clamped =
            Foam::min
            (
                scalar(1.0),
                Foam::max(scalar(-1.0), minOrtho)
            );

        result.maxNonOrth =
            Foam::acos(clamped)*180.0/M_PI;
    }

    // CFMitch V4.9 -- exact OpenFOAM primitiveMesh face-skewness
    // metric.  This is the same formula used by the proven V4.8
    // final parity audit.  V4.9 introduced candidate telemetry; V5.0
    // also uses the result as a no-regression acceptance guard.

    part_.next("eval: skewness");
    // skewness per face in parallel (exact); the bookkeeping below stays
    // serial in face order
    List<scalar> skewOf(faces.size());
    # ifdef USE_OMP
    # pragma omp parallel for num_threads(nEvalThreads) schedule(static, 4096)
    # endif
    forAll(faces, faceI)
    {
        scalar skew = 0.0;

        if( faceI < nInternalFaces )
        {
            const point& ownCc =
                cellCtrs[own[faceI]];

            const point& neiCc =
                cellCtrs[nei[faceI]];

            const vector Cpf =
                faceCtrs[faceI] - ownCc;

            const vector d =
                neiCc - ownCc;

            const vector sv =
                Cpf
              - (
                    (faceAreas[faceI] & Cpf)
                  / (
                        (faceAreas[faceI] & d)
                      + rootVSmall
                    )
                )*d;

            const vector svHat =
                sv/(mag(sv) + rootVSmall);

            scalar fd =
                0.2*mag(d) + rootVSmall;

            const face& f = faces[faceI];

            forAll(f, pI)
            {
                fd =
                    Foam::max
                    (
                        fd,
                        Foam::mag
                        (
                            svHat
                          & (
                                points[f[pI]]
                              - faceCtrs[faceI]
                            )
                        )
                    );
            }

            skew = mag(sv)/fd;
        }
        else
        {
            const point& ownCc =
                cellCtrs[own[faceI]];

            const vector Cpf =
                faceCtrs[faceI] - ownCc;

            vector normal =
                faceAreas[faceI];

            normal /=
                mag(normal) + rootVSmall;

            const vector d =
                normal*(normal & Cpf);

            const vector sv =
                Cpf
              - (
                    (faceAreas[faceI] & Cpf)
                  / (
                        (faceAreas[faceI] & d)
                      + rootVSmall
                    )
                )*d;

            const vector svHat =
                sv/(mag(sv) + rootVSmall);

            scalar fd =
                0.4*mag(d) + rootVSmall;

            const face& f = faces[faceI];

            forAll(f, pI)
            {
                fd =
                    Foam::max
                    (
                        fd,
                        Foam::mag
                        (
                            svHat
                          & (
                                points[f[pI]]
                              - faceCtrs[faceI]
                            )
                        )
                    );
            }

            skew = mag(sv)/fd;
        }

        skewOf[faceI] = skew;
    }

    // (the rim of a part of a mesh: faces inside the whole one, away from what is mended)
    forAll(mesh.boundaries(), patchI)
        if( mesh.boundaries()[patchI].patchType() == "rimOfPart" )
        {
            const label first = mesh.boundaries()[patchI].patchStart(), end = first + mesh.boundaries()[patchI].patchSize();
            for( label faceI = first; faceI < end; ++faceI ) skewOf[faceI] = 0;
        }

    // (as for the orthogonality)
    result.maxSkew = qualityFoldInOrder
    (
        result.maxSkew, faces.size(), nEvalThreads,
        [&](const label faceI) { return skewOf[faceI]; },
        [](const scalar a, const scalar b) { return Foam::max(a, b); }
    );
    if( collectFanData )
    {
        label nNonFinite = 0;
        # ifdef USE_OMP
        # pragma omp parallel for num_threads(nEvalThreads) schedule(static, 4096) reduction(+ : nNonFinite)
        # endif
        forAll(skewOf, faceI)
            if( !std::isfinite(skewOf[faceI]) )
                ++nNonFinite;
        result.fanNonFinite += nNonFinite;

    }
    std::vector<label> skewedFaces;
    qualityCollectInOrder
    (
        faces.size(), nEvalThreads,
        [&](const label faceI) { return skewOf[faceI] > skewThreshold; },
        skewedFaces
    );
    for(const label faceI : skewedFaces)
    {
        const scalar skew = skewOf[faceI];
        {
            ++result.highSkewFaces;
            result.fanSkewFaces.insert(faceI);

            if( collectFanData )
                result.fanSkewValues[faceI] = skew;
        }
    }

    // CFMitch V5.1a -- OpenFOAM advanced finite-volume telemetry.
    //
    // IMPORTANT:
    //   * report-only in V5.1a
    //   * no mesh motion
    //   * no acceptance-gate changes
    //   * uses the same OpenFOAM-parity face centres, face areas,
    //     cell centres and signed cell volumes calculated above
    //
    // For the current serial 3-D mesher path, internal faces are the
    // relevant face set.  Uncoupled boundary faces have stock weight
    // and volume-ratio value 1 and therefore cannot trigger these tests.
    part_.next("eval: weights");
    const scalar faceWeightThreshold = 0.05;
    const scalar volRatioThreshold = 0.01;
    const scalar determinantThreshold = 1.0e-3;

    List<scalar> weightOf(nInternalFaces);
    List<scalar> volRatioOf(nInternalFaces);
    # ifdef USE_OMP
    # pragma omp parallel for num_threads(nEvalThreads) schedule(static, 4096)
    # endif
    for(label faceI=0; faceI<nInternalFaces; ++faceI)
    {
        const label ownCell = own[faceI];
        const label neiCell = nei[faceI];

        // OpenFOAM face interpolation weight.
        const scalar dOwn =
            Foam::mag
            (
                faceAreas[faceI]
              & (faceCtrs[faceI] - cellCtrs[ownCell])
            );

        const scalar dNei =
            Foam::mag
            (
                faceAreas[faceI]
              & (cellCtrs[neiCell] - faceCtrs[faceI])
            );

        weightOf[faceI] =
            Foam::min(dNei, dOwn)
           /(dNei + dOwn + vSmall);

        // OpenFOAM adjacent-cell volume ratio.
        const scalar ownVol = cellVol3[ownCell]/3.0;
        const scalar neiVol = cellVol3[neiCell]/3.0;

        volRatioOf[faceI] =
            Foam::min(ownVol, neiVol)
           /(Foam::max(ownVol, neiVol) + vSmall);
    }

    // (the smallest values on the threads, taken in order; the faces under
    // the thresholds into their sets in rising order, as before)
    {
        result.minFaceWeight = qualityFoldInOrder
        (
            result.minFaceWeight, nInternalFaces, nEvalThreads,
            [&](const label faceI) { return weightOf[faceI]; },
            [](const scalar a, const scalar b) { return Foam::min(a, b); }
        );
        result.minVolRatio = qualityFoldInOrder
        (
            result.minVolRatio, nInternalFaces, nEvalThreads,
            [&](const label faceI) { return volRatioOf[faceI]; },
            [](const scalar a, const scalar b) { return Foam::min(a, b); }
        );
        std::vector<label> small;
        qualityCollectInOrder
        (
            nInternalFaces, nEvalThreads,
            [&](const label faceI) { return weightOf[faceI] < faceWeightThreshold; },
            small
        );
        result.smallWeightFaces += label(small.size());
        qualityCollectInOrder
        (
            nInternalFaces, nEvalThreads,
            [&](const label faceI) { return volRatioOf[faceI] < volRatioThreshold; },
            small
        );
        result.smallVolRatioFaces += label(small.size());
    }

    // OpenFOAM cell determinant for the current 3-D mesh path.
    //
    // Stock formulation:
    //
    //   avgArea = average(|Sf|) over participating internal/coupled faces
    //   areaTensor += sqr(Sf/avgArea)
    //   determinant = |det(areaTensor)|
    //
    // Accumulate the symmetric area tensor component-wise to avoid
    // introducing a second mesh-geometry representation.
    part_.next("eval: determinant");
    // Each cell's sums over its internal faces in rising face order, as the
    // loop over the faces made them one face after another: its owned and
    // its neighbour faces (each group rising in cfFaces) merged, cell by
    // cell on the threads.
    // (and the determinant from them in the same loop, each cell its own:
    // the same operations in the same order as the loop over the cells that
    // made it from lists of the sums)
    List<scalar> detOf(nCells);

    # ifdef USE_OMP
    # pragma omp parallel for num_threads(nEvalThreads) schedule(static, 4096)
    # endif
    for(label cellI=0; cellI<nCells; ++cellI)
    {
        scalar sMag = 0.0, sxx = 0.0, sxy = 0.0, sxz = 0.0, syy = 0.0, syz = 0.0, szz = 0.0;
        label count = 0;
        label i = cfStart[cellI];
        const label iEnd = cfStart[cellI] + cfOwned[cellI];
        label j = iEnd;
        const label jEnd = cfStart[cellI + 1];
        while( true )
        {
            // the next internal face of the cell, in rising order
            const label fi = (i < iEnd && cfFaces[i] < nInternalFaces) ? cfFaces[i] : -1;
            const label fj = (j < jEnd) ? cfFaces[j] : -1;
            label faceI;
            if( fi >= 0 && (fj < 0 || fi < fj) ) { faceI = fi; ++i; }
            else if( fj >= 0 ) { faceI = fj; ++j; }
            else break;

            const vector& a = faceAreas[faceI];
            const scalar aMag = Foam::mag(a);

            const scalar ax = a.x();
            const scalar ay = a.y();
            const scalar az = a.z();

            sMag += aMag;
            ++count;

            sxx += ax*ax;
            sxy += ax*ay;
            sxz += ax*az;
            syy += ay*ay;
            syz += ay*az;
            szz += az*az;
        }

        scalar determinant = 0.0;

        if( count > 0 )
        {
            const scalar avgArea =
                sMag/scalar(count);

            if( avgArea > vSmall )
            {
                const scalar invAvgArea2 =
                    1.0/(avgArea*avgArea);

                const scalar xx = sxx*invAvgArea2;
                const scalar xy = sxy*invAvgArea2;
                const scalar xz = sxz*invAvgArea2;
                const scalar yy = syy*invAvgArea2;
                const scalar yz = syz*invAvgArea2;
                const scalar zz = szz*invAvgArea2;

                const scalar det =
                    xx*(yy*zz - yz*yz)
                  - xy*(xy*zz - yz*xz)
                  + xz*(xy*yz - yy*xz);

                determinant = Foam::mag(det);
            }
        }
        detOf[cellI] = determinant;
    }

    // (the count and the smallest value on the threads, the small cells into
    // their set in rising order, as before)
    {
        if( collectFanData )
        {
            label nNonFinite = 0;
            # ifdef USE_OMP
            # pragma omp parallel for num_threads(nEvalThreads) schedule(static, 4096) reduction(+ : nNonFinite)
            # endif
            for(label cellI=0; cellI<nCells; ++cellI)
                if( !std::isfinite(detOf[cellI]) )
                    ++nNonFinite;
            result.fanNonFinite += nNonFinite;
        }
        result.minDeterminant = qualityFoldInOrder
        (
            result.minDeterminant, nCells, nEvalThreads,
            [&](const label cellI) { return detOf[cellI]; },
            [](const scalar a, const scalar b) { return Foam::min(a, b); }
        );
        std::vector<label> small;
        qualityCollectInOrder
        (
            nCells, nEvalThreads,
            [&](const label cellI) { return detOf[cellI] < determinantThreshold; },
            small
        );
        result.smallDeterminantCells += label(small.size());
    }

    // -------------------------------------------------------------
    // CFMitch V5.1c -- Foundation OpenFOAM-13 face-tet parity.
    //
    // Deliberately optional because this test is substantially more
    // expensive than the normal hard-quality evaluator.
    // -------------------------------------------------------------
    part_.next("eval: face tets");
    if( evaluateFaceTets )
    {
        result.faceTetEvaluated = true;

        // polyMeshTetDecomposition::minTetQuality
        const scalar tetTol = sqr(small);
        FixedList<label, 5> tetEventKinds(label(0));


        // Pre-pass in parallel: a face that passes every test below with
        // only finite qualities has no effect on the result (no set entry,
        // no event, no non-finite count), so the serial loop skips it.
        // (whether every tetrahedron of the fan from that base point is good on that side)
        auto fanIsGood =
        [&]
        (
            const point& cellCentre,
            const label faceI,
            const bool isOwner,
            const label faceBasePtI,
            bool& finite
        ) -> bool
        {
            const face& f = faces[faceI];
            const point& tetBasePt = points[f[faceBasePtI]];
            for(label tetPtI = 1; tetPtI < f.size() - 1; ++tetPtI)
            {
                const label facePtI = (tetPtI + faceBasePtI) % f.size();
                const label otherFacePtI = f.fcIndex(facePtI);
                const label ptAI = isOwner ? f[facePtI] : f[otherFacePtI];
                const label ptBI = isOwner ? f[otherFacePtI] : f[facePtI];
                if( tetSide(cellCentre, tetBasePt, points[ptAI], points[ptBI], &finite) <= 0 ) return false;
            }
            return true;
        };
        // (each entry set first thing on the threads, not the whole list in
        // one loop beforehand)
        List<char> faceTetClean(faces.size());
        # ifdef USE_OMP
        # pragma omp parallel for num_threads(nEvalThreads) schedule(dynamic, 1024)
        # endif
        forAll(faces, faceI)
        {
            faceTetClean[faceI] = 0;
            const face& f = faces[faceI];
            if( f.size() < 3 )
                continue;
            bool finite = true;
            const label ownCell = own[faceI];
            forAll(f, fPtI)
            {
                if( tetSide(points[f[fPtI]], points[f.nextLabel(fPtI)], faceCtrs[faceI], cellCtrs[ownCell]) >= 0 )
                {
                    finite = false;
                    break;
                }
            }
            if( !finite )
                continue;
            bool found = false;
            if( faceI < nInternalFaces )
            {
                const label neiCell = nei[faceI];
                forAll(f, fPtI)
                    if( tetSide(points[f[fPtI]], points[f.nextLabel(fPtI)], faceCtrs[faceI], cellCtrs[neiCell]) <= 0 )
                    {
                        finite = false;
                        break;
                    }
                if( !finite )
                    continue;
                forAll(f, b)
                    if( fanIsGood(cellCtrs[ownCell], faceI, true, b, finite)
                     && fanIsGood(cellCtrs[neiCell], faceI, false, b, finite) )
                    {
                        found = true;
                        break;
                    }
            }
            else
            {
                forAll(f, b)
                    if( fanIsGood(cellCtrs[ownCell], faceI, true, b, finite) )
                    {
                        found = true;
                        break;
                    }
            }
            faceTetClean[faceI] = (found && finite) ? 1 : 0;
        }

        part_.next("eval: face tets serial");
        // The faces that are not clean, each measured by itself (in parallel) into its own
        // record; then the records put into the result one after the other in rising face
        // order, as the serial loop over the faces did (the same sets, counts and order)
        // (The worst qualities of each failing face went into five maps besides, which nothing
        // read: 0.6 s on one thread each time a mesh of 15 million cells was measured.)
        struct faceTetRecord
        {
            unsigned char kinds = 0;        // bit k: an event of kind k (tetEventKinds)
            label nonFinite = 0;
        };
        std::vector<label> unclean;
        qualityCollectInOrder
        (
            faces.size(), nEvalThreads,
            [&](const label faceI) { return !faceTetClean[faceI]; },
            unclean
        );
        const label nUnclean = unclean.size();
        std::vector<faceTetRecord> records(nUnclean);
        # ifdef USE_OMP
        # pragma omp parallel for num_threads(nEvalThreads) schedule(dynamic, 64)
        # endif
        for(label u = 0; u < nUnclean; ++u)
        {
            const label faceI = unclean[u];
            faceTetRecord& rec = records[u];
            const face& f = faces[faceI];
            // minFaceTetQuality, with its count of non-finite qualities kept in the record
            auto minFaceTetQ = [&](const point& cellCentre, const bool isOwner, const label faceBasePtI) -> scalar
            {
                const point& tetBasePt = points[f[faceBasePtI]];
                scalar thisBaseMinTetQuality = GREAT;
                for(label tetPtI = 1; tetPtI < f.size() - 1; ++tetPtI)
                {
                    const label facePtI = (tetPtI + faceBasePtI) % f.size();
                    const label otherFacePtI = f.fcIndex(facePtI);
                    const label ptAI = isOwner ? f[facePtI] : f[otherFacePtI];
                    const label ptBI = isOwner ? f[otherFacePtI] : f[facePtI];
                    const scalar tetQuality =
                        tetPointRef(cellCentre, tetBasePt, points[ptAI], points[ptBI]).quality();
                    if( collectFanData && !std::isfinite(tetQuality) )
                        ++rec.nonFinite;
                    if( tetQuality < thisBaseMinTetQuality )
                        thisBaseMinTetQuality = tetQuality;
                }
                return thisBaseMinTetQuality;
            };
            if( f.size() < 3 )
            {
                rec.kinds |= 1;
                continue;
            }
            const label ownCell = own[faceI];
            // owner-side edge tets (Foundation: tetQual > -tol is an error)
            forAll(f, fPtI)
            {
                const scalar tetQual =
                    tetPointRef
                    (
                        points[f[fPtI]], points[f.nextLabel(fPtI)],
                        faceCtrs[faceI], cellCtrs[ownCell]
                    ).quality();
                if( collectFanData && !std::isfinite(tetQual) )
                    ++rec.nonFinite;
                if( tetQual > -tetTol )
                {
                    rec.kinds |= 2;
                    break;
                }
            }
            if( faceI < nInternalFaces )
            {
                const label neiCell = nei[faceI];
                // neighbour-side edge tets (tetQual < tol is an error)
                forAll(f, fPtI)
                {
                    const scalar tetQual =
                        tetPointRef
                        (
                            points[f[fPtI]], points[f.nextLabel(fPtI)],
                            faceCtrs[faceI], cellCtrs[neiCell]
                        ).quality();
                    if( collectFanData && !std::isfinite(tetQual) )
                        ++rec.nonFinite;
                    if( tetQual < tetTol )
                    {
                        rec.kinds |= 4;
                        break;
                    }
                }
                // findSharedBasePoint() parity
                bool sharedBaseFound = false;
                forAll(f, faceBasePtI)
                {
                    scalar minQ = minFaceTetQ(cellCtrs[ownCell], true, faceBasePtI);
                    minQ = Foam::min(minQ, minFaceTetQ(cellCtrs[neiCell], false, faceBasePtI));
                    if( minQ > tetTol )
                    {
                        sharedBaseFound = true;
                        break;
                    }
                }
                if( !sharedBaseFound )
                    rec.kinds |= 8;
                // (each base point of a failing face, for the count of qualities that are not finite)
                if( collectFanData && rec.kinds )
                    forAll(f, faceBasePtI)
                    {
                        minFaceTetQ(cellCtrs[ownCell], true, faceBasePtI);
                        minFaceTetQ(cellCtrs[neiCell], false, faceBasePtI);
                    }
            }
            else
            {
                // findBasePoint() on the owner side
                bool baseFound = false;
                forAll(f, faceBasePtI)
                    if( minFaceTetQ(cellCtrs[ownCell], true, faceBasePtI) > tetTol )
                    {
                        baseFound = true;
                        break;
                    }
                if( !baseFound )
                    rec.kinds |= 16;
            }
        }
        part_.next("eval: face tets records");
        for(label u = 0; u < nUnclean; ++u)
        {
            const label faceI = unclean[u];
            const faceTetRecord& rec = records[u];
            result.fanNonFinite += rec.nonFinite;
            for(label k = 0; k < 5; ++k)
                if( rec.kinds & (1 << k) )
                {
                    result.badFaceTetFaceSet.insert(faceI);
                    ++result.faceTetErrorEvents;
                    ++tetEventKinds[k];
                }
        }

        // CFMitch V5.1d -- bounded Q1 geometry export. Read-only.
        // Existing Foundation geometry and tests above remain authoritative.

    }
}


// ---------------------------------------------------------------------------
// The quality of a mesh that has not changed is not measured twice.
//
// A run measures the whole mesh about fifteen times, and about half of those
// calls come straight after another one on the same mesh with the same
// options (the end of one stage and the start of the next). The wrapper
// below keeps the last result with a fingerprint of the mesh it was made on
// (points, faces, owner, neighbour: two independent 64-bit sums, the same at
// any number of threads) and hands it back when the fingerprint and the
// options are those of the last call.
//
// The result handed back is the one a new measurement would give, down to
// the order in which its sets are walked: evaluateOpenFOAMHardQualityNow
// clears each set of the caller's object and fills it in one serial loop in
// rising order, and that is replayed here on the caller's own tables.
// CFMESH_QUALITY_CACHE=0 measures every time.
// ---------------------------------------------------------------------------
inline unsigned long long qualityMix64(unsigned long long x)
{
    x += 0x9E3779B97F4A7C15ULL;
    x = (x ^ (x >> 30))*0xBF58476D1CE4E5B9ULL;
    x = (x ^ (x >> 27))*0x94D049BB133111EBULL;
    return x ^ (x >> 31);
}

struct qualityMeshFingerprint
{
    unsigned long long s1, s2;
    label nPoints, nFaces, nCells, nInternalFaces;

    qualityMeshFingerprint() : s1(0), s2(0), nPoints(-1), nFaces(-1), nCells(-1), nInternalFaces(-1) {}

    bool operator==(const qualityMeshFingerprint& f) const
    {
        return s1 == f.s1 && s2 == f.s2 && nPoints == f.nPoints && nFaces == f.nFaces
            && nCells == f.nCells && nInternalFaces == f.nInternalFaces;
    }
};

inline qualityMeshFingerprint fingerprintForQuality(const polyMeshGen& mesh)
{
    scopeTimer timer_("evaluateOpenFOAMHardQuality: mesh fingerprint");
    const pointFieldPMG& points = mesh.points();
    const faceListPMG& faces = mesh.faces();
    const labelList& own = mesh.owner();
    const labelList& nei = mesh.neighbour();
    qualityMeshFingerprint f;
    f.nPoints = points.size();
    f.nFaces = faces.size();
    f.nCells = mesh.cells().size();
    f.nInternalFaces = mesh.nInternalFaces();
    unsigned long long s1 = 0, s2 = 0;
    const int nT = threadBudget::requested();
    (void)nT;
    // sums of mixed (position, value) pairs: the same in any order, so at any number of threads
    # define QUALITY_FP_ADD(idx, val) \
        { const unsigned long long i_ = (idx), v_ = (val); \
          s1 += qualityMix64((i_*0x100000001B3ULL) ^ v_); \
          s2 += qualityMix64(v_*0xD6E8FEB86659FD93ULL + i_ + 0x632BE59BD9B4E019ULL); }
    # ifdef USE_OMP
    # pragma omp parallel for num_threads(nT) schedule(static) reduction(+:s1,s2)
    # endif
    for(label pI=0; pI<f.nPoints; ++pI)
    {
        const point& pt = points[pI];
        for(label k=0; k<3; ++k)
        {
            unsigned long long bits;
            const double c = pt[k];
            std::memcpy(&bits, &c, sizeof(bits));
            QUALITY_FP_ADD(3ULL*pI + k, bits)
        }
    }
    # ifdef USE_OMP
    # pragma omp parallel for num_threads(nT) schedule(static) reduction(+:s1,s2)
    # endif
    for(label fI=0; fI<f.nFaces; ++fI)
    {
        const face& fc = faces[fI];
        const unsigned long long base = (1ULL << 44) + 64ULL*fI;
        QUALITY_FP_ADD(base + 63, static_cast<unsigned long long>(fc.size()))
        forAll(fc, k)
            QUALITY_FP_ADD(base + (k % 63), static_cast<unsigned long long>(fc[k]) + 1 + 131ULL*(k/63))
    }
    const label nOwn = own.size(), nNei = nei.size();
    # ifdef USE_OMP
    # pragma omp parallel for num_threads(nT) schedule(static) reduction(+:s1,s2)
    # endif
    for(label fI=0; fI<nOwn; ++fI)
        QUALITY_FP_ADD((2ULL << 44) + fI, static_cast<unsigned long long>(own[fI]) + 1)
    # ifdef USE_OMP
    # pragma omp parallel for num_threads(nT) schedule(static) reduction(+:s1,s2)
    # endif
    for(label fI=0; fI<nNei; ++fI)
        QUALITY_FP_ADD((3ULL << 44) + fI, static_cast<unsigned long long>(nei[fI]) + 2)
    # undef QUALITY_FP_ADD
    f.s1 = s1;
    f.s2 = s2 ^ (static_cast<unsigned long long>(nOwn) << 32) ^ static_cast<unsigned long long>(nNei);
    return f;
}

//- to = from, with the sets of `to` filled the way a new measurement fills them
inline void copyQualityAsMeasured(const CFMitchOFHardQuality& from, CFMitchOFHardQuality& to)
{
    // every labelHashSet of the result must be listed here (twice, same order)
    const labelHashSet* src[] =
    {
        &from.badPyramidFaces, &from.errorNonOrthFaces, &from.badFaceTetFaceSet, &from.fanNegativeCells, &from.fanSkewFaces
    };
    labelHashSet* dst[] =
    {
        &to.badPyramidFaces, &to.errorNonOrthFaces, &to.badFaceTetFaceSet, &to.fanNegativeCells, &to.fanSkewFaces
    };
    const label nSets = sizeof(src)/sizeof(src[0]);
    // the caller's own tables: their size before the fill is part of the order they are walked in
    labelHashSet keep[sizeof(src)/sizeof(src[0])];
    for(label i=0; i<nSets; ++i)
        keep[i].transfer(*dst[i]);
    to = from;
    for(label i=0; i<nSets; ++i)
    {
        dst[i]->transfer(keep[i]);
        dst[i]->clear();
        const labelList keys(src[i]->sortedToc());
        forAll(keys, k)
            dst[i]->insert(keys[k]);
    }
}

inline void evaluateOpenFOAMHardQuality
(
    const polyMeshGen& mesh,
    CFMitchOFHardQuality& result,
    const bool evaluateFaceTets = false,
    const CFMitchQ1FaceTetProbe* q1Probe = nullptr,
    const bool collectFanData = false,
    const scalar skewThreshold = 4.0
)
{
    struct lastMeasurement
    {
        bool valid;
        qualityMeshFingerprint mesh;
        bool faceTets, fanData;
        scalar skew;
        CFMitchOFHardQuality q;
        lastMeasurement() : valid(false), faceTets(false), fanData(false), skew(0) {}
    };
    static lastMeasurement last;
    static const bool enabled = []()
    {
        const char* e = std::getenv("CFMESH_QUALITY_CACHE");
        return !(e && std::string(e) == "0");
    }();

    bool usable = enabled && q1Probe == nullptr;
    # ifdef USE_OMP
    if( omp_in_parallel() )
        usable = false;                 // one result is kept, not one per thread
    # endif
    if( !usable )
    {
        evaluateOpenFOAMHardQualityNow(mesh, result, evaluateFaceTets, q1Probe, collectFanData, skewThreshold);
        return;
    }

    const qualityMeshFingerprint now = fingerprintForQuality(mesh);
    if
    (
        last.valid && last.mesh == now && last.faceTets == evaluateFaceTets
     && last.fanData == collectFanData && last.skew == skewThreshold
    )
    {
        scopeTimer timer_("evaluateOpenFOAMHardQuality: unchanged mesh, last result reused");
        copyQualityAsMeasured(last.q, result);
        return;
    }

    evaluateOpenFOAMHardQualityNow(mesh, result, evaluateFaceTets, q1Probe, collectFanData, skewThreshold);
    last.valid = false;
    last.q = result;
    last.mesh = now;
    last.faceTets = evaluateFaceTets;
    last.fanData = collectFanData;
    last.skew = skewThreshold;
    last.valid = true;
}


inline void printOpenFOAMCandidateQuality
(
    const char* stage,
    const CFMitchOFHardQuality& quality
)
{
    DiagInfo
        << "CFMITCH V4.9 CANDIDATE QUALITY:"
        << " stage=" << stage
        << " pyramidErrors=" << quality.pyramidErrors
        << " pyramidFaces=" << quality.badPyramidFaces.size()
        << " severeNonOrth=" << quality.severeNonOrthFaces
        << " nonOrthErrors=" << quality.errorNonOrthFaces.size()
        << " nonOrthFaces="
        << (
               quality.severeNonOrthFaces
             + quality.errorNonOrthFaces.size()
           )
        << " maxNonOrth=" << quality.maxNonOrth
        << " skewFaces=" << quality.highSkewFaces
        << " maxSkew=" << quality.maxSkew
        << " signedNegVol=" << quality.signedNegVolCells
        << " minSignedVol=" << quality.minSignedVol
        << " zeroFaceCells=" << quality.zeroFaceCells
        << " centreFallbackCells=" << quality.centreFallbackCells
        << " smallWeightFaces=" << quality.smallWeightFaces
        << " minFaceWeight=" << quality.minFaceWeight
        << " smallVolRatioFaces=" << quality.smallVolRatioFaces
        << " minVolRatio=" << quality.minVolRatio
        << " smallDetCells=" << quality.smallDeterminantCells
        << " minDet=" << quality.minDeterminant
        << " faceTetEvaluated="
        << (quality.faceTetEvaluated ? "yes" : "no")
        << " faceTetErrorEvents=" << quality.faceTetErrorEvents
        << " faceTetUniqueFaces="
        << quality.badFaceTetFaceSet.size()
        << endl;
}


// Non-mutating scan for near-coincident vertices
// Returns count of unique vertex pairs closer than tolerance
inline label scanNearCoincidentPoints
(
    const triSurf& surf,
    const meshOctree& octree,
    const scalar tolerance,
    const dictionary& meshDict,
    const bool verbose = false
)
{
    const pointField& pts = surf.points();
    const wordList pNames = surf.patchNames();

    // Build BL patch index set from meshDict patchBoundaryLayers
    labelHashSet blPatchIndices;
    if( meshDict.isDict("boundaryLayers") )
    {
        const dictionary& bndL = meshDict.subDict("boundaryLayers");
        if( bndL.isDict("patchBoundaryLayers") )
        {
            const dictionary& pbl = bndL.subDict("patchBoundaryLayers");
            forAll(pNames, pi)
            {
                if( pbl.isDict(pNames[pi]) )
                {
                    const dictionary& pd = pbl.subDict(pNames[pi]);
                    const label nL = pd.found("nLayers") ?
                        readLabel(pd.lookup("nLayers")) : 0;
                    if( nL > 0 )
                        blPatchIndices.insert(pi);
                }
            }
        }
        // Also check global nLayers
        if( bndL.found("nLayers") )
        {
            const label globalN = readLabel(bndL.lookup("nLayers"));
            if( globalN > 0 )
                forAll(pNames, pi)
                    blPatchIndices.insert(pi);
        }
    }
    std::set<std::pair<label,label>> countedPairs;
    label nPairs = 0;

    // Build point-to-patch membership once
    List<labelHashSet> pointPatches(surf.nPoints());
    forAll(surf, triI)
    {
        const labelledTri& tri = surf[triI];
        const label region = tri.region();
        forAll(tri, vi)
        {
            const label pI = tri[vi];
            if( pI >= 0 && pI < label(pointPatches.size()) )
                pointPatches[pI].insert(region);
        }
    }

    for(label leafI=0; leafI<octree.numberOfLeaves(); ++leafI)
    {
        DynList<label> ct;
        octree.containedTriangles(leafI, ct);

        std::set<label> points;
        forAll(ct, ctI)
        {
            const label triI = ct[ctI];
            if( triI < 0 || triI >= label(surf.size()) ) continue;
            const labelledTri& tri = surf[triI];
            forAll(tri, i)
                points.insert(tri[i]);
        }

        for
        (
            std::set<label>::const_iterator it = points.begin();
            it != points.end();
            ++it
        )
        {
            const label pointI = *it;
            std::set<label>::const_iterator nIt = it;
            ++nIt;
            for(; nIt != points.end(); ++nIt)
            {
                const label pointJ = *nIt;
                if( magSqr(pts[pointI] - pts[pointJ]) < sqr(tolerance) )
                {
                    const label a = Foam::min(pointI, pointJ);
                    const label b = Foam::max(pointI, pointJ);
                    if( countedPairs.insert(std::make_pair(a, b)).second )
                    {
                        ++nPairs;

                        // Collect patch names -- always, not just verbose
                        DynList<word> pNamesA, pNamesB;
                        forAllConstIter(labelHashSet, pointPatches[a], it2)
                        {
                            const label r = it2.key();
                            if( r >= 0 && r < label(pNames.size()) )
                                pNamesA.append(pNames[r]);
                        }
                        forAllConstIter(labelHashSet, pointPatches[b], it2)
                        {
                            const label r = it2.key();
                            if( r >= 0 && r < label(pNames.size()) )
                                pNamesB.append(pNames[r]);
                        }

                        const scalar d = mag(pts[pointI]-pts[pointJ]);
                        const scalar ratio = d / tolerance;

                        // Conservative classification
                        word classification = "UNKNOWN";
                        bool samePatch = false;
                        forAll(pNamesA, pi)
                            forAll(pNamesB, pj)
                                if( pNamesA[pi] == pNamesB[pj] )
                                    samePatch = true;

                        // Check if both points are on BL wall patches
                        bool bothBLWall = false;
                        if( pNamesA.size() && pNamesB.size() )
                        {
                            bool aIsBL = false, bIsBL = false;
                            forAll(pNamesA, pii)
                            {
                                forAll(pNames, ni)
                                    if( pNames[ni] == pNamesA[pii]
                                     && blPatchIndices.found(ni) )
                                        aIsBL = true;
                            }
                            forAll(pNamesB, pii)
                            {
                                forAll(pNames, ni)
                                    if( pNames[ni] == pNamesB[pii]
                                     && blPatchIndices.found(ni) )
                                        bIsBL = true;
                            }
                            bothBLWall = aIsBL && bIsBL;
                        }

                        if( ratio < 0.20 )
                            // Feature <20% of tolerance -- almost certainly defect
                            classification = "WELD_SAFE_RATIO";
                        else if( !pNamesA.size() || !pNamesB.size() )
                            // Missing patch data -- never auto-weld
                            classification = "FLAG_INCOMPLETE";
                        else if( samePatch && ratio < 0.80 && pNamesA.size() && pNamesB.size() )
                            // Same patch, moderate ratio -- surface sliver
                            classification = "WELD_SAME_PATCH";
                        else if( bothBLWall && ratio < 0.50 )
                            // Both BL wall patches, moderate ratio -- TE knife-edge
                            classification = "WELD_BL_WALL_PAIR";
                        else if( ratio > 0.80 )
                            // High ratio -- may be legitimate geometry
                            classification = "FLAG_HIGH_RATIO";
                        else
                            // Cross-patch or unknown -- flag for review
                            classification = "FLAG_CROSS_PATCH_CANDIDATE";

                        if( verbose )
                        {
                            Info << "  Near-coincident pair: "
                                 << a << " " << b
                                 << " d=" << d*1000.0 << "mm"
                                 << " ratio=" << ratio
                                 << " class=" << classification
                                 << " at " << pts[pointI];
                            Info << " pA(" << pNamesA.size() << ")=(";
                            forAll(pNamesA, i) Info << pNamesA[i] << " ";
                            Info << ")";
                            Info << " pB(" << pNamesB.size() << ")=(";
                            forAll(pNamesB, i) Info << pNamesB[i] << " ";
                            Info << ")" << endl;
                        }
                    }
                }
            }
        }
    }
    return nPairs;
}


//- Copy of a mesh's points, topology, patches and subsets, so a change that turns
//  out worse can be undone instead of aborting the run.
// (singleThreadedScope: see threadBudget.H)

//- Points, faces and cells copied from one set of lists to another, each entry
//  on its own: on several threads
template<class Points, class Faces, class Cells, class ToPoints, class ToFaces, class ToCells>
void copyMeshLists
(
    const Points& points, const Faces& faces, const Cells& cells,
    ToPoints& toPoints, ToFaces& toFaces, ToCells& toCells
)
{
    toPoints.setSize(points.size());
    toFaces.setSize(faces.size());
    toCells.setSize(cells.size());
    # ifdef USE_OMP
    # pragma omp parallel num_threads(listThreads(faces.size()))
    # endif
    {
        # ifdef USE_OMP
        # pragma omp for schedule(static, 4096) nowait
        # endif
        for(label i = 0; i < points.size(); ++i) toPoints[i] = points[i];
        # ifdef USE_OMP
        # pragma omp for schedule(static, 4096) nowait
        # endif
        for(label i = 0; i < faces.size(); ++i) toFaces[i] = faces[i];
        # ifdef USE_OMP
        # pragma omp for schedule(static, 4096) nowait
        # endif
        for(label i = 0; i < cells.size(); ++i) toCells[i] = cells[i];
    }
}

struct meshStateSnapshot
{
    pointField points;
    faceList faces;
    cellList cells;
    wordList patchNames;
    labelList patchStart;
    labelList patchSize;
    std::map<label, meshSubset> pointSubsets;
    std::map<label, meshSubset> faceSubsets;
    std::map<label, meshSubset> cellSubsets;

    explicit meshStateSnapshot(polyMeshGen& mesh)
    {
        copyMeshLists(mesh.points(), mesh.faces(), mesh.cells(), points, faces, cells);
        const PtrList<boundaryPatch>& bnd = mesh.boundaries();
        patchNames.setSize(bnd.size());
        patchStart.setSize(bnd.size());
        patchSize.setSize(bnd.size());
        forAll(bnd, patchI)
        {
            patchNames[patchI] = bnd[patchI].patchName();
            patchStart[patchI] = bnd[patchI].patchStart();
            patchSize[patchI] = bnd[patchI].patchSize();
        }
        polyMeshGenModifier modifier(mesh);
        pointSubsets = modifier.pointSubsetsAccess();
        faceSubsets = modifier.faceSubsetsAccess();
        cellSubsets = modifier.cellSubsetsAccess();
    }

    ~meshStateSnapshot()
    {
        forgetInnerLists(faces);
        forgetInnerLists(cells);
    }

    //- Restore the saved state; the patch list must not have changed in length
    bool restore(polyMeshGen& mesh) const
    {
        polyMeshGenModifier modifier(mesh);
        PtrList<boundaryPatch>& bnd = modifier.boundariesAccess();
        if( bnd.size() != patchNames.size() )
            return false;
        copyMeshLists(points, faces, cells, modifier.pointsAccess(), modifier.facesAccess(), modifier.cellsAccess());
        forAll(bnd, patchI)
        {
            bnd[patchI].patchName() = patchNames[patchI];
            bnd[patchI].patchStart() = patchStart[patchI];
            bnd[patchI].patchSize() = patchSize[patchI];
        }
        modifier.pointSubsetsAccess() = pointSubsets;
        modifier.faceSubsetsAccess() = faceSubsets;
        modifier.cellSubsetsAccess() = cellSubsets;
        modifier.clearTopologyAddressing();
        mesh.clearAddressingData();
        return true;
    }
};

// The answer of polyMeshGenChecks::checkPoints(mesh, false): is there a
// point that no face uses, or that no cell uses (through its faces)? The
// same test without building pointFaces and pointCells, which are thrown
// away straight after it: a face is in a cell where it has an owner (the
// owner is made from the cells, -1 for a face of no cell). The marks are
// set on the threads (each a single store of 1), the answer is a count.
inline bool hasUnusedPoints(const polyMeshGen& mesh)
{
    const label nPoints = mesh.points().size();
    const faceListPMG& faces = mesh.faces();
    const labelList& owner = mesh.owner();
    std::vector<char> inFace(nPoints, 0), inCell(nPoints, 0);
    const label nFaces = faces.size();
    # ifdef USE_OMP
    # pragma omp parallel for num_threads(threadBudget::requested()) schedule(static, 4096)
    # endif
    for( label faceI = 0; faceI < nFaces; ++faceI )
    {
        const face& f = faces[faceI];
        const bool used = owner[faceI] >= 0;
        forAll(f, pI)
        {
            const label p = f[pI];
            if( p < 0 || p >= nPoints ) continue;
            # ifdef USE_OMP
            # pragma omp atomic write
            # endif
            inFace[p] = 1;
            if( used )
            {
                # ifdef USE_OMP
                # pragma omp atomic write
                # endif
                inCell[p] = 1;
            }
        }
    }
    label nUnused = 0;
    # ifdef USE_OMP
    # pragma omp parallel for num_threads(threadBudget::requested()) schedule(static, 4096) reduction(+ : nUnused)
    # endif
    for( label pointI = 0; pointI < nPoints; ++pointI )
        if( !inFace[pointI] || !inCell[pointI] )
            ++nUnused;
    return nUnused > 0;
}


} // End namespace Foam

#endif
