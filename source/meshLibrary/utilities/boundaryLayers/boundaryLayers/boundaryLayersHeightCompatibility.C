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
  CFMitch - cfMesh Boundary-Layer Constraint Planner

  V2 height-field atlas.

  Diagnostic only.

  Samples the actual as-born extrusion height immediately after the
  extrusion coordinate swap and before contact-line smoothing or rollback.
\*---------------------------------------------------------------------------*/

#include "boundaryLayers.H"
#include "OFstream.H"

namespace Foam
{

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

void boundaryLayers::applyCFMitchHeightCompatibility
(
    const word& passName,
    const labelList& bPoints,
    const VRWGraph& pointPoints,
    const boolList& treatPatches,
    const labelList& boundaryFacePatches,
    const VRWGraph& pointFaces
)
{
    if( !cfmitchHeightSmoothing_ )
        return;

    pointFieldPMG& points = mesh_.points();

    const label nBP =
        bPoints.size();

    const scalar maxEdgeRatio =
        Foam::max
        (
            scalar(1.01),
            cfmitchHeightMaxEdgeRatio_
        );

    const scalar logMaxEdgeRatio =
        Foam::log(maxEdgeRatio);

    const scalar maxMoveFraction =
        Foam::max
        (
            scalar(0),
            Foam::min
            (
                scalar(0.20),
                cfmitchHeightMaxMoveFraction_
            )
        );

    const label nIterations =
        Foam::max
        (
            label(0),
            cfmitchHeightSmoothingIterations_
        );


    Info
        << "CFMITCH V2.3 GRAPH HEIGHT SOLVE:"
        << " pass=" << passName
        << " enabled=1"
        << " maxEdgeRatio=" << maxEdgeRatio
        << " maxMoveFraction=" << maxMoveFraction
        << " iterations=" << nIterations
        << endl;


    if
    (
        nIterations == 0
     || maxMoveFraction <= SMALL
    )
        return;


    // ------------------------------------------------------------
    // Active treated-patch classification.
    // ------------------------------------------------------------

    labelList primaryPatch(nBP, -1);
    labelList nActivePatches(nBP, 0);

    forAll(bPoints, bpI)
    {
        DynList<label> active;

        forAllRow(pointFaces, bpI, pfI)
        {
            const label bfI =
                pointFaces(bpI, pfI);

            if
            (
                bfI < 0
             || bfI >= label(boundaryFacePatches.size())
            )
                continue;

            const label patchI =
                boundaryFacePatches[bfI];

            if
            (
                patchI < 0
             || patchI >= label(treatPatches.size())
             || !treatPatches[patchI]
            )
                continue;

            active.appendIfNotIn(patchI);
        }

        nActivePatches[bpI] =
            active.size();

        if( active.size() == 1 )
            primaryPatch[bpI] = active[0];
    }


    // ------------------------------------------------------------
    // Ordinary smooth-wall candidate classification.
    // ------------------------------------------------------------

    boolList smoothCandidate(nBP, false);

    label nSmoothCandidates = 0;

    forAll(bPoints, bpI)
    {
        const label meshPtI =
            bPoints[bpI];

        if
        (
            meshPtI < 0
         || meshPtI >= label(newLabelForVertex_.size())
        )
            continue;

        const label basePtI =
            newLabelForVertex_[meshPtI];

        if
        (
            basePtI < 0
         || basePtI >= label(points.size())
         || meshPtI >= label(points.size())
        )
            continue;

        const bool isNoBl =
            blNoBlEdgePoints_.found(bpI);

        const bool isNeutral =
            blNeutralEdgePoints_.found(bpI);

        const bool isBlbl =
            blblJunctionPoints_.found(bpI);

        const bool isCorner =
            blblCornerPoints_.found(bpI);

        const bool isAcute =
            blblAcuteCornerPoints_.found(bpI);

        const bool isRamp =
        (
            bpI >= 0
         && bpI < label(rampSeedPoints_.size())
         && rampSeedPoints_[bpI]
        );

        const label suppressReason =
        (
            bpI >= 0
         && bpI < label(blSuppressReason_.size())
        )
        ? blSuppressReason_[bpI]
        : -1;

        const scalar ls =
        (
            bpI >= 0
         && bpI < label(layerScale_.size())
        )
        ? layerScale_[bpI]
        : scalar(1);

        if
        (
            primaryPatch[bpI] >= 0
         && nActivePatches[bpI] == 1
         && !isNoBl
         && !isNeutral
         && !isBlbl
         && !isCorner
         && !isAcute
         && !isRamp
         && suppressReason == 0
         && ls >= scalar(1) - SMALL
        )
        {
            smoothCandidate[bpI] = true;
            ++nSmoothCandidates;
        }
    }


    // ------------------------------------------------------------
    // Historical-raw-height verification.
    //
    // Hraw = 0.5 * minimum connected boundary-edge length.
    //
    // A point is allowed to move only when its actual as-born hair
    // still matches this historical sizing heuristic.  Anything
    // shortened by another geometry/crossing constraint remains
    // immutable.
    // ------------------------------------------------------------

    boolList graphEligible(nBP, false);

    label nGraphEligible = 0;
    label nRawMismatch = 0;
    label nNoRawNeighbour = 0;

    scalar worstRelativeRawMismatch =
        scalar(0);


    forAll(bPoints, bpI)
    {
        if( !smoothCandidate[bpI] )
            continue;

        const label meshPtI =
            bPoints[bpI];

        const label basePtI =
            newLabelForVertex_[meshPtI];

        const point& baseP =
            points[basePtI];

        scalar rawHalfEdge = GREAT;
        label nRawNeighbours = 0;


        forAllRow(pointPoints, bpI, ppI)
        {
            const label nbpI =
                pointPoints(bpI, ppI);

            if
            (
                nbpI < 0
             || nbpI >= nBP
            )
                continue;

            const label nbMeshPtI =
                bPoints[nbpI];

            if
            (
                nbMeshPtI < 0
             || nbMeshPtI >= label(newLabelForVertex_.size())
            )
                continue;

            const label nbBasePtI =
                newLabelForVertex_[nbMeshPtI];

            if
            (
                nbBasePtI < 0
             || nbBasePtI >= label(points.size())
            )
                continue;

            const scalar d =
                scalar(0.5)
              * mag
                (
                    points[nbBasePtI]
                  - baseP
                );

            rawHalfEdge =
                Foam::min
                (
                    rawHalfEdge,
                    d
                );

            ++nRawNeighbours;
        }


        if
        (
            nRawNeighbours == 0
         || rawHalfEdge >= GREAT
         || rawHalfEdge <= VSMALL
        )
        {
            ++nNoRawNeighbour;
            continue;
        }


        const scalar bornH =
            mag
            (
                points[meshPtI]
              - points[basePtI]
            );

        const scalar absMismatch =
            mag(bornH - rawHalfEdge);

        const scalar relativeMismatch =
            absMismatch
          / Foam::max
            (
                rawHalfEdge,
                VSMALL
            );

        worstRelativeRawMismatch =
            Foam::max
            (
                worstRelativeRawMismatch,
                relativeMismatch
            );


        const scalar matchTolerance =
            Foam::max
            (
                scalar(1e-12),
                scalar(1e-6)
              * rawHalfEdge
            );


        if( absMismatch <= matchTolerance )
        {
            graphEligible[bpI] = true;
            ++nGraphEligible;
        }
        else
        {
            ++nRawMismatch;
        }
    }


    Info
        << "CFMITCH V2.3 GRAPH HEIGHT ELIGIBILITY:"
        << " pass=" << passName
        << " smoothCandidates=" << nSmoothCandidates
        << " graphEligible=" << nGraphEligible
        << " rawMismatch=" << nRawMismatch
        << " noRawNeighbour=" << nNoRawNeighbour
        << " worstRelativeRawMismatch="
        << worstRelativeRawMismatch
        << endl;


    // ------------------------------------------------------------
    // Symmetric log-height graph projection.
    //
    // For every eligible SAME-PATCH edge:
    //
    //      |log(Hi)-log(Hj)| <= log(maxEdgeRatio)
    //
    // A violating edge contributes equal-and-opposite log-space
    // corrections to its endpoints.
    //
    // Multiple incident edge corrections are averaged before the
    // Jacobi commit.
    //
    // Final point movement is bounded by maxMoveFraction.
    // ------------------------------------------------------------

    for(label iter=0; iter<nIterations; ++iter)
    {
        scalarField oldHeight
        (
            nBP,
            scalar(-1)
        );

        vectorField oldDirection
        (
            nBP,
            vector::zero
        );


        forAll(bPoints, bpI)
        {
            if( !graphEligible[bpI] )
                continue;

            const label meshPtI =
                bPoints[bpI];

            const label basePtI =
                newLabelForVertex_[meshPtI];

            const vector hVec =
                points[meshPtI]
              - points[basePtI];

            const scalar h =
                mag(hVec);

            if( h <= VSMALL )
                continue;

            oldHeight[bpI] =
                h;

            oldDirection[bpI] =
                hVec / h;
        }


        scalarField correctionSum
        (
            nBP,
            scalar(0)
        );

        labelList correctionCount
        (
            nBP,
            label(0)
        );


        label nEdges = 0;
        label nViolatingEdges = 0;

        scalar worstEdgeRatioBefore =
            scalar(1);

        scalar sumViolationExcess =
            scalar(0);


        forAll(bPoints, bpI)
        {
            if
            (
                !graphEligible[bpI]
             || oldHeight[bpI] <= VSMALL
            )
                continue;

            const label patchI =
                primaryPatch[bpI];


            forAllRow(pointPoints, bpI, ppI)
            {
                const label nbpI =
                    pointPoints(bpI, ppI);

                // Unique undirected edge.
                if( nbpI <= bpI )
                    continue;

                if
                (
                    nbpI < 0
                 || nbpI >= nBP
                 || !graphEligible[nbpI]
                 || primaryPatch[nbpI] != patchI
                 || oldHeight[nbpI] <= VSMALL
                )
                    continue;


                ++nEdges;


                const scalar logHi =
                    Foam::log
                    (
                        oldHeight[bpI]
                    );

                const scalar logHj =
                    Foam::log
                    (
                        oldHeight[nbpI]
                    );

                const scalar delta =
                    logHj - logHi;

                const scalar absDelta =
                    mag(delta);

                const scalar edgeRatio =
                    Foam::exp(absDelta);


                worstEdgeRatioBefore =
                    Foam::max
                    (
                        worstEdgeRatioBefore,
                        edgeRatio
                    );


                if
                (
                    absDelta
                 <= logMaxEdgeRatio
                )
                    continue;


                ++nViolatingEdges;


                const scalar excess =
                    absDelta
                  - logMaxEdgeRatio;

                sumViolationExcess +=
                    excess;


                // Exact symmetric pair projection would move each
                // endpoint by excess/2 in opposite directions.
                const scalar halfCorrection =
                    scalar(0.5)
                  * excess;


                if( delta > scalar(0) )
                {
                    // j is taller than i.
                    correctionSum[bpI] +=
                        halfCorrection;

                    correctionSum[nbpI] -=
                        halfCorrection;
                }
                else
                {
                    // i is taller than j.
                    correctionSum[bpI] -=
                        halfCorrection;

                    correctionSum[nbpI] +=
                        halfCorrection;
                }


                ++correctionCount[bpI];
                ++correctionCount[nbpI];
            }
        }


        boolList movePoint
        (
            nBP,
            false
        );

        pointField proposedTop
        (
            nBP,
            point::zero
        );


        label nPointsCorrected = 0;
        label nRaised = 0;
        label nLowered = 0;

        scalar maxRelativeMove =
            scalar(0);

        scalar maxAbsoluteMove =
            scalar(0);

        scalar sumAbsoluteMove =
            scalar(0);

        scalar maxAbsLogCorrection =
            scalar(0);


        forAll(bPoints, bpI)
        {
            if
            (
                !graphEligible[bpI]
             || oldHeight[bpI] <= VSMALL
             || correctionCount[bpI] == 0
            )
                continue;


            scalar logCorrection =
                correctionSum[bpI]
              / scalar(correctionCount[bpI]);


            maxAbsLogCorrection =
                Foam::max
                (
                    maxAbsLogCorrection,
                    mag(logCorrection)
                );


            const scalar oldH =
                oldHeight[bpI];

            scalar requestedH =
                oldH
              * Foam::exp(logCorrection);


            // Bound physical movement around current hair height.
            const scalar minH =
                oldH
              * (
                    scalar(1)
                  - maxMoveFraction
                );

            const scalar maxH =
                oldH
              * (
                    scalar(1)
                  + maxMoveFraction
                );


            const scalar newH =
                Foam::max
                (
                    minH,
                    Foam::min
                    (
                        maxH,
                        requestedH
                    )
                );


            const scalar absMove =
                mag(newH - oldH);


            if
            (
                absMove
             <= scalar(1e-12) * oldH
            )
                continue;


            const label meshPtI =
                bPoints[bpI];

            const label basePtI =
                newLabelForVertex_[meshPtI];


            proposedTop[bpI] =
                points[basePtI]
              + newH
              * oldDirection[bpI];


            movePoint[bpI] = true;

            ++nPointsCorrected;


            if( newH > oldH )
                ++nRaised;
            else
                ++nLowered;


            const scalar relMove =
                absMove / oldH;


            maxRelativeMove =
                Foam::max
                (
                    maxRelativeMove,
                    relMove
                );

            maxAbsoluteMove =
                Foam::max
                (
                    maxAbsoluteMove,
                    absMove
                );

            sumAbsoluteMove +=
                absMove;
        }


        // Jacobi commit.
        forAll(bPoints, bpI)
        {
            if( !movePoint[bpI] )
                continue;

            const label meshPtI =
                bPoints[bpI];

            if
            (
                meshPtI >= 0
             && meshPtI < label(points.size())
            )
            {
                points[meshPtI] =
                    proposedTop[bpI];
            }
        }


        const scalar avgAbsoluteMove =
        (
            nPointsCorrected > 0
          ? sumAbsoluteMove
          / scalar(nPointsCorrected)
          : scalar(0)
        );


        const scalar avgViolationExcess =
        (
            nViolatingEdges > 0
          ? sumViolationExcess
          / scalar(nViolatingEdges)
          : scalar(0)
        );


        Info
            << "CFMITCH V2.3 GRAPH HEIGHT ITER:"
            << " pass=" << passName
            << " iter=" << iter
            << " edges=" << nEdges
            << " violatingEdges=" << nViolatingEdges
            << " correctedPoints=" << nPointsCorrected
            << " raised=" << nRaised
            << " lowered=" << nLowered
            << " worstEdgeRatioBefore="
            << worstEdgeRatioBefore
            << " avgViolationLogExcess="
            << avgViolationExcess
            << " maxAbsLogCorrection="
            << maxAbsLogCorrection
            << " maxRelativeMove="
            << maxRelativeMove
            << " maxAbsoluteMove="
            << maxAbsoluteMove
            << " avgAbsoluteMove="
            << avgAbsoluteMove
            << endl;


        if( nPointsCorrected == 0 )
            break;
    }
}

} // End namespace Foam
