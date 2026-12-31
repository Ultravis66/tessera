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

\*---------------------------------------------------------------------------*/

// ===========================================================================
// FILE INDEX  (search for the quoted banner text; line numbers drift)
//
// generateNewCells() builds the refined layer cells from the one-layer mesh.
// It is one long function; its phases, in order:
//
//   "CFMITCH V2.9a PROSPECTIVE FRONT OPTIMIZER"   prospective (not yet built)
//        cell geometry helpers: polygon centre/area, cell quality, split-edge
//        sets, type-0/type-1 child topology, wall-child seed predicate
//   "CFMITCH V5.2a -- PROSPECTIVE MARCHING CONTRACT CENSUS"   layer planner:
//        per wall column, how many layers are safe (face-tet, pyramid,
//        concavity, interface checks); the main cost of this file and a place
//        where layer counts get reduced
//   "Quality comparison."                          candidate scoring
//   "CFMITCH V10I TYPE2 BIRTH LINEAGE"             type-2 cell births
//   "CFMITCH V10J TYPE1 CROSS-PATCH LINEAGE"       type-1 cross-patch births
//   "CFMITCH V5.7a QUAD-FAN ESCAPE"                fan faces where quads fail
//   "CFMITCH V4.5 FINAL FACE-INCIDENCE GATE"       topology gate before commit
//   "BL_VALIDITY_REPAIR_V1C"                       local repair of invalid
//        children after construction (BL_VALIDITY_REPAIR_* log lines)
// ===========================================================================

# ifdef USE_OMP
#include <omp.h>
# endif
#include <string>
#include "OStringStream.H"
#include "scopeTimer.H"
#include "VRWGraphSMPModifier.H"
#include "pointsOnTrial.H"
#include "diagnosticLog.H"
#include "refineBoundaryLayers.H"
#include "cellEdgeUse.H"
#include <vector>
#include <algorithm>
#include "threadBudget.H"
#include <unordered_set>
#include <chrono>
#include "polyMeshGenAddressing.H"
#include "meshSurfaceEngine.H"
#include "helperFunctions.H"
#include "demandDrivenData.H"
#include "pyramidPointFaceRef.H"
#include "centreClearance.H"
#include "tetPointRef.H"
#include "tetSide.H"
#include "OFstream.H"
#include <map>
#include <set>
#include <utility>
#include <cstring>
#include <cmath>

//#define DEBUGLayer

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

bool refineBoundaryLayers::generateNewCellsPrism
(
    const label cellI,
    DynList<DynList<DynList<label, 8>, 10>, 64>& cellsFromCell
) const
{
    cellsFromCell.clear();

    // --------------------------------------------------------------
    // CFMitch V3.5 -- fail-closed prism structural preflight.
    //
    // A topology-retreat candidate can convert a multidirectional
    // BL-intersection parent into refType 1 while leaving face/split-edge
    // metadata that does not satisfy the classical prism contract.
    //
    // Historically generateNewCellsPrism() indexed this metadata without
    // validation.  An unresolved opposite face or split edge therefore
    // became an index of -1 and caused SIGSEGV.
    //
    // Valid parents follow the original construction path unchanged.
    // --------------------------------------------------------------
    auto prismPreflightFail =
    [&]
    (
        const char* reason,
        const label d0,
        const label d1,
        const label d2,
        const label d3
    ) -> bool
    {
        Info
            << "CFMITCH V3.5 PRISM PREFLIGHT FAIL:"
            << " cell=" << cellI
            << " reason=" << reason
            << " d0=" << d0
            << " d1=" << d1
            << " d2=" << d2
            << " d3=" << d3
            << endl;

        cellsFromCell.clear();
        return false;
    };

    if
    (
        cellI < 0
     || cellI >= label(mesh_.cells().size())
    )
    {
        return prismPreflightFail
        (
            "cellOutOfRange",
            cellI,
            mesh_.cells().size(),
            -1,
            -1
        );
    }

    if( mesh_.boundaries().size() == 0 )
    {
        return prismPreflightFail
        (
            "noBoundaryPatches",
            -1,
            -1,
            -1,
            -1
        );
    }

    const cell& c = mesh_.cells()[cellI];
    const labelList& owner = mesh_.owner();

    # ifdef DEBUGLayer
    Pout << "New cells from cell " << cellI << endl;
    # endif

    const label startBoundary = mesh_.boundaries()[0].patchStart();

    //- find the number of lyers for this cell
    label nLayers(1), baseFace(-1);
    forAll(c, fI)
    {
        const label bfI = c[fI] - startBoundary;

        if( (bfI < 0) || (bfI >= nLayersAtBndFace_.size()) )
            continue;

        if( nLayersAtBndFace_[bfI] < 2 )
            continue;

        # ifdef DEBUGLayer
        Pout << "Boundary face " << bfI << endl;
        # endif

        nLayers = nLayersAtBndFace_[bfI];
        baseFace = fI;
    }

    if
    (
        baseFace < 0
     || baseFace >= label(c.size())
     || nLayers < 2
    )
    {
        return prismPreflightFail
        (
            "activeBaseFaceMissing",
            baseFace,
            nLayers,
            c.size(),
            -1
        );
    }

    const faceListPMG& preflightFaces =
        mesh_.faces();

    label preflightOtherBaseFace = -1;
    label nOtherBaseCandidates = 0;

    forAll(c, preflightLocalFaceI)
    {
        const label sourceFaceI =
            c[preflightLocalFaceI];

        if
        (
            sourceFaceI < 0
         || sourceFaceI >= label(preflightFaces.size())
         || sourceFaceI >= label(owner.size())
         || sourceFaceI >= label(facesFromFace_.size())
        )
        {
            return prismPreflightFail
            (
                "sourceFaceOutOfRange",
                preflightLocalFaceI,
                sourceFaceI,
                preflightFaces.size(),
                facesFromFace_.size()
            );
        }

        const label nDerived =
            facesFromFace_.sizeOfRow(sourceFaceI);

        if( nDerived <= 0 )
        {
            return prismPreflightFail
            (
                "sourceFaceHasNoDerivedFaces",
                preflightLocalFaceI,
                sourceFaceI,
                nDerived,
                -1
            );
        }

        forAllRow
        (
            facesFromFace_,
            sourceFaceI,
            preflightDerivedI
        )
        {
            const label derivedFaceI =
                facesFromFace_
                (
                    sourceFaceI,
                    preflightDerivedI
                );

            if
            (
                derivedFaceI < 0
             || derivedFaceI >= label(newFaces_.size())
            )
            {
                return prismPreflightFail
                (
                    "derivedFaceOutOfRange",
                    sourceFaceI,
                    preflightDerivedI,
                    derivedFaceI,
                    newFaces_.size()
                );
            }
        }

        if
        (
            preflightLocalFaceI != baseFace
         && nDerived == 1
        )
        {
            preflightOtherBaseFace =
                preflightLocalFaceI;

            ++nOtherBaseCandidates;
        }
    }

    if( nOtherBaseCandidates != 1 )
    {
        return prismPreflightFail
        (
            "oppositeBaseFaceCount",
            nOtherBaseCandidates,
            preflightOtherBaseFace,
            baseFace,
            nLayers
        );
    }

    # ifdef DEBUGLayer
    Pout << "Number of layers " << nLayers << endl;
    Pout << "Base face " << baseFace << " has points "
         << mesh_.faces()[c[baseFace]] << endl;
    forAll(c, fI)
    {
        Pout << "Faces from face " << fI << " are "
             << facesFromFace_[c[fI]] << endl;

        forAllRow(facesFromFace_, c[fI], i)
            Pout << "Face " << facesFromFace_(c[fI], i)
                 << " is " << newFaces_[facesFromFace_(c[fI], i)] << endl;
    }
    # endif

    //- set the number of layers
    cellsFromCell.setSize(nLayers);

    //- distribute existing faces into new cells
    label otherBaseFace(preflightOtherBaseFace);
    forAll(c, fI)
    {
        if( fI == baseFace )
        {
            const label faceI = facesFromFace_(c[fI], 0);
            DynList<label, 8> f;
            f = newFaces_[faceI];
            cellsFromCell[nLayers-1].append(f);
        }
        else if( facesFromFace_.sizeOfRow(c[fI]) == 1 )
        {
            const label faceI = facesFromFace_(c[fI], 0);
            otherBaseFace = fI;
            DynList<label, 8> f;
            f = newFaces_[faceI];
            cellsFromCell[0].append(f);
        }
        else
        {
            forAllRow(facesFromFace_, c[fI], cfI)
            {
                const label nfI = facesFromFace_(c[fI], cfI);

                DynList<label, 8> cf;
                cf = newFaces_[nfI];

                if( owner[c[fI]] != cellI )
                    cf = help::reverseFace(cf);

                cellsFromCell[Foam::max(nLayers-1-cfI, 0)].append(cf);
            }
        }
    }

    //- generate missing faces
    const faceListPMG& faces = mesh_.faces();
    const face& bf = faces[c[baseFace]];
    const face& obf = faces[c[otherBaseFace]];

    if( bf.size() < 3 || obf.size() < 3 )
    {
        return prismPreflightFail
        (
            "baseFaceTooSmall",
            bf.size(),
            obf.size(),
            baseFace,
            otherBaseFace
        );
    }

    for(label layerI=1;layerI<nLayers;++layerI)
    {
        //- create new face from points at the same height
        DynList<label, 8> cf;
        forAll(bf, pI)
        {
            const label pointI = bf[pI];

            # ifdef DEBUGLayer
            Pout << "Split edges at point " << pointI << " are "
                 << splitEdgesAtPoint_[pointI] << endl;
            # endif

            if
            (
                pointI < 0
             || pointI >= label(splitEdgesAtPoint_.size())
            )
            {
                return prismPreflightFail
                (
                    "basePointOutOfRange",
                    pointI,
                    splitEdgesAtPoint_.size(),
                    layerI,
                    pI
                );
            }

            label seI(-1);
            if( splitEdgesAtPoint_.sizeOfRow(pointI) == 1 )
            {
                seI = splitEdgesAtPoint_(pointI, 0);
            }
            else
            {
                forAllRow(splitEdgesAtPoint_, pointI, sepI)
                {
                    const label seJ =
                        splitEdgesAtPoint_(pointI, sepI);

                    if
                    (
                        seJ < 0
                     || seJ >= label(splitEdges_.size())
                    )
                        continue;

                    const edge& se = splitEdges_[seJ];

                    if( obf.which(se.end()) >= 0 || obf.which(se.start()) >= 0 )
                    {
                        seI = seJ;
                        break;
                    }
                }
            }

            if
            (
                seI < 0
             || seI >= label(splitEdges_.size())
             || seI >= label(newVerticesForSplitEdge_.size())
            )
            {
                return prismPreflightFail
                (
                    "splitEdgeUnresolved",
                    pointI,
                    layerI,
                    seI,
                    splitEdgesAtPoint_.sizeOfRow(pointI)
                );
            }

            if
            (
                newVerticesForSplitEdge_.sizeOfRow(seI)
             <= layerI
            )
            {
                return prismPreflightFail
                (
                    "splitEdgeRowTooShort",
                    seI,
                    layerI,
                    newVerticesForSplitEdge_.sizeOfRow(seI),
                    nLayers
                );
            }

            const label generatedPointI =
                newVerticesForSplitEdge_
                (
                    seI,
                    layerI
                );

            if
            (
                generatedPointI < 0
             || generatedPointI >= label(mesh_.points().size())
            )
            {
                return prismPreflightFail
                (
                    "generatedPointOutOfRange",
                    seI,
                    layerI,
                    generatedPointI,
                    mesh_.points().size()
                );
            }

            cf.append(generatedPointI);
        }

        // C3: skip degenerate intermediate face where all vertices are
        // the same point (zero-length hair edge at BL/BL junction).
        // This produces correct wedge topology instead of zero-volume cells.
        bool degenerateFace = true;
        for(label pI=1;pI<cf.size();++pI)
            if( cf[pI] != cf[0] )
            { degenerateFace = false; break; }
        if( degenerateFace )
        {
            //- DEGFACE_AUDIT: diagnostic only, no behavior change
            static label nDegFaceSkips = 0;
            # ifdef USE_OMP
            # pragma omp critical(degenerateFaceAudit)
            # endif
            {
            if( nDegFaceSkips < 10 )
            {
                const label baseGlobalFaceI = c[baseFace];
                const label startBnd = mesh_.boundaries()[0].patchStart();
                const label bfI_audit = baseGlobalFaceI - startBnd;
                Info << "DEGFACE_AUDIT:"
                     << " cellI=" << cellI
                     << " layerI=" << layerI
                     << " nLayers=" << nLayers
                     << " baseFace=" << baseFace
                     << " bfI=" << bfI_audit
                     << " cf0=" << cf[0]
                     << " cfSize=" << cf.size()
                     << endl;
            }
            ++nDegFaceSkips;
            if( nDegFaceSkips == 10 )
                Info << "DEGFACE_AUDIT: (further suppressed)" << endl;
            }
            continue;
        }

        //- add faces to cells
        cellsFromCell[nLayers-layerI].append(cf);
        cellsFromCell[nLayers-1-layerI].append(cf);
    }

    # ifdef DEBUGLayer
    Pout << "New cells from cell " << cellI << " are " << cellsFromCell << endl;
    //::exit(1);

    Pout << "1. Newly generated cells " << cellsFromCell << endl;

    //- check if all generated cells are topologically closed
    forAll(cellsFromCell, cI)
    {
        const DynList<DynList<label, 8>, 10>& cellFaces = cellsFromCell[cI];

        DynList<edge, 12> edges;
        DynList<label, 12> nAppearances;

        forAll(cellFaces, fI)
        {
            const DynList<label, 8>& f = cellFaces[fI];

            forAll(f, eI)
            {
                const edge e(f[eI], f.fcElement(eI));

                const label pos = edges.containsAtPosition(e);

                if( pos < 0 )
                {
                    edges.append(e);
                    nAppearances.append(1);
                }
                else
                {
                    ++nAppearances[pos];
                }
            }
        }

        forAll(nAppearances, eI)
            if( nAppearances[eI] != 2 )
            {
                Pout << "Prism cell " << cI << " edge " << edges[eI]
                    << " is present " << nAppearances[eI] << " times!" << endl;
                abort(FatalError);
            }
    }
    # endif

    return true;
}

void refineBoundaryLayers::storeFacesIntoCells
(
    const label faceI,
    const bool reverseOrientation,
    const label normalDirection,
    const bool maxCoordinate,
    const label nLayersI,
    const label nLayersJ,
    const label nLayersK,
    DynList<DynList<DynList<label, 4>, 6>, 256>& cellsFromCell
) const
{
    DynList<DynList<label> > faceFaces;
    sortFaceFaces(faceI, faceFaces, reverseOrientation);

    const label maxI = nLayersI - 1;
    const label maxJ = nLayersJ - 1;
    const label maxK = nLayersK - 1;

    # ifdef DEBUGLayer
    Pout << "Storing new faces from face " << faceI
         << " reverseOrientation = " << reverseOrientation
         << " normal direction " << normalDirection
         << " maxCoordinate " << maxCoordinate << endl;
    Pout << "faceFaces " << faceFaces << endl;
    # endif

    label i(-1), j(-1), k(-1);

    forAll(faceFaces, nI)
    {
        forAll(faceFaces[nI], nJ)
        {
            const label nfI = faceFaces[nI][nJ];

            # ifdef DEBUGLayer
            Pout << "nI = " << nI << " nJ = " << nJ << endl;
            # endif

            if( normalDirection == 0 )
            {
                //- k is const
                i = Foam::min(nI, maxI);
                j = Foam::min(nJ, maxJ);
                k = maxCoordinate?maxK:0;
            }
            else if( normalDirection == 1 )
            {
                //- j is const
                i = Foam::min(nJ, maxI);
                j = maxCoordinate?maxJ:0;
                k = Foam::min(nI, maxK);
            }
            else if( normalDirection == 2 )
            {
                //- i is const
                i = maxCoordinate?maxI:0;
                j = Foam::min(nI, maxJ);
                k = Foam::min(nJ, maxK);
            }

            //- store the face into a new cell
            const label cI
            (
                j * nLayersI +
                k * nLayersI * nLayersJ +
                i
            );

            # ifdef DEBUGLayer
            Pout << "Storing face " << newFaces_[nfI]
                 << " i = " << i << " j = " << j << " k = " << k
                 << "\n cell label " << cI << endl;
            # endif

            cellsFromCell[cI].append(newFaces_[nfI]);
        }
    }
}

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

void refineBoundaryLayers::refineEdgeHexCell::determineFacesInDirections()
{
    const labelList& nLayersAtBndFace = bndLayers_.nLayersAtBndFace_;
    const polyMeshGen& mesh = bndLayers_.mesh_;
    const faceListPMG& faces = mesh.faces();
    const cell& c = mesh.cells()[cellI_];

    # ifdef DEBUGLayer
    Pout << "Generating new cells from edge cell " << cellI_ << endl;
    # endif

    const PtrList<boundaryPatch>& bnd = mesh.boundaries();
    const label startBoundary = bnd[0].patchStart();

    //- find the number of layers for this cell
    FixedList<label, 2> layersInDirection(-1), dirFace;
    label currDir(0);

    FixedList<bool, 6> determinedFace(false);

    forAll(c, fI)
    {
        const label bfI = c[fI] - startBoundary;

        if( (bfI < 0) || (bfI >= nLayersAtBndFace.size()) )
            continue;

        # ifdef DEBUGLayer
        Pout << "Boundary face " << bfI << endl;
        # endif

        if( nLayersAtBndFace[bfI] < 2 )
            continue;

        layersInDirection[currDir] = nLayersAtBndFace[bfI];
        dirFace[currDir] = fI;
        ++currDir;
    }

    //- set the number of newly create cells
    nLayersI_ = layersInDirection[0];
    nLayersJ_ = layersInDirection[1];
    cellsFromCell_.setSize(nLayersI_ * nLayersJ_);

    //- find the shared edge between the boundary faces
    const edge commonEdge =
        help::sharedEdge(faces[c[dirFace[0]]], faces[c[dirFace[1]]]);

    //- faces at i = const in the local coordinate system
    faceInDirection_[4] = dirFace[0];
    determinedFace[dirFace[0]] = true;
    forAll(c, fI)
    {
        if( determinedFace[fI] )
            continue;

        if( !help::shareAnEdge(faces[c[dirFace[0]]], faces[c[fI]]) )
        {
            faceInDirection_[5] = fI;
            determinedFace[fI] = true;
            break;
        }
    }

    //- faces k = const in the local coordinate system
    faceInDirection_[2] = dirFace[1];
    determinedFace[dirFace[1]] = true;
    forAll(c, fI)
    {
        if( determinedFace[fI] )
            continue;

        if( !help::shareAnEdge(faces[c[dirFace[1]]], faces[c[fI]]) )
        {
            faceInDirection_[3] = fI;
            determinedFace[fI] = true;
            break;
        }
    }

    # ifdef DEBUGLayer
    Pout << "Common edge " << commonEdge << endl;
    Pout << "Donor face " << dirFace[0] << endl;
    Pout << "Donor face points " << faces[c[dirFace[0]]] << endl;
    # endif

    //- find the face attached to the starting point of the edge and
    //- the face attached to the end point of the edge
    forAll(c, fI)
    {
        if( determinedFace[fI] )
            continue;

        if(
            (faces[c[fI]].which(commonEdge.start()) >= 0) &&
            (help::positionOfEdgeInFace(commonEdge, faces[c[fI]]) < 0)
        )
            faceInDirection_[0] = fI;

        if(
            (faces[c[fI]].which(commonEdge.end()) >= 0) &&
            (help::positionOfEdgeInFace(commonEdge, faces[c[fI]]) < 0)
        )
            faceInDirection_[1] = fI;
    }

    //- check the orientation of faces
    const labelList& owner = mesh.owner();

    //- checking face at direction k = 0
    faceOrientation_[0] = owner[c[faceInDirection_[0]]] == cellI_?true:false;

    //- checking face in direction k = 1
    faceOrientation_[1] = owner[c[faceInDirection_[1]]] == cellI_?false:true;

    //- set orientation flag for face in direction j = 0
    faceOrientation_[2] = true;

    //- checking face in direction j = nLayersJ_
    faceOrientation_[3] = owner[c[faceInDirection_[3]]] == cellI_?false:true;

    //- set orientation flag for face in direction i = 0
    faceOrientation_[4] = true;

    //- checking face in direction i = nLayersI_
    faceOrientation_[5] = owner[c[faceInDirection_[5]]] == cellI_?false:true;

    # ifdef DEBUGLayer
    Pout << "Face at start " << faces[c[faceInDirection_[0]]] << endl;
    Pout << "Face at end " << faces[c[faceInDirection_[1]]] << endl;
    forAll(faceInDirection_, i)
        Pout << "Face in direction " << i << " is "
             << faces[c[faceInDirection_[i]]]
             << " orientation " << faceOrientation_[i] << endl;
    # endif
}

void refineBoundaryLayers::refineEdgeHexCell::populateExistingFaces()
{
    const cell& c = bndLayers_.mesh_.cells()[cellI_];
    const VRWGraph& facesFromFace = bndLayers_.facesFromFace_;
    const VRWGraph& newFaces = bndLayers_.newFaces_;

    cellsFromCell_.setSize(nLayersI_ * nLayersJ_);
    forAll(cellsFromCell_, cI)
        cellsFromCell_[cI].clear();

    //- store new faces at k = 0
    bndLayers_.storeFacesIntoCells
    (
        c[faceInDirection_[0]], faceOrientation_[0],
        0, 0,
        nLayersI_, nLayersJ_, 1,
        cellsFromCell_
    );

    //- store new faces at k = 1
    bndLayers_.storeFacesIntoCells
    (
        c[faceInDirection_[1]], faceOrientation_[1],
        0, 1,
        nLayersI_, nLayersJ_, 1,
        cellsFromCell_
    );

    //- store new faces at j = 0
    forAllRow(facesFromFace, c[faceInDirection_[2]], i)
    {
        const label faceI = facesFromFace(c[faceInDirection_[2]], i);
        cellsFromCell_[i].append(newFaces[faceI]);
    }

    // (a cell beside this one may have more layers: the strips over the last ones here lie on the last cells)
    const label maxI = nLayersI_ - 1;

    //- store faces at j = nLayersJ
    const label maxJ = nLayersJ_ - 1;
    forAllRow(facesFromFace, c[faceInDirection_[3]], i)
    {
        const label faceI = facesFromFace(c[faceInDirection_[3]], i);
        cellsFromCell_[Foam::min(i, maxI) + maxJ * nLayersI_].append(newFaces[faceI]);
    }

    //- store new faces at i = 0
    forAllRow(facesFromFace, c[faceInDirection_[4]], j)
    {
        const label faceI = facesFromFace(c[faceInDirection_[4]], j);
        cellsFromCell_[j * nLayersI_].append(newFaces[faceI]);
    }

    //- store new faces at i = nLayersI
    forAllRow(facesFromFace, c[faceInDirection_[5]], j)
    {
        const label faceI = facesFromFace(c[faceInDirection_[5]], j);
        cellsFromCell_[Foam::min(j, maxJ) * nLayersI_ + maxI].append(newFaces[faceI]);
    }

    # ifdef DEBUGLayer
    Pout << "New cells after populating existing faces "
         << cellsFromCell_ << endl;
    # endif
}

void refineBoundaryLayers::refineEdgeHexCell::generateMissingFaces()
{
    const cell& c = bndLayers_.mesh_.cells()[cellI_];

    //- fill up the matrix of points for this cell
    //- the matrix is used for generation of new cells
    FixedList<DynList<DynList<label> >, 2> cellPoints;

    //- fill in the data for a cross-split faces
    bndLayers_.sortFacePoints
    (
        c[faceInDirection_[0]],
        cellPoints[0],
        faceOrientation_[0]
    );
    bndLayers_.sortFacePoints
    (
        c[faceInDirection_[1]],
        cellPoints[1],
        faceOrientation_[1]
    );

    //- generate new internal faces for this cell
    //- generate faces with normal in the i direction
    const label maxI = nLayersI_ - 1;
    const label maxJ = nLayersJ_ - 1;

    for(label i=1;i<nLayersI_;++i)
    {
        for(label j=0;j<nLayersJ_;++j)
        {
            const label own = j * nLayersI_ + i - 1;
            const label nei = own + 1;

            if( j < maxJ )
            {
                //- generate a quad face
                FixedList<label, 4> mf;

                //- populate the points form cellPoints
                mf[0] = cellPoints[0][i][j];
                mf[1] = cellPoints[0][i][j+1];
                mf[2] = cellPoints[1][i][j+1];
                mf[3] = cellPoints[1][i][j];

                # ifdef DEBUGLayer
                Pout << "1. Adding missing face " << mf
                     << " to cells " << own << " and " << nei << endl;
                # endif

                cellsFromCell_[own].append(mf);
                cellsFromCell_[nei].append(help::reverseFace(mf));
            }
            else
            {
                DynList<label> mf;
                for(label index=j;index<cellPoints[0][i].size();++index)
                    mf.append(cellPoints[0][i][index]);
                for(label index=cellPoints[1][i].size()-1;index>=j;--index)
                    mf.append(cellPoints[1][i][index]);

                # ifdef DEBUGLayer
                Pout << "2. Adding missing face " << mf
                     << " to cells " << own << " and " << nei << endl;
                # endif

                cellsFromCell_[own].append(mf);
                cellsFromCell_[nei].append(help::reverseFace(mf));
            };
        }
    }

    //- generate faces with the normal in j direction
    for(label i=0;i<nLayersI_;++i)
    {
        for(label j=1;j<nLayersJ_;++j)
        {
            const label nei = j * nLayersI_ + i;
            const label own = (j - 1) * nLayersI_ + i;

            if( i < maxI )
            {
                //- generate a quad face
                FixedList<label, 4> mf;

                //- populate the points form cellPoints
                mf[0] = cellPoints[0][i][j];
                mf[1] = cellPoints[1][i][j];
                mf[2] = cellPoints[1][i+1][j];
                mf[3] = cellPoints[0][i+1][j];

                # ifdef DEBUGLayer
                Pout << "3. Adding missing face " << mf
                     << " to cells " << own << " and " << nei << endl;
                # endif

                cellsFromCell_[own].append(mf);
                cellsFromCell_[nei].append(help::reverseFace(mf));
            }
            else
            {
                DynList<label> mf;
                for(label index=i;index<cellPoints[1].size();++index)
                    mf.append(cellPoints[1][index][j]);
                for(label index=cellPoints[0].size()-1;index>=i;--index)
                    mf.append(cellPoints[0][index][j]);

                # ifdef DEBUGLayer
                Pout << "4. Adding missing face " << mf
                     << " to cells " << own << " and " << nei << endl;
                # endif

                cellsFromCell_[own].append(mf);
                cellsFromCell_[nei].append(help::reverseFace(mf));
            };
        }
    }

    # ifdef DEBUGLayer
    Pout << "Cell " << cellI_ << " new cells are " << cellsFromCell_ << endl;
    //::exit(1);
    # endif
}

refineBoundaryLayers::refineEdgeHexCell::refineEdgeHexCell
(
    const label cellI,
    const refineBoundaryLayers& ref
)
:
    cellI_(cellI),
    nLayersI_(),
    nLayersJ_(),
    cellsFromCell_(),
    bndLayers_(ref),
    faceInDirection_(),
    faceOrientation_(),
    cellPoints_()
{
    determineFacesInDirections();

    populateExistingFaces();

    generateMissingFaces();
}

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

void refineBoundaryLayers::refineCornerHexCell::determineFacesInDirections()
{
    const polyMeshGen& mesh = bndLayers_.mesh_;
    const cell& c = mesh.cells()[cellI_];
    const faceListPMG& faces = mesh.faces();
    const labelList& nLayersAtBndFace = bndLayers_.nLayersAtBndFace_;

    # ifdef DEBUGLayer
    Pout << "Generating new cells from corner hex cell " << cellI_ << endl;
    Pout << "Cell faces " << c << endl;
    # endif

    const label startBoundary = mesh.boundaries()[0].patchStart();

    //- find the number of layers for this cell
    FixedList<label, 3> layersInDirection(-1), dirFace;
    FixedList<bool, 6> usedDirection(false);
    label currDir(0);

    forAll(c, fI)
    {
        const label bfI = c[fI] - startBoundary;

        if( (bfI < 0) || (bfI >= nLayersAtBndFace.size()) )
            continue;

        # ifdef DEBUGLayer
        Pout << "Boundary face " << bfI << endl;
        # endif

        if( nLayersAtBndFace[bfI] < 2 )
            continue;

        usedDirection[fI] = true;
        layersInDirection[currDir] = nLayersAtBndFace[bfI];
        dirFace[currDir] = fI;
        ++currDir;
    }

    //- find a common point for all three boundary faces
    FixedList<DynList<label, 4>, 3> bndFaces;
    forAll(dirFace, i)
    {
        bndFaces[i] = faces[c[dirFace[i]]];
    }

    const label commonPoint = help::sharedVertex(bndFaces);

    # ifdef DEBUGLayer
    Pout << "Used directions " << usedDirection << endl;
    Pout << "Layers in direction " << layersInDirection << endl;
    Pout << "dirFace " << dirFace << endl;
    Pout << "Common point " << commonPoint << endl;

    forAll(dirFace, i)
        Pout << "bnd face " << i << " is " << faces[c[dirFace[i]]] << endl;
    # endif

    //- find the position of the common point in each boundary face
    const edgeLongList& splitEdges = bndLayers_.splitEdges_;
    const VRWGraph& splitEdgesAtPoint = bndLayers_.splitEdgesAtPoint_;

    const face& baseFace = faces[c[dirFace[0]]];
    const label posInBndFace = baseFace.which(commonPoint);

    //- find split edges starting at the commonPoints
    forAllRow(splitEdgesAtPoint, commonPoint, i)
    {
        const edge& se = splitEdges[splitEdgesAtPoint(commonPoint, i)];

        if( se == baseFace.faceEdge(posInBndFace) )
        {
            //- this edge is in j direction
            splitEdgeInDirection_[1] = splitEdgesAtPoint(commonPoint, i);
        }
        else if( se == baseFace.faceEdge(baseFace.rcIndex(posInBndFace)) )
        {
            //- this edge is in i diretion
            splitEdgeInDirection_[0] = splitEdgesAtPoint(commonPoint, i);
        }
        else if( splitEdgesAtPoint.sizeOfRow(commonPoint) == 3 )
        {
            //- this point is in k direction
            splitEdgeInDirection_[2] = splitEdgesAtPoint(commonPoint, i);
        }
        else
        {
            //- this situation is not allowed
            FatalErrorIn
            (
                "void refineBoundaryLayers::refineCornerHexCell::"
                "determineFacesInDirections()"
            ) << "Cannot refine layer for cell " << cellI_ << abort(FatalError);
        }
    }

    # ifdef DEBUGLayer
    const VRWGraph& newVerticesForSplitEdge =
        bndLayers_.newVerticesForSplitEdge_;
    forAll(splitEdgeInDirection_, i)
        Pout << "Split edge in direction " << i << " has nodes "
             << splitEdges[splitEdgeInDirection_[i]]
             << " number of points on split edge "
             << newVerticesForSplitEdge.sizeOfRow(splitEdgeInDirection_[i])
             << endl;
    # endif

    //- find the direction od other boundary faces
    //- in the local coordinate system
    FixedList<label, 3> permutation;
    permutation[0] = 0;

    label helper = help::positionOfEdgeInFace
    (
        baseFace.faceEdge(baseFace.rcIndex(posInBndFace)),
        faces[c[dirFace[1]]]
    );

    if( helper >= 0 )
    {
        permutation[1] = 1;
        permutation[2] = 2;
    }
    else
    {
        permutation[1] = 2;
        permutation[2] = 1;
    }

    //- find the number of layers and a split in each direction
    nLayersI_ = layersInDirection[permutation[2]];
    nLayersJ_ = layersInDirection[permutation[1]];
    nLayersK_ = layersInDirection[permutation[0]];

    //- determine the directions of cell faces
    //- store boundary faces first. Their normals point in the wrong direction
    //- face at k = 0
    faceInDirection_[0] = dirFace[permutation[0]];
    faceOrientation_[0] = true;
    //- face at j = 0
    faceInDirection_[2] = dirFace[permutation[1]];
    faceOrientation_[2] = true;
    //- face at i = 0
    faceInDirection_[4] = dirFace[permutation[2]];
    faceOrientation_[4] = true;

    //- find directions of other faces and thrie orientation
    const labelList& owner = mesh.owner();
    forAll(c, fI)
    {
        if( usedDirection[fI] )
            continue;

        const bool orientation = owner[c[fI]]==cellI_?false:true;

        if( !help::shareAnEdge(faces[c[fI]], faces[c[faceInDirection_[0]]]) )
        {
            //- face at k = nLayersK_
            faceInDirection_[1] = fI;
            faceOrientation_[1] = orientation;
        }
        else if
        (
            !help::shareAnEdge(faces[c[fI]], faces[c[faceInDirection_[2]]])
        )
        {
            //- face at j = nLayersJ_
            faceInDirection_[3] = fI;
            faceOrientation_[3] = orientation;
        }
        else if
        (
            !help::shareAnEdge(faces[c[fI]], faces[c[faceInDirection_[4]]])
        )
        {
            //- face at i = nLayersI_
            faceInDirection_[5] = fI;
            faceOrientation_[5] = orientation;
        }
    }

    # ifdef DEBUGLayer
    forAll(faceInDirection_, i)
        Pout << "Face in direction " << i
             << " is " << faces[c[faceInDirection_[i]]]
             << " orientation " << faceOrientation_[i] << endl;
    Pout << "nLayersI = " << nLayersI_
         << " nLayersJ = " << nLayersJ_
         << " nLayersK = " << nLayersK_ << endl;
    # endif
}

void refineBoundaryLayers::refineCornerHexCell::populateExistingFaces()
{
    const cell& c = bndLayers_.mesh_.cells()[cellI_];

    //- set the number of cells
    cellsFromCell_.setSize(nLayersI_ * nLayersJ_ * nLayersK_);
    forAll(cellsFromCell_, i)
        cellsFromCell_[i].clear();

    //- add new faces from existing faces into new cells
    forAll(faceInDirection_, dirI)
    {
        bndLayers_.storeFacesIntoCells
        (
            c[faceInDirection_[dirI]], faceOrientation_[dirI],
            dirI / 2, dirI % 2,
            nLayersI_, nLayersJ_, nLayersK_,
            cellsFromCell_
        );
    }

    # ifdef DEBUGLayer
    Pout << "cellsFromCell_ before new faces " << cellsFromCell_ << endl;
    //::exit(1);
    # endif
}

void refineBoundaryLayers::refineCornerHexCell::generateNewPoints()
{
    const cell& c = bndLayers_.mesh_.cells()[cellI_];

    //- allocate space for points generated inside the cell
    cellPoints_.setSize(nLayersI_+1);
    forAll(cellPoints_, i)
    {
        cellPoints_[i].setSize(nLayersJ_+1);

        forAll(cellPoints_[i], j)
        {
            cellPoints_[i][j].setSize(nLayersK_+1);
            cellPoints_[i][j] = -1;
        }
    }

    //- collect information about points generated on faces of the cell
    forAll(faceInDirection_, dirI)
    {
        bndLayers_.sortFacePoints
        (
            c[faceInDirection_[dirI]],
            facePoints_[dirI],
            faceOrientation_[dirI]
        );
    }

    # ifdef DEBUGLayer
    Pout << "Face points " << facePoints_ << endl;
    # endif

    //- fill in cellPoints at the boundary
    forAll(cellPoints_, i)
    {
        forAll(cellPoints_[i], j)
        {
            cellPoints_[i][j][0] = facePoints_[0][i][j];
            cellPoints_[i][j][nLayersK_] = facePoints_[1][i][j];
        }
    }

    forAll(cellPoints_, i)
    {
        forAll(cellPoints_[i][0], k)
        {
            cellPoints_[i][0][k] = facePoints_[2][k][i];
            cellPoints_[i][nLayersJ_][k] = facePoints_[3][k][i];
        }
    }

    forAll(cellPoints_[0], j)
    {
        forAll(cellPoints_[0][j], k)
        {
            cellPoints_[0][j][k] = facePoints_[4][j][k];
            cellPoints_[nLayersI_][j][k] = facePoints_[5][j][k];
        }
    }

    //- useful data for generating missing points
    const edgeLongList& splitEdges = bndLayers_.splitEdges_;
    const edge& seDirI = splitEdges[splitEdgeInDirection_[0]];
    const edge& seDirJ = splitEdges[splitEdgeInDirection_[1]];
    const edge& seDirK = splitEdges[splitEdgeInDirection_[2]];
    const VRWGraph& ptsAtEdge = bndLayers_.newVerticesForSplitEdge_;

    //- const references to vertices of the cell ordered in a local
    //- i, j, k coordinate system
    pointFieldPMG& points = bndLayers_.mesh_.points();
    const point v000 = points[seDirI.start()];
    const point v100 = points[seDirI.end()];
    const point v110 = points[facePoints_[0].lastElement().lastElement()];
    const point v010 = points[seDirJ.end()];
    const point v001 = points[seDirK.end()];
    const point v101 = points[facePoints_[1].lastElement()[0]];
    const point v111 = points[facePoints_[1].lastElement().lastElement()];
    const point v011 = points[facePoints_[1][0].lastElement()];

    for(label i=1;i<nLayersI_;++i)
    {
        const scalar uLen = seDirI.mag(points);
        const scalar u
        (
            uLen > VSMALL
            ? Foam::mag
              (
                  points[ptsAtEdge(splitEdgeInDirection_[0], i)] -
                  points[seDirI.start()]
              )/uLen
            : scalar(i)/scalar(nLayersI_)
        );

        for(label j=1;j<nLayersJ_;++j)
        {
            const scalar vLen = seDirJ.mag(points);
            const scalar v
            (
                vLen > VSMALL
                ? Foam::mag
                  (
                      points[ptsAtEdge(splitEdgeInDirection_[1], j)] -
                      points[seDirJ.start()]
                  )/vLen
                : scalar(j)/scalar(nLayersJ_)
            );

            for(label k=1;k<nLayersK_;++k)
            {
                const scalar wLen = seDirK.mag(points);
                const scalar w
                (
                    wLen > VSMALL
                    ? Foam::mag
                      (
                          points[ptsAtEdge(splitEdgeInDirection_[2], k)] -
                          points[seDirK.start()]
                      )/wLen
                    : scalar(k)/scalar(nLayersK_)
                );

                # ifdef DEBUGLayer
                Pout << "Generating point in corner cell local coordinates "
                     << "u = " << u << " v = " << v << " w = " << w << endl;
                # endif

                //- calculate coordinates of the new vertex
                const point newP =
                    (1.0 - u) * (1.0 - v) * (1.0 - w) * v000 +
                    u * (1.0 - v) * (1.0 - w) * v100 +
                    u * v * (1.0 - w) * v110 +
                    (1.0 - u) * v * (1.0 - w) * v010 +
                    (1.0 - u) * (1.0 - v) * w * v001 +
                    u * (1.0 - v) * w * v101 +
                    u * v * w * v111 +
                    (1.0 - u) * v * w * v011;

                # ifdef DEBUGLayer
                Pout << "New point " << points.size() << " in corner hex "
                    << "has coordinates " << newP << endl;
                # endif

                //- add the point to the mesh
                cellPoints_[i][j][k] = points.size();
                points.append(newP);
            }
        }
    }

    # ifdef DEBUGLayer
    Pout << "New cell points " << cellPoints_ << endl;
    //::exit(1);
    # endif
}

void refineBoundaryLayers::refineCornerHexCell::generateMissingFaces()
{
    //- generate face in direction i
    for(label i=1;i<nLayersI_;++i)
    {
        //- generate quad faces
        for(label j=0;j<nLayersJ_;++j)
        {
            for(label k=0;k<nLayersK_;++k)
            {
                //- skip generating last face because it might not be a quad
                if( (j == (nLayersJ_-1)) && (k == (nLayersK_-1)) )
                    continue;

                const label own
                (
                    k * nLayersI_ * nLayersJ_ +
                    j * nLayersI_ +
                    i - 1
                );
                const label nei = own + 1;

                FixedList<label, 4> mf;

                mf[0] = cellPoints_[i][j][k];
                mf[1] = cellPoints_[i][j+1][k];
                mf[2] = cellPoints_[i][j+1][k+1];
                mf[3] = cellPoints_[i][j][k+1];

                cellsFromCell_[own].append(mf);
                cellsFromCell_[nei].append(help::reverseFace(mf));
            }
        }

        //- generate faces which might not be a quads
        DynList<label> mf;

        mf.append(cellPoints_[i][nLayersJ_-1][nLayersK_-1]);

        //- this face might not be a quad
        //- add points fom the last face in direction j
        const DynList<DynList<label> >& f3 = facePoints_[3];
        for(label index=nLayersK_-1;index<f3.size()-1;++index)
            mf.append(f3[index][i]);

        //- add points from the last face in direction k
        const DynList<DynList<label> >& f1 = facePoints_[1];
        for(label index=f1[i].size()-1;index>=nLayersJ_-1;--index)
            mf.append(f1[i][index]);

        const label own
        (
            (nLayersK_-1) * nLayersI_ * nLayersJ_ +
            (nLayersJ_-1) * nLayersI_ +
            i - 1
        );

        const label nei = own + 1;

        # ifdef DEBUGLayer
        Pout << "Additional face in direction i = " << i
             << " j = " << (nLayersJ_-1)
             << " has owner " << own
             << " neighbour " << nei << " with nodes " << mf << endl;
        # endif

        cellsFromCell_[own].append(mf);
        cellsFromCell_[nei].append(help::reverseFace(mf));
    }

    //- generate faces in direction j
    for(label j=1;j<nLayersJ_;++j)
    {
        //- generate quad faces
        for(label i=0;i<nLayersI_;++i)
        {
            for(label k=0;k<nLayersK_;++k)
            {
                //- skip generating late face because it might not be a quad
                if( (i == (nLayersI_-1)) && (k == (nLayersK_-1)) )
                    continue;

                const label own
                (
                    k * nLayersI_ * nLayersJ_ +
                    (j-1) * nLayersI_ +
                    i
                );

                const label nei
                (
                    k * nLayersI_ * nLayersJ_ +
                    j * nLayersI_ +
                    i
                );

                FixedList<label, 4> mf;

                mf[0] = cellPoints_[i][j][k];
                mf[1] = cellPoints_[i][j][k+1];
                mf[2] = cellPoints_[i+1][j][k+1];
                mf[3] = cellPoints_[i+1][j][k];

                cellsFromCell_[own].append(mf);
                cellsFromCell_[nei].append(help::reverseFace(mf));
            }
        }

        //- generate a face which might not be a quad
        DynList<label> mf;

        mf.append(cellPoints_[nLayersI_-1][j][nLayersK_-1]);

        //- add points from the last face in direction k
        const DynList<DynList<label> >& fp1 = facePoints_[1];
        for(label index=nLayersI_-1;index<fp1.size()-1;++index)
            mf.append(fp1[index][j]);

        //- add points from the last face in direction i
        const DynList<DynList<label> >& fp5 = facePoints_[5];
        for(label index=fp5[j].size()-1;index>=nLayersK_-1;--index)
            mf.append(fp5[j][index]);

        const label own
        (
            (nLayersK_-1) * nLayersI_ * nLayersJ_ +
            (j-1) * nLayersI_ +
            (nLayersI_ - 1)
        );

        const label nei
        (
            (nLayersK_-1) * nLayersI_ * nLayersJ_ +
            j * nLayersI_ +
            (nLayersI_ - 1)
        );

        # ifdef DEBUGLayer
        Pout << "Additional face at i = " << (nLayersI_-1)
             << " j = " << j << " k = " << (nLayersK_-1)
             << " has owner " << own
             << " neighbour " << nei << " with nodes " << mf << endl;
        # endif

        cellsFromCell_[own].append(mf);
        cellsFromCell_[nei].append(help::reverseFace(mf));
    }

    //- generate faces in direction k
    for(label k=1;k<nLayersK_;++k)
    {
        //- generate quad faces
        for(label i=0;i<nLayersI_;++i)
        {
            for(label j=0;j<nLayersJ_;++j)
            {
                //- skip the last face because it might not be a quad
                if( (i == (nLayersI_-1)) && (j == (nLayersJ_-1)) )
                    continue;

                const label own
                (
                    (k-1) * nLayersI_ * nLayersJ_ +
                    j * nLayersI_ +
                    i
                );

                const label nei
                (
                    k * nLayersI_ * nLayersJ_ +
                    j * nLayersI_ +
                    i
                );

                FixedList<label, 4> mf;

                mf[0] = cellPoints_[i][j][k];
                mf[1] = cellPoints_[i+1][j][k];
                mf[2] = cellPoints_[i+1][j+1][k];
                mf[3] = cellPoints_[i][j+1][k];

                cellsFromCell_[own].append(mf);
                cellsFromCell_[nei].append(help::reverseFace(mf));
            }
        }

        //- generate a face which might not be a quad
        DynList<label> mf;

        mf.append(cellPoints_[nLayersI_-1][nLayersJ_-1][k]);

        //- this face might not be a quad
        //- add points from the last face in direction i
        const DynList<DynList<label> >& fp5 = facePoints_[5];
        for(label index=nLayersJ_-1;index<fp5.size()-1;++index)
            mf.append(fp5[index][k]);

        //- add points from the last face in direction j
        const DynList<DynList<label> >& fp3 = facePoints_[3];
        for(label index=fp3[k].size()-1;index>=nLayersI_-1;--index)
            mf.append(fp3[k][index]);

        const label own
        (
            (k-1) * nLayersI_ * nLayersJ_ +
            (nLayersJ_-1) * nLayersI_ +
            (nLayersI_ - 1)
        );

        const label nei
        (
            k * nLayersI_ * nLayersJ_ +
            (nLayersJ_-1) * nLayersI_ +
            (nLayersI_ - 1)
        );

        # ifdef DEBUGLayer
        Pout << "Additional face at position i = " << (nLayersI_-1)
             << " j = " << (nLayersJ_-1) << " k = " << k
             << " has owner " << own
             << " neighbour " << nei << " with nodes " << mf << endl;
        # endif

        cellsFromCell_[own].append(mf);
        cellsFromCell_[nei].append(help::reverseFace(mf));
    }

    # ifdef DEBUGLayer
    Pout << "Generated cells " << cellsFromCell_ << endl;

    forAll(cellsFromCell_, cI)
    {
        const DynList<DynList<label, 4>, 6>& cellFaces = cellsFromCell_[cI];

        DynList<edge, 12> edges;
        DynList<label, 12> nAppearances;

        forAll(cellFaces, fI)
        {
            const DynList<label, 4>& f = cellFaces[fI];

            forAll(f, eI)
            {
                const edge e(f[eI], f.fcElement(eI));

                const label pos = edges.containsAtPosition(e);

                if( pos < 0 )
                {
                    edges.append(e);
                    nAppearances.append(1);
                }
                else
                {
                    ++nAppearances[pos];
                }
            }
        }

        forAll(nAppearances, eI)
            if( nAppearances[eI] != 2 )
            {
                Pout << "Edge hex cell " << cI << " edge " << edges[eI]
                    << " is present " << nAppearances[eI] << " times!" << endl;
                abort(FatalError);
            }
    }

    //::exit(1);
    # endif
}

refineBoundaryLayers::refineCornerHexCell::refineCornerHexCell
(
    const label cellI,
    const refineBoundaryLayers& ref
)
:
    cellI_(cellI),
    nLayersI_(),
    nLayersJ_(),
    nLayersK_(),
    splitEdgeInDirection_(),
    cellsFromCell_(),
    bndLayers_(ref),
    faceInDirection_(),
    faceOrientation_(),
    facePoints_(),
    cellPoints_()
{
    determineFacesInDirections();

    populateExistingFaces();

    generateNewPoints();

    generateMissingFaces();
}

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

void refineBoundaryLayers::generateNewCells()
{
    scopeTimer timer_("refineBoundaryLayers::generateNewCells");
    sectionTimer part_;
    part_.next("new cells: counting (start)");

    labelList nCellsFromCell(mesh_.cells().size(), 1);
    labelList refType(mesh_.cells().size(), 0);
    labelList cellToBfI(mesh_.cells().size(), -1);

    // CFMitch zero-layer accounting diagnostics.
    //
    // A zero-layer boundary face is an inactive/terminated BL direction.
    // It must not delete the owning parent from the cell-count predictor.
    boolList zeroLayerParent(mesh_.cells().size(), false);
    label nZeroLayerOwnerHits = 0;
    label nZeroLayerParentsTouched = 0;
    label nZeroLayerFactorsClamped = 0;

    const meshSurfaceEngine& mse = surfaceEngine();
    const labelList& faceOwners = mse.faceOwners();
    const labelList& childSweepFacePatch =
        mse.boundaryFacePatches();

    // Owning copy survives deleteDemandDrivenData(msePtr_) and lets the
    // exact-volume birth audit recover the source BL patch afterwards.
    const labelList exactVolumeFacePatch(childSweepFacePatch);

    const PtrList<boundaryPatch>& childSweepBoundaries =
        mesh_.boundaries();

    part_.next("new cells: counting");
    //- calculate the number new cells generated from a cell
    forAll(faceOwners, bfI)
    {
        const label cellI = faceOwners[bfI];

        const label faceLayers =
            nLayersAtBndFace_[bfI];

        if( faceLayers == 0 )
        {
            ++nZeroLayerOwnerHits;

            if( !zeroLayerParent[cellI] )
            {
                zeroLayerParent[cellI] = true;
                ++nZeroLayerParentsTouched;
            }
        }

        // nCellsFromCell is a multiplicative child-count predictor.
        //
        // A zero-layer face means "no BL subdivision in this direction";
        // it does NOT mean that the owning parent cell disappears.
        //
        // Using zero here makes nNewCells subtract one from allocation while
        // refType still preserves/refines the parent.  That under-allocates
        // cells and lets appended children write beyond cells.size().
        const label cellCountFactor =
            Foam::max(faceLayers, label(1));

        if( faceLayers == 0 )
            ++nZeroLayerFactorsClamped;

        nCellsFromCell[cellI] *= cellCountFactor;

        if( faceLayers > 1 )
        {
            ++refType[cellI];
            if( cellToBfI[cellI] < 0 )
                cellToBfI[cellI] = bfI;
        }
    }

    //- add cells which shall be refined in a subset
    if( cellSubsetName_ != "" )
    {
        label subsetI = mesh_.cellSubsetIndex(cellSubsetName_);
        if( subsetI >= 0 )
            Warning << "The subset with name " << cellSubsetName_
                    << " already exists. Skipping generation of a new subset"
                    << endl;

        subsetI = mesh_.addCellSubset(cellSubsetName_);

        forAll(nCellsFromCell, cI)
            if( nCellsFromCell[cI] > 1 )
                mesh_.addCellToSubset(subsetI, cI);
    }

    label nZeroLayerParentType0 = 0;
    label nZeroLayerParentType1 = 0;
    label nZeroLayerParentType2 = 0;
    label nZeroLayerParentType3Plus = 0;
    label nCellCountBelowOne = 0;

    forAll(zeroLayerParent, cellI)
    {
        if( zeroLayerParent[cellI] )
        {
            if( refType[cellI] == 0 )
                ++nZeroLayerParentType0;
            else if( refType[cellI] == 1 )
                ++nZeroLayerParentType1;
            else if( refType[cellI] == 2 )
                ++nZeroLayerParentType2;
            else
                ++nZeroLayerParentType3Plus;
        }

        if( nCellsFromCell[cellI] < 1 )
            ++nCellCountBelowOne;
    }

    //- check the number of cells which will be generated
    label nNewCells(0);
    forAll(nCellsFromCell, cellI)
        nNewCells += (nCellsFromCell[cellI] - 1);

    Info
        << "CFMITCH ZERO-LAYER ACCOUNTING:"
        << " ownerHits=" << nZeroLayerOwnerHits
        << " parentCells=" << nZeroLayerParentsTouched
        << " factorsClamped=" << nZeroLayerFactorsClamped
        << " parentType0=" << nZeroLayerParentType0
        << " parentType1=" << nZeroLayerParentType1
        << " parentType2=" << nZeroLayerParentType2
        << " parentType3Plus=" << nZeroLayerParentType3Plus
        << " countBelowOne=" << nCellCountBelowOne
        << " predictedNewCells=" << nNewCells
        << " predictedTotalCells="
        << label(mesh_.cells().size()+nNewCells)
        << endl;

    if( nCellCountBelowOne )
    {
        refinementValid_ = false;

        FatalErrorIn("void refineBoundaryLayers::generateNewCells()")
            << "CFMITCH zero-layer accounting failure: "
            << nCellCountBelowOne
            << " parent cells have predicted replacement count < 1"
            << exit(FatalError);
    }

    # ifdef DEBUGLayer
    forAll(nCellsFromCell, cellI)
    {
        Pout << "\nCell " << cellI << endl;
        Pout << "nCellsFromCell " << nCellsFromCell[cellI] << endl;
        Pout << "Ref type " << refType[cellI] << endl;
    }
    #  endif

    const label totalNumNewCells = returnReduce(nNewCells, sumOp<label>());
    Info << "Number of newly generated cells " << totalNumNewCells << endl;

    //- create mesh modifier
    polyMeshGenModifier meshModifier(mesh_);
    faceListPMG& faces = meshModifier.facesAccess();

    const label numFacesBefore = newFaces_.size();

    //- set the number of cells to the new value
    cellListPMG& cells = meshModifier.cellsAccess();
    label nCells = cells.size();
    cells.setSize(nCells+nNewCells);

    part_.next("new cells: lists");
    // Exact-volume provenance.
    //
    // A refined parent's local child zero may reuse the original cell label,
    // while later children receive new labels.  Preserve the mapping now so
    // it remains available after newCellsFromCell is discarded and faces
    // are relabelled.
    labelList exactVolumeParent(cells.size(), -1);
    labelList exactVolumeLocalChild(cells.size(), -1);
    labelList exactVolumeRefType(cells.size(), -1);

    // BL_CHILD_SWEEP_AUDIT
    //
    // Diagnostic only.
    //
    // For triangular type-1 prism parents, inspect the exact six points
    // used by every discrete child interval.  Unlike the earlier coarse
    // contact-sweep test, this uses the independently generated
    // newVerticesForSplitEdge_ rows consumed by generateNewCellsPrism().
    //
    // A child is bad if its complete linear-wedge Jacobian is singular
    // somewhere, or if its orientation differs from the full parent sweep.
    label nChildSweepBadPrinted = 0;
    struct sweepCounts
    {
        label parents=0, children=0, bad=0, unsafe=0, skipped=0;
    } swept;

    auto childSweepState =
    [&]
    (
        const point& B0,
        const point& B1,
        const point& B2,
        const point& T0,
        const point& T1,
        const point& T2,
        scalar& normalizedMargin
    ) -> label
    {
        const vector H0 = T0 - B0;
        const vector H1 = T1 - B1;
        const vector H2 = T2 - B2;

        const vector A0 = B1 - B0;
        const vector Bv0 = B2 - B0;

        const vector dA = H1 - H0;
        const vector dB = H2 - H0;

        scalar L = scalar(0);

        L = Foam::max(L, mag(B1-B0));
        L = Foam::max(L, mag(B2-B0));
        L = Foam::max(L, mag(B2-B1));

        L = Foam::max(L, mag(T1-T0));
        L = Foam::max(L, mag(T2-T0));
        L = Foam::max(L, mag(T2-T1));

        L = Foam::max(L, mag(H0));
        L = Foam::max(L, mag(H1));
        L = Foam::max(L, mag(H2));

        if( L <= VSMALL )
        {
            normalizedMargin = scalar(0);
            return 0;
        }

        const scalar L3 = L*L*L;

        // Numerical-zero tolerance only, not a quality criterion.
        const scalar tol =
            scalar(1e-12)*L3 + VSMALL;

        scalar globalMin = GREAT;
        scalar globalMax = -GREAT;

        vector H[3];
        H[0] = H0;
        H[1] = H1;
        H[2] = H2;

        for(label k=0; k<3; ++k)
        {
            const scalar c0 =
                (A0 ^ Bv0) & H[k];

            const scalar c1 =
                ((dA ^ Bv0) + (A0 ^ dB)) & H[k];

            const scalar c2 =
                (dA ^ dB) & H[k];

            auto sample =
            [&](const scalar t)
            {
                const scalar q =
                    c0 + c1*t + c2*t*t;

                globalMin =
                    Foam::min(globalMin, q);

                globalMax =
                    Foam::max(globalMax, q);
            };

            sample(scalar(0));
            sample(scalar(1));

            if( mag(c2) > VSMALL )
            {
                const scalar tStar =
                    -c1/(scalar(2)*c2);

                if
                (
                    tStar > scalar(0)
                 && tStar < scalar(1)
                )
                    sample(tStar);
            }
        }

        if( globalMin > tol )
        {
            normalizedMargin = globalMin/L3;
            return 1;
        }

        if( globalMax < -tol )
        {
            normalizedMargin = -globalMax/L3;
            return -1;
        }

        normalizedMargin = scalar(0);
        return 0;
    };


    auto auditExactPrismChildren =
    [&]
    (
        const label parentCellI,
        sweepCounts& swept,
        const bool print
    )
    {
        if
        (
            parentCellI < 0
         || parentCellI >= label(cells.size())
        )
        {
            ++swept.skipped;
            return;
        }

        const cell& ac = cells[parentCellI];

        const label startBoundary =
            mesh_.boundaries()[0].patchStart();

        label nLayers = 1;
        label baseFace = -1;

        forAll(ac, fI)
        {
            const label bfI =
                ac[fI] - startBoundary;

            if
            (
                bfI < 0
             || bfI >= label(nLayersAtBndFace_.size())
            )
                continue;

            if( nLayersAtBndFace_[bfI] < 2 )
                continue;

            nLayers =
                nLayersAtBndFace_[bfI];

            baseFace = fI;
        }

        if
        (
            baseFace < 0
         || nLayers < 2
        )
        {
            ++swept.skipped;
            return;
        }

        label otherBaseFace = -1;

        forAll(ac, fI)
        {
            if( fI == baseFace )
                continue;

            if
            (
                facesFromFace_.sizeOfRow(ac[fI]) == 1
            )
                otherBaseFace = fI;
        }

        if( otherBaseFace < 0 )
        {
            ++swept.skipped;
            return;
        }

        const face& bf =
            faces[ac[baseFace]];

        const face& obf =
            faces[ac[otherBaseFace]];

        // This first audit targets the triangular-prism/wedge population,
        // including the known surviving deep-BL failure.  Polygonal type-1
        // parents remain untouched and are counted as skipped.
        if( bf.size() != 3 )
        {
            ++swept.skipped;
            return;
        }

        label seI[3];
        seI[0] = -1;
        seI[1] = -1;
        seI[2] = -1;

        for(label pI=0; pI<3; ++pI)
        {
            const label pointI = bf[pI];

            if
            (
                pointI < 0
             || pointI >= label(splitEdgesAtPoint_.size())
            )
            {
                ++swept.skipped;
                return;
            }

            if
            (
                splitEdgesAtPoint_.sizeOfRow(pointI) == 1
            )
            {
                seI[pI] =
                    splitEdgesAtPoint_(pointI, 0);
            }
            else
            {
                forAllRow
                (
                    splitEdgesAtPoint_,
                    pointI,
                    sepI
                )
                {
                    const label seJ =
                        splitEdgesAtPoint_(pointI, sepI);

                    if
                    (
                        seJ < 0
                     || seJ >= label(splitEdges_.size())
                    )
                        continue;

                    const edge& se =
                        splitEdges_[seJ];

                    if
                    (
                        obf.which(se.end()) >= 0
                     || obf.which(se.start()) >= 0
                    )
                    {
                        seI[pI] = seJ;
                        break;
                    }
                }
            }

            if
            (
                seI[pI] < 0
             || seI[pI] >= label(splitEdges_.size())
             || newVerticesForSplitEdge_.sizeOfRow
                (
                    seI[pI]
                ) <= nLayers
            )
            {
                ++swept.skipped;
                return;
            }
        }

        const pointFieldPMG& auditPoints =
            mesh_.points();

        // Local provenance for the targeted forensic dump.
        // Keep this independent of the later child-sweep provenance block.
        const label badParentDumpBfI =
            ac[baseFace] - startBoundary;

        label badParentDumpPatchI = -1;

        if
        (
            badParentDumpBfI >= 0
         && badParentDumpBfI < label(childSweepFacePatch.size())
        )
            badParentDumpPatchI =
                childSweepFacePatch[badParentDumpBfI];

        word badParentDumpPatchName("?");

        if
        (
            badParentDumpPatchI >= 0
         && badParentDumpPatchI < label(childSweepBoundaries.size())
        )
            badParentDumpPatchName =
                childSweepBoundaries[badParentDumpPatchI].patchName();

        // Temporary forensic dump for the exact Q1 birth parent.
        // Diagnostic only; remove after the mechanism is established.


        auto splitPoint =
        [&]
        (
            const label edgeSlot,
            const label rowI
        ) -> const point&
        {
            const label pI =
                newVerticesForSplitEdge_
                (
                    seI[edgeSlot],
                    rowI
                );

            return auditPoints[pI];
        };


        // Full parent sweep using the same three split edges.
        scalar parentMargin = scalar(0);

        const label parentState =
            childSweepState
            (
                splitPoint(0, 0),
                splitPoint(1, 0),
                splitPoint(2, 0),

                splitPoint(0, nLayers),
                splitPoint(1, nLayers),
                splitPoint(2, nLayers),

                parentMargin
            );

        ++swept.parents;

        const label baseBfI =
            ac[baseFace] - startBoundary;

        label patchI = -1;

        if
        (
            baseBfI >= 0
         && baseBfI < label(childSweepFacePatch.size())
        )
            patchI =
                childSweepFacePatch[baseBfI];

        word patchName("?");

        if
        (
            patchI >= 0
         && patchI < label(childSweepBoundaries.size())
        )
            patchName =
                childSweepBoundaries[patchI].patchName();

        if( parentState == 0 )
        {
            ++swept.unsafe;

            if( print && nChildSweepBadPrinted < 20 )
            {
                ++nChildSweepBadPrinted;

                DiagInfo
                    << "BL_CHILD_SWEEP_PARENT_UNSAFE"
                    << " parentCell=" << parentCellI
                    << " bfI=" << baseBfI
                    << " patch=" << patchName
                    << " nLayers=" << nLayers
                    << " parentMargin="
                    << parentMargin
                    << " splitEdges=("
                    << seI[0] << " "
                    << seI[1] << " "
                    << seI[2] << ")"
                    << endl;
            }

            return;
        }


        auto edgeFraction =
        [&]
        (
            const label edgeSlot,
            const label rowI
        ) -> scalar
        {
            const label splitEdgeI =
                seI[edgeSlot];

            const edge& se =
                splitEdges_[splitEdgeI];

            const vector ev =
                auditPoints[se.end()]
              - auditPoints[se.start()];

            const scalar ev2 = ev & ev;

            if( ev2 <= VSMALL )
                return scalar(0);

            const label pI =
                newVerticesForSplitEdge_
                (
                    splitEdgeI,
                    rowI
                );

            return
                (
                    (
                        auditPoints[pI]
                      - auditPoints[se.start()]
                    )
                  & ev
                ) / ev2;
        };


        for
        (
            label layerI=0;
            layerI<nLayers;
            ++layerI
        )
        {
            scalar childMargin = scalar(0);

            const label childState =
                childSweepState
                (
                    splitPoint(0, layerI),
                    splitPoint(1, layerI),
                    splitPoint(2, layerI),

                    splitPoint(0, layerI+1),
                    splitPoint(1, layerI+1),
                    splitPoint(2, layerI+1),

                    childMargin
                );

            ++swept.children;

            if( childState == parentState )
                continue;

            ++swept.bad;

            const scalar l0 =
                edgeFraction(0, layerI);
            const scalar l1 =
                edgeFraction(1, layerI);
            const scalar l2 =
                edgeFraction(2, layerI);

            const scalar u0 =
                edgeFraction(0, layerI+1);
            const scalar u1 =
                edgeFraction(1, layerI+1);
            const scalar u2 =
                edgeFraction(2, layerI+1);

            const scalar lowerMin =
                Foam::min(l0, Foam::min(l1, l2));

            const scalar lowerMax =
                Foam::max(l0, Foam::max(l1, l2));

            const scalar upperMin =
                Foam::min(u0, Foam::min(u1, u2));

            const scalar upperMax =
                Foam::max(u0, Foam::max(u1, u2));

            if( print && nChildSweepBadPrinted < 20 )
            {
                ++nChildSweepBadPrinted;

                Info
                    << "BL_CHILD_SWEEP_BAD"
                    << " parentCell=" << parentCellI
                    << " bfI=" << baseBfI
                    << " patch=" << patchName
                    << " nLayers=" << nLayers
                    << " layerInterval="
                    << layerI << "->" << layerI+1
                    << " localChild="
                    << nLayers-1-layerI
                    << " parentState="
                    << parentState
                    << " childState="
                    << childState
                    << " parentMargin="
                    << parentMargin
                    << " childMargin="
                    << childMargin
                    << " splitEdges=("
                    << seI[0] << " "
                    << seI[1] << " "
                    << seI[2] << ")"
                    << " lowerT=("
                    << l0 << " "
                    << l1 << " "
                    << l2 << ")"
                    << " upperT=("
                    << u0 << " "
                    << u1 << " "
                    << u2 << ")"
                    << " lowerSpread="
                    << lowerMax-lowerMin
                    << " upperSpread="
                    << upperMax-upperMin
                    << endl;
            }
        }
    };


    // REFINE_CHILD_CLOSURE_AUDIT
    // Diagnostic only.  Check generated child shells before face-label
    // consolidation/reconstruction can alter their connectivity.
    label nGeneratedChildrenChecked = 0;
    label nGeneratedChildrenBad = 0;
    label nGeneratedBadType1 = 0;
    label nGeneratedBadType2 = 0;
    label nGeneratedBadType3 = 0;
    label nGeneratedBadEdges = 0;
    label nGeneratedMalformedFaces = 0;

    cellEdgeUse<label> edgeUse;

    //- the cells with an edge that is not in two of their faces, or with a face that is none; the points
    //  of a face: n = sizeOf(faceI), pointOf(faceI, i)
    auto openCells =
    [&](const label nFaces, const auto& sizeOf, const auto& pointOf) -> std::vector<label>
    {
        std::vector<label> open;
        gatherInOrder<label>(cells.size(), open, [&](const label cellI, std::vector<label>& mine)
        {
            static thread_local cellEdgeUse<label> use;
            use.clear();
            bool good = true;
            const cell& c = cells[cellI];
            for(label cfI=0; good && cfI<c.size(); ++cfI)
            {
                const label faceI = c[cfI];
                const label nPts = faceI >= 0 && faceI < nFaces ? label(sizeOf(faceI)) : 0;
                good = nPts > 2;
                for(label pI=0; good && pI<nPts; ++pI)
                {
                    const label a = pointOf(faceI, pI), b = pointOf(faceI, (pI+1)%nPts);
                    good = a != b;
                    use.add(a, b);
                }
            }
            if( good ) use.forEach([&](const auto&, const label uses) { if( uses != 2 ) good = false; });
            if( !good ) mine.push_back(cellI);
        });
        return open;
    };

    auto auditGeneratedChild =
    [&]
    (
        const auto& childFaces,
        const label parentCellI,
        const label localChildI,
        const label childRefType
    ) -> bool
    {
        ++nGeneratedChildrenChecked;

        edgeUse.clear();

        bool bad = false;
        label badEdgesThisChild = 0;
        label malformedThisChild = 0;

        forAll(childFaces, fI)
        {
            const auto& f = childFaces[fI];

            if( f.size() < 3 )
            {
                bad = true;
                ++malformedThisChild;
                continue;
            }

            forAll(f, pI)
            {
                const label a = f[pI];
                const label b = f[(pI+1)%f.size()];

                if( a == b )
                    bad = true;

                edgeUse.add(a, b);
            }
        }

        edgeUse.forEach([&](const auto&, const label uses)
        {
            if( uses != 2 )
            {
                bad = true;
                ++badEdgesThisChild;
            }
        });

        if( bad )
        {
            ++nGeneratedChildrenBad;
            nGeneratedBadEdges += badEdgesThisChild;
            nGeneratedMalformedFaces += malformedThisChild;

            if( childRefType == 1 )
                ++nGeneratedBadType1;
            else if( childRefType == 2 )
                ++nGeneratedBadType2;
            else if( childRefType == 3 )
                ++nGeneratedBadType3;

            if( nGeneratedChildrenBad <= 50 )
            {
                Info << "REFINE_CHILD_CLOSURE_BAD"
                     << " parent=" << parentCellI
                     << " childLocal=" << localChildI
                     << " refType=" << childRefType
                     << " nFaces=" << childFaces.size()
                     << " badEdges=" << badEdgesThisChild
                     << " malformedFaces=" << malformedThisChild
                     << endl;
            }
        }

        return !bad;
    };

    part_.next("new cells: front optimizer");
    // ==================================================================
    // CFMITCH V2.9a PROSPECTIVE FRONT OPTIMIZER
    //
    // Birth-time quality control for type-1 BL refinement.
    //
    // IMPORTANT:
    //
    //   * splitEdges_[seI].start() and .end() remain FIXED.
    //   * Only newly-created interior split-row points move.
    //   * This runs after generateNewFaces(), so prospective child topology
    //     is available, but before generateNewCells() commits those children.
    //
    // The objective differs fundamentally from the post-construction V1C/
    // V1D repair:
    //
    //   - zero negative prospective cells is mandatory;
    //   - fewer bad prospective pyramids wins;
    //   - at equal bad-pyramid count, a better worst pyramid margin wins.
    //
    // A seed transaction is rejected if its moved generated points touch
    // a refType-2/3 parent.  Those junction/intersection topologies require
    // their own prospective evaluator and are deliberately fail-closed here.
    // ==================================================================
    {
        pointFieldPMG& v29Points =
            mesh_.points();

        const labelList& v29Owner =
            mesh_.owner();

        const labelList& v29Neighbour =
            mesh_.neighbour();

        const label v29StartBoundary =
            mesh_.boundaries()[0].patchStart();


        // The ordinary type-1 path also runs when the optional front
        // census is disabled. Screen the actual oriented children here.
        // Only additional face-driven trials need a shared-face index.
        struct FrontClearance
        {
            using Key=std::vector<label>;
            std::map<Key,point> previous;
            std::set<Key> bad;
            std::vector<scalar> volumes;
        };
        struct V29Score
        {
            label invalid;
            label negative;
            label badPyr;
            bool screen=false, folded=false;
            FrontClearance* front=nullptr;

            scalar negMag;
            scalar minPyr;
            scalar minPositiveVol;

            V29Score()
            :
                invalid(0),
                negative(0),
                badPyr(0),
                negMag(0),
                minPyr(GREAT),
                minPositiveVol(GREAT)
            {}
        };


        // --------------------------------------------------------------
        // OpenFOAM-parity polygon face centre and area, but operating on
        // temporary DynList faces rather than committed mesh faces.
        // --------------------------------------------------------------

        // Prospective columns can share split-edge points. Virtual line
        // searches in the parallel census must never edit the live field.
        // All geometric tests within one trial use this same local overlay.
        using TrialRow = std::map<label,point>;
        struct PointView
        {
            const pointFieldPMG& live;
            const TrialRow* trial;
            const point& operator[](label i) const
            {
                if( trial )
                {
                    const auto it=trial->find(i);
                    if( it!=trial->end() ) return it->second;
                }
                return live[i];
            }
        };

        // The moved points of the trial a thread is at; none: the mesh as it is.
        std::vector<const TrialRow*> rowsMoved(threadBudget::requested(), nullptr);
        auto pointNow = [&](const label pointI) -> const point&
        {
            # ifdef USE_OMP
            const TrialRow* const moved = rowsMoved[omp_get_thread_num()];
            # else
            const TrialRow* const moved = rowsMoved[0];
            # endif
            return PointView{v29Points, moved}[pointI];
        };

        auto v29FaceCentreArea =
        [&]
        (
            const auto& f,
            vector& fCtr,
            vector& fArea,
            const TrialRow* trial=nullptr
        ) -> bool
        {
            # ifdef USE_OMP
                const TrialRow* const moved = rowsMoved[omp_get_thread_num()];
                # else
                const TrialRow* const moved = rowsMoved[0];
                # endif
                const PointView coords{v29Points, trial ? trial : moved};
            const label nFp =
                f.size();

            if( nFp < 3 )
                return false;

            if( nFp == 3 )
            {
                const point& p0 =
                    coords[f[0]];

                const point& p1 =
                    coords[f[1]];

                const point& p2 =
                    coords[f[2]];

                fArea =
                    scalar(0.5)
                   *((p1-p0)^(p2-p0));

                fCtr =
                    (scalar(1)/scalar(3))
                   *(p0+p1+p2);

                return
                    (
                        !help::isnan(fCtr)
                     && !help::isinf(fCtr)
                     && !help::isnan(fArea)
                     && !help::isinf(fArea)
                    );
            }

            point pAvg(vector::zero);

            for(label fpI=0; fpI<nFp; ++fpI)
                pAvg += coords[f[fpI]];

            pAvg /= scalar(nFp);

            vector sumA(vector::zero);

            for(label fpI=0; fpI<nFp; ++fpI)
            {
                const label nextI =
                    (fpI+1)%nFp;

                const point& fp =
                    coords[f[fpI]];

                const point& fpNext =
                    coords[f[nextI]];

                sumA +=
                    (fpNext-fp)^(pAvg-fp);
            }

            const scalar magSumA =
                mag(sumA);

            if( magSumA <= VSMALL )
                return false;

            const vector sumAHat =
                sumA/(magSumA + VSMALL);

            scalar sumAn =
                scalar(0);

            vector sumAnc(vector::zero);

            for(label fpI=0; fpI<nFp; ++fpI)
            {
                const label nextI =
                    (fpI+1)%nFp;

                const point& fp =
                    coords[f[fpI]];

                const point& fpNext =
                    coords[f[nextI]];

                const vector a =
                    (fpNext-fp)^(pAvg-fp);

                const vector c =
                    fp + fpNext + pAvg;

                const scalar an =
                    a & sumAHat;

                sumAn += an;
                sumAnc += an*c;
            }

            fArea =
                scalar(0.5)*sumA;

            if( sumAn > VSMALL )
            {
                fCtr =
                    (scalar(1)/scalar(3))
                   *sumAnc/sumAn;
            }
            else
            {
                fCtr = pAvg;
            }

            return
                (
                    !help::isnan(fCtr)
                 && !help::isinf(fCtr)
                 && !help::isnan(fArea)
                 && !help::isinf(fArea)
                );
        };


        // --------------------------------------------------------------
        // Prospective cell quality.
        //
        // childFaces are face POINT LABELS, already oriented relative to
        // the prospective cell by generateNewCellsPrism() or by the type-0
        // builder below.
        //
        // The centre calculation mirrors primitiveMesh:
        //
        //       cEst = average(face centres)
        //       pyr3 = Sf & (Cf-cEst)
        //       C = sum(pyr3*(.75Cf+.25cEst))/sum(pyr3)
        //
        // A positive outward-oriented face pyramid has:
        //
        //       Sf & (Cf-C) > 0
        //
        // so this directly provides the checkMesh-facing pyramid margin.
        // --------------------------------------------------------------

        auto v29EvaluateChild =
        [&]
        (
            const auto& childFaces,
            V29Score& score,
            point* centre=nullptr,
            const label shared=-1,
            const point* across=nullptr
        ) -> bool
        {
            const label nCf =
                childFaces.size();

            if( nCf < 4 )
            {
                ++score.invalid;
                return false;
            }

            List<vector> faceCtr(nCf);
            List<vector> faceArea(nCf);

            point cEst(vector::zero);

            for(label cfI=0; cfI<nCf; ++cfI)
            {
                if
                (
                    !v29FaceCentreArea
                    (
                        childFaces[cfI],
                        faceCtr[cfI],
                        faceArea[cfI]
                    )
                )
                {
                    ++score.invalid;
                    return false;
                }

                cEst += faceCtr[cfI];
            }

            cEst /= scalar(nCf);

            // ------------------------------------------------------
            // TOPOLOGICALLY ORIENTED prospective cell evaluation.
            //
            // childFaces MUST already be oriented outward relative to THIS
            // prospective cell.  Orientation is never inferred from the
            // candidate geometry here.
            //
            // For type-1 cells v29BuildOrientedType1Children() below fixes
            // the two cross-layer faces using layer topology while retaining
            // generateNewCellsPrism()'s exact lateral polygons.
            //
            // For type-0 cells v29BuildType0Cell() already reverses every
            // derived source face according to the original owner relation.
            //
            // With cell-local outward faces, this is directly equivalent to
            // primitiveMesh::makeCellCentresAndVols() after applying the
            // owner/neighbour sign for the cell.
            // ------------------------------------------------------

            vector weightedCentre(vector::zero);
            scalar vol3 = scalar(0);

            for(label cfI=0; cfI<nCf; ++cfI)
            {
                const scalar pyr3 =
                    faceArea[cfI]
                  & (
                        faceCtr[cfI]
                       -cEst
                    );

                const vector pc =
                    scalar(0.75)*faceCtr[cfI]
                  + scalar(0.25)*cEst;

                weightedCentre +=
                    pyr3*pc;

                vol3 += pyr3;
            }

            point cellCtr(cEst);

            if( Foam::mag(vol3) > VSMALL )
                cellCtr = weightedCentre/vol3;

            if
            (
                help::isnan(cellCtr)
             || help::isinf(cellCtr)
            )
            {
                ++score.invalid;
                return false;
            }

            const scalar cellVol =
                vol3/scalar(3);

            if( cellVol <= scalar(0) )
            {
                ++score.negative;

                score.negMag +=
                    Foam::mag(cellVol);
            }
            else
            {
                score.minPositiveVol =
                    Foam::min
                    (
                        score.minPositiveVol,
                        cellVol
                    );
            }


            if( centre ) *centre=cellCtr;
            if( score.front ) score.front->volumes.push_back(cellVol);
            // With outward cell-local orientation:
            //
            //     Sf & (Cf-C) / 3
            //
            // is the positive pyramid margin.  This is equivalent to
            // -pyramidPointFaceRef(...).mag() for an OpenFOAM owner cell.
            for(label cfI=0; cfI<nCf; ++cfI)
            {
                const scalar pyrMargin =
                    (
                        faceArea[cfI]
                      & (
                            faceCtr[cfI]
                           -cellCtr
                        )
                    )
                   /scalar(3);

                score.minPyr =
                    Foam::min
                    (
                        score.minPyr,
                        pyrMargin
                    );

                if( pyrMargin < -SMALL )
                    ++score.badPyr;

                if( score.screen || score.front )
                {
                    const auto& side=childFaces[cfI];
                    const point* other=cfI==shared ? across : nullptr;
                    FrontClearance::Key key;
                    if( score.front )
                    {
                        forAll(side,vi) key.push_back(side[vi]);
                        std::sort(key.begin(),key.end());
                        const auto slot=score.front->previous.emplace(key,cellCtr);
                        if( !slot.second ) other=&slot.first->second;
                    }
                    if( !localRepair::clearAtCentres
                        (
                            side.size(),[&](label i) -> const point& { return pointNow(side[i]); },
                            faceCtr[cfI],cellCtr,other,1e-7*Foam::sqrt(mag(faceArea[cfI]))
                        ) )
                    {
                        score.folded=true;
                        if( score.front ) score.front->bad.insert(key);
                    }
                }
            }

            return true;
        };


        // --------------------------------------------------------------
        // Exact split-edge set used by a type-1 parent.
        //
        // This deliberately mirrors generateNewCellsPrism().
        // --------------------------------------------------------------

        auto v29Type1Edges =
        [&]
        (
            const label parentCellI,
            DynList<label, 16>& parentEdges
        ) -> bool
        {
            parentEdges.clear();

            if
            (
                parentCellI < 0
             || parentCellI >= nCells
             || refType[parentCellI] != 1
            )
                return false;

            const cell& ac =
                cells[parentCellI];

            label baseFace = -1;
            label nLayers = 1;

            forAll(ac, fI)
            {
                const label bfI =
                    ac[fI] - v29StartBoundary;

                if
                (
                    bfI < 0
                 || bfI >= label(nLayersAtBndFace_.size())
                )
                    continue;

                if( nLayersAtBndFace_[bfI] < 2 )
                    continue;

                nLayers =
                    nLayersAtBndFace_[bfI];

                baseFace = fI;
            }

            if
            (
                baseFace < 0
             || nLayers < 2
            )
                return false;

            label otherBaseFace = -1;

            forAll(ac, fI)
            {
                if( fI == baseFace )
                    continue;

                if
                (
                    facesFromFace_.sizeOfRow
                    (
                        ac[fI]
                    ) == 1
                )
                    otherBaseFace = fI;
            }

            if( otherBaseFace < 0 )
                return false;

            const face& bf =
                faces[ac[baseFace]];

            const face& obf =
                faces[ac[otherBaseFace]];

            if( bf.size() < 3 )
                return false;

            forAll(bf, pI)
            {
                const label pointI =
                    bf[pI];

                if
                (
                    pointI < 0
                 || pointI >=
                    label(splitEdgesAtPoint_.size())
                )
                    return false;

                label seI = -1;

                if
                (
                    splitEdgesAtPoint_.
                        sizeOfRow(pointI) == 1
                )
                {
                    seI =
                        splitEdgesAtPoint_
                        (
                            pointI,
                            0
                        );
                }
                else
                {
                    forAllRow
                    (
                        splitEdgesAtPoint_,
                        pointI,
                        sepI
                    )
                    {
                        const label seJ =
                            splitEdgesAtPoint_
                            (
                                pointI,
                                sepI
                            );

                        if
                        (
                            seJ < 0
                         || seJ >= label(splitEdges_.size())
                        )
                            continue;

                        const edge& se =
                            splitEdges_[seJ];

                        if
                        (
                            obf.which(se.end()) >= 0
                         || obf.which(se.start()) >= 0
                        )
                        {
                            seI = seJ;
                            break;
                        }
                    }
                }

                if
                (
                    seI < 0
                 || seI >= label(splitEdges_.size())
                 || newVerticesForSplitEdge_.
                    sizeOfRow(seI) < 3
                )
                    return false;

                parentEdges.appendIfNotIn(seI);
            }

            return
                (
                    parentEdges.size()
                 == bf.size()
                );
        };


        // --------------------------------------------------------------
        // Exact type-1 prospective child topology with CELL-LOCAL
        // topological orientation.
        //
        // generateNewCellsPrism() is still used to obtain the exact lateral
        // polygons, including NONQUAD_EDGE_CONFORM / inserted vertices.
        //
        // Its two cross-layer face orderings cannot be trusted directly:
        // the same ordering is deliberately appended to both adjacent
        // children.  Recover those two orientations from the known
        // CORE<->WALL layer topology instead of candidate geometry.
        //
        // Also impose a hard triangle-fan sweep/Jacobian guard using the
        // existing childSweepState().  Any sign change or singular triangle
        // rejects the prospective state before pyramid scoring.
        // --------------------------------------------------------------

        auto v29BuildOrientedType1Children =
        [&]
        (
            const label parentCellI,
            DynList
            <
                DynList
                <
                    DynList<label,8>,
                    10
                >,
                64
            >& children,
            label* firstCap=nullptr
        ) -> bool
        {
            children.clear();

            DynList<label,16> parentEdges;

            if
            (
                !v29Type1Edges
                (
                    parentCellI,
                    parentEdges
                )
            )
                return false;

            const label nHairs =
                parentEdges.size();

            if( nHairs < 3 )
                return false;

            const label firstEdgeI =
                parentEdges[0];

            if
            (
                firstEdgeI < 0
             || firstEdgeI >= label(splitEdges_.size())
            )
                return false;

            const label nLayers =
                newVerticesForSplitEdge_.
                    sizeOfRow(firstEdgeI) - 1;

            if( nLayers < 2 )
                return false;


            // All hairs of one type-1 parent must use the same number of
            // rows.  Otherwise the ordinary prism constructor itself is
            // not a legal model for this prospective parent.
            forAll(parentEdges, peI)
            {
                const label seI =
                    parentEdges[peI];

                if
                (
                    seI < 0
                 || seI >= label(splitEdges_.size())
                 || newVerticesForSplitEdge_.
                    sizeOfRow(seI) != nLayers + 1
                )
                    return false;
            }


            auto rowPointLabel =
            [&]
            (
                const label hairI,
                const label rowI
            ) -> label
            {
                return
                    newVerticesForSplitEdge_
                    (
                        parentEdges[hairI],
                        rowI
                    );
            };


            auto rowPoint =
            [&]
            (
                const label hairI,
                const label rowI
            ) -> const point&
            {
                return
                    pointNow(rowPointLabel(hairI, rowI));
            };


            // ----------------------------------------------------------
            // HARD SWEEP/JACOBIAN GUARD.
            //
            // Fan triangulation is tied to the base-face/hair ordering:
            //
            //     (0,1,2), (0,2,3), (0,3,4), ...
            //
            // For each fan triangle, every discrete child interval must
            // retain the orientation of the complete original sweep.
            // ----------------------------------------------------------

            for
            (
                label fanI=1;
                fanI<nHairs-1;
                ++fanI
            )
            {
                scalar parentMargin =
                    scalar(0);

                const label parentState =
                    childSweepState
                    (
                        rowPoint(0,    0),
                        rowPoint(fanI, 0),
                        rowPoint(fanI+1, 0),

                        rowPoint(0,    nLayers),
                        rowPoint(fanI, nLayers),
                        rowPoint(fanI+1, nLayers),

                        parentMargin
                    );

                if( parentState == 0 )
                    return false;


                for
                (
                    label layerI=0;
                    layerI<nLayers;
                    ++layerI
                )
                {
                    scalar childMargin =
                        scalar(0);

                    const label childState =
                        childSweepState
                        (
                            rowPoint(0,    layerI),
                            rowPoint(fanI, layerI),
                            rowPoint(fanI+1, layerI),

                            rowPoint(0,    layerI+1),
                            rowPoint(fanI, layerI+1),
                            rowPoint(fanI+1, layerI+1),

                            childMargin
                        );

                    if
                    (
                        childState == 0
                     || childState != parentState
                    )
                        return false;
                }
            }


            // Obtain the EXACT prospective polygons cfMesh will consume.
            if
            (
                !generateNewCellsPrism
                (
                    parentCellI,
                    children
                )
            )
                return false;

            if
            (
                children.size() != nLayers
            )
                return false;


            // ----------------------------------------------------------
            // Fix ONLY the two cross-layer face orientations.
            //
            // Type-1 child numbering:
            //
            //     child 0          = core-side child
            //     child N-1        = wall-side child
            //
            // Therefore:
            //
            //     wallRow = N-1-child
            //     coreRow = wallRow+1
            //
            // Base-face/hair ordering is outward at the wall side.
            // Thus:
            //
            //     wall cross-face  = base ordering
            //     core cross-face  = reversed base ordering
            //
            // Lateral polygons are left untouched because
            // generateNewCellsPrism() already reverses them according to
            // the original parent owner relation.
            // ----------------------------------------------------------

            forAll(children, childI)
            {
                const label wallRow =
                    nLayers - 1 - childI;

                const label coreRow =
                    wallRow + 1;

                if
                (
                    wallRow < 0
                 || coreRow > nLayers
                )
                    return false;


                DynList<label,8> wallFace;
                DynList<label,8> coreFace;

                for
                (
                    label hairI=0;
                    hairI<nHairs;
                    ++hairI
                )
                {
                    wallFace.append
                    (
                        rowPointLabel
                        (
                            hairI,
                            wallRow
                        )
                    );
                }

                for
                (
                    label hairI=nHairs-1;
                    hairI>=0;
                    --hairI
                )
                {
                    coreFace.append
                    (
                        rowPointLabel
                        (
                            hairI,
                            coreRow
                        )
                    );
                }


                label wallFaceI = -1;
                label coreFaceI = -1;

                forAll(children[childI], cfI)
                {
                    const DynList<label,8>& f =
                        children[childI][cfI];

                    if
                    (
                        help::areFacesEqual
                        (
                            f,
                            wallFace
                        )
                    )
                    {
                        if( wallFaceI >= 0 )
                            return false;

                        wallFaceI = cfI;
                    }

                    if
                    (
                        help::areFacesEqual
                        (
                            f,
                            coreFace
                        )
                    )
                    {
                        if( coreFaceI >= 0 )
                            return false;

                        coreFaceI = cfI;
                    }
                }


                if
                (
                    wallFaceI < 0
                 || coreFaceI < 0
                 || wallFaceI == coreFaceI
                )
                    return false;


                children[childI][wallFaceI] =
                    wallFace;

                children[childI][coreFaceI] =
                    coreFace;
                if( firstCap && childI+1==children.size() ) *firstCap=coreFaceI;
            }


            return true;
        };


        // --------------------------------------------------------------
        // Prospective type-0 cell.
        //
        // facesFromFace_ has already been generated.  Preserve the
        // original source-face orientation relative to this cell.
        // --------------------------------------------------------------

        auto v29BuildType0Cell =
        [&]
        (
            const label cellI,
            DynList<DynList<label,8>, 10>& childFaces
        ) -> bool
        {
            childFaces.clear();

            if
            (
                cellI < 0
             || cellI >= nCells
             || refType[cellI] != 0
            )
                return false;

            const cell& c =
                cells[cellI];

            forAll(c, cfI)
            {
                const label sourceFaceI =
                    c[cfI];

                if
                (
                    sourceFaceI < 0
                 || sourceFaceI >=
                    label(facesFromFace_.size())
                 || sourceFaceI >=
                    label(v29Owner.size())
                )
                    return false;

                if
                (
                    facesFromFace_.
                        sizeOfRow(sourceFaceI) == 0
                )
                    return false;

                forAllRow
                (
                    facesFromFace_,
                    sourceFaceI,
                    dfI
                )
                {
                    const label newFaceI =
                        facesFromFace_
                        (
                            sourceFaceI,
                            dfI
                        );

                    if
                    (
                        newFaceI < 0
                     || newFaceI >=
                        label(newFaces_.size())
                    )
                        return false;

                    DynList<label,8> f;

                    f =
                        newFaces_[newFaceI];

                    if
                    (
                        v29Owner[sourceFaceI]
                     != cellI
                    )
                    {
                        f =
                            help::reverseFace(f);
                    }

                    childFaces.append(f);
                }
            }

            return
                childFaces.size() >= 4;
        };


        // --------------------------------------------------------------
        // Prospective quality of one ORIGINAL coarse parent.
        //
        // refType 0 => one replacement cell
        // refType 1 => exact future BL children from generateNewCellsPrism
        //
        // refType 2/3 intentionally fail closed.
        // --------------------------------------------------------------

        auto v29EvaluateParent =
        [&]
        (
            const label parentCellI,
            V29Score& score
        ) -> bool
        {
            if
            (
                parentCellI < 0
             || parentCellI >= nCells
            )
            {
                ++score.invalid;
                return false;
            }

            if( refType[parentCellI] == 0 )
            {
                DynList
                <
                    DynList<label,8>,
                    10
                > childFaces;

                if
                (
                    !v29BuildType0Cell
                    (
                        parentCellI,
                        childFaces
                    )
                )
                {
                    ++score.invalid;
                    return false;
                }

                return
                    v29EvaluateChild
                    (
                        childFaces,
                        score
                    );
            }

            if( refType[parentCellI] == 1 )
            {
                DynList
                <
                    DynList
                    <
                        DynList<label,8>,
                        10
                    >,
                    64
                > children;

                if
                (
                    !v29BuildOrientedType1Children
                    (
                        parentCellI,
                        children
                    )
                )
                {
                    ++score.invalid;
                    return false;
                }

                forAll(children, childI)
                {
                    if
                    (
                        !v29EvaluateChild
                        (
                            children[childI],
                            score
                        )
                    )
                        return false;
                }

                return true;
            }

            ++score.invalid;
            return false;
        };


        // --------------------------------------------------------------
        // Wall-adjacent prospective child seed predicate.
        //
        // Type-1 local child numbering is CORE -> WALL, therefore the last
        // prospective child is the wall-adjacent child.
        // --------------------------------------------------------------

        auto v29WallChildScore =
        [&]
        (
            const label parentCellI,
            V29Score& score
        ) -> bool
        {
            if
            (
                parentCellI < 0
             || parentCellI >= nCells
             || refType[parentCellI] != 1
            )
                return false;

            DynList
            <
                DynList
                <
                    DynList<label,8>,
                    10
                >,
                64
            > children;

            label cap=-1;
            if( !v29BuildOrientedType1Children(parentCellI,children,&cap) || !children.size() )
                return false;
            // A one-sided test can miss a first cap whose two cells
            // require opposite diagonals. Keep the original hard score
            // confined to the wall child when obtaining the other centre.
            const label last=children.size()-1;
            point across;
            V29Score next;
            const bool both=last>0 && cap>=0
                && v29EvaluateChild(children[last-1],next,&across)
                && !next.invalid && !next.negative;
            return v29EvaluateChild(children[last],score,nullptr,cap,both ? &across : nullptr);
        };


        // --------------------------------------------------------------
        // newFace -> source original face.
        // --------------------------------------------------------------

        sectionTimer front_;
        front_.next("front: sources");
        // (the first of them, should a face come from two)
        std::vector<label> v29NewFaceSource;
        fillList(v29NewFaceSource, newFaces_.size(), label(-1));
        # ifdef USE_OMP
        # pragma omp parallel for num_threads(listThreads(facesFromFace_.size())) schedule(static)
        # endif
        for(label sourceFaceI=0; sourceFaceI<label(facesFromFace_.size()); ++sourceFaceI)
            forAllRow(facesFromFace_, sourceFaceI, dfI)
            {
                const label newFaceI = facesFromFace_(sourceFaceI, dfI);
                if( newFaceI < 0 || newFaceI >= label(v29NewFaceSource.size()) ) continue;
                label was = __atomic_load_n(&v29NewFaceSource[newFaceI], __ATOMIC_RELAXED);
                while
                (
                    (was < 0 || was > sourceFaceI)
                 && !__atomic_compare_exchange_n
                    (
                        &v29NewFaceSource[newFaceI], &was, sourceFaceI, false, __ATOMIC_RELAXED, __ATOMIC_RELAXED
                    )
                ) {}
            }

        // Point -> generated face reverse addressing.
        VRWGraph v29PointNewFaces;

        VRWGraphSMPModifier(v29PointNewFaces).reverseAddressing(newFaces_);


        auto v29AffectedParents =
        [&]
        (
            const DynList<label,16>& seedEdges,
            std::set<label>& affected
        ) -> bool
        {
            affected.clear();

            forAll(seedEdges, eeI)
            {
                const label seI =
                    seedEdges[eeI];

                if
                (
                    seI < 0
                 || seI >= label(splitEdges_.size())
                )
                    return false;

                const label rowSize =
                    newVerticesForSplitEdge_.
                        sizeOfRow(seI);

                if( rowSize < 3 )
                    return false;

                for
                (
                    label rowI=1;
                    rowI<rowSize-1;
                    ++rowI
                )
                {
                    const label pointI =
                        newVerticesForSplitEdge_
                        (
                            seI,
                            rowI
                        );

                    if
                    (
                        pointI < 0
                     || pointI >=
                        label(v29PointNewFaces.size())
                    )
                        return false;

                    forAllRow
                    (
                        v29PointNewFaces,
                        pointI,
                        pfI
                    )
                    {
                        const label newFaceI =
                            v29PointNewFaces
                            (
                                pointI,
                                pfI
                            );

                        if
                        (
                            newFaceI < 0
                         || newFaceI >=
                            label(v29NewFaceSource.size())
                        )
                            continue;

                        const label sourceFaceI =
                            v29NewFaceSource[newFaceI];

                        if
                        (
                            sourceFaceI < 0
                         || sourceFaceI >=
                            label(v29Owner.size())
                        )
                            continue;

                        const label own =
                            v29Owner[sourceFaceI];

                        if
                        (
                            own >= 0
                         && own < nCells
                        )
                            affected.insert(own);

                        if
                        (
                            sourceFaceI <
                            label(v29Neighbour.size())
                        )
                        {
                            const label nei =
                                v29Neighbour[sourceFaceI];

                            if
                            (
                                nei >= 0
                             && nei < nCells
                            )
                                affected.insert(nei);
                        }
                    }
                }
            }

            return !affected.empty();
        };


        auto v29EvaluateSet =
        [&]
        (
            const std::set<label>& affected,
            V29Score& score
        ) -> bool
        {
            for
            (
                std::set<label>::const_iterator
                    cIt=affected.begin();
                cIt!=affected.end();
                ++cIt
            )
            {
                const label cellI =
                    *cIt;

                if
                (
                    refType[cellI] != 0
                 && refType[cellI] != 1
                )
                {
                    ++score.invalid;
                    return false;
                }

                if
                (
                    !v29EvaluateParent
                    (
                        cellI,
                        score
                    )
                )
                    return false;
            }

            return true;
        };


        // ==============================================================
        // CFMITCH V5.2a -- PROSPECTIVE MARCHING CONTRACT CENSUS
        //
        // This is deliberately diagnostic-only.  It evaluates the exact
        // type-1 children already staged by generateNewFaces(), before any
        // child cell is committed.  Children are inspected from WALL to
        // CORE, which is the order a prevention-first layer marcher will
        // use.  The first unsafe interval defines the presently achievable
        // prefix for the parent column.
        //
        // Hard prospective invariants:
        //   * finite, positive child volume;
        //   * non-negative face pyramids;
        //   * exact OF13 face-plane concavity test;
        //   * an admissible one-sided face-tet base on every child face;
        //   * an admissible shared base on each completed layer interface;
        //   * no >=90 degree completed layer interface.
        //
        // Severe non-orthogonality (>70 degrees) is measured but is NOT a
        // hard validity failure.  It is an anisotropy-sensitive quality
        // heuristic and belongs in the later bounded quality contract.
        //
        // A virtual backtrack projects only the proposed core row in
        // private storage. V5.9a can commit rows when explicitly selected
        // or implied by a legacy dictionary.
        // ==============================================================
        if( cfmitchV52aFrontCensus_ || repairLayerRows_ )
        {
            scopeTimer v52aTimer("generateNewCells: V5.2a front census");
            sectionTimer v52aSections;
            v52aSections.next("census block: setup and helpers");
            if( Pstream::parRun() )
            {
                FatalErrorIn
                (
                    "refineBoundaryLayers::generateNewCells"
                )
                    << "Sheet row repair and front inspection require a single process"
                    << exit(FatalError);
            }

            static label v52aInvocationCounter = 0;
            const label v52aInvocation = ++v52aInvocationCounter;

            Info
                << "CFMITCH V5.2a MODE:"
                << " invocation=" << v52aInvocation
                << " stage=preV29Prospective"
                << " marchOrder=wallToCore"
                << " census=" << Switch(cfmitchV52aFrontCensus_)
                << " repairLayerRows=" << Switch(repairLayerRows_)
                << " diagnosticOnly=" << Switch(!repairLayerRows_ && !cfmitchV52bApplyFrontCaps_)
                << endl;

            const scalar v52aTetTolerance = sqr(small);
            const scalar v52aPlanarCosAngle = 1.0e-6;
            const scalar v52aRootVSmall = Foam::sqrt(VSMALL);
            const scalar v52aSevereCos =
                Foam::cos(scalar(70.0)*M_PI/scalar(180.0));

            enum V52aFailureBits
            {
                V52A_INVALID  = 1,
                V52A_NEGATIVE = 2,
                V52A_PYRAMID = 4,
                V52A_CONCAVE = 8,
                V52A_FACETET = 16,
                V52A_NONORTH_ERROR = 32
            };

            // CFMitch V5.3 hard/soft prospective contract.
            //
            // Only truly inadmissible prospective geometry/topology may
            // terminate a BL column. Concavity and tet-decomposition quality
            // remain diagnostics and must not directly delete boundary layers.
            const label v52aHardFailureBits =
                V52A_INVALID
              | V52A_NEGATIVE
              | V52A_PYRAMID
              | V52A_NONORTH_ERROR;

            Info
                << "CFMITCH V5.3 HARD-SOFT CONTRACT:"
                << " hard=invalid|negative|pyramid|nonOrth90"
                << " soft=concave|faceTet|sharedTet|severeNonOrth"
                << " softCanTerminate=false"
                << endl;

            struct V52aChildMetrics
            {
                label invalid;
                label negative;
                label badPyramid;
                label concave;
                label badFaceTet;
                scalar volume;
                scalar minPyramid;
                point centre;

                V52aChildMetrics()
                :
                    invalid(0),
                    negative(0),
                    badPyramid(0),
                    concave(0),
                    badFaceTet(0),
                    volume(0),
                    minPyramid(GREAT),
                    centre(vector::zero)
                {}
            };

            auto v52aMinFaceTetQuality =
            [&]
            (
                const auto& f,
                const point& cellCentre,
                const bool ownerSide,
                const label baseI,
                const TrialRow* trial
            ) -> scalar
            {
                const PointView coords{v29Points,trial};
                if( f.size() < 3 || baseI < 0 || baseI >= f.size() )
                    return -GREAT;

                const point& base = coords[f[baseI]];

                for(label tetI=1; tetI<f.size()-1; ++tetI)
                {
                    const label facePtI = (tetI + baseI) % f.size();
                    const label nextPtI = (facePtI + 1) % f.size();

                    const label aI =
                        ownerSide ? f[facePtI] : f[nextPtI];
                    const label bI =
                        ownerSide ? f[nextPtI] : f[facePtI];

                    // (callers only ask whether it is above v52aTetTolerance)
                    if( tetSide(cellCentre, base, coords[aI], coords[bI]) <= 0 ) return -GREAT;
                }

                return GREAT;
            };

            auto v52aMeasureChild =
            [&]
            (
                const auto& childFaces,
                V52aChildMetrics& metrics,
                const TrialRow* trial=nullptr
            ) -> bool
            {
                const PointView coords{v29Points,trial};
                metrics = V52aChildMetrics();

                const label nChildFaces = childFaces.size();
                if( nChildFaces < 4 )
                {
                    ++metrics.invalid;
                    return false;
                }

                List<vector> faceCentres(nChildFaces);
                List<vector> faceAreas(nChildFaces);
                point centreEstimate(vector::zero);

                for(label faceI=0; faceI<nChildFaces; ++faceI)
                {
                    if
                    (
                        !v29FaceCentreArea
                        (
                            childFaces[faceI],
                            faceCentres[faceI],
                            faceAreas[faceI], trial
                        )
                    )
                    {
                        ++metrics.invalid;
                        return false;
                    }
                    centreEstimate += faceCentres[faceI];
                }

                centreEstimate /= scalar(nChildFaces);

                vector weightedCentre(vector::zero);
                scalar volume3 = scalar(0);

                for(label faceI=0; faceI<nChildFaces; ++faceI)
                {
                    const scalar pyramid3 =
                        faceAreas[faceI]
                      & (faceCentres[faceI] - centreEstimate);

                    weightedCentre +=
                        pyramid3
                       *(
                            scalar(0.75)*faceCentres[faceI]
                          + scalar(0.25)*centreEstimate
                        );
                    volume3 += pyramid3;
                }

                metrics.centre = centreEstimate;
                if( Foam::mag(volume3) > VSMALL )
                    metrics.centre = weightedCentre/volume3;

                if
                (
                    help::isnan(metrics.centre)
                 || help::isinf(metrics.centre)
                )
                {
                    ++metrics.invalid;
                    return false;
                }

                metrics.volume = volume3/scalar(3);
                if( metrics.volume <= scalar(0) )
                    ++metrics.negative;

                // Exact OF13 face-pyramid and face-plane concavity tests.
                for(label faceI=0; faceI<nChildFaces; ++faceI)
                {
                    const scalar pyramidMargin =
                        (
                            faceAreas[faceI]
                          & (faceCentres[faceI] - metrics.centre)
                        )/scalar(3);

                    metrics.minPyramid =
                        Foam::min(metrics.minPyramid, pyramidMargin);

                    if( pyramidMargin < -SMALL )
                        ++metrics.badPyramid;

                    vector normal = faceAreas[faceI];
                    normal /= Foam::max(mag(normal), scalar(VSMALL));

                    for(label otherI=0; otherI<nChildFaces; ++otherI)
                    {
                        if( otherI == faceI )
                            continue;

                        vector displacement =
                            faceCentres[otherI] - faceCentres[faceI];
                        displacement /=
                            Foam::max(mag(displacement), scalar(VSMALL));

                        if
                        (
                            (displacement & normal)
                          > -v52aPlanarCosAngle
                        )
                        {
                            metrics.concave = 1;
                            break;
                        }
                    }
                }

                // Necessary one-sided OF13 base-point condition for every
                // prospective face of this child.
                for(label faceI=0; faceI<nChildFaces; ++faceI)
                {
                    const auto& f = childFaces[faceI];
                    scalar bestBase = -GREAT;
                    bool badFaceTet = false;

                    // Exact owner-side edge-tet branch from OF13
                    // polyMeshTetDecomposition::checkFaceTets().  A face
                    // stored outward from this prospective cell has the
                    // owner-side sign convention (valid quality < -tol).
                    forAll(f, facePointI)
                    {
                        if
                        (
                            tetSide
                            (
                                coords[f[facePointI]], coords[f[(facePointI + 1) % f.size()]],
                                faceCentres[faceI], metrics.centre
                            ) >= 0
                        )
                        {
                            badFaceTet = true;
                            break;
                        }
                    }

                    forAll(f, baseI)
                    {
                        bestBase = Foam::max
                        (
                            bestBase,
                            v52aMinFaceTetQuality
                            (
                                f,
                                metrics.centre,
                                true,
                                baseI, trial
                            )
                        );
                        if( bestBase > v52aTetTolerance )
                            break;   // only "some base passes" is used
                    }

                    if
                    (
                        badFaceTet
                     || !(bestBase > v52aTetTolerance)
                    )
                        ++metrics.badFaceTet;
                }

                return metrics.invalid == 0;
            };

            // (the face of coreChild that it shares with wallChild; -1 where
            // there is none, or more than one)
            auto v52aSharedFace =
            [&](const auto& coreChild, const auto& wallChild) -> label
            {
                label coreFaceI = -1, matches = 0;
                forAll(coreChild, cfI)
                    forAll(wallChild, wfI)
                        if( help::areFacesEqual(coreChild[cfI], wallChild[wfI]) )
                        {
                            coreFaceI = cfI;
                            ++matches;
                        }
                return matches == 1 ? coreFaceI : label(-1);
            };

            // (f: that face, as coreChild has it)
            auto v52aMeasureInterface =
            [&]
            (
                const auto& f,
                const point& coreCentre,
                const point& wallCentre,
                label& invalid,
                label& badSharedTet,
                label& severeNonOrth,
                label& nonOrthError,
                scalar& angle,
                scalar& bestShared,
                const TrialRow* trial=nullptr
            )
            {
                invalid = 0;
                badSharedTet = 0;
                severeNonOrth = 0;
                nonOrthError = 0;
                angle = scalar(0);
                bestShared = -GREAT;

                vector faceCentre(vector::zero);
                vector faceArea(vector::zero);

                if( !v29FaceCentreArea(f, faceCentre, faceArea, trial) )
                {
                    invalid = 1;
                    return;
                }

                forAll(f, baseI)
                {
                    const scalar coreQuality =
                        v52aMinFaceTetQuality(f, coreCentre, true, baseI, trial);
                    const scalar commonQuality =
                        (coreQuality > v52aTetTolerance)
                      ? Foam::min
                        (
                            coreQuality,
                            v52aMinFaceTetQuality(f, wallCentre, false, baseI, trial)
                        )
                      : coreQuality;

                    bestShared = Foam::max(bestShared, commonQuality);
                    if( bestShared > v52aTetTolerance )
                        break;   // only "some shared base passes" is used
                }

                if( !(bestShared > v52aTetTolerance) )
                    badSharedTet = 1;

                const vector d = wallCentre - coreCentre;
                const scalar orthogonality =
                    (d & faceArea)
                   /(mag(d)*mag(faceArea) + v52aRootVSmall);

                const scalar clamped = Foam::min
                (
                    scalar(1),
                    Foam::max(scalar(-1), orthogonality)
                );
                angle = Foam::acos(clamped)*scalar(180.0)/M_PI;

                if( orthogonality <= SMALL )
                    nonOrthError = 1;
                else if( orthogonality < v52aSevereCos )
                    severeNonOrth = 1;
            };

            auto v52aInterfaceMetrics =
            [&]
            (
                const auto& coreChild,
                const point& coreCentre,
                const auto& wallChild,
                const point& wallCentre,
                label& invalid,
                label& badSharedTet,
                label& severeNonOrth,
                label& nonOrthError,
                scalar& angle,
                scalar& bestShared,
                const TrialRow* trial=nullptr
            )
            {
                const label coreFaceI = v52aSharedFace(coreChild, wallChild);
                if( coreFaceI < 0 )
                {
                    invalid = 1;
                    badSharedTet = 0;
                    severeNonOrth = 0;
                    nonOrthError = 0;
                    angle = scalar(0);
                    bestShared = -GREAT;
                    return;
                }
                v52aMeasureInterface
                (
                    coreChild[coreFaceI], coreCentre, wallCentre,
                    invalid, badSharedTet, severeNonOrth, nonOrthError, angle, bestShared, trial
                );
            };

            auto v52aChildFailureMask =
            [&](const V52aChildMetrics& metrics) -> label
            {
                label mask = 0;
                if( metrics.invalid ) mask |= V52A_INVALID;
                if( metrics.negative ) mask |= V52A_NEGATIVE;
                if( metrics.badPyramid ) mask |= V52A_PYRAMID;
                if( metrics.concave ) mask |= V52A_CONCAVE;
                if( metrics.badFaceTet ) mask |= V52A_FACETET;
                return mask;
            };

            auto v52aBaseContext =
            [&]
            (
                const label bfI,
                bool& touchesPeriodic,
                bool& tripleJunction,
                word& patchName,
                word& patchType
            )
            {
                touchesPeriodic = false;
                tripleJunction = false;
                patchName = word("unknown");
                patchType = word("unknown");

                const faceList::subList& boundaryFaces =
                    mse.boundaryFaces();
                const labelList& boundaryPointMap = mse.bp();
                const VRWGraph& boundaryPointFaces = mse.pointFaces();
                const labelList& boundaryFacePatch =
                    mse.boundaryFacePatches();

                if( bfI < 0 || bfI >= label(boundaryFaces.size()) )
                    return;

                const label basePatchI = boundaryFacePatch[bfI];
                if
                (
                    basePatchI >= 0
                 && basePatchI < label(childSweepBoundaries.size())
                )
                {
                    patchName =
                        childSweepBoundaries[basePatchI].patchName();
                    patchType =
                        childSweepBoundaries[basePatchI].patchType();
                }

                labelHashSet incidentPatches;
                const face& bf = boundaryFaces[bfI];

                forAll(bf, pointI)
                {
                    const label meshPointI = bf[pointI];
                    if
                    (
                        meshPointI < 0
                     || meshPointI >= label(boundaryPointMap.size())
                    )
                        continue;

                    const label boundaryPointI =
                        boundaryPointMap[meshPointI];
                    if
                    (
                        boundaryPointI < 0
                     || boundaryPointI >= label(boundaryPointFaces.size())
                    )
                        continue;

                    forAllRow
                    (
                        boundaryPointFaces,
                        boundaryPointI,
                        pointFaceI
                    )
                    {
                        const label incidentBfI =
                            boundaryPointFaces
                            (
                                boundaryPointI,
                                pointFaceI
                            );
                        if
                        (
                            incidentBfI < 0
                         || incidentBfI >=
                            label(boundaryFacePatch.size())
                        )
                            continue;

                        const label patchI =
                            boundaryFacePatch[incidentBfI];
                        if
                        (
                            patchI < 0
                         || patchI >= label(childSweepBoundaries.size())
                        )
                            continue;

                        incidentPatches.insert(patchI);
                        const word& name =
                            childSweepBoundaries[patchI].patchName();
                        const word& type =
                            childSweepBoundaries[patchI].patchType();

                        if
                        (
                            name.find("periodic") != std::string::npos
                         || name.find("cyclic") != std::string::npos
                         || type.find("periodic") != std::string::npos
                         || type.find("cyclic") != std::string::npos
                        )
                            touchesPeriodic = true;
                    }
                }

                tripleJunction = incidentPatches.size() >= 3;
            };

            const fileName v52aCsvName
            (
                "cfmitchV52a_front_contract_"
              + Foam::name(v52aInvocation)
              + ".csv"
            );

            label requestedColumns = 0;
            label supportedColumns = 0;
            label unsupportedColumns = 0;
            label safeFullDepth = 0;
            label terminatedEarly = 0;
            label noValidFirstLayer = 0;
            label backtracked = 0;
            label backtrackAttempts = 0;
            label periodicColumns = 0;
            label tripleJunctionColumns = 0;
            label evaluatedChildren = 0;
            label evaluatedInterfaces = 0;
            label severeInterfaces = 0;
            label nonOrthErrorInterfaces = 0;
            label invalidColumns = 0;
            label negativeColumns = 0;
            label pyramidColumns = 0;
            label concaveColumns = 0;
            label faceTetColumns = 0;
            label nonOrthColumns = 0;
            label safe0 = 0;
            label safe1to3 = 0;
            label safe4to7 = 0;
            label safe8to14 = 0;
            label safe15plus = 0;

            Map<label> v52bDirectCaps;

            // CFMitch V5.2b diagnostic isolation controls.
            //
            // These are intentionally local to this experiment.  They do not
            // change the public meshDict contract.
            //
            // skipZero=true:
            //   preserve every positive prospective safe-depth cap while
            //   withholding explicit zero-layer/dropout caps.
            //
            // maxDirectCaps=-1:
            //   no population limit.  A non-negative value deterministically
            //   limits the number of newly admitted direct-cap faces.

            const label v52bDiagnosticMaxDirectCaps = -1;

            label v52bDiagnosticSkippedZero = 0;
            label v52bDiagnosticSkippedLimit = 0;
            label v53UnsupportedNoCap = 0;

            auto v52bRecordCap =
            [&](const label bfI, const label cap)
            {
                if
                (
                    !cfmitchV52bApplyFrontCaps_
                 || bfI < 0
                 || cap < 0
                )
                    return;


                if
                (
                    v52bDiagnosticMaxDirectCaps >= 0
                 && !v52bDirectCaps.found(bfI)
                 && label(v52bDirectCaps.size())
                    >= v52bDiagnosticMaxDirectCaps
                )
                {
                    ++v52bDiagnosticSkippedLimit;
                    return;
                }

                if( v52bDirectCaps.found(bfI) )
                {
                    v52bDirectCaps[bfI] =
                        Foam::min(v52bDirectCaps[bfI], cap);
                }
                else
                {
                    v52bDirectCaps.insert(bfI, cap);
                }
            };

            const scalar v52aBacktrackFactors[] =
            {
                scalar(0.75), scalar(0.50), scalar(0.25)
            };
            const label nV52aBacktrackFactors =
                sizeof(v52aBacktrackFactors)
               /sizeof(v52aBacktrackFactors[0]);

            // ==========================================================
            // CFMitch V5.9a -- ITERATIVE TRANSACTIONAL ROW REPAIR
            //
            // This is the first COMMITTED upstream face-tet geometry
            // repair.
            //
            // Evidence leading here:
            //
            //   V5.8a next-core-row motion:
            //       zero shared-base recovery.
            //
            //   V5.8b failed-row coherent motion:
            //       material recovery (~12.5% in the final invocation).
            //
            //   V5.8c one-hair axial motion:
            //       weak recovery.
            //
            //   V5.8d one-vertex planarization:
            //       weak recovery and frequent hard/soft regressions.
            //
            // Therefore:
            //
            //   * preserve row 0 and row 1/h1;
            //   * move an entire failed layer row coherently;
            //   * require the target interface to become shared-base clean;
            //   * reduce shared-base or one-sided face failures without
            //     increasing either, on the seed and affected parents;
            //   * permit no increase in concavity, one-sided face-tet
            //     failures or >70-degree BL interfaces;
            //   * preserve positive child volume;
            //   * pass the existing V2.9 full affected-parent
            //     volume/pyramid hard gate;
            //   * commit only after every gate passes;
            //   * rescan and repeat, with a strict decrease in total defects.
            //
            // Topology is unchanged here. V5.7 remains downstream as the
            // topology escape for survivors.
            // ==========================================================

            if( repairLayerRows_ )
            {
            const scalar v59aFractions[] =
            {
                scalar(0.02),
                scalar(0.05),
                scalar(0.10),
                scalar(0.20),
                scalar(0.35),
                scalar(0.50)
            };

            const label nV59aFractions =
                sizeof(v59aFractions)
               /sizeof(v59aFractions[0]);

            labelList v59aFractionHits
            (
                nV59aFractions,
                label(0)
            );

            label v59aColumnsSeen = 0;
            label v59aColumnsEligible = 0;
            label v59aColumnsChanged = 0;
            label v59aColumnsFullyCleaned = 0, faceOnlyAccepted = 0;

            label v59aH1Protected = 0;
            label v59aAffectedUnsupported = 0;
            label v59aBaselineHardReject = 0;

            label v59aPasses = 0;
            label v59aAttempts = 0;
            label v59aLocalPromising = 0;
            label v59aAccepted = 0;

            label v59aWallwardAccepted = 0;
            label v59aCorewardAccepted = 0;

            label v59aRejectRowInvalid = 0;
            label v59aRejectLocalHard = 0;
            label v59aRejectLocalSoft = 0;
            label v59aRejectLocalNoGain = 0;
            label v59aRejectAffectedHard = 0;
            label v59aRejectAffectedSoft = 0;
            label v59aRejectVolumeFloor = 0;

            label v59aNoProgress = 0;
            label v59aAcceptedMaxColumn = 0;

            label v59aSeedSharedBefore = 0;
            label v59aSeedSharedAfter = 0;

            label v59aAffectedSharedBefore = 0;
            label v59aAffectedSharedAfter = 0;


            // ----------------------------------------------------------
            // The prospective cells of a column and of every coarse cell its
            // split edges touch, with their quality. Which points a cell has
            // does not change here, so the cells are made once; a row that is
            // tried moves the points of one row, so only the cells with such
            // a point, and the faces between two layer cells next to them,
            // are measured again.
            //
            //   type 0: one exact replacement cell;
            //   type 1: the prospective layer cells and the faces they share;
            //   type 2 and 3: not supported (fail closed).
            // ----------------------------------------------------------
            struct V59aCells
            {
                typedef DynList<DynList<DynList<label,8>,10>,64> children;

                struct quality
                {
                    V52aChildMetrics cell;
                    // the face shared with the next cell of the column
                    label badShared, severe;
                    quality() : badShared(0), severe(0) {}
                };

                std::vector<children> cells;    // kept for the next column
                label nCells, seed;             // seed: the column itself
                std::vector<label> first;       // first child of each cell
                std::vector<label> cellOf;
                std::vector<label> shared;      // -1: the last of its column
                std::vector<quality> now, tried;
                std::vector<char> moved, touched;
                std::vector<label> toMeasure, faces;
                // sums over every cell
                label concave, faceTet, sharedTet, severe;
                scalar minVolume;

                V59aCells() : nCells(0), seed(-1), concave(0), faceTet(0), sharedTet(0), severe(0), minVolume(GREAT) {}

                const DynList<DynList<label,8>,10>& child(const label i) const { return cells[cellOf[i]][i - first[cellOf[i]]]; }
            };

            // (false: a cell of negative volume or with a face on the wrong
            // side of its centre, or a cell that cannot be measured)
            auto v59aSound = [&](const V52aChildMetrics& m) -> bool
            {
                return !(v52aChildFailureMask(m) & v52aHardFailureBits);
            };

            // (false: the two cells on either side cannot be told apart, or
            // lie at 90 degrees or more)
            auto v59aMeasureShared =
            [&](const V59aCells& w, const label i, const point& centre, const point& next, V59aCells::quality& q) -> bool
            {
                label invalid = 0, nonOrthError = 0;
                scalar angle = scalar(0), bestShared = -GREAT;
                v52aMeasureInterface
                (
                    w.child(i)[w.shared[i]], centre, next,
                    invalid, q.badShared, q.severe, nonOrthError, angle, bestShared
                );
                return !invalid && !nonOrthError;
            };

            // The cells themselves; false where one is not supported
            auto v59aLoad =
            [&](const std::set<label>& affected, const label seedCellI, V59aCells& w) -> bool
            {
                w.nCells = 0;
                w.seed = -1;
                w.first.clear();
                w.cellOf.clear();
                w.shared.clear();
                for(const label cellI : affected)
                {
                    if( cellI < 0 || cellI >= nCells )
                        return false;
                    if( label(w.cells.size()) <= w.nCells )
                        w.cells.resize(w.nCells + 1);
                    V59aCells::children& ch = w.cells[w.nCells];
                    // (a list made shorter keeps what it held: emptied down
                    // to the faces, as a new one is)
                    forAll(ch, i)
                    {
                        forAll(ch[i], fI)
                            ch[i][fI].clear();
                        ch[i].clear();
                    }
                    if( refType[cellI] == 0 )
                    {
                        ch.setSize(1);
                        if( !v29BuildType0Cell(cellI, ch[0]) )
                            return false;
                    }
                    else if( refType[cellI] != 1 || !v29BuildOrientedType1Children(cellI, ch) || !ch.size() )
                        return false;
                    if( cellI == seedCellI )
                        w.seed = w.nCells;
                    w.first.push_back(label(w.cellOf.size()));
                    forAll(ch, i)
                    {
                        w.cellOf.push_back(w.nCells);
                        w.shared.push_back(i + 1 < ch.size() ? v52aSharedFace(ch[i], ch[i + 1]) : label(-1));
                        if( i + 1 < ch.size() && w.shared.back() < 0 )
                            return false;
                    }
                    ++w.nCells;
                }
                const std::size_t n = w.cellOf.size();
                w.first.push_back(label(n));
                w.now.assign(n, V59aCells::quality());
                w.tried.resize(n);
                w.moved.assign(n, 0);
                w.touched.assign(n, 0);
                return w.seed >= 0;
            };

            // The quality of every cell as it is; false where one is unsound
            auto v59aMeasureAll = [&](V59aCells& w) -> bool
            {
                const label n = w.cellOf.size();
                w.minVolume = GREAT;
                for(label i = 0; i < n; ++i)
                {
                    if( !v52aMeasureChild(w.child(i), w.now[i].cell) || !v59aSound(w.now[i].cell) )
                        return false;
                    w.minVolume = Foam::min(w.minVolume, w.now[i].cell.volume);
                }
                return true;
            };

            // ... and of every face between two layer cells of one column
            auto v59aMeasureAllShared = [&](V59aCells& w) -> bool
            {
                const label n = w.cellOf.size();
                w.concave = w.faceTet = w.sharedTet = w.severe = 0;
                for(label i = 0; i < n; ++i)
                {
                    if( w.shared[i] >= 0 && !v59aMeasureShared(w, i, w.now[i].cell.centre, w.now[i + 1].cell.centre, w.now[i]) )
                        return false;
                    w.concave += w.now[i].cell.concave;
                    w.faceTet += w.now[i].cell.badFaceTet;
                    w.sharedTet += w.now[i].badShared;
                    w.severe += w.now[i].severe;
                }
                return true;
            };


            // ----------------------------------------------------------
            // Parallel pre-pass (read-only). Most columns are clean: the
            // serial pass below would build their children, evaluate the
            // affected parents and find no bad row. That check runs here
            // for every column in parallel; the serial pass then skips a
            // clean column unless an earlier commit changed one of its
            // affected cells (a commit moves only rows on the column's split
            // edges, which changes exactly its affected cells), so the result
            // is the same as running every column serially.
            // ----------------------------------------------------------
            mse.boundaryFaces();
            mse.bp();
            mse.pointFaces();
            mse.boundaryFacePatches();
            mesh_.owner();
            mesh_.neighbour();
            mesh_.points();
            // (the cells round the column are looked at afterwards: a cell
            // has some nine columns round it and is measured once)
            auto v59aHasBadRow = [&](const label parentCellI) -> bool
            {
                // mirrors the serial pass up to its first "no bad row" exit
                if( refType[parentCellI] != 1 )
                    return false;
                DynList<DynList<DynList<label,8>,10>,64> children;
                if( !v29BuildOrientedType1Children(parentCellI, children) || children.size() < 2 )
                    return false;
                const label requestedLayers = children.size();
                List<V52aChildMetrics> baseMetrics(requestedLayers);
                forAll(children, childI)
                {
                    if
                    (
                        !v52aMeasureChild(children[childI], baseMetrics[childI])
                     || (v52aChildFailureMask(baseMetrics[childI]) & v52aHardFailureBits)
                    )
                        return false;
                }
                for(label wallStep=1; wallStep<requestedLayers; ++wallStep)
                {
                    const label coreChildI = requestedLayers - 1 - wallStep;
                    const label wallChildI = coreChildI + 1;
                    label invalid = 0, badShared = 0, severe = 0, nonOrthError = 0;
                    scalar angle = scalar(0), bestShared = -GREAT;
                    v52aInterfaceMetrics
                    (
                        children[coreChildI], baseMetrics[coreChildI].centre,
                        children[wallChildI], baseMetrics[wallChildI].centre,
                        invalid, badShared, severe, nonOrthError, angle, bestShared
                    );
                    if( invalid || nonOrthError )
                        return false;
                    if( wallStep > 1 && (badShared || baseMetrics[coreChildI].badFaceTet
                     || baseMetrics[wallChildI].badFaceTet) )
                        return true;     // a bad row: the serial pass will act
                }
                return false;
            };
            v52aSections.next("census block: needs-work scan");
            std::vector<char> v59aNeedsWork(nCells, 0);
            {
                const int nThreads = threadBudget::requested();
                # ifdef USE_OMP
                # pragma omp parallel for num_threads(nThreads) schedule(dynamic, 64)
                # endif
                for(label cellI = 0; cellI < nCells; ++cellI)
                    v59aNeedsWork[cellI] = v59aHasBadRow(cellI) ? 1 : 0;
            }

            // ==========================================================
            v52aSections.next("census block: affected sets and levels");
            // COMMITTED REPAIR PASS
            // ==========================================================

            // ----------------------------------------------------------
            // Level schedule (exactly the serial result, run in parallel):
            // a column's repair reads and writes only its affected cells, so
            // columns whose affected cells are disjoint cannot influence each
            // other. Each column's level is one more than the highest level
            // of any EARLIER column sharing an affected cell; levels run in
            // order, the columns of a level in parallel. Conflicting columns
            // therefore keep their serial order.
            // ----------------------------------------------------------
            std::vector<std::vector<label>> v59aAffectedOf(nCells);
            {
                const int nThreads = threadBudget::requested();
                # ifdef USE_OMP
                # pragma omp parallel for num_threads(nThreads) schedule(dynamic, 64)
                # endif
                for(label cellI = 0; cellI < nCells; ++cellI)
                {
                    if( refType[cellI] != 1 )
                        continue;
                    DynList<label,16> edgesC;
                    std::set<label> affectedC;
                    if
                    (
                        v29Type1Edges(cellI, edgesC)
                     && v29AffectedParents(edgesC, affectedC)
                    )
                        v59aAffectedOf[cellI].assign(affectedC.begin(), affectedC.end());
                }
            }
            // (Replaced 2026-11-20: the levels were built over every type-1
            // column of the mesh, which kept the serial order exactly but gave
            // thousands of levels with a handful of working columns each. Now
            // only columns with work are scheduled, by colour: a column takes
            // the lowest colour not used by an earlier column sharing an
            // affected cell; colours run in order, the columns of a colour in
            // parallel. Columns that were clean but whose affected cells a
            // commit has changed are scheduled in a further round. The result
            // does not depend on the number of threads.)
            // Of the columns with a bad row those are repaired whose cells,
            // and the cells round them, are all sound.
            {
                const int nThreads = threadBudget::requested();
                std::vector<char> asked(nCells, 0), unsound(nCells, 0);
                # ifdef USE_OMP
                # pragma omp parallel num_threads(nThreads)
                # endif
                {
                    # ifdef USE_OMP
                    # pragma omp for schedule(static)
                    # endif
                    for(label cellI = 0; cellI < nCells; ++cellI)
                        if( v59aNeedsWork[cellI] )
                            for(const label c : v59aAffectedOf[cellI])
                            {
                                # ifdef USE_OMP
                                # pragma omp atomic write
                                # endif
                                asked[c] = 1;
                            }
                    # ifdef USE_OMP
                    # pragma omp for schedule(dynamic, 64)
                    # endif
                    for(label cellI = 0; cellI < nCells; ++cellI)
                        if( asked[cellI] )
                        {
                            V29Score hard;
                            unsound[cellI] =
                                !v29EvaluateParent(cellI, hard) || hard.invalid || hard.negative || hard.badPyr;
                        }
                    # ifdef USE_OMP
                    # pragma omp for schedule(static)
                    # endif
                    for(label cellI = 0; cellI < nCells; ++cellI)
                        if( v59aNeedsWork[cellI] )
                            for(const label c : v59aAffectedOf[cellI])
                                if( unsound[c] )
                                    v59aNeedsWork[cellI] = 0;
                }
            }
            std::vector<std::vector<label>> v59aLevels;
            std::vector<char> v59aScheduled(nCells, 0);
            auto v59aSchedule =
            [&](const std::vector<label>& work)
            {
                std::vector<unsigned long long> taken(nCells, 0ull);
                const std::size_t first = v59aLevels.size();
                for(const label cellI : work)
                {
                    v59aScheduled[cellI] = 1;
                    unsigned long long used = 0ull;
                    for(const label c : v59aAffectedOf[cellI])
                        used |= taken[c];
                    label colour = 0;
                    while( colour < 63 && (used & (1ull << colour)) )
                        ++colour;
                    if( colour >= 63 )
                    {
                        // more than 63 overlapping columns: a step of its own
                        v59aLevels.push_back(std::vector<label>(1, cellI));
                        continue;
                    }
                    for(const label c : v59aAffectedOf[cellI])
                        taken[c] |= (1ull << colour);
                    if( v59aLevels.size() <= first + colour )
                        v59aLevels.resize(first + colour + 1);
                    v59aLevels[first + colour].push_back(cellI);
                }
            };
            {
                std::vector<label> work;
                for(label cellI = 0; cellI < nCells; ++cellI)
                {
                    if( refType[cellI] != 1 )
                        continue;
                    // (a column without a known affected set is run, as before)
                    if( v59aNeedsWork[cellI] || v59aAffectedOf[cellI].empty() )
                        work.push_back(cellI);
                }
                v59aSchedule(work);
            }
            label v59aRounds = 1;

            v52aSections.next("census block: V5.9a row repair (colours)");
            std::vector<char> v59aChangedCell(nCells, 0);
            const int v59aThreads = threadBudget::requested();
            std::vector<V59aCells> v59aWork(v59aThreads);
            for(std::size_t v59aLevelI = 0; v59aLevelI < v59aLevels.size(); ++v59aLevelI)
            {
            // (copied: the list grows when a further round is scheduled)
            const std::vector<label> v59aLevel = v59aLevels[v59aLevelI];
            const label v59aLevelSize = v59aLevel.size();
            # ifdef USE_OMP
            # pragma omp parallel for num_threads(v59aThreads) schedule(dynamic, 1) \
                reduction(+: v59aColumnsSeen, v59aColumnsEligible, v59aColumnsChanged, v59aColumnsFullyCleaned, faceOnlyAccepted, v59aH1Protected, v59aAffectedUnsupported, v59aBaselineHardReject, v59aPasses, v59aAttempts, v59aLocalPromising, v59aAccepted, v59aWallwardAccepted, v59aCorewardAccepted, v59aRejectRowInvalid, v59aRejectLocalHard, v59aRejectLocalSoft, v59aRejectLocalNoGain, v59aRejectAffectedHard, v59aRejectAffectedSoft, v59aRejectVolumeFloor, v59aNoProgress, v59aSeedSharedBefore, v59aSeedSharedAfter, v59aAffectedSharedBefore, v59aAffectedSharedAfter) \
                reduction(max: v59aAcceptedMaxColumn)
            # endif
            for(label v59aTaskI = 0; v59aTaskI < v59aLevelSize; ++v59aTaskI)
            {
                const label parentCellI = v59aLevel[v59aTaskI];

                if( refType[parentCellI] != 1 )
                    continue;
                if( !v59aNeedsWork[parentCellI] )
                {
                    // clean in the pre-pass; still clean unless a commit
                    // changed one of its affected cells since
                    bool stale = v59aAffectedOf[parentCellI].empty();  // unknown: run it
                    for(const label c : v59aAffectedOf[parentCellI])
                        if( v59aChangedCell[c] )
                            stale = true;
                    if( !stale )
                        continue;
                }

                ++v59aColumnsSeen;

                DynList<label,16> parentEdges;
                {
                    DynList<DynList<DynList<label,8>,10>,64> children;
                    if
                    (
                        !v29Type1Edges(parentCellI, parentEdges)
                     || !v29BuildOrientedType1Children(parentCellI, children)
                     || children.size() < 2
                    )
                        continue;
                }

                std::set<label> affected;
                if( !v29AffectedParents(parentEdges, affected) )
                {
                    ++v59aAffectedUnsupported;
                    continue;
                }

                # ifdef USE_OMP
                V59aCells& w = v59aWork[omp_get_thread_num()];
                # else
                V59aCells& w = v59aWork[0];
                # endif

                if( !v59aLoad(affected, parentCellI, w) || !v59aMeasureAll(w) )
                {
                    ++v59aBaselineHardReject;
                    continue;
                }

                ++v59aColumnsEligible;

                label acceptedThisColumn = 0;

                // the column's own cells, from core to wall
                const label from = w.first[w.seed], to = w.first[w.seed + 1];
                const label requestedLayers = to - from;
                bool sharedMeasured = false, sound = true;

                // A step may now reduce one-sided failures alone. Keep
                // the same bound on passes through a long layer stack.
                const label maxPasses = 2*requestedLayers + 2;

                for(label repairPass=0; repairPass<maxPasses; ++repairPass)
                {
                    ++v59aPasses;

                    // (measured once; a row that is accepted leaves its
                    // measurements behind)
                    if( !sharedMeasured )
                    {
                        for(label i = from; i < to - 1 && sound; ++i)
                            sound = v59aMeasureShared(w, i, w.now[i].cell.centre, w.now[i + 1].cell.centre, w.now[i]);
                        if( !sound )
                        {
                            ++v59aBaselineHardReject;
                            break;
                        }
                    }

                    label baseConcave = 0, baseFaceTet = 0, baseShared = 0, baseSevere = 0;
                    for(label i = from; i < to; ++i)
                    {
                        baseConcave += w.now[i].cell.concave;
                        baseFaceTet += w.now[i].cell.badFaceTet;
                        baseShared += w.now[i].badShared;
                        baseSevere += w.now[i].severe;
                    }

                    // A shared diagonal can work while one child has an
                    // inverted centre triangle. Use the same prospective row
                    // move and protect the first row.
                    DynList<label,32> badRows;
                    for(label wallStep=1; wallStep<requestedLayers; ++wallStep)
                    {
                        const label core = to - 1 - wallStep;
                        if( wallStep == 1 )
                        {
                            if( w.now[core].badShared )
                                ++v59aH1Protected;
                        }
                        else if
                        (
                            w.now[core].badShared
                         || w.now[core].cell.badFaceTet
                         || w.now[core + 1].cell.badFaceTet
                        )
                            badRows.append(wallStep);
                    }

                    if( badRows.size() == 0 )
                    {
                        if( acceptedThisColumn > 0 && !baseFaceTet && !baseShared )
                            ++v59aColumnsFullyCleaned;
                        break;
                    }

                    v59aSeedSharedBefore += baseShared;

                    if( !sharedMeasured )
                    {
                        if( !v59aMeasureAllShared(w) )
                        {
                            ++v59aBaselineHardReject;
                            break;
                        }
                        sharedMeasured = true;
                    }

                    v59aAffectedSharedBefore += w.sharedTet;

                    bool acceptedPass = false;

                    for(label badRowI=0; badRowI<label(badRows.size()) && !acceptedPass; ++badRowI)
                    {
                        const label failedRow = badRows[badRowI];

                        // the points of this row, where they are now
                        DynList<std::pair<label,point>,16> row;
                        bool rowValid = true;
                        forAll(parentEdges, edgeI)
                        {
                            const label seI = parentEdges[edgeI];
                            if
                            (
                                seI < 0
                             || seI >= label(splitEdges_.size())
                             || seI >= label(newVerticesForSplitEdge_.size())
                             || failedRow >= label(newVerticesForSplitEdge_.sizeOfRow(seI)) - 1
                            )
                            {
                                rowValid = false;
                                break;
                            }
                            const label movingPointI = newVerticesForSplitEdge_(seI, failedRow);
                            if
                            (
                                movingPointI < 0
                             || movingPointI >= label(v29Points.size())
                             || movingPointI == splitEdges_[seI].start()
                             || movingPointI == splitEdges_[seI].end()
                            )
                            {
                                rowValid = false;
                                break;
                            }
                            row.append(std::make_pair(movingPointI, point(v29Points[movingPointI])));
                        }
                        if( !rowValid || row.size() == 0 )
                        {
                            ++v59aRejectRowInvalid;
                            continue;
                        }

                        const auto hasMoved = [&](const label i) -> bool
                        {
                            const DynList<DynList<label,8>,10>& c = w.child(i);
                            forAll(c, fI)
                                forAll(c[fI], pI)
                                    forAll(row, k)
                                        if( c[fI][pI] == row[k].first )
                                            return true;
                            return false;
                        };
                        // the cells i with a point of the row, and the shared
                        // faces next to them: between i and i + 1
                        const auto addCells = [&](const label a, const label b)
                        {
                            for(label i = a; i < b; ++i)
                                if( hasMoved(i) )
                                {
                                    w.moved[i] = 1;
                                    w.toMeasure.push_back(i);
                                }
                            for(label i = a; i < b; ++i)
                                if( w.shared[i] >= 0 && (w.moved[i] || w.moved[i + 1]) )
                                {
                                    w.touched[i] = 1;
                                    w.faces.push_back(i);
                                }
                        };
                        w.toMeasure.clear();
                        w.faces.clear();
                        addCells(from, to);
                        const std::size_t nSeedCells = w.toMeasure.size(), nSeedFaces = w.faces.size();
                        bool othersFound = false;

                        const auto centreTried = [&](const label i) -> const point&
                        {
                            return w.moved[i] ? w.tried[i].cell.centre : w.now[i].cell.centre;
                        };

                        for(label fractionI=0; fractionI<nV59aFractions && !acceptedPass; ++fractionI)
                        {
                            const scalar fraction = v59aFractions[fractionI];

                            // 0 = wallward
                            // 1 = coreward
                            for(label direction=0; direction<2; ++direction)
                            {
                                ++v59aAttempts;

                                forAll(parentEdges, edgeI)
                                {
                                    const label targetPointI = newVerticesForSplitEdge_
                                    (
                                        parentEdges[edgeI],
                                        direction == 0 ? failedRow-1 : failedRow+1
                                    );
                                    const point& oldP = row[edgeI].second;
                                    v29Points[row[edgeI].first] =
                                        oldP + fraction*(v29Points[targetPointI] - oldP);
                                }

                                // --------------------------------------
                                // The column itself first.
                                // --------------------------------------
                                bool localHardOK = true, volumeFloorOK = true;
                                label trialConcave = baseConcave, trialFaceTet = baseFaceTet;
                                label trialShared = baseShared, trialSevere = baseSevere;
                                for(std::size_t k = 0; k < nSeedCells && localHardOK; ++k)
                                {
                                    const label i = w.toMeasure[k];
                                    V52aChildMetrics& t = w.tried[i].cell;
                                    const V52aChildMetrics& now = w.now[i].cell;
                                    if( !v52aMeasureChild(w.child(i), t) || !v59aSound(t) )
                                    {
                                        localHardOK = false;
                                        break;
                                    }
                                    if( t.volume < scalar(0.50)*now.volume )
                                        volumeFloorOK = false;
                                    trialConcave += t.concave - now.concave;
                                    trialFaceTet += t.badFaceTet - now.badFaceTet;
                                }
                                for(std::size_t k = 0; k < nSeedFaces && localHardOK; ++k)
                                {
                                    const label i = w.faces[k];
                                    if( !v59aMeasureShared(w, i, centreTried(i), centreTried(i + 1), w.tried[i]) )
                                    {
                                        localHardOK = false;
                                        break;
                                    }
                                    trialShared += w.tried[i].badShared - w.now[i].badShared;
                                    trialSevere += w.tried[i].severe - w.now[i].severe;
                                }
                                // (the face the row lies in)
                                const label target = to - 1 - failedRow;

                                if( !localHardOK )
                                {
                                    ++v59aRejectLocalHard;
                                }
                                else if( !volumeFloorOK )
                                {
                                    ++v59aRejectVolumeFloor;
                                }
                                else if
                                (
                                    trialConcave > baseConcave
                                 || trialFaceTet > baseFaceTet
                                 || trialSevere > baseSevere
                                )
                                {
                                    ++v59aRejectLocalSoft;
                                }
                                else if
                                (
                                    (w.touched[target] ? w.tried[target] : w.now[target]).badShared
                                 || trialShared > baseShared
                                 || (trialShared == baseShared && trialFaceTet >= baseFaceTet)
                                )
                                {
                                    ++v59aRejectLocalNoGain;
                                }
                                else
                                {
                                    ++v59aLocalPromising;

                                    // ----------------------------------
                                    // Then every other cell with a point
                                    // of the row.
                                    // ----------------------------------
                                    if( !othersFound )
                                    {
                                        for(label c = 0; c < w.nCells; ++c)
                                            if( c != w.seed )
                                                addCells(w.first[c], w.first[c + 1]);
                                        othersFound = true;
                                    }

                                    bool affectedHardOK = true;
                                    label concave = w.concave + trialConcave - baseConcave;
                                    label faceTet = w.faceTet + trialFaceTet - baseFaceTet;
                                    label sharedTet = w.sharedTet + trialShared - baseShared;
                                    label severe = w.severe + trialSevere - baseSevere;
                                    for(std::size_t k = nSeedCells; k < w.toMeasure.size(); ++k)
                                    {
                                        const label i = w.toMeasure[k];
                                        V52aChildMetrics& t = w.tried[i].cell;
                                        if( !v52aMeasureChild(w.child(i), t) || !v59aSound(t) )
                                        {
                                            affectedHardOK = false;
                                            break;
                                        }
                                        concave += t.concave - w.now[i].cell.concave;
                                        faceTet += t.badFaceTet - w.now[i].cell.badFaceTet;
                                    }
                                    scalar minVolume = GREAT;
                                    if( affectedHardOK )
                                    {
                                        const label n = w.cellOf.size();
                                        for(label i = 0; i < n; ++i)
                                            minVolume = Foam::min(minVolume, (w.moved[i] ? w.tried[i] : w.now[i]).cell.volume);
                                        if( w.minVolume < GREAT/scalar(2) && minVolume < scalar(0.50)*w.minVolume )
                                            affectedHardOK = false;
                                    }

                                    if( !affectedHardOK )
                                    {
                                        ++v59aRejectAffectedHard;
                                    }
                                    else
                                    {
                                        bool affectedSoftOK = true;
                                        for(std::size_t k = nSeedFaces; k < w.faces.size(); ++k)
                                        {
                                            const label i = w.faces[k];
                                            if( !v59aMeasureShared(w, i, centreTried(i), centreTried(i + 1), w.tried[i]) )
                                            {
                                                affectedSoftOK = false;
                                                break;
                                            }
                                            sharedTet += w.tried[i].badShared - w.now[i].badShared;
                                            severe += w.tried[i].severe - w.now[i].severe;
                                        }
                                        affectedSoftOK =
                                            affectedSoftOK
                                         && sharedTet <= w.sharedTet
                                         && (sharedTet < w.sharedTet || faceTet < w.faceTet)
                                         && concave <= w.concave
                                         && faceTet <= w.faceTet
                                         && severe <= w.severe;

                                        if( !affectedSoftOK )
                                        {
                                            ++v59aRejectAffectedSoft;
                                        }
                                        else
                                        {
                                            // ==========================
                                            // COMMIT.
                                            //
                                            // The row stays where it is; the
                                            // next pass starts from here.
                                            // ==========================
                                            ++v59aAccepted;
                                            if( trialShared == baseShared ) ++faceOnlyAccepted;
                                            ++acceptedThisColumn;

                                            # ifdef USE_OMP
                                            # pragma omp atomic
                                            # endif
                                            ++v59aFractionHits[fractionI];

                                            if( direction == 0 )
                                                ++v59aWallwardAccepted;
                                            else
                                                ++v59aCorewardAccepted;

                                            for(const label i : w.toMeasure)
                                                w.now[i].cell = w.tried[i].cell;
                                            for(const label i : w.faces)
                                            {
                                                w.now[i].badShared = w.tried[i].badShared;
                                                w.now[i].severe = w.tried[i].severe;
                                            }
                                            w.concave = concave;
                                            w.faceTet = faceTet;
                                            w.sharedTet = sharedTet;
                                            w.severe = severe;
                                            w.minVolume = minVolume;

                                            v59aSeedSharedAfter += trialShared;
                                            v59aAffectedSharedAfter += sharedTet;
                                            acceptedPass = true;
                                        }
                                    }
                                }

                                if( acceptedPass )
                                    break;

                                // Exact prospective rollback.
                                forAll(row, k)
                                    v29Points[row[k].first] = row[k].second;
                            }
                        }

                        for(const label i : w.toMeasure)
                            w.moved[i] = 0;
                        for(const label i : w.faces)
                            w.touched[i] = 0;
                    }

                    if( !acceptedPass )
                    {
                        ++v59aNoProgress;
                        break;
                    }
                }


                if( acceptedThisColumn > 0 )
                {
                    ++v59aColumnsChanged;

                    v59aAcceptedMaxColumn =
                        Foam::max
                        (
                            v59aAcceptedMaxColumn,
                            acceptedThisColumn
                        );
                }
                if( acceptedThisColumn > 0 )
                    for(const label c : affected)
                        v59aChangedCell[c] = 1;
            }
            
            // the last scheduled step is done: columns that were clean in the
            // pre-pass but whose affected cells a commit has changed since
            if( v59aLevelI + 1 == v59aLevels.size() )
            {
                std::vector<label> work;
                for(label cellI = 0; cellI < nCells; ++cellI)
                {
                    if( refType[cellI] != 1 || v59aScheduled[cellI] )
                        continue;
                    for(const label c : v59aAffectedOf[cellI])
                    {
                        if( v59aChangedCell[c] )
                        {
                            work.push_back(cellI);
                            break;
                        }
                    }
                }
                if( !work.empty() )
                {
                    v59aSchedule(work);
                    ++v59aRounds;
                }
            }
            }
            Info
                << "CFMITCH V5.9a ITERATIVE ROW REPAIR:"
                << " steps=" << label(v59aLevels.size())
                << " rounds=" << v59aRounds
                << " columnsSeen=" << v59aColumnsSeen
                << " eligible=" << v59aColumnsEligible
                << " columnsChanged=" << v59aColumnsChanged
                << " columnsFullyCleaned=" << v59aColumnsFullyCleaned
                << " faceOnlyAccepted=" << faceOnlyAccepted
                << " h1Protected=" << v59aH1Protected
                << " affectedUnsupported="
                << v59aAffectedUnsupported
                << " baselineHardReject="
                << v59aBaselineHardReject
                << " passes=" << v59aPasses
                << " attempts=" << v59aAttempts
                << " localPromising=" << v59aLocalPromising
                << " accepted=" << v59aAccepted
                << " maxAcceptedPerColumn="
                << v59aAcceptedMaxColumn
                << " wallwardAccepted="
                << v59aWallwardAccepted
                << " corewardAccepted="
                << v59aCorewardAccepted
                << " fractionHits=" << v59aFractionHits
                << " rejectRowInvalid="
                << v59aRejectRowInvalid
                << " rejectLocalHard="
                << v59aRejectLocalHard
                << " rejectLocalSoft="
                << v59aRejectLocalSoft
                << " rejectLocalNoGain="
                << v59aRejectLocalNoGain
                << " rejectVolumeFloor="
                << v59aRejectVolumeFloor
                << " rejectAffectedHard="
                << v59aRejectAffectedHard
                << " rejectAffectedSoft="
                << v59aRejectAffectedSoft
                << " noProgress=" << v59aNoProgress
                << " seedSharedBefore="
                << v59aSeedSharedBefore
                << " seedSharedAfter="
                << v59aSeedSharedAfter
                << " affectedSharedBefore="
                << v59aAffectedSharedBefore
                << " affectedSharedAfter="
                << v59aAffectedSharedAfter
                << " h1Moved=false"
                << " topologyChanged=false"
                << " committed=" << Switch(v59aColumnsChanged>0)
                << endl;
            } // repairLayerRows_

            if( cfmitchV52aFrontCensus_ )
            {
            // The column loop below is parallel: each parent cell is
            // evaluated independently (read-only mesh data; the lazily built
            // surface-engine and owner/neighbour addressing is built first),
            // counters are reductions, and caps are buffered per thread and
            // applied afterwards in parent-cell order, as the serial loop did.
            mse.boundaryFaces();
            mse.bp();
            mse.pointFaces();
            mse.boundaryFacePatches();
            mesh_.owner();
            mesh_.neighbour();
            mesh_.points();
            v52aSections.next("census block: planner census loop");
            const int nPlannerThreads = threadBudget::requested();
            std::vector<std::vector<std::pair<label, std::pair<label, label>>>>
                plannerCaps(nPlannerThreads);
            # ifdef USE_OMP
            # pragma omp parallel for num_threads(nPlannerThreads) schedule(dynamic, 64) \
                reduction(+: backtrackAttempts, backtracked, concaveColumns, evaluatedChildren, evaluatedInterfaces, faceTetColumns, invalidColumns, negativeColumns, noValidFirstLayer, nonOrthColumns, nonOrthErrorInterfaces, periodicColumns, pyramidColumns, requestedColumns, safe0, safe1to3, safe4to7, safe8to14, safe15plus, safeFullDepth, severeInterfaces, supportedColumns, terminatedEarly, tripleJunctionColumns, unsupportedColumns, v53UnsupportedNoCap)
            # endif
            for(label parentCellI=0; parentCellI<nCells; ++parentCellI)
            {
                if( refType[parentCellI] != 1 )
                    continue;

                ++requestedColumns;

                DynList
                <
                    DynList<DynList<label,8>,10>,
                    64
                > children;
                DynList<label,16> parentEdges;

                const bool topologyValid =
                    v29Type1Edges(parentCellI, parentEdges)
                 && v29BuildOrientedType1Children(parentCellI, children);

                const label bfI = cellToBfI[parentCellI];
                bool touchesPeriodic = false;
                bool tripleJunction = false;
                word patchName;
                word patchType;
                v52aBaseContext
                (
                    bfI,
                    touchesPeriodic,
                    tripleJunction,
                    patchName,
                    patchType
                );

                if( touchesPeriodic ) ++periodicColumns;
                if( tripleJunction ) ++tripleJunctionColumns;

                if( !topologyValid || children.size() == 0 )
                {
                    ++unsupportedColumns;
                    ++terminatedEarly;
                    ++noValidFirstLayer;
                    ++invalidColumns;
                    ++safe0;

                    // CFMitch V5.3b:
                    // Unsupported prospective reconstruction is not evidence
                    // that the requested physical BL depth is zero.  Preserve
                    // the existing requested/planned layer count and leave
                    // this face unresolved for a later local topology repair.
                    ++v53UnsupportedNoCap;
                    continue;
                }

                ++supportedColumns;
                const label requestedLayers = children.size();
                label safeLayers = 0;
                label firstFailureMask = 0;
                V52aChildMetrics firstFailureMetrics;

                List<V52aChildMetrics> childMetrics(requestedLayers);
                forAll(children, childI)
                {
                    if
                    (
                        !v52aMeasureChild
                        (
                            children[childI],
                            childMetrics[childI]
                        )
                    )
                        childMetrics[childI].invalid = 1;
                    ++evaluatedChildren;
                }

                for(label wallStep=0; wallStep<requestedLayers; ++wallStep)
                {
                    const label childI =
                        requestedLayers - 1 - wallStep;
                    // Preserve the complete observed state for diagnostics,
                    // but use only hard failures to control BL depth.
                    label observedMask =
                        v52aChildFailureMask(childMetrics[childI]);

                    label failureMask =
                        observedMask & v52aHardFailureBits;

                    label interfaceInvalid = 0;
                    label badSharedTet = 0;
                    label severeNonOrth = 0;
                    label nonOrthError = 0;
                    scalar interfaceAngle = scalar(0);
                    scalar bestSharedTet = GREAT;

                    if( wallStep > 0 )
                    {
                        const label wallChildI = childI + 1;
                        v52aInterfaceMetrics
                        (
                            children[childI],
                            childMetrics[childI].centre,
                            children[wallChildI],
                            childMetrics[wallChildI].centre,
                            interfaceInvalid,
                            badSharedTet,
                            severeNonOrth,
                            nonOrthError,
                            interfaceAngle,
                            bestSharedTet
                        );
                        ++evaluatedInterfaces;
                        severeInterfaces += severeNonOrth;
                        nonOrthErrorInterfaces += nonOrthError;

                        if( interfaceInvalid )
                        {
                            observedMask |= V52A_INVALID;
                            failureMask |= V52A_INVALID;
                        }

                        // Shared-tet quality is soft in V5.3.
                        if( badSharedTet )
                            observedMask |= V52A_FACETET;

                        // A completed >=90-degree interface remains hard.
                        if( nonOrthError )
                        {
                            observedMask |= V52A_NONORTH_ERROR;
                            failureMask |= V52A_NONORTH_ERROR;
                        }
                    }

                    if( failureMask == 0 )
                    {
                        ++safeLayers;
                        continue;
                    }

                    firstFailureMask = observedMask;
                    firstFailureMetrics = childMetrics[childI];

                    // Virtual local line search. The fixed core endpoint is
                    // never moved.  This reports recoverability only.
                    const label coreRow = wallStep + 1;
                    const label wallRow = wallStep;

                    if( coreRow < requestedLayers )
                    {
                        TrialRow trialRow;
                        bool rowValid = true;

                        forAll(parentEdges, edgeI)
                        {
                            const label seI = parentEdges[edgeI];
                            if
                            (
                                seI < 0
                             || seI >=
                                label(newVerticesForSplitEdge_.size())
                             || newVerticesForSplitEdge_.sizeOfRow(seI)
                                <= coreRow
                            )
                            {
                                rowValid = false;
                                break;
                            }

                            const label pointI =
                                newVerticesForSplitEdge_(seI, coreRow);
                            if
                            (
                                pointI == splitEdges_[seI].start()
                             || pointI == splitEdges_[seI].end()
                            )
                            {
                                rowValid = false;
                                break;
                            }
                            trialRow[pointI] = v29Points[pointI];
                        }

                        if( rowValid && !trialRow.empty() )
                        {
                            for
                            (
                                label factorI=0;
                                factorI<nV52aBacktrackFactors;
                                ++factorI
                            )
                            {
                                ++backtrackAttempts;
                                const scalar factor =
                                    v52aBacktrackFactors[factorI];

                                forAll(parentEdges, edgeI)
                                {
                                    const label seI = parentEdges[edgeI];
                                    const label wallPointI =
                                        newVerticesForSplitEdge_(seI, wallRow);
                                    const label corePointI =
                                        newVerticesForSplitEdge_(seI, coreRow);
                                    trialRow.at(corePointI) =
                                        v29Points[wallPointI]
                                      + factor
                                       *(
                                            v29Points[corePointI]
                                          - v29Points[wallPointI]
                                        );
                                }

                                V52aChildMetrics trialMetrics;
                                label trialMask = 0;
                                if
                                (
                                    !v52aMeasureChild
                                    (
                                        children[childI],
                                        trialMetrics, &trialRow
                                    )
                                )
                                    trialMask |= V52A_INVALID;

                                trialMask |=
                                (
                                    v52aChildFailureMask(trialMetrics)
                                  & v52aHardFailureBits
                                );

                                if( wallStep > 0 )
                                {
                                    label trialInvalid = 0;
                                    label trialBadTet = 0;
                                    label trialSevere = 0;
                                    label trialNonOrth = 0;
                                    scalar trialAngle = scalar(0);
                                    scalar trialBest = -GREAT;
                                    const label wallChildI = childI + 1;
                                    v52aInterfaceMetrics
                                    (
                                        children[childI],
                                        trialMetrics.centre,
                                        children[wallChildI],
                                        childMetrics[wallChildI].centre,
                                        trialInvalid,
                                        trialBadTet,
                                        trialSevere,
                                        trialNonOrth,
                                        trialAngle,
                                        trialBest, &trialRow
                                    );
                                    if( trialInvalid )
                                        trialMask |= V52A_INVALID;

                                    // trialBadTet is deliberately soft in V5.3.

                                    if( trialNonOrth )
                                        trialMask |= V52A_NONORTH_ERROR;
                                }

                                if( trialMask == 0 )
                                {
                                    ++backtracked;
                                    break;
                                }
                            }
                        }
                    }

                    break;
                }

                if( safeLayers == requestedLayers )
                    ++safeFullDepth;
                else
                {
                    ++terminatedEarly;
                    if( safeLayers == 0 ) ++noValidFirstLayer;
                    if( firstFailureMask & V52A_INVALID ) ++invalidColumns;
                    if( firstFailureMask & V52A_NEGATIVE ) ++negativeColumns;
                    if( firstFailureMask & V52A_PYRAMID ) ++pyramidColumns;
                    if( firstFailureMask & V52A_CONCAVE ) ++concaveColumns;
                    if( firstFailureMask & V52A_FACETET ) ++faceTetColumns;
                    if( firstFailureMask & V52A_NONORTH_ERROR )
                        ++nonOrthColumns;
                }

                if( safeLayers == 0 ) ++safe0;
                else if( safeLayers <= 3 ) ++safe1to3;
                else if( safeLayers <= 7 ) ++safe4to7;
                else if( safeLayers <= 14 ) ++safe8to14;
                else ++safe15plus;

                if( safeLayers < requestedLayers )
                    {
                        # ifdef USE_OMP
                        const int threadI = omp_get_thread_num();
                        # else
                        const int threadI = 0;
                        # endif
                        plannerCaps[threadI].emplace_back
                        (
                            parentCellI, std::make_pair(bfI, safeLayers)
                        );
                    }
            }
            {
                // apply the buffered caps in parent-cell order
                std::vector<std::pair<label, std::pair<label, label>>> allCaps;
                for(const auto& buf : plannerCaps)
                    allCaps.insert(allCaps.end(), buf.begin(), buf.end());
                std::stable_sort
                (
                    allCaps.begin(), allCaps.end(),
                    [](const auto& a, const auto& b) { return a.first < b.first; }
                );
                for(const auto& c : allCaps)
                    v52bRecordCap(c.second.first, c.second.second);
            }

            if( cfmitchV52bApplyFrontCaps_ )
            {
                label zeroCaps = 0;
                label minCap = labelMax;
                label maxCap = -1;

                forAllConstIter
                (
                    Map<label>,
                    v52bDirectCaps,
                    capIt
                )
                {
                    const label cap = capIt();

                    if( cap == 0 )
                        ++zeroCaps;

                    minCap = Foam::min(minCap, cap);
                    maxCap = Foam::max(maxCap, cap);
                }

                if( v52bDirectCaps.size() == 0 )
                    minCap = -1;

                setQualityMaxLayersAtFaces(v52bDirectCaps);

                Info
                    << "CFMITCH V5.2b DIRECT CAPS:"
                    << " invocation=" << v52aInvocation
                    << " faces=" << v52bDirectCaps.size()
                    << " zero=" << zeroCaps
                    << " min=" << minCap
                    << " max=" << maxCap
                    << " exported="
                    << qualityMaxLayersAtFace_.size()
                    << " diagnosticSkipZero="
                    << false
                    << " diagnosticMaxDirectCaps="
                    << v52bDiagnosticMaxDirectCaps
                    << " skippedZero="
                    << v52bDiagnosticSkippedZero
                    << " skippedLimit="
                    << v52bDiagnosticSkippedLimit
                    << " unsupportedNoCap="
                    << v53UnsupportedNoCap
                    << " appliesOnNextFreshBuild=true"
                    << endl;
            }

            Info
                << "CFMITCH V5.2a FRONT CONTRACT:"
                << " invocation=" << v52aInvocation
                << " stage=preV29Prospective"
                << " requestedColumns=" << requestedColumns
                << " supported=" << supportedColumns
                << " unsupported=" << unsupportedColumns
                << " safeFullDepth=" << safeFullDepth
                << " terminatedEarly=" << terminatedEarly
                << " noValidFirstLayer=" << noValidFirstLayer
                << " backtrackRecoverable=" << backtracked
                << " backtrackAttempts=" << backtrackAttempts
                << " periodicColumns=" << periodicColumns
                << " tripleJunctionColumns=" << tripleJunctionColumns
                << " evaluatedChildren=" << evaluatedChildren
                << " evaluatedInterfaces=" << evaluatedInterfaces
                << " csv=" << v52aCsvName
                << endl;

            Info
                << "CFMITCH V5.2a TERMINATION HISTOGRAM:"
                << " invocation=" << v52aInvocation
                << " invalid=" << invalidColumns
                << " negativeVolume=" << negativeColumns
                << " badPyramid=" << pyramidColumns
                << " concaveCell=" << concaveColumns
                << " faceTetFailure=" << faceTetColumns
                << " nonOrthError=" << nonOrthColumns
                << " safe0=" << safe0
                << " safe1to3=" << safe1to3
                << " safe4to7=" << safe4to7
                << " safe8to14=" << safe8to14
                << " safe15plus=" << safe15plus
                << endl;

            Info
                << "CFMITCH V5.2a QUALITY HEURISTICS:"
                << " invocation=" << v52aInvocation
                << " severeNonOrthInterfaces=" << severeInterfaces
                << " nonOrthErrorInterfaces=" << nonOrthErrorInterfaces
                << " severeIsHardFailure=false"
                << " exactConcavity=true"
                << " exactFaceTet=true"
                << " topologyChanged=false"
                << " pointsChanged=false"
                << endl;

            Info
                << "CFMITCH V5.2a NEXT PLAN:"
                << " invocation=" << v52aInvocation
                << " consumeSafeDepths="
                << cfmitchV52bApplyFrontCaps_
                << " propagateCapsOnNextFreshBuild="
                << cfmitchV52bApplyFrontCaps_
                << " commitCurrentTopology=false"
                << " diagnosticOnly="
                << Switch(!repairLayerRows_ && !cfmitchV52bApplyFrontCaps_)
                << endl;
            } // cfmitchV52aFrontCensus_
        }


        // --------------------------------------------------------------
        // Quality comparison.
        //
        // Negative prospective cells are never introduced.
        //
        // A lower bad-pyramid count wins, provided:
        //
        //   * minimum positive cell volume retains >= 50% baseline;
        //   * worst pyramid margin is not made >2x worse.
        //
        // At equal bad-pyramid count the worst margin must improve.
        // --------------------------------------------------------------

        auto v29CandidateBetter =
        [&]
        (
            const V29Score& trial,
            const V29Score& base
        ) -> bool
        {
            // v2.9a is intentionally strict:
            //
            //   * never introduce a prospective negative cell;
            //   * retain at least half the baseline minimum raw volume;
            //   * MUST remove at least one prospective bad pyramid.
            //
            // Equal bad-pyramid count is NOT an improvement in v2.9a.
            // This prevents large row deformations being accepted for
            // numerically insignificant margin changes.

            if
            (
                trial.invalid != 0
             || base.invalid != 0
            )
                return false;

            if
            (
                base.negative != 0
             || trial.negative != 0
            )
                return false;

            if
            (
                base.minPositiveVol < GREAT/scalar(2)
             && trial.minPositiveVol <
                scalar(0.50)*base.minPositiveVol
            )
                return false;

            if( trial.badPyr >= base.badPyr )
                return false;

            // Permit a lower total bad-pyramid count to win, but prevent
            // trading it for an extreme worsening of the worst survivor.
            if
            (
                base.minPyr < scalar(0)
             && trial.minPyr <
                scalar(2.0)*base.minPyr
            )
                return false;

            return true;
        };


        front_.next("front: asks");
        label clearanceSeeds=0, clearanceAccepted=0;
        label v29Seeds = 0;
        label v29Attempted = 0;
        label v29Accepted = 0;
        label v29SkippedMixed = 0;
        label v29SkippedInvalid = 0;
        label v29Trials = 0;

        label v29Reported = 0;


        const scalar v29Amplitudes[] =
        {
            scalar(-0.01), scalar( 0.01),
            scalar(-0.02), scalar( 0.02),
            scalar(-0.03), scalar( 0.03),
            scalar(-0.05), scalar( 0.05),
            scalar(-0.08), scalar( 0.08),
            scalar(-0.12), scalar( 0.12),
            scalar(-0.16), scalar( 0.16),
            scalar(-0.20), scalar( 0.20)
        };


        // Cells whose child at the wall asks for a trial: 1: a face with its cell on the wrong side, 2: a
        // triangle of a face folded over (a positive pyramid can still have one).
        std::vector<char> asks(nCells, 0);
        auto wallAsks = [&](const label parentCellI) -> char
        {
            if( refType[parentCellI] != 1 ) return 0;
            V29Score wallScore;
            wallScore.screen=true;
            if( !v29WallChildScore(parentCellI, wallScore) || wallScore.invalid || wallScore.negative ) return 0;
            return wallScore.badPyr ? 1 : wallScore.folded ? 2 : 0;
        };
        # ifdef USE_OMP
        # pragma omp parallel for num_threads(threadBudget::requested()) schedule(dynamic, 256)
        # endif
        for(label cellI=0; cellI<nCells; ++cellI) asks[cellI] = wallAsks(cellI);

        // One cell's trials: its rows of points moved along their edges a little, with the points of the
        // mesh left as they are.
        struct RowTrial
        {
            enum { notTried, skippedMixed, skippedInvalid, nothingToGain, tried } state=notTried;
            bool better=false;
            label nHairs=0, nTrials=0;
            scalar amplitude=0;
            V29Score before, after;
            std::set<label> affected;
            TrialRow positions;
        };
        auto tryRows = [&](const label parentCellI, const bool faceTrial, RowTrial& r)
        {
            r = RowTrial();
            r.state = RowTrial::skippedInvalid;
            DynList<label,16> seedEdges;
            if( !v29Type1Edges(parentCellI, seedEdges) ) return;
            r.nHairs = seedEdges.size();
            if( !v29AffectedParents(seedEdges, r.affected) ) return;
            r.affected.insert(parentCellI);
            for(const label cellI : r.affected)
                if( refType[cellI] != 0 && refType[cellI] != 1 )
                {
                    r.state = RowTrial::skippedMixed;
                    return;
                }

            FrontClearance reference;
            if( faceTrial ) r.before.front=&reference;
            const bool scored = v29EvaluateSet(r.affected, r.before);
            r.before.front = nullptr;
            if( !scored || r.before.invalid || r.before.negative ) return;
            if( faceTrial && (r.before.badPyr || reference.bad.empty()) )
            {
                r.state = RowTrial::nothingToGain;
                return;
            }

            // The points between the ends of every split edge; a point on two
            // of these edges cannot be moved along one.
            TrialRow original;
            forAll(seedEdges, eeI)
            {
                const label seI = seedEdges[eeI];
                const edge& se = splitEdges_[seI];
                const label rowSize = newVerticesForSplitEdge_.sizeOfRow(seI);
                if( rowSize < 3 ) return;
                for(label rowI=1; rowI<rowSize-1; ++rowI)
                {
                    const label pointI = newVerticesForSplitEdge_(seI, rowI);
                    if
                    (
                        pointI == se.start() || pointI == se.end()
                     || !original.emplace(pointI, v29Points[pointI]).second
                    )
                        return;
                }
            }
            if( original.empty() ) return;
            r.state = RowTrial::tried;

            TrialRow moved(original);
            auto applyAmplitude = [&](const scalar amplitude) -> bool
            {
                forAll(seedEdges, eeI)
                {
                    const label seI = seedEdges[eeI];
                    const edge& se = splitEdges_[seI];
                    const point& from = v29Points[se.start()];
                    const vector edgeVec = v29Points[se.end()] - from;
                    const scalar edgeMagSqr = edgeVec & edgeVec;
                    if( edgeMagSqr <= VSMALL ) return false;

                    const label rowSize = newVerticesForSplitEdge_.sizeOfRow(seI);
                    const scalar firstT =
                        ((original.at(newVerticesForSplitEdge_(seI, 1)) - from) & edgeVec)
                       /(edgeMagSqr + VSMALL);
                    if( firstT <= scalar(0) || firstT >= scalar(1) ) return false;

                    scalar prevOriginalT(0), prevWarpedT(0);
                    for(label rowI=1; rowI<rowSize-1; ++rowI)
                    {
                        const label pointI = newVerticesForSplitEdge_(seI, rowI);
                        const scalar t =
                            ((original.at(pointI) - from) & edgeVec)/(edgeMagSqr + VSMALL);
                        if( !(t > prevOriginalT) || !(t < scalar(1)) ) return false;

                        const scalar decayBase =
                            Foam::max(scalar(0), (scalar(1) - t)/(scalar(1) - firstT + VSMALL));
                        const scalar deltaT = amplitude*firstT*Foam::pow(decayBase, scalar(4));
                        const scalar warpedT = t + deltaT;
                        if( !(warpedT > prevWarpedT) || !(warpedT < scalar(1)) ) return false;

                        moved.at(pointI) = from + warpedT*edgeVec;
                        prevOriginalT = t;
                        prevWarpedT = warpedT;
                    }
                }
                return true;
            };

            # ifdef USE_OMP
            const TrialRow*& mine = rowsMoved[omp_get_thread_num()];
            # else
            const TrialRow*& mine = rowsMoved[0];
            # endif
            r.after = r.before;
            for(const scalar amplitude : v29Amplitudes)
            {
                if( faceTrial && mag(amplitude)>0.05 ) continue;
                if( !applyAmplitude(amplitude) ) continue;
                ++r.nTrials;

                FrontClearance proposal;
                V29Score trial;
                if( faceTrial ) trial.front=&proposal;
                mine = &moved;
                const bool valid = v29EvaluateSet(r.affected, trial);
                mine = nullptr;
                trial.front = nullptr;
                if( !valid ) continue;

                if( faceTrial )
                {
                    if( trial.invalid || trial.negative || trial.badPyr
                     || proposal.bad.size()>=reference.bad.size()
                     || proposal.volumes.size()!=reference.volumes.size() ) continue;
                    bool safe=true;
                    for( const auto& key : proposal.bad )
                        if( !reference.bad.count(key) ) safe=false;
                    for( size_t i=0; i<proposal.volumes.size(); ++i )
                        if( mag(proposal.volumes[i]-reference.volumes[i])>0.1*reference.volumes[i] )
                            safe=false;
                    if( !safe ) continue;
                }
                else if( !v29CandidateBetter(trial, r.after) ) continue;

                r.better = true;
                r.after = trial;
                r.amplitude = amplitude;
                r.positions = moved;
                // The smallest move that helps keeps the first height best.
                if( faceTrial ) break;
            }
        };

        // Some at a time on all threads, then taken in the order of the cells. The few that are accepted
        // move points: what had looked at those is looked at again.
        front_.next("front: trials");
        const label nAtOnce = 8*threadBudget::requested(), maxFaceTrials = 512;
        std::vector<RowTrial> trials(nAtOnce);
        for(label from=0; from<nCells; )
        {
            std::vector<label> todo;
            label upTo = from, nFaceTrials = clearanceSeeds;
            for(; upTo<nCells && label(todo.size())<nAtOnce; ++upTo)
                if( asks[upTo] == 1 || (asks[upTo] == 2 && ++nFaceTrials <= maxFaceTrials) )
                    todo.push_back(upTo);
            const label nTodo = todo.size();
            # ifdef USE_OMP
            # pragma omp parallel for num_threads(threadBudget::requested()) schedule(dynamic, 1) if( nTodo > 1 )
            # endif
            for(label i=0; i<nTodo; ++i) tryRows(todo[i], asks[todo[i]] == 2, trials[i]);

            std::set<label> changed;
            label at = 0;
            RowTrial again;
            for(label parentCellI=from; parentCellI<upTo; ++parentCellI)
            {
                while( at<nTodo && todo[at]<parentCellI ) ++at;
                const char asked = changed.count(parentCellI) ? wallAsks(parentCellI) : asks[parentCellI];
                if( !asked ) continue;
                const bool faceTrial = asked == 2;
                if( faceTrial && ++clearanceSeeds>maxFaceTrials ) continue;
                ++v29Seeds;

                bool known = at<nTodo && todo[at]==parentCellI && asked==asks[parentCellI];
                if( known && !changed.empty() )
                    for(const label cellI : trials[at].affected)
                        if( changed.count(cellI) ) { known = false; break; }
                if( !known ) tryRows(parentCellI, faceTrial, again);
                const RowTrial& r = known ? trials[at] : again;

                if( r.state == RowTrial::skippedMixed ) ++v29SkippedMixed;
                if( r.state == RowTrial::skippedInvalid ) ++v29SkippedInvalid;
                if( r.state != RowTrial::tried ) continue;
                ++v29Attempted;
                v29Trials += r.nTrials;
                if( !r.better ) continue;

                for(const auto& moved : r.positions) v29Points[moved.first] = moved.second;
                changed.insert(r.affected.begin(), r.affected.end());
                ++v29Accepted;
                if( faceTrial ) ++clearanceAccepted;
                if( v29Reported < 50 )
                {
                    ++v29Reported;
                    Info<< "CFMITCH V2.9a.1 FRONT ACCEPT"
                        << " parent=" << parentCellI
                        << " hairs=" << r.nHairs
                        << " affectedParents=" << label(r.affected.size())
                        << " amplitude=" << r.amplitude
                        << " badPyr=" << r.before.badPyr << "->" << r.after.badPyr
                        << " minPyr=" << r.before.minPyr << "->" << r.after.minPyr
                        << " minPositiveVol=" << r.before.minPositiveVol
                        << "->" << r.after.minPositiveVol
                        << endl;
                }
            }
            // (further on: what the moves of this turn have changed)
            for(const label cellI : changed) if( cellI >= upTo ) asks[cellI] = wallAsks(cellI);
            from = upTo;
        }

        Info
            << "CFMITCH V2.9a.1 PROSPECTIVE FRONT SUMMARY:"
            << " seeds=" << v29Seeds
            << " attempted=" << v29Attempted
            << " accepted=" << v29Accepted
            << " trials=" << v29Trials
            << " skippedMixed=" << v29SkippedMixed
            << " skippedInvalid=" << v29SkippedInvalid
            << endl;
        if( clearanceSeeds ) Info<< "Prism layer clearance: " << clearanceSeeds
            << " suspect wall children, " << clearanceAccepted << " row adjustments" << endl;
    }


    part_.next("new cells: provenance and faces at points");
    //- provenance map: newCellI -> bfI that generated it (-1 if not a BL cell)
    cellToBaseBndFace_.setSize(nCells+nNewCells, -1);
    forAll(cellToBfI, cI)
        if( cellToBfI[cI] >= 0 )
            cellToBaseBndFace_[cI] = cellToBfI[cI];

    //- start creating new cells
    //- store the information which new cells were generated from
    //- an existing cell
    //  (the cell itself, then a run of new labels)
    std::vector<label> firstNewCell(refType.size(), -1), nCellsNow(refType.size(), 1);

    VRWGraph pointNewFaces;
    VRWGraphSMPModifier(pointNewFaces).reverseAddressing(newFaces_);

    //- the label of the face with these points; made if there is none
    label nFacesListed = newFaces_.size();
    auto faceWith = [&](const auto& f) -> label
    {
        for(; nFacesListed<newFaces_.size(); ++nFacesListed)
            forAllRow(newFaces_, nFacesListed, pI)
                pointNewFaces.append(newFaces_(nFacesListed, pI), nFacesListed);

        forAllRow(pointNewFaces, f[0], pfI)
        {
            const label faceI = pointNewFaces(f[0], pfI);
            if( help::areFacesEqual(f, newFaces_[faceI]) )
                return faceI;
        }

        newFaces_.appendList(f);
        return newFaces_.size() - 1;
    };

    auto checkedNewCellLabel =
    [&]
    (
        const label parentCellI,
        const label localChildI,
        const label parentRefType
    ) -> label
    {
        const label newCellI =
            localChildI == 0 ? parentCellI : nCells++;

        if
        (
            newCellI < 0
         || newCellI >= label(cells.size())
        )
        {
            refinementValid_ = false;

            FatalErrorIn("void refineBoundaryLayers::generateNewCells()")
                << "CFMITCH CHILD CELL ALLOCATION OVERFLOW:"
                << " newCellI=" << newCellI
                << " allocated=" << cells.size()
                << " parent=" << parentCellI
                << " localChild=" << localChildI
                << " refType=" << parentRefType
                << " runningNextCell=" << nCells
                << exit(FatalError);
        }

        nCellsNow[parentCellI] = localChildI + 1;
        if( localChildI == 1 )
            firstNewCell[parentCellI] = newCellI;

        return newCellI;
    };

    // Local fallback. A parent whose children do not close is kept as one
    // cell bounded by the refined faces of its own faces, exactly as an
    // unrefined neighbour is stored below. That parent carries no layers,
    // but the split of the rest of the mesh stands (one such parent used
    // to reject the split of the whole mesh).
    label nParentsKeptWhole = 0;

    auto childrenClose =
    [&]
    (
        const auto& children,
        const label parentCellI,
        const label parentRefType
    ) -> bool
    {
        // the commit loop audits and counts the children again
        const label c0 = nGeneratedChildrenChecked;
        const label c1 = nGeneratedChildrenBad;
        const label c2 = nGeneratedBadEdges;
        const label c3 = nGeneratedMalformedFaces;
        const label t1 = nGeneratedBadType1;
        const label t2 = nGeneratedBadType2;
        const label t3 = nGeneratedBadType3;

        bool ok = true;
        forAll(children, cI)
        {
            if( !auditGeneratedChild(children[cI], parentCellI, cI, parentRefType) )
            {
                ok = false;
                break;
            }
        }

        nGeneratedChildrenChecked = c0;
        nGeneratedChildrenBad = c1;
        nGeneratedBadEdges = c2;
        nGeneratedMalformedFaces = c3;
        nGeneratedBadType1 = t1;
        nGeneratedBadType2 = t2;
        nGeneratedBadType3 = t3;

        return ok;
    };

    //- a cell that is not split: with the faces its own faces are split into
    auto takeSplitFaces =
    [&](const label cellI)
    {
        cell& c = cells[cellI];
        DynList<label, 64> newC;
        forAll(c, fI)
        {
            forAllRow(facesFromFace_, c[fI], cfI)
                newC.append(facesFromFace_(c[fI], cfI));
        }

        c.setSize(newC.size());
        forAll(c, fI)
            c[fI] = newC[fI];
    };

    auto keepParentWhole =
    [&](const label parentCellI)
    {
        takeSplitFaces(parentCellI);
        ++nParentsKeptWhole;
    };

    part_.next("new cells: prisms");
    // The cells that are not split and the prisms split in one direction,
    // some at a time on all threads. A face of a layer cell is a face of the
    // split mesh already, or lies between two cells of the same prism. Where
    // it is neither, or a layer cell does not close, the prism is taken
    // again below, by itself.
    struct prismCells
    {
        bool good=false, tellSweep=false;
        label nCells=0;
        std::vector<label> faces;       // of each cell: how many, their labels (-1-i: new face i)
        std::vector<label> newFaces;    // of each new face: how many points, the points
    };
    const label nAtOnce = 20000;
    std::vector<prismCells> prisms(Foam::min(nAtOnce, label(refType.size())));

    auto splitPrisms =
    [&](const label from, const label upTo)
    {
        # ifdef USE_OMP
        # pragma omp parallel num_threads(threadBudget::requested()) if( upTo - from > 1000 )
        # endif
        {
            std::vector<DynList<label, 8>> between;
            std::vector<label> nUsed;
            cellEdgeUse<label> use;
            sweepCounts mine;

            # ifdef USE_OMP
            # pragma omp for schedule(dynamic, 64)
            # endif
            for(label cellI=from; cellI<upTo; ++cellI)
            {
                if( refType[cellI] == 0 ) takeSplitFaces(cellI);
                if( refType[cellI] != 1 ) continue;

                prismCells& p = prisms[cellI - from];
                p.good = false;
                p.faces.clear();
                p.newFaces.clear();

                sweepCounts here;
                auditExactPrismChildren(cellI, here, false);
                p.tellSweep = here.unsafe || here.bad;
                if( !p.tellSweep )
                {
                    mine.parents += here.parents;
                    mine.children += here.children;
                    mine.skipped += here.skipped;
                }

                // (a new list for each: a list that is cleared keeps what its lists hold)
                DynList<DynList<DynList<label, 8>, 10>, 64> cellsFromCell;
                if( !generateNewCellsPrism(cellI, cellsFromCell) ) continue;

                bool good = true;
                between.clear();
                nUsed.clear();
                forAll(cellsFromCell, cI)
                {
                    const DynList<DynList<label, 8>, 10>& nc = cellsFromCell[cI];
                    use.clear();
                    p.faces.push_back(nc.size());
                    forAll(nc, fI)
                    {
                        const DynList<label, 8>& nf = nc[fI];
                        if( nf.size() < 3 ) { good = false; break; }
                        forAll(nf, pI)
                        {
                            const label a = nf[pI], b = nf[(pI+1)%nf.size()];
                            if( a == b ) good = false;
                            use.add(a, b);
                        }

                        label faceLabel = labelMax;
                        forAllRow(pointNewFaces, nf[0], pfI)
                        {
                            const label nfI = pointNewFaces(nf[0], pfI);
                            if( help::areFacesEqual(nf, newFaces_[nfI]) )
                            {
                                faceLabel = nfI;
                                break;
                            }
                        }
                        for(size_t i=0; faceLabel==labelMax && i<between.size(); ++i)
                            if( help::areFacesEqual(nf, between[i]) )
                            {
                                faceLabel = -1 - label(i);
                                ++nUsed[i];
                            }
                        if( faceLabel == labelMax )
                        {
                            between.push_back(nf);
                            nUsed.push_back(1);
                            faceLabel = -label(between.size());
                        }
                        p.faces.push_back(faceLabel);
                    }
                    if( good ) use.forEach([&](const auto&, const label uses) { if( uses != 2 ) good = false; });
                    if( !good ) break;
                }
                for(const label n : nUsed) if( n != 2 ) good = false;

                p.good = good;
                p.nCells = cellsFromCell.size();
                if( good )
                    for(const DynList<label, 8>& f : between)
                    {
                        p.newFaces.push_back(f.size());
                        forAll(f, pI) p.newFaces.push_back(f[pI]);
                    }
            }

            # ifdef USE_OMP
            # pragma omp critical(splitPrismsSwept)
            # endif
            {
                swept.parents += mine.parents;
                swept.children += mine.children;
                swept.skipped += mine.skipped;
            }
        }
    };

    //- the cells of these prisms, once their labels are known
    std::vector<label> firstNewFace(prisms.size());
    auto storePrisms =
    [&](const label from, const label upTo)
    {
        # ifdef USE_OMP
        # pragma omp parallel for num_threads(threadBudget::requested()) schedule(dynamic, 64) if( upTo - from > 1000 )
        # endif
        for(label cellI=from; cellI<upTo; ++cellI)
        {
            const prismCells& p = prisms[cellI - from];
            if( refType[cellI] != 1 || !p.good ) continue;

            const label* at = p.faces.data();
            for(label cI=0; cI<p.nCells; ++cI)
            {
                const label newCellI = cI ? firstNewCell[cellI] + cI - 1 : cellI;
                cellToBaseBndFace_[newCellI] = cellToBfI[cellI];
                exactVolumeParent[newCellI] = cellI;
                exactVolumeLocalChild[newCellI] = cI;
                exactVolumeRefType[newCellI] = 1;

                cell& c = cells[newCellI];
                c.setSize(*at++);
                forAll(c, fI)
                {
                    const label f = *at++;
                    c[fI] = f >= 0 ? f : firstNewFace[cellI - from] - 1 - f;
                }
            }
        }
    };

    for(label from=0; from<label(refType.size()); from+=nAtOnce)
    {
      const label upTo = Foam::min(from + nAtOnce, label(refType.size()));
      splitPrisms(from, upTo);

      for(label cellI=from; cellI<upTo; ++cellI)
      {
        if( refType[cellI] == 0 )
        {
            // (done: only its faces are split)
        }
        else if( refType[cellI] == 1 )
        {
            prismCells& p = prisms[cellI - from];
            if( p.tellSweep )
                auditExactPrismChildren(cellI, swept, true);

            if( p.good && nCells + p.nCells - 1 <= label(cells.size()) )
            {
                nGeneratedChildrenChecked += p.nCells;
                nCellsNow[cellI] = p.nCells;
                firstNewCell[cellI] = nCells;
                nCells += p.nCells - 1;
                firstNewFace[cellI - from] = newFaces_.size();
                DynList<label, 8> f;
                for(size_t i=0; i<p.newFaces.size(); i+=p.newFaces[i]+1)
                {
                    f.setSize(p.newFaces[i]);
                    forAll(f, pI) f[pI] = p.newFaces[i + 1 + pI];
                    newFaces_.appendList(f);
                }
                continue;
            }
            p.good = false;

            DynList<DynList<DynList<label, 8>, 10>, 64> cellsFromCell;
            if( !generateNewCellsPrism(cellI, cellsFromCell) )
            {
                refinementValid_ = false;
                // The wall faces of the cells that cannot be cut are named,
                // for the split to be made again with those cells whole.
                {
                    const label start = mesh_.boundaries()[0].patchStart();
                    for(label cellJ=cellI; cellJ<upTo; ++cellJ)
                    {
                        if( refType[cellJ] != 1 || prisms[cellJ - from].good )
                            continue;
                        if
                        (
                            cellJ != cellI
                         && generateNewCellsPrism(cellJ, cellsFromCell)
                        )
                            continue;
                        const cell& c = mesh_.cells()[cellJ];
                        forAll(c, cfI)
                        {
                            const label bfI = c[cfI] - start;
                            if( bfI >= 0 && !childrenTurnFaces_.found(bfI) )
                                childrenTurnFaces_.insert(bfI, 1);
                        }
                    }
                }
                WarningIn("void refineBoundaryLayers::generateNewCells()")
                    << "CFMitch V3.5 rejected structurally invalid "
                    << "type-1 prism parent " << cellI
                    << " -- aborting this refinement transaction"
                    << endl;
                return;
            }

            if( !childrenClose(cellsFromCell, cellI, refType[cellI]) )
            {
                keepParentWhole(cellI);
                continue;
            }

            forAll(cellsFromCell, cI)
            {
                const DynList<DynList<label, 8>, 10>& nc = cellsFromCell[cI];

                auditGeneratedChild(nc, cellI, cI, refType[cellI]);

                const label newCellI = checkedNewCellLabel(cellI, cI, refType[cellI]);

                cellToBaseBndFace_[newCellI] = cellToBfI[cellI];
                exactVolumeParent[newCellI] = cellI;
                exactVolumeLocalChild[newCellI] = cI;
                exactVolumeRefType[newCellI] = 1;

                cell& c = cells[newCellI];
                c.setSize(nc.size());
                forAll(nc, fI)
                    c[fI] = faceWith(nc[fI]);
            }
        }
        else if( refType[cellI] == 2 )
        {
            // ---------------------------------------------------------
            // CFMitch V3.6 -- type-2 edge-hex structural preflight.
            //
            // refType==2 only proves that two boundary faces request
            // refinement.  It does NOT prove that the parent is the
            // six-faced topological hex required by refineEdgeHexCell.
            //
            // Validate that assumption before the constructor indexes
            // its FixedList<...,6> directional storage.
            // ---------------------------------------------------------

            // CFMitch V3.8: retain the original parent while generated
            // child zero reuses and overwrites cells[cellI].
            const cell type2Parent(cells[cellI]);

            FixedList<label, 2> type2BfI(-1);
            FixedList<label, 2> type2BoundaryLocalFace(-1);

            label type2ActiveBoundaryFaces = 0;
            bool type2ParentValid = true;
            word type2FailureReason("none");

            if( type2Parent.size() != 6 )
            {
                type2ParentValid = false;
                type2FailureReason = "parentNotSixFaced";
            }

            const label type2StartBoundary =
                childSweepBoundaries.size()
              ? childSweepBoundaries[0].patchStart()
              : -1;

            std::map<std::pair<label,label>, label>
                type2ParentEdgeUse;

            if( type2ParentValid )
            {
                forAll(type2Parent, parentLocalFI)
                {
                    const label parentFaceI =
                        type2Parent[parentLocalFI];

                    if
                    (
                        parentFaceI < 0
                     || parentFaceI >= label(faces.size())
                    )
                    {
                        type2ParentValid = false;
                        type2FailureReason =
                            "parentFaceOutOfRange";
                        break;
                    }

                    const face& parentFace =
                        faces[parentFaceI];

                    if( parentFace.size() < 3 )
                    {
                        type2ParentValid = false;
                        type2FailureReason =
                            "parentFaceTooSmall";
                        break;
                    }

                    forAll(parentFace, parentPointI)
                    {
                        const label a =
                            parentFace[parentPointI];

                        const label b =
                            parentFace
                            [
                                (parentPointI+1)
                              % parentFace.size()
                            ];

                        if
                        (
                            a < 0
                         || b < 0
                         || a >= label(mesh_.points().size())
                         || b >= label(mesh_.points().size())
                         || a == b
                        )
                        {
                            type2ParentValid = false;
                            type2FailureReason =
                                "parentFaceBadEdge";
                            break;
                        }

                        ++type2ParentEdgeUse
                        [
                            std::make_pair
                            (
                                Foam::min(a,b),
                                Foam::max(a,b)
                            )
                        ];
                    }

                    if( !type2ParentValid )
                        break;

                    const label bfI =
                        parentFaceI - type2StartBoundary;

                    if
                    (
                        bfI >= 0
                     && bfI < label(nLayersAtBndFace_.size())
                     && nLayersAtBndFace_[bfI] > 1
                    )
                    {
                        if( type2ActiveBoundaryFaces < 2 )
                        {
                            type2BfI
                            [
                                type2ActiveBoundaryFaces
                            ] = bfI;

                            type2BoundaryLocalFace
                            [
                                type2ActiveBoundaryFaces
                            ] = parentLocalFI;
                        }

                        ++type2ActiveBoundaryFaces;
                    }
                }
            }

            if
            (
                type2ParentValid
             && type2ActiveBoundaryFaces != 2
            )
            {
                type2ParentValid = false;
                type2FailureReason =
                    "activeBoundaryFaceCount";
            }

            if( type2ParentValid )
            {
                for
                (
                    std::map
                    <
                        std::pair<label,label>,
                        label
                    >::const_iterator edgeIt =
                        type2ParentEdgeUse.begin();

                    edgeIt != type2ParentEdgeUse.end();
                    ++edgeIt
                )
                {
                    if( edgeIt->second != 2 )
                    {
                        type2ParentValid = false;
                        type2FailureReason =
                            "parentShellOpen";
                        break;
                    }
                }
            }

            label type2CommonEdgeCount = 0;

            if( type2ParentValid )
            {
                const face& activeFace0 =
                    faces
                    [
                        type2Parent
                        [
                            type2BoundaryLocalFace[0]
                        ]
                    ];

                const face& activeFace1 =
                    faces
                    [
                        type2Parent
                        [
                            type2BoundaryLocalFace[1]
                        ]
                    ];

                forAll(activeFace0, edge0I)
                {
                    const label a0 =
                        activeFace0[edge0I];

                    const label b0 =
                        activeFace0
                        [
                            (edge0I+1)
                          % activeFace0.size()
                        ];

                    const label lo0 = Foam::min(a0,b0);
                    const label hi0 = Foam::max(a0,b0);

                    forAll(activeFace1, edge1I)
                    {
                        const label a1 =
                            activeFace1[edge1I];

                        const label b1 =
                            activeFace1
                            [
                                (edge1I+1)
                              % activeFace1.size()
                            ];

                        if
                        (
                            lo0 == Foam::min(a1,b1)
                         && hi0 == Foam::max(a1,b1)
                        )
                        {
                            ++type2CommonEdgeCount;
                        }
                    }
                }

                if( type2CommonEdgeCount != 1 )
                {
                    type2ParentValid = false;
                    type2FailureReason =
                        "refinedFacesDoNotShareOneEdge";
                }
            }

            if( !type2ParentValid )
            {
                refinementValid_ = false;

                WarningIn
                (
                    "void refineBoundaryLayers::generateNewCells()"
                )
                    << "CFMITCH V3.6 EDGEHEX PREFLIGHT FAIL:"
                    << " parent=" << cellI
                    << " nFaces=" << type2Parent.size()
                    << " activeBoundaryFaces="
                    << type2ActiveBoundaryFaces
                    << " bfI=("
                    << type2BfI[0] << " "
                    << type2BfI[1] << ")"
                    << " commonEdges="
                    << type2CommonEdgeCount
                    << " reason="
                    << type2FailureReason
                    << " -- rejecting refinement transaction"
                    << endl;

                return;
            }

            //- generate new cells from a topologically validated hex
            //- where two boundary-layer directions intersect.
            refineEdgeHexCell refEdgeHex(cellI, *this);

            const DynList
            <
                DynList<DynList<label, 4>, 6>,
                256
            >& cellsFromCell =
                refEdgeHex.newCells();

            // ----------------------------------------------------
            // V10I: exact parent-side junction context.
            //
            // type2BfI[] was obtained from the two active boundary
            // faces validated by the V3.6 preflight above.
            // ----------------------------------------------------
            if( !childrenClose(cellsFromCell, cellI, refType[cellI]) )
            {
                keepParentWhole(cellI);
                continue;
            }


            forAll(cellsFromCell, cI)
            {
                const DynList<DynList<label, 4>, 6>& nc =
                    cellsFromCell[cI];

                if
                (
                    !auditGeneratedChild
                    (
                        nc,
                        cellI,
                        cI,
                        refType[cellI]
                    )
                )
                {
                    // -------------------------------------------------
                    // CFMitch V3.7 -- first-failure edge-hex forensic.
                    //
                    // Diagnostic only.  V3.6 still rejects the child
                    // before commitment and restores Q0.
                    // -------------------------------------------------

                    const label forensicLayers0 =
                        (
                            type2BfI[0] >= 0
                         && type2BfI[0] <
                            label(nLayersAtBndFace_.size())
                        )
                      ? nLayersAtBndFace_[type2BfI[0]]
                      : -1;

                    const label forensicLayers1 =
                        (
                            type2BfI[1] >= 0
                         && type2BfI[1] <
                            label(nLayersAtBndFace_.size())
                        )
                      ? nLayersAtBndFace_[type2BfI[1]]
                      : -1;

                    Info
                        << "CFMITCH V3.7 EDGEHEX FORENSIC BEGIN:"
                        << " parent=" << cellI
                        << " childLocal=" << cI
                        << " parentFaces=" << type2Parent.size()
                        << " generatedChildren="
                        << cellsFromCell.size()
                        << " bfI=("
                        << type2BfI[0] << " "
                        << type2BfI[1] << ")"
                        << " localBoundaryFaces=("
                        << type2BoundaryLocalFace[0] << " "
                        << type2BoundaryLocalFace[1] << ")"
                        << " layers=("
                        << forensicLayers0 << " "
                        << forensicLayers1 << ")"
                        << endl;

                    forAll(type2Parent, forensicParentLocalFI)
                    {
                        const label forensicSourceFaceI =
                            type2Parent[forensicParentLocalFI];

                        const label forensicBfI =
                            forensicSourceFaceI
                          - type2StartBoundary;

                        label forensicRequestedLayers = -1;

                        if
                        (
                            forensicBfI >= 0
                         && forensicBfI <
                            label(nLayersAtBndFace_.size())
                        )
                        {
                            forensicRequestedLayers =
                                nLayersAtBndFace_
                                [
                                    forensicBfI
                                ];
                        }

                        Info
                            << "CFMITCH V3.7 EDGEHEX PARENT FACE:"
                            << " parent=" << cellI
                            << " localFace="
                            << forensicParentLocalFI
                            << " sourceFace="
                            << forensicSourceFaceI
                            << " bfI=" << forensicBfI
                            << " requestedLayers="
                            << forensicRequestedLayers;

                        if
                        (
                            forensicSourceFaceI >= 0
                         && forensicSourceFaceI <
                            label(faces.size())
                        )
                        {
                            Info
                                << " oldPoints="
                                << faces[forensicSourceFaceI];
                        }
                        else
                        {
                            Info << " oldPoints=OUT_OF_RANGE";
                        }

                        label forensicDerivedCount = 0;

                        if
                        (
                            forensicSourceFaceI >= 0
                         && forensicSourceFaceI <
                            label(facesFromFace_.size())
                        )
                        {
                            forensicDerivedCount =
                                facesFromFace_.sizeOfRow
                                (
                                    forensicSourceFaceI
                                );
                        }

                        Info
                            << " derivedCount="
                            << forensicDerivedCount
                            << endl;

                        if
                        (
                            forensicSourceFaceI < 0
                         || forensicSourceFaceI >=
                            label(facesFromFace_.size())
                        )
                        {
                            continue;
                        }

                        forAllRow
                        (
                            facesFromFace_,
                            forensicSourceFaceI,
                            forensicDerivedI
                        )
                        {
                            const label forensicDerivedFaceI =
                                facesFromFace_
                                (
                                    forensicSourceFaceI,
                                    forensicDerivedI
                                );

                            Info
                                << "CFMITCH V3.7 EDGEHEX DERIVED FACE:"
                                << " parent=" << cellI
                                << " sourceLocal="
                                << forensicParentLocalFI
                                << " sourceFace="
                                << forensicSourceFaceI
                                << " derivedLocal="
                                << forensicDerivedI
                                << " derivedFace="
                                << forensicDerivedFaceI;

                            if
                            (
                                forensicDerivedFaceI >= 0
                             && forensicDerivedFaceI <
                                label(newFaces_.size())
                            )
                            {
                                Info
                                    << " points="
                                    << newFaces_
                                       [
                                           forensicDerivedFaceI
                                       ];
                            }
                            else
                            {
                                Info << " points=OUT_OF_RANGE";
                            }

                            Info << endl;
                        }
                    }

                    forAll(nc, forensicChildLocalFI)
                    {
                        label forensicMatchedSource = -1;
                        label forensicMatchedDerived = -1;

                        forAll(type2Parent, forensicParentLocalFI)
                        {
                            const label forensicSourceFaceI =
                                type2Parent[forensicParentLocalFI];

                            if
                            (
                                forensicSourceFaceI < 0
                             || forensicSourceFaceI >=
                                label(facesFromFace_.size())
                            )
                            {
                                continue;
                            }

                            forAllRow
                            (
                                facesFromFace_,
                                forensicSourceFaceI,
                                forensicDerivedI
                            )
                            {
                                const label forensicDerivedFaceI =
                                    facesFromFace_
                                    (
                                        forensicSourceFaceI,
                                        forensicDerivedI
                                    );

                                if
                                (
                                    forensicDerivedFaceI >= 0
                                 && forensicDerivedFaceI <
                                    label(newFaces_.size())
                                 && help::areFacesEqual
                                    (
                                        nc[forensicChildLocalFI],
                                        newFaces_
                                        [
                                            forensicDerivedFaceI
                                        ]
                                    )
                                )
                                {
                                    forensicMatchedSource =
                                        forensicSourceFaceI;

                                    forensicMatchedDerived =
                                        forensicDerivedFaceI;
                                }
                            }
                        }

                        Info
                            << "CFMITCH V3.7 EDGEHEX CHILD FACE:"
                            << " parent=" << cellI
                            << " childLocal=" << cI
                            << " faceLocal="
                            << forensicChildLocalFI
                            << " matchedSource="
                            << forensicMatchedSource
                            << " matchedDerived="
                            << forensicMatchedDerived
                            << " points="
                            << nc[forensicChildLocalFI]
                            << endl;
                    }

                    std::map
                    <
                        std::pair<label,label>,
                        label
                    > forensicEdgeUse;

                    forAll(nc, forensicChildLocalFI)
                    {
                        const DynList<label, 4>& forensicFace =
                            nc[forensicChildLocalFI];

                        forAll(forensicFace, forensicPointI)
                        {
                            const label a =
                                forensicFace[forensicPointI];

                            const label b =
                                forensicFace
                                [
                                    (forensicPointI+1)
                                  % forensicFace.size()
                                ];

                            ++forensicEdgeUse
                            [
                                std::make_pair
                                (
                                    Foam::min(a,b),
                                    Foam::max(a,b)
                                )
                            ];
                        }
                    }

                    for
                    (
                        std::map
                        <
                            std::pair<label,label>,
                            label
                        >::const_iterator forensicEdgeIt =
                            forensicEdgeUse.begin();

                        forensicEdgeIt !=
                            forensicEdgeUse.end();
                        ++forensicEdgeIt
                    )
                    {
                        if( forensicEdgeIt->second == 2 )
                            continue;

                        const label forensicA =
                            forensicEdgeIt->first.first;

                        const label forensicB =
                            forensicEdgeIt->first.second;

                        Info
                            << "CFMITCH V3.7 EDGEHEX BAD EDGE:"
                            << " parent=" << cellI
                            << " childLocal=" << cI
                            << " edge=("
                            << forensicA << " "
                            << forensicB << ")"
                            << " use="
                            << forensicEdgeIt->second;

                        if
                        (
                            forensicA >= 0
                         && forensicB >= 0
                         && forensicA <
                            label(mesh_.points().size())
                         && forensicB <
                            label(mesh_.points().size())
                        )
                        {
                            Info
                                << " p0="
                                << mesh_.points()[forensicA]
                                << " p1="
                                << mesh_.points()[forensicB];
                        }

                        Info << " childFaces=(";

                        forAll(nc, forensicChildLocalFI)
                        {
                            const DynList<label, 4>& forensicFace =
                                nc[forensicChildLocalFI];

                            bool forensicContainsEdge = false;

                            forAll(forensicFace, forensicPointI)
                            {
                                const label a =
                                    forensicFace[forensicPointI];

                                const label b =
                                    forensicFace
                                    [
                                        (forensicPointI+1)
                                      % forensicFace.size()
                                    ];

                                if
                                (
                                    Foam::min(a,b) == forensicA
                                 && Foam::max(a,b) == forensicB
                                )
                                {
                                    forensicContainsEdge = true;
                                    break;
                                }
                            }

                            if( forensicContainsEdge )
                            {
                                Info << " "
                                     << forensicChildLocalFI;
                            }
                        }

                        Info << " )" << endl;
                    }

                    Info
                        << "CFMITCH V3.7 EDGEHEX FORENSIC END:"
                        << " parent=" << cellI
                        << " childLocal=" << cI
                        << endl;

                    refinementValid_ = false;

                    WarningIn
                    (
                        "void refineBoundaryLayers::generateNewCells()"
                    )
                        << "CFMITCH V3.6 EDGEHEX CHILD FAIL:"
                        << " parent=" << cellI
                        << " childLocal=" << cI
                        << " bfI=("
                        << type2BfI[0] << " "
                        << type2BfI[1] << ")"
                        << " -- rejecting before child commitment"
                        << endl;

                    return;
                }

                # ifdef DEBUGLayer
                Pout << "Adding cell " << (cI==0?cellI:nCells)
                     << " originating from cell " << cellI << endl;
                # endif

                const label newCellI =
                    checkedNewCellLabel(cellI, cI, refType[cellI]);
                cellToBaseBndFace_[newCellI] = cellToBfI[cellI];


                cell& c = cells[newCellI];
                c.setSize(nc.size());

                //- find face labels for this cell
                forAll(nc, fI)
                    c[fI] = faceWith(nc[fI]);
            }
        }
        else if( refType[cellI] == 3 )
        {
            //- generate new cells from a hex at a corner where three
            //- layers intersect
            //- generate mostly hex cells
            refineCornerHexCell refCell(cellI, *this);
            const DynList<DynList<DynList<label, 4>, 6>, 256>& cellsFromCell =
                refCell.newCells();

            //- new points have been generated
            pointNewFaces.setSize(mesh_.points().size());

            if( !childrenClose(cellsFromCell, cellI, refType[cellI]) )
            {
                keepParentWhole(cellI);
                continue;
            }

            //- recognise face cells in the graph of new faces
            forAll(cellsFromCell, cI)
            {
                const DynList<DynList<label, 4>, 6>& nc = cellsFromCell[cI];

                auditGeneratedChild(nc, cellI, cI, refType[cellI]);

                const label newCellI =
                    checkedNewCellLabel(cellI, cI, refType[cellI]);
                cellToBaseBndFace_[newCellI] = cellToBfI[cellI];

                cell& c = cells[newCellI];
                c.setSize(nc.size());

                //- find face labels for this cell
                forAll(nc, fI)
                    c[fI] = faceWith(nc[fI]);
            }
        }
        else
        {
            FatalErrorIn
            (
                "void refineBoundaryLayers::generateNewCells()"
            ) << "Cannot refine boundary layer for cell "
              << cellI << abort(FatalError);
        }
      }
      storePrisms(from, upTo);
    }

    VRWGraph newCellsFromCell;
    newCellsFromCell.setSizeAndRowSize(nCellsNow);
    # ifdef USE_OMP
    # pragma omp parallel for num_threads(threadBudget::requested()) schedule(static)
    # endif
    for(label cellI=0; cellI<label(nCellsNow.size()); ++cellI)
        for(label i=0; i<nCellsNow[cellI]; ++i)
            newCellsFromCell(cellI, i) = i ? firstNewCell[cellI] + i - 1 : cellI;

    if( nParentsKeptWhole )
    {
        // the children of those parents were allocated but never made
        cells.setSize(nCells);

        Info<< "Boundary-layer split: " << nParentsKeptWhole
            << " cells kept whole because their layer cells would not close;"
            << " no layers at those cells" << endl;
    }

    part_.next("new cells: closure audits");
    Info << "REFINE_CHILD_CLOSURE"
         << " checked=" << nGeneratedChildrenChecked
         << " bad=" << nGeneratedChildrenBad
         << " badType1=" << nGeneratedBadType1
         << " badType2=" << nGeneratedBadType2
         << " badType3=" << nGeneratedBadType3
         << " badEdges=" << nGeneratedBadEdges
         << " malformedFaces=" << nGeneratedMalformedFaces
         << endl;

    if( nGeneratedChildrenBad > 0 )
    {
        refinementValid_ = false;

        WarningIn
        (
            "void refineBoundaryLayers::generateNewCells()"
        )
            << "CFMITCH V4.4 GENERATED CHILD CLOSURE REJECT:"
            << " badChildren=" << nGeneratedChildrenBad
            << " badType1=" << nGeneratedBadType1
            << " badType2=" << nGeneratedBadType2
            << " badType3=" << nGeneratedBadType3
            << " badEdges=" << nGeneratedBadEdges
            << " malformedFaces=" << nGeneratedMalformedFaces
            << " -- rejecting before face relabel"
            << endl;

        return;
    }

    // REFINE_PRE_RELABEL_CLOSURE_AUDIT
    //
    // Diagnostic only. At this point every cell already references
    // newFaces_, but the final face-list reconstruction/newFaceLabel
    // renumbering has NOT happened yet.
    //
    // This catches both:
    //   - refined cells after face consolidation, and
    //   - refType==0 cells reconstructed from facesFromFace_.
    {
        labelLongList badCellIds;

        label nBadCellsType0 = 0;
        label nBadCellsType1 = 0;
        label nBadCellsType2 = 0;
        label nBadCellsType3 = 0;
        label nBadCellsAppended = 0;

        label nBadEdgesTotal = 0;
        label nBadFaceRefs = 0;
        label nDegenerateFaces = 0;
        label nPinchedBefore = 0;

        for
        (
            const label cellI : openCells
            (
                newFaces_.size(),
                [&](const label f) { return newFaces_.sizeOfRow(f); },
                [&](const label f, const label i) { return newFaces_(f, i); }
            )
        )
        {
            const cell& c = cells[cellI];

            edgeUse.clear();

            bool bad = false;
            label badEdgesThisCell = 0;

            forAll(c, cfI)
            {
                const label faceI = c[cfI];

                if
                (
                    faceI < 0
                 || faceI >= label(newFaces_.size())
                )
                {
                    bad = true;
                    ++nBadFaceRefs;
                    continue;
                }

                const label nPts = newFaces_.sizeOfRow(faceI);

                if( nPts < 3 )
                {
                    bad = true;
                    ++nDegenerateFaces;
                    continue;
                }

                for(label pI=0; pI<nPts; ++pI)
                {
                    const label a = newFaces_(faceI, pI);
                    const label b =
                        newFaces_(faceI, (pI+1)%nPts);

                    if( a == b )
                        bad = true;

                    edgeUse.add(a, b);
                }
            }

            edgeUse.forEach([&](const auto& edge, const label uses)
            {
                // A cell the split leaves whole (type 0) keeps the edges it
                // had. One that touches itself along an edge (four of its
                // faces meet there: a cut cell pinched by a poor surface, as
                // on the propeller) was like that before and is no fault of
                // the split; the whole split used to be thrown away for it.
                if
                (
                    uses == 4
                 && cellI < label(refType.size())
                 && refType[cellI] == 0
                )
                {
                    ++nPinchedBefore;
                    return;
                }
                if( uses != 2 )
                {
                    bad = true;
                    ++badEdgesThisCell;
                    if( badCellIds.size() < 20 )
                        Info << "REFINE_PRE_RELABEL_BAD_EDGE cell=" << cellI
                             << " points=(" << edge.first << ' '
                             << edge.second << ") uses="
                             << uses << " at "
                             << mesh_.points()[edge.first] << ' '
                             << mesh_.points()[edge.second] << endl;
                }
            });

            if( bad )
            {
                badCellIds.append(cellI);
                nBadEdgesTotal += badEdgesThisCell;

                label rt = -1;

                if( cellI < label(refType.size()) )
                {
                    rt = refType[cellI];

                    if( rt == 0 )
                        ++nBadCellsType0;
                    else if( rt == 1 )
                        ++nBadCellsType1;
                    else if( rt == 2 )
                        ++nBadCellsType2;
                    else if( rt == 3 )
                        ++nBadCellsType3;
                }
                else
                {
                    ++nBadCellsAppended;
                }

                if( badCellIds.size() <= 100 )
                {
                    Info << "REFINE_PRE_RELABEL_BAD"
                         << " cell=" << cellI
                         << " refType=" << rt
                         << " nFaces=" << c.size()
                         << " badEdges=" << badEdgesThisCell
                         << endl;
                }
            }
        }

        if( nPinchedBefore > 0 )
            Info << "Layer split: " << nPinchedBefore << " edges where a cell"
                 << " that is not split touches itself (four faces at one"
                 << " edge) are left as they were" << endl;
        Info << "REFINE_PRE_RELABEL_CLOSURE"
             << " cells=" << cells.size()
             << " badCells=" << badCellIds.size()
             << " badType0=" << nBadCellsType0
             << " badType1=" << nBadCellsType1
             << " badType2=" << nBadCellsType2
             << " badType3=" << nBadCellsType3
             << " badAppended=" << nBadCellsAppended
             << " badEdges=" << nBadEdgesTotal
             << " badFaceRefs=" << nBadFaceRefs
             << " degenerateFaces=" << nDegenerateFaces
             << endl;

        if( badCellIds.size() > 0 )
        {
            closureRejectCells_ = badCellIds;
            refinementValid_ = false;

            WarningIn
            (
                "void refineBoundaryLayers::generateNewCells()"
            )
                << "CFMITCH V4.4 PRE-RELABEL CLOSURE REJECT:"
                << " badCells=" << badCellIds.size()
                << " badType0=" << nBadCellsType0
                << " badType1=" << nBadCellsType1
                << " badType2=" << nBadCellsType2
                << " badType3=" << nBadCellsType3
                << " badAppended=" << nBadCellsAppended
                << " badEdges=" << nBadEdgesTotal
                << " badFaceRefs=" << nBadFaceRefs
                << " degenerateFaces=" << nDegenerateFaces
                << " -- rejecting before owner/neighbour relabel"
                << endl;

            return;
        }
    }

    part_.next("new cells: orientation");
    //- check the orientation of new faces, because owner and neighbour cells
    //- may require a face to be flipped
    //
    //- Warm owner/neighbour addressing serially before entering OpenMP.
    //- polyMeshGen explicitly forbids lazy construction of this addressing
    //- from inside a parallel region.
    const label nOrigInternalFaces = mesh_.nInternalFaces();
    const labelList& owner = mesh_.owner();
    const labelList& neighbour = mesh_.neighbour();

    //- One slot per original internal face.  Each fI is owned by exactly
    //- one OpenMP iteration, so these diagnostics require no lock.
    labelList orientationFailureFace(nOrigInternalFaces, -1);
    labelList orientationFailureOwner(nOrigInternalFaces, -1);
    labelList orientationFailureNeighbour(nOrigInternalFaces, -1);

    # ifdef USE_OMP
    # pragma omp parallel num_threads(listThreads(nOrigInternalFaces))
    # endif
    {
        # ifdef USE_OMP
        # pragma omp for schedule(dynamic, 1024)
        # endif
        for(label fI=0;fI<nOrigInternalFaces;++fI)
        {
            const label own = owner[fI];
            const label nei = neighbour[fI];

            if( facesFromFace_.sizeOfRow(fI) == 1 )
                continue;

            forAllRow(facesFromFace_, fI, cfI)
            {
                const label nfI = facesFromFace_(fI, cfI);

                //- find the new owner and neighbour cells of the new face
                label newOwner(-1), newNeighbour(-1);
                forAllRow(newCellsFromCell, own, cI)
                {
                    const cell& cOwn = cells[newCellsFromCell(own, cI)];

                    const label pos = help::positionInList(nfI, cOwn);

                    if( pos >= 0 )
                    {
                        newOwner = newCellsFromCell(own, cI);
                        break;
                    }
                }

                forAllRow(newCellsFromCell, nei, cI)
                {
                    const cell& cNei = cells[newCellsFromCell(nei, cI)];

                    const label pos = help::positionInList(nfI, cNei);

                    if( pos >= 0 )
                    {
                        newNeighbour = newCellsFromCell(nei, cI);
                        break;
                    }
                }

                //- Both reconstructed sides must exist before orientation
                //- can be inferred.  Comparing a valid cell label with -1
                //- can otherwise silently reverse a malformed face.
                if( newOwner < 0 || newNeighbour < 0 )
                {
                    if( orientationFailureFace[fI] < 0 )
                    {
                        orientationFailureFace[fI] = nfI;
                        orientationFailureOwner[fI] = newOwner;
                        orientationFailureNeighbour[fI] = newNeighbour;
                    }

                    continue;
                }

                if( newOwner > newNeighbour )
                {
                    DynList<label> rf;
                    rf.setSize(newFaces_.sizeOfRow(nfI));

                    forAll(rf, i)
                        rf[i] = newFaces_(nfI, i);

                    rf = help::reverseFace(rf);

                    newFaces_.setRow(nfI, rf);
                }
            }
        }
    }

    //- Check reconstruction lookup failures serially.
    label nOrientationLookupFailures = 0;

    forAll(orientationFailureFace, fI)
    {
        if( orientationFailureFace[fI] < 0 )
            continue;

        ++nOrientationLookupFailures;

        if( nOrientationLookupFailures <= 50 )
        {
            Info
                << "REFINE_ORIENTATION_LOOKUP_FAIL"
                << " oldFace=" << fI
                << " newFace=" << orientationFailureFace[fI]
                << " newOwner=" << orientationFailureOwner[fI]
                << " newNeighbour=" << orientationFailureNeighbour[fI]
                << endl;
        }
    }

    if( nOrientationLookupFailures > 0 )
    {
        refinementValid_ = false;

        WarningIn
        (
            "void refineBoundaryLayers::generateNewCells()"
        )
            << "Unable to map "
            << nOrientationLookupFailures
            << " derived internal faces to both reconstructed cells. "
            << "Rejecting refinement before face relabel."
            << endl;

        return;
    }

    part_.next("new cells: faces into the mesh");
    //- update cell sets
    mesh_.updateCellSubsets(newCellsFromCell);
    newCellsFromCell.setSize(0);

    //- point-faces addressing is not needed any more
    pointNewFaces.setSize(0);

    //- copy newFaces to the mesh
    # ifdef DEBUGLayer
    Pout << "Copying internal faces " << endl;
    Pout << "Original number of internal faces " << nOrigInternalFaces << endl;
    # endif

    //- store internal faces originating from existing faces
    labelLongList newFaceLabel(newFaces_.size());
    faces.setSize(newFaces_.size());

    label currFace = 0;

    // (where the faces of each go, counted first: then on all threads)
    std::vector<label> facesUpTo(nOrigInternalFaces + 1, 0);
    label nInternalRelabelMismatch = 0;
    const int nThr = listThreads(newFaces_.size());
    # ifdef USE_OMP
    # pragma omp parallel for num_threads(nThr) schedule(static)
    # endif
    for(label faceI=0;faceI<nOrigInternalFaces;++faceI)
        facesUpTo[faceI + 1] = facesFromFace_.sizeOfRow(faceI);
    runningSums(facesUpTo, 1, nOrigInternalFaces);

    # ifdef USE_OMP
    # pragma omp parallel for num_threads(nThr) schedule(static) reduction(+ : nInternalRelabelMismatch)
    # endif
    for(label faceI=0;faceI<nOrigInternalFaces;++faceI)
    {
        forAllRow(facesFromFace_, faceI, ffI)
        {
            const label newFaceI = facesFromFace_(faceI, ffI);
            const label at = facesUpTo[faceI] + ffI;
            face& f = faces[at];

            // newFaceLabel maps an index in newFaces_ to its final
            // face index in the reconstructed mesh.  Using the final
            // index as both key and value is only valid accidentally
            // when the two are equal.
            if( newFaceI != at )
                ++nInternalRelabelMismatch;

            newFaceLabel[newFaceI] = at;

            f.setSize(newFaces_.sizeOfRow(newFaceI));

            forAll(f, pI)
                f[pI] = newFaces_(newFaceI, pI);
        }
    }
    currFace = facesUpTo[nOrigInternalFaces];

    Info << "REFINE_RELABEL internalDerivedMismatch="
         << nInternalRelabelMismatch
         << " internalDerivedFaces=" << currFace
         << endl;

    //- store newly-generated internal faces
    # ifdef DEBUGLayer
    Pout << "Copying newly generated internal faces" << endl;
    Pout << "nNewInternalFaces " << currFace << endl;
    Pout << "numFacesBefore " << numFacesBefore << endl;
    Pout << "Total number of faces " << newFaces_.size() << endl;
    # endif

    const label nNewAtEnd = newFaces_.size() - numFacesBefore;
    # ifdef USE_OMP
    # pragma omp parallel for num_threads(nThr) schedule(static)
    # endif
    for(label i=0;i<nNewAtEnd;++i)
    {
        newFaceLabel[numFacesBefore + i] = currFace + i;
        face& f = faces[currFace + i];

        f.setSize(newFaces_.sizeOfRow(numFacesBefore + i));

        forAll(f, pI)
            f[pI] = newFaces_(numFacesBefore + i, pI);
    }
    currFace += nNewAtEnd;

    //- store new boundary faces
    # ifdef DEBUGLayer
    Pout << "Copying boundary faces " << endl;
    Pout << "currFace " << currFace << endl;
    Pout << "Faces size " << faces.size() << endl;
    Pout << "Initial number of faces " << facesFromFace_.size() << endl;
    # endif

    PtrList<boundaryPatch>& boundaries = meshModifier.boundariesAccess();
    {
        // (as inside: the places counted first, patch by patch, then all threads)
        std::vector<label> bndFace;
        forAll(boundaries, patchI)
            for(label fI=0;fI<boundaries[patchI].patchSize();++fI)
                bndFace.push_back(boundaries[patchI].patchStart() + fI);
        const label nBnd = bndFace.size();
        std::vector<label> upTo(nBnd + 1, 0);
        # ifdef USE_OMP
        # pragma omp parallel for num_threads(nThr) schedule(static)
        # endif
        for(label i=0;i<nBnd;++i)
            upTo[i + 1] = facesFromFace_.sizeOfRow(bndFace[i]);
        runningSums(upTo, 1, nBnd);
        # ifdef USE_OMP
        # pragma omp parallel for num_threads(nThr) schedule(static)
        # endif
        for(label i=0;i<nBnd;++i)
            forAllRow(facesFromFace_, bndFace[i], nfI)
            {
                const label at = currFace + upTo[i] + nfI;
                face& f = faces[at];

                //- update the new label
                const label origFaceI = facesFromFace_(bndFace[i], nfI);
                newFaceLabel[origFaceI] = at;
                facesFromFace_(bndFace[i], nfI) = at;

                //- copy the face into the mesh
                f.setSize(newFaces_.sizeOfRow(origFaceI));
                forAll(f, pI)
                    f[pI] = newFaces_(origFaceI, pI);
            }
        label i = 0;
        forAll(boundaries, patchI)
        {
            //- update patch
            const label end = i + boundaries[patchI].patchSize();
            boundaries[patchI].patchStart() = currFace + upTo[i];
            boundaries[patchI].patchSize() = upTo[end] - upTo[i];
            i = end;
        }
        currFace += upTo[nBnd];
    }

    if( Pstream::parRun() )
    {
        # ifdef DEBUGLayer
        Pout << "Copying processor faces" << endl;
        # endif

        //- copy faces at inter-processor boundaries
        PtrList<processorBoundaryPatch>& procBoundaries =
            meshModifier.procBoundariesAccess();

        forAll(procBoundaries, patchI)
        {
            const label start = procBoundaries[patchI].patchStart();
            const label size = procBoundaries[patchI].patchSize();

            const label newStart = currFace;
            label nNewFacesInPatch(0);
            for(label fI=0;fI<size;++fI)
            {
                const label faceI = start + fI;
                forAllRow(facesFromFace_, faceI, nfI)
                {
                    face& f = faces[currFace];

                    //- update the new label
                    const label origFaceI = facesFromFace_(faceI, nfI);
                    newFaceLabel[origFaceI] = currFace;
                    facesFromFace_(faceI, nfI) = currFace;
                    ++currFace;

                    //- copy the face into the mesh
                    f.setSize(newFaces_.sizeOfRow(origFaceI));
                    forAll(f, pI)
                        f[pI] = newFaces_(origFaceI, pI);

                    ++nNewFacesInPatch;
                }
            }

            //- update patch
            procBoundaries[patchI].patchStart() = newStart;
            procBoundaries[patchI].patchSize() = nNewFacesInPatch;
        }
    }

    # ifdef DEBUGLayer
    Pout << "Faces after refinement " << faces << endl;
    Pout << "newFaceLabel " << newFaceLabel << endl;
    # endif

    //- update face subsets
    mesh_.updateFaceSubsets(facesFromFace_);
    facesFromFace_.setSize(0);
    newFaces_.setSize(0);

    part_.next("new cells: cells to faces");
    //- update cells to match the faces
    # ifdef DEBUGLayer
    Pout << "Updating cells to match new faces" << endl;
    # endif

    # ifdef USE_OMP
    # pragma omp parallel for num_threads(listThreads(cells.size())) schedule(static)
    # endif
    forAll(cells, cellI)
    {
        cell& c = cells[cellI];

        forAll(c, fI)
            c[fI] = newFaceLabel[c[fI]];
    }

    part_.next("new cells: quad fans");
    // =================================================================
    // CFMITCH V5.7a QUAD-FAN ESCAPE
    //
    // Mechanism established by cfmitchTetLocationDiag:
    //
    //   * ordinary cross-layer quad shared-base failures are reproduced
    //     exactly by physical owner/neighbour triangle-plane clearance;
    //
    //   * a four-triangle fan through the existing OpenFOAM face centre
    //     virtually recovers ~96.56% of those failures;
    //
    //   * this topology escape requires zero movement of the four
    //     existing BL vertices.
    //
    // IMPORTANT:
    //
    // This runs only AFTER the normal BL child cells and final face labels
    // have been constructed.  Therefore four fan triangles are explicitly
    // attached to the SAME two already-existing cells.  They are NOT put
    // through facesFromFace_, whose row multiplicity has layer-position
    // semantics in the ordinary child-cell generators.
    //
    // V5.7a is deliberately SERIAL-ONLY and capped at 2048 applied faces
    // for the first topology-plumbing experiment.
    // =================================================================

    if( cfmitchV57QuadFanEscape_ )
    {
        const label v57ApplyCap = 2048;

        if( Pstream::parRun() )
        {
            Info
                << "CFMITCH V5.7a QUAD-FAN:"
                << " enabled=yes"
                << " applied=0"
                << " reason=serialOnly"
                << endl;
        }
        else
        {
            // The final faces/cells were just reconstructed above.
            // Invalidate old addressing before asking polyMeshGen for
            // owner/neighbour and geometric centres of THIS topology.
            meshModifier.clearAll();

            const label v57NInternal =
                mesh_.nInternalFaces();

            const label v57OldFaceCount =
                faces.size();

            const label v57OldPointCount =
                mesh_.points().size();

            const labelList v57Owner(mesh_.owner());
            const labelList v57Neighbour(mesh_.neighbour());

            const vectorField v57FaceCentres
            (
                mesh_.addressingData().faceCentres()
            );

            const vectorField v57FaceAreas
            (
                mesh_.addressingData().faceAreas()
            );

            const vectorField v57CellCentres
            (
                mesh_.addressingData().cellCentres()
            );

            pointFieldPMG& v57Points =
                meshModifier.pointsAccess();

            boolList v57Selected(v57NInternal, false);

            label v57RegularColumnQuads = 0;
            label v57PhysicalFail = 0;
            label v57Recoverable = 0;
            label v57SelectedCount = 0;

            label v57Degenerate = 0;
            label v57NotSix = 0;
            label v57NotSameColumn = 0;

            // CFMITCH V5.7b accumulated post-fan hard-admission telemetry.
            label v57HardEvaluated = 0;
            label v57HardSafe = 0;
            label v57HardRejected = 0;
            label v57HardRejectInvalid = 0;
            label v57HardRejectVolume = 0;
            label v57HardRejectPyramid = 0;
            label v57HardRejectNonOrth = 0;

            scalar v57SelectedClearMin = GREAT;
            scalar v57SelectedClearMax = -GREAT;
            scalar v57SelectedClearSum = scalar(0);

            const label v57BoundaryStart =
                boundaries.size()
              ? boundaries[0].patchStart()
              : label(faces.size());

            bool v57LayoutOK =
            (
                v57BoundaryStart == v57NInternal
             && v57Owner.size() == v57OldFaceCount
             && v57Neighbour.size() == v57OldFaceCount
             && v57FaceCentres.size() == v57OldFaceCount
             && v57FaceAreas.size() == v57OldFaceCount
             && v57CellCentres.size() == cells.size()
             && v57Points.size() == v57OldPointCount
            );

            if( !v57LayoutOK )
            {
                Info
                    << "CFMITCH V5.7a QUAD-FAN LAYOUT REJECT:"
                    << " nInternal=" << v57NInternal
                    << " boundaryStart=" << v57BoundaryStart
                    << " faces=" << v57OldFaceCount
                    << " owner=" << v57Owner.size()
                    << " neighbour=" << v57Neighbour.size()
                    << " faceCentres=" << v57FaceCentres.size()
                    << " faceAreas=" << v57FaceAreas.size()
                    << " cells=" << cells.size()
                    << " cellCentres=" << v57CellCentres.size()
                    << " points=" << v57Points.size()
                    << endl;
            }
            else
            {
                // -----------------------------------------------------
                // =====================================================
            // CFMITCH V5.7b ACCUMULATED HARD ADMISSION
            //
            // V5.7a checked each prospective fan against PRE-FAN cached
            // cell centres.  But replacing one quad by four triangles
            // changes primitiveMesh's face-weighted cell-centre calculation.
            //
            // A cell may also contain more than one selected fan.  Therefore
            // every tentative candidate below is evaluated against the full
            // ACCUMULATED virtual topology represented by v57Selected.
            //
            // This is a read-only prospective transaction.  The real mesh
            // topology is not changed until the existing V5.7 apply block.
            // =====================================================

            // ---------------------------------------------------------
            // Exact OpenFOAM face::areaAndCentre() parity for an existing
            // old face.  This mirrors v1OFFaceCentreArea below.
            // ---------------------------------------------------------

            auto v57OFFaceCentreArea =
            [&]
            (
                const face& f,
                point& fCtr,
                vector& fArea
            ) -> bool
            {
                const label nPoints =
                    f.size();

                if( nPoints < 3 )
                    return false;

                forAll(f, pi)
                {
                    const label pointI =
                        f[pi];

                    if
                    (
                        pointI < 0
                     || pointI >= label(v57Points.size())
                    )
                        return false;
                }

                if( nPoints == 3 )
                {
                    const point& p0 =
                        v57Points[f[0]];

                    const point& p1 =
                        v57Points[f[1]];

                    const point& p2 =
                        v57Points[f[2]];

                    fArea =
                        scalar(0.5)
                       *((p1-p0)^(p2-p0));

                    fCtr =
                        (scalar(1)/scalar(3))
                       *(p0+p1+p2);

                    return
                    (
                        !help::isnan(fCtr)
                     && !help::isinf(fCtr)
                     && std::isfinite(mag(fArea))
                    );
                }

                point pAvg(vector::zero);

                forAll(f, pi)
                    pAvg += v57Points[f[pi]];

                pAvg /= scalar(nPoints);

                vector sumA(vector::zero);

                forAll(f, pi)
                {
                    const point& fp =
                        v57Points[f[pi]];

                    const point& fpNext =
                        v57Points[f.nextLabel(pi)];

                    const vector a =
                        (fpNext-fp)^(pAvg-fp);

                    sumA += a;
                }

                const scalar sumAMag =
                    mag(sumA);

                if
                (
                    !std::isfinite(sumAMag)
                 || sumAMag <= rootVSmall
                )
                    return false;

                const vector sumAHat =
                    normalised(sumA);

                scalar sumAn = scalar(0);
                vector sumAnc(vector::zero);

                forAll(f, pi)
                {
                    const point& fp =
                        v57Points[f[pi]];

                    const point& fpNext =
                        v57Points[f.nextLabel(pi)];

                    const vector a =
                        (fpNext-fp)^(pAvg-fp);

                    const vector c =
                        fp + fpNext + pAvg;

                    const scalar an =
                        a & sumAHat;

                    sumAn += an;
                    sumAnc += an*c;
                }

                fArea =
                    scalar(0.5)*sumA;

                if( sumAn > vSmall )
                {
                    fCtr =
                        (scalar(1)/scalar(3))
                       *sumAnc/sumAn;
                }
                else
                {
                    fCtr = pAvg;
                }

                return
                (
                    !help::isnan(fCtr)
                 && !help::isinf(fCtr)
                 && std::isfinite(mag(fArea))
                );
            };


            // ---------------------------------------------------------
            // Geometry for one face in the virtual topology.
            //
            // pieceI=0 for an untouched old face.
            //
            // A selected old quad contributes:
            //   piece 0 = p0 p1 x
            //   piece 1 = p1 p2 x
            //   piece 2 = p2 p3 x
            //   piece 3 = p3 p0 x
            //
            // x is exactly the point the existing APPLY code will append:
            // v57FaceCentres[oldFaceI].
            // ---------------------------------------------------------

            auto v57VirtualFaceCentreArea =
            [&]
            (
                const label oldFaceI,
                const label pieceI,
                point& fCtr,
                vector& fArea
            ) -> bool
            {
                if
                (
                    oldFaceI < 0
                 || oldFaceI >= v57OldFaceCount
                )
                    return false;

                const bool split =
                (
                    oldFaceI < v57NInternal
                 && v57Selected[oldFaceI]
                );

                if( !split )
                {
                    if( pieceI != 0 )
                        return false;

                    return
                        v57OFFaceCentreArea
                        (
                            faces[oldFaceI],
                            fCtr,
                            fArea
                        );
                }

                if( pieceI < 0 || pieceI >= 4 )
                    return false;

                const face& f =
                    faces[oldFaceI];

                if( f.size() != 4 )
                    return false;

                const label aI =
                    f[pieceI];

                const label bI =
                    f[(pieceI+1)%4];

                if
                (
                    aI < 0
                 || bI < 0
                 || aI >= label(v57Points.size())
                 || bI >= label(v57Points.size())
                )
                    return false;

                const point& a =
                    v57Points[aI];

                const point& b =
                    v57Points[bI];

                const point& x =
                    v57FaceCentres[oldFaceI];

                fCtr =
                    (scalar(1)/scalar(3))
                   *(a+b+x);

                fArea =
                    scalar(0.5)
                   *((b-a)^(x-a));

                const scalar areaMag =
                    mag(fArea);

                return
                (
                    !help::isnan(fCtr)
                 && !help::isinf(fCtr)
                 && std::isfinite(areaMag)
                 && areaMag > rootVSmall
                );
            };


            // ---------------------------------------------------------
            // Exact signed OpenFOAM-style cell centre/volume under the
            // accumulated virtual fan topology.
            //
            // Mirrors v1OFCellCentreVolume / primitiveMesh:
            //
            //   cEst = arithmetic mean of all virtual face centres
            //   pyr3 = Sf & (Cf-cEst), outward for this cell
            //   C    = sum(pyr3*Cp)/sum(pyr3)
            // ---------------------------------------------------------

            auto v57VirtualCellCentreVolume =
            [&]
            (
                const label cellI,
                point& cellCtr,
                scalar& cellVol
            ) -> bool
            {
                if
                (
                    cellI < 0
                 || cellI >= label(cells.size())
                )
                    return false;

                const cell& c =
                    cells[cellI];

                if( c.empty() )
                    return false;

                label nVirtualFaces = 0;

                forAll(c, cfI)
                {
                    const label oldFaceI =
                        c[cfI];

                    if
                    (
                        oldFaceI < 0
                     || oldFaceI >= v57OldFaceCount
                    )
                        return false;

                    nVirtualFaces +=
                    (
                        oldFaceI < v57NInternal
                     && v57Selected[oldFaceI]
                    )
                  ? label(4)
                  : label(1);
                }

                if( nVirtualFaces <= 0 )
                    return false;

                point cEst(vector::zero);

                forAll(c, cfI)
                {
                    const label oldFaceI =
                        c[cfI];

                    const label nPieces =
                    (
                        oldFaceI < v57NInternal
                     && v57Selected[oldFaceI]
                    )
                  ? label(4)
                  : label(1);

                    for
                    (
                        label pieceI=0;
                        pieceI<nPieces;
                        ++pieceI
                    )
                    {
                        point fc(vector::zero);
                        vector fa(vector::zero);

                        if
                        (
                            !v57VirtualFaceCentreArea
                            (
                                oldFaceI,
                                pieceI,
                                fc,
                                fa
                            )
                        )
                            return false;

                        cEst += fc;
                    }
                }

                cEst /= scalar(nVirtualFaces);

                point weightedCentre(vector::zero);
                scalar vol3 = scalar(0);

                forAll(c, cfI)
                {
                    const label oldFaceI =
                        c[cfI];

                    const label nPieces =
                    (
                        oldFaceI < v57NInternal
                     && v57Selected[oldFaceI]
                    )
                  ? label(4)
                  : label(1);

                    for
                    (
                        label pieceI=0;
                        pieceI<nPieces;
                        ++pieceI
                    )
                    {
                        point fc(vector::zero);
                        vector fa(vector::zero);

                        if
                        (
                            !v57VirtualFaceCentreArea
                            (
                                oldFaceI,
                                pieceI,
                                fc,
                                fa
                            )
                        )
                            return false;

                        scalar pyr3Vol =
                            fa & (fc-cEst);

                        if( v57Owner[oldFaceI] != cellI )
                            pyr3Vol *= scalar(-1);

                        const point pc =
                            scalar(0.75)*fc
                          + scalar(0.25)*cEst;

                        weightedCentre +=
                            pyr3Vol*pc;

                        vol3 +=
                            pyr3Vol;
                    }
                }

                if( Foam::mag(vol3) > vSmall )
                    cellCtr = weightedCentre/vol3;
                else
                    cellCtr = cEst;

                cellVol =
                    vol3/scalar(3);

                return
                (
                    !help::isnan(cellCtr)
                 && !help::isinf(cellCtr)
                 && std::isfinite(cellVol)
                );
            };


            // ---------------------------------------------------------
            // Hard quality of one old face under the current accumulated
            // virtual topology.
            //
            // For untouched polygon faces, use pyramidPointFaceRef exactly
            // as the established V1 OF-parity evaluator does.
            //
            // For selected fan triangles, the exact signed pyramid volume
            // is Sf & (Cf-C)/3.
            // ---------------------------------------------------------

            auto v57AuditOldFaceHard =
            [&]
            (
                const label oldFaceI,
                bool& badInvalid,
                bool& badVolume,
                bool& badPyramid,
                bool& badNonOrth
            )
            {
                if
                (
                    oldFaceI < 0
                 || oldFaceI >= v57OldFaceCount
                )
                {
                    badInvalid = true;
                    return;
                }

                const label own =
                    v57Owner[oldFaceI];

                const label nei =
                    v57Neighbour[oldFaceI];

                if
                (
                    own < 0
                 || own >= label(cells.size())
                 || nei < -1
                 || nei >= label(cells.size())
                )
                {
                    badInvalid = true;
                    return;
                }

                point ownCc(vector::zero);
                scalar ownVol = scalar(0);

                if
                (
                    !v57VirtualCellCentreVolume
                    (
                        own,
                        ownCc,
                        ownVol
                    )
                )
                {
                    badInvalid = true;
                    return;
                }

                if( ownVol <= scalar(0) )
                    badVolume = true;

                point neiCc(vector::zero);
                scalar neiVol = scalar(0);

                if( nei >= 0 )
                {
                    if
                    (
                        !v57VirtualCellCentreVolume
                        (
                            nei,
                            neiCc,
                            neiVol
                        )
                    )
                    {
                        badInvalid = true;
                        return;
                    }

                    if( neiVol <= scalar(0) )
                        badVolume = true;
                }

                const bool split =
                (
                    oldFaceI < v57NInternal
                 && v57Selected[oldFaceI]
                );

                if( !split )
                {
                    point fc(vector::zero);
                    vector fa(vector::zero);

                    if
                    (
                        !v57VirtualFaceCentreArea
                        (
                            oldFaceI,
                            0,
                            fc,
                            fa
                        )
                    )
                    {
                        badInvalid = true;
                        return;
                    }

                    const scalar ownerPyrVol =
                        pyramidPointFaceRef
                        (
                            faces[oldFaceI],
                            ownCc
                        ).mag(v57Points);

                    if( !std::isfinite(ownerPyrVol) )
                    {
                        badInvalid = true;
                        return;
                    }

                    if( ownerPyrVol > SMALL )
                        badPyramid = true;

                    if( nei >= 0 )
                    {
                        const scalar neighbourPyrVol =
                            pyramidPointFaceRef
                            (
                                faces[oldFaceI],
                                neiCc
                            ).mag(v57Points);

                        if( !std::isfinite(neighbourPyrVol) )
                        {
                            badInvalid = true;
                            return;
                        }

                        if( neighbourPyrVol < -SMALL )
                            badPyramid = true;

                        const vector d =
                            neiCc-ownCc;

                        const scalar orthogonality =
                            (d & fa)
                           /(
                                mag(d)*mag(fa)
                              + rootVSmall
                            );

                        if( !std::isfinite(orthogonality) )
                        {
                            badInvalid = true;
                            return;
                        }

                        if( orthogonality <= SMALL )
                            badNonOrth = true;
                    }

                    return;
                }

                // Selected old quad: audit its four prospective triangles.
                for(label pieceI=0; pieceI<4; ++pieceI)
                {
                    point fc(vector::zero);
                    vector fa(vector::zero);

                    if
                    (
                        !v57VirtualFaceCentreArea
                        (
                            oldFaceI,
                            pieceI,
                            fc,
                            fa
                        )
                    )
                    {
                        badInvalid = true;
                        return;
                    }

                    // Positive means correctly oriented for the owner.
                    const scalar ownerMargin =
                        (
                            fa
                          & (fc-ownCc)
                        )/scalar(3);

                    if( !std::isfinite(ownerMargin) )
                    {
                        badInvalid = true;
                        return;
                    }

                    if( ownerMargin < -SMALL )
                        badPyramid = true;

                    if( nei >= 0 )
                    {
                        // Same stored winding is reversed relative to the
                        // neighbour cell, so positive neighbour margin is:
                        const scalar neighbourMargin =
                           -(
                                fa
                              & (fc-neiCc)
                            )/scalar(3);

                        if( !std::isfinite(neighbourMargin) )
                        {
                            badInvalid = true;
                            return;
                        }

                        if( neighbourMargin < -SMALL )
                            badPyramid = true;

                        const vector d =
                            neiCc-ownCc;

                        const scalar orthogonality =
                            (d & fa)
                           /(
                                mag(d)*mag(fa)
                              + rootVSmall
                            );

                        if( !std::isfinite(orthogonality) )
                        {
                            badInvalid = true;
                            return;
                        }

                        if( orthogonality <= SMALL )
                            badNonOrth = true;
                    }
                }
            };


            // ---------------------------------------------------------
            // CFMITCH V5.7c INCREMENTAL SEVERE-NONORTH ADMISSION
            //
            // Exact OpenFOAM-13 checkMesh severe-face parity:
            //
            //     dDotS =
            //         (d & S)/(mag(d)*mag(S) + vSmall)
            //
            // checkMesh default nonOrthThreshold = 70 degrees,
            // and a face is severe when:
            //
            //     dDotS < cos(70 degrees)
            //
            // Do NOT reject a candidate merely because its local
            // neighbourhood already contains a severe face.
            //
            // Instead count the exact local severe-face population
            // before and after the tentative fan and reject only an
            // INCREASE.
            //
            // An untouched old face contributes one prospective face.
            // A selected old quad contributes its four prospective
            // triangle faces exactly as written by V5.7.
            // ---------------------------------------------------------

            const scalar v57SevereNonOrthThreshold =
                scalar(0.34202014332566873304);


            auto v57CountOldFaceSevere =
            [&]
            (
                const label oldFaceI,
                label& severeCount,
                bool& badInvalid
            ) -> bool
            {
                if
                (
                    oldFaceI < 0
                 || oldFaceI >= v57OldFaceCount
                )
                {
                    badInvalid = true;
                    return false;
                }

                const label own =
                    v57Owner[oldFaceI];

                const label nei =
                    v57Neighbour[oldFaceI];

                if
                (
                    own < 0
                 || own >= label(cells.size())
                 || nei < -1
                 || nei >= label(cells.size())
                )
                {
                    badInvalid = true;
                    return false;
                }

                // Uncoupled boundary faces are not part of the
                // internal-face non-orthogonality population.
                if( nei < 0 )
                    return true;

                point ownCc(vector::zero);
                point neiCc(vector::zero);

                scalar ownVol = scalar(0);
                scalar neiVol = scalar(0);

                if
                (
                    !v57VirtualCellCentreVolume
                    (
                        own,
                        ownCc,
                        ownVol
                    )
                 || !v57VirtualCellCentreVolume
                    (
                        nei,
                        neiCc,
                        neiVol
                    )
                )
                {
                    badInvalid = true;
                    return false;
                }

                const vector d =
                    neiCc-ownCc;

                const bool split =
                (
                    oldFaceI < v57NInternal
                 && v57Selected[oldFaceI]
                );

                if( !split )
                {
                    point fc(vector::zero);
                    vector fa(vector::zero);

                    if
                    (
                        !v57VirtualFaceCentreArea
                        (
                            oldFaceI,
                            0,
                            fc,
                            fa
                        )
                    )
                    {
                        badInvalid = true;
                        return false;
                    }

                    const scalar dDotS =
                        (d & fa)
                       /(
                            mag(d)*mag(fa)
                          + vSmall
                        );

                    if( !std::isfinite(dDotS) )
                    {
                        badInvalid = true;
                        return false;
                    }

                    if
                    (
                        dDotS
                      < v57SevereNonOrthThreshold
                    )
                    {
                        ++severeCount;
                    }

                    return true;
                }

                // Selected old quad: four prospective triangles.
                for(label pieceI=0; pieceI<4; ++pieceI)
                {
                    point fc(vector::zero);
                    vector fa(vector::zero);

                    if
                    (
                        !v57VirtualFaceCentreArea
                        (
                            oldFaceI,
                            pieceI,
                            fc,
                            fa
                        )
                    )
                    {
                        badInvalid = true;
                        return false;
                    }

                    const scalar dDotS =
                        (d & fa)
                       /(
                            mag(d)*mag(fa)
                          + vSmall
                        );

                    if( !std::isfinite(dDotS) )
                    {
                        badInvalid = true;
                        return false;
                    }

                    if
                    (
                        dDotS
                      < v57SevereNonOrthThreshold
                    )
                    {
                        ++severeCount;
                    }
                }

                return true;
            };


            auto v57CountLocalSevere =
            [&]
            (
                const label own,
                const label nei,
                label& severeCount,
                bool& badInvalid
            ) -> bool
            {
                severeCount = 0;
                badInvalid = false;

                if
                (
                    own < 0
                 || nei < 0
                 || own >= label(cells.size())
                 || nei >= label(cells.size())
                )
                {
                    badInvalid = true;
                    return false;
                }

                const cell& ownCell =
                    cells[own];

                const cell& neiCell =
                    cells[nei];

                // Count all old faces incident on owner.
                forAll(ownCell, cfI)
                {
                    if
                    (
                        !v57CountOldFaceSevere
                        (
                            ownCell[cfI],
                            severeCount,
                            badInvalid
                        )
                    )
                    {
                        return false;
                    }
                }

                // Count neighbour-cell faces not already present in
                // ownerCell.  This prevents counting their shared
                // interface twice.
                forAll(neiCell, cfI)
                {
                    const label oldFaceI =
                        neiCell[cfI];

                    bool alreadyCounted = false;

                    forAll(ownCell, ownCfI)
                    {
                        if
                        (
                            ownCell[ownCfI]
                         == oldFaceI
                        )
                        {
                            alreadyCounted = true;
                            break;
                        }
                    }

                    if( alreadyCounted )
                        continue;

                    if
                    (
                        !v57CountOldFaceSevere
                        (
                            oldFaceI,
                            severeCount,
                            badInvalid
                        )
                    )
                    {
                        return false;
                    }
                }

                return true;
            };


            label v57SoftEvaluated = 0;
            label v57SoftAccepted = 0;
            label v57SoftRejected = 0;
            label v57SoftRejectInvalid = 0;
            label v57SoftRejectSevereIncrease = 0;

            label v57SoftRejectAddedSevereFaces = 0;
            label v57SoftRejectMaxAddedSevere = 0;


            // ---------------------------------------------------------
            // Exact local transaction for a tentative candidate.
            //
            // The caller has already set v57Selected[faceI]=true.
            //
            // Auditing every old face incident on owner and neighbour is
            // important: changing either cell centre can make an UNCHANGED
            // neighbouring face fail a pyramid or non-orthogonality test.
            //
            // Previously selected fans on these cells are automatically
            // re-evaluated using the updated accumulated virtual centres.
            // ---------------------------------------------------------

            auto v57CandidateHardSafe =
            [&]
            (
                const label own,
                const label nei,
                bool& badInvalid,
                bool& badVolume,
                bool& badPyramid,
                bool& badNonOrth
            ) -> bool
            {
                badInvalid = false;
                badVolume = false;
                badPyramid = false;
                badNonOrth = false;

                if
                (
                    own < 0
                 || nei < 0
                 || own >= label(cells.size())
                 || nei >= label(cells.size())
                )
                {
                    badInvalid = true;
                    return false;
                }

                point ownCc(vector::zero);
                point neiCc(vector::zero);

                scalar ownVol = scalar(0);
                scalar neiVol = scalar(0);

                if
                (
                    !v57VirtualCellCentreVolume
                    (
                        own,
                        ownCc,
                        ownVol
                    )
                 || !v57VirtualCellCentreVolume
                    (
                        nei,
                        neiCc,
                        neiVol
                    )
                )
                {
                    badInvalid = true;
                    return false;
                }

                if
                (
                    ownVol <= scalar(0)
                 || neiVol <= scalar(0)
                )
                    badVolume = true;

                const cell& ownCell =
                    cells[own];

                forAll(ownCell, cfI)
                {
                    v57AuditOldFaceHard
                    (
                        ownCell[cfI],
                        badInvalid,
                        badVolume,
                        badPyramid,
                        badNonOrth
                    );

                    if( badInvalid )
                        break;
                }

                if( !badInvalid )
                {
                    const cell& neiCell =
                        cells[nei];

                    forAll(neiCell, cfI)
                    {
                        v57AuditOldFaceHard
                        (
                            neiCell[cfI],
                            badInvalid,
                            badVolume,
                            badPyramid,
                            badNonOrth
                        );

                        if( badInvalid )
                            break;
                    }
                }

                return
                (
                    !badInvalid
                 && !badVolume
                 && !badPyramid
                 && !badNonOrth
                );
            };


            // Selection pass against the frozen pre-fan topology.
                //
                // Restriction to equal cellToBaseBndFace_ provenance
                // isolates successive children of the same BL column,
                // rather than side faces between neighbouring columns.
                // -----------------------------------------------------

                for
                (
                    label faceI = 0;
                    faceI < v57NInternal;
                    ++faceI
                )
                {
                    const face& f = faces[faceI];

                    if( f.size() != 4 )
                        continue;

                    const label own = v57Owner[faceI];
                    const label nei = v57Neighbour[faceI];

                    if
                    (
                        own < 0
                     || nei < 0
                     || own >= label(cells.size())
                     || nei >= label(cells.size())
                    )
                        continue;

                    if
                    (
                        cells[own].size() != 6
                     || cells[nei].size() != 6
                    )
                    {
                        ++v57NotSix;
                        continue;
                    }

                    if
                    (
                        own >= label(cellToBaseBndFace_.size())
                     || nei >= label(cellToBaseBndFace_.size())
                    )
                    {
                        ++v57NotSameColumn;
                        continue;
                    }

                    const label ownBf =
                        cellToBaseBndFace_[own];

                    const label neiBf =
                        cellToBaseBndFace_[nei];

                    if
                    (
                        ownBf < 0
                     || neiBf < 0
                     || ownBf != neiBf
                    )
                    {
                        ++v57NotSameColumn;
                        continue;
                    }

                    ++v57RegularColumnQuads;

                    const point& p0 = v57Points[f[0]];
                    const point& p1 = v57Points[f[1]];
                    const point& p2 = v57Points[f[2]];
                    const point& p3 = v57Points[f[3]];

                    const vector n012 =
                        (p1-p0) ^ (p2-p0);

                    const vector n023 =
                        (p2-p0) ^ (p3-p0);

                    const vector n013 =
                        (p1-p0) ^ (p3-p0);

                    const vector n123 =
                        (p2-p1) ^ (p3-p1);

                    const scalar m012 = mag(n012);
                    const scalar m023 = mag(n023);
                    const scalar m013 = mag(n013);
                    const scalar m123 = mag(n123);

                    if
                    (
                        m012 <= rootVSmall
                     || m023 <= rootVSmall
                     || m013 <= rootVSmall
                     || m123 <= rootVSmall
                    )
                    {
                        ++v57Degenerate;
                        continue;
                    }

                    // -------------------------------------------------
                    // Exact physical sign analogue of the OpenFOAM
                    // shared-base test for the two quad diagonals.
                    //
                    // Face winding is owner -> neighbour.
                    // Correct owner side     => negative signed distance.
                    // Correct neighbour side => positive signed distance.
                    // -------------------------------------------------

                    const scalar own012 =
                        (
                            (v57CellCentres[own]-p0)
                          & n012
                        ) / m012;

                    const scalar own023 =
                        (
                            (v57CellCentres[own]-p0)
                          & n023
                        ) / m023;

                    const scalar nei012 =
                        (
                            (v57CellCentres[nei]-p0)
                          & n012
                        ) / m012;

                    const scalar nei023 =
                        (
                            (v57CellCentres[nei]-p0)
                          & n023
                        ) / m023;

                    const scalar diag02Owner =
                        Foam::min(-own012, -own023);

                    const scalar diag02Neighbour =
                        Foam::min(nei012, nei023);

                    const scalar diag02Common =
                        Foam::min
                        (
                            diag02Owner,
                            diag02Neighbour
                        );

                    const scalar own013 =
                        (
                            (v57CellCentres[own]-p0)
                          & n013
                        ) / m013;

                    const scalar own123 =
                        (
                            (v57CellCentres[own]-p1)
                          & n123
                        ) / m123;

                    const scalar nei013 =
                        (
                            (v57CellCentres[nei]-p0)
                          & n013
                        ) / m013;

                    const scalar nei123 =
                        (
                            (v57CellCentres[nei]-p1)
                          & n123
                        ) / m123;

                    const scalar diag13Owner =
                        Foam::min(-own013, -own123);

                    const scalar diag13Neighbour =
                        Foam::min(nei013, nei123);

                    const scalar diag13Common =
                        Foam::min
                        (
                            diag13Owner,
                            diag13Neighbour
                        );

                    const scalar originalBestCommon =
                        Foam::max
                        (
                            diag02Common,
                            diag13Common
                        );

                    // Existing quad already has a physical shared base.
                    if( originalBestCommon > scalar(0) )
                        continue;

                    ++v57PhysicalFail;

                    // -------------------------------------------------
                    // Virtual four-triangle fan through the EXISTING
                    // OpenFOAM face centre.
                    // -------------------------------------------------

                    const point fc =
                        v57FaceCentres[faceI];

                    scalar fanCommon = GREAT;
                    bool fanValid = true;

                    for(label fp=0; fp<4; ++fp)
                    {
                        const point& a =
                            v57Points[f[fp]];

                        const point& b =
                            v57Points[f[(fp+1)%4]];

                        const vector fn =
                            (b-a) ^ (fc-a);

                        const scalar fm =
                            mag(fn);

                        if( fm <= rootVSmall )
                        {
                            fanValid = false;
                            break;
                        }

                        const scalar ownSigned =
                            (
                                (v57CellCentres[own]-a)
                              & fn
                            ) / fm;

                        const scalar neiSigned =
                            (
                                (v57CellCentres[nei]-a)
                              & fn
                            ) / fm;

                        const scalar thisCommon =
                            Foam::min
                            (
                                -ownSigned,
                                neiSigned
                            );

                        fanCommon =
                            Foam::min
                            (
                                fanCommon,
                                thisCommon
                            );
                    }

                    if
                    (
                        !fanValid
                     || !(fanCommon > scalar(0))
                    )
                        continue;

                    ++v57Recoverable;

                    // -------------------------------------------------
                    // V5.7c accumulated hard + incremental severe
                    // non-orthogonality admission.
                    //
                    // Candidate sequence:
                    //
                    //   current accumulated topology
                    //       -> tentative fan
                    //       -> existing V5.7b hard audit
                    //       -> severe count before/after
                    //
                    // Reject the candidate only if it creates a net
                    // increase in the exact local OpenFOAM >70-degree
                    // face population.
                    // -------------------------------------------------
                    if( v57SelectedCount < v57ApplyCap )
                    {
                        ++v57HardEvaluated;

                        // Tentative transaction.  No actual mesh topology
                        // has changed yet.
                        v57Selected[faceI] = true;

                        bool hardInvalid = false;
                        bool hardVolume = false;
                        bool hardPyramid = false;
                        bool hardNonOrth = false;

                        const bool hardSafe =
                            v57CandidateHardSafe
                            (
                                own,
                                nei,
                                hardInvalid,
                                hardVolume,
                                hardPyramid,
                                hardNonOrth
                            );

                        if( !hardSafe )
                        {
                            // Exact prospective rollback.
                            v57Selected[faceI] = false;

                            ++v57HardRejected;

                            if( hardInvalid )
                                ++v57HardRejectInvalid;

                            if( hardVolume )
                                ++v57HardRejectVolume;

                            if( hardPyramid )
                                ++v57HardRejectPyramid;

                            if( hardNonOrth )
                                ++v57HardRejectNonOrth;

                            continue;
                        }

                        ++v57HardSafe;
                        ++v57SoftEvaluated;

                        // -------------------------------------------------
                        // Baseline accumulated state BEFORE this fan.
                        //
                        // Previously accepted fans remain selected.
                        // Only this candidate is temporarily rolled back.
                        // -------------------------------------------------
                        v57Selected[faceI] = false;

                        label severeBefore = 0;
                        bool severeBeforeInvalid = false;

                        const bool severeBeforeOk =
                            v57CountLocalSevere
                            (
                                own,
                                nei,
                                severeBefore,
                                severeBeforeInvalid
                            );

                        if
                        (
                            !severeBeforeOk
                         || severeBeforeInvalid
                        )
                        {
                            ++v57SoftRejected;
                            ++v57SoftRejectInvalid;

                            // Candidate remains rolled back.
                            continue;
                        }

                        // -------------------------------------------------
                        // Exact accumulated state AFTER this fan.
                        // -------------------------------------------------
                        v57Selected[faceI] = true;

                        label severeAfter = 0;
                        bool severeAfterInvalid = false;

                        const bool severeAfterOk =
                            v57CountLocalSevere
                            (
                                own,
                                nei,
                                severeAfter,
                                severeAfterInvalid
                            );

                        if
                        (
                            !severeAfterOk
                         || severeAfterInvalid
                        )
                        {
                            v57Selected[faceI] = false;

                            ++v57SoftRejected;
                            ++v57SoftRejectInvalid;

                            continue;
                        }

                        if( severeAfter > severeBefore )
                        {
                            const label addedSevere =
                                severeAfter-severeBefore;

                            v57Selected[faceI] = false;

                            ++v57SoftRejected;
                            ++v57SoftRejectSevereIncrease;

                            v57SoftRejectAddedSevereFaces +=
                                addedSevere;

                            v57SoftRejectMaxAddedSevere =
                                Foam::max
                                (
                                    v57SoftRejectMaxAddedSevere,
                                    addedSevere
                                );

                            continue;
                        }

                        ++v57SoftAccepted;
                        ++v57SelectedCount;

                        v57SelectedClearMin =
                            Foam::min
                            (
                                v57SelectedClearMin,
                                fanCommon
                            );

                        v57SelectedClearMax =
                            Foam::max
                            (
                                v57SelectedClearMax,
                                fanCommon
                            );

                        v57SelectedClearSum += fanCommon;
                    }
                }

                Info
                    << "CFMITCH V5.7c QUAD-FAN SELECT:"
                    << " regularColumnQuads="
                    << v57RegularColumnQuads
                    << " physicalFail=" << v57PhysicalFail
                    << " recoverable=" << v57Recoverable
                    << " hardEvaluated=" << v57HardEvaluated
                    << " hardSafe=" << v57HardSafe
                    << " hardRejected=" << v57HardRejected
                    << " hardRejectInvalid=" << v57HardRejectInvalid
                    << " hardRejectVolume=" << v57HardRejectVolume
                    << " hardRejectPyramid=" << v57HardRejectPyramid
                    << " hardRejectNonOrth=" << v57HardRejectNonOrth
                    << " softEvaluated=" << v57SoftEvaluated
                    << " softAccepted=" << v57SoftAccepted
                    << " softRejected=" << v57SoftRejected
                    << " softRejectInvalid=" << v57SoftRejectInvalid
                    << " softRejectSevereIncrease="
                    << v57SoftRejectSevereIncrease
                    << " softRejectAddedSevereFaces="
                    << v57SoftRejectAddedSevereFaces
                    << " softRejectMaxAddedSevere="
                    << v57SoftRejectMaxAddedSevere
                    << " selected=" << v57SelectedCount
                    << " cap=" << v57ApplyCap
                    << " degenerate=" << v57Degenerate
                    << " notSix=" << v57NotSix
                    << " notSameColumn=" << v57NotSameColumn
                    << " selectedClearMin="
                    << (
                           v57SelectedCount
                         ? v57SelectedClearMin
                         : scalar(0)
                       )
                    << " selectedClearAvg="
                    << (
                           v57SelectedCount
                         ? v57SelectedClearSum
                          /scalar(v57SelectedCount)
                         : scalar(0)
                       )
                    << " selectedClearMax="
                    << (
                           v57SelectedCount
                         ? v57SelectedClearMax
                         : scalar(0)
                       )
                    << endl;

                if( v57SelectedCount > 0 )
                {
                    // -------------------------------------------------
                    // Prefix number of selected old internal faces.
                    //
                    // An unsplit old face maps to:
                    //
                    //   oldI + 3*(number of selected faces before oldI)
                    //
                    // A split face maps to four consecutive positions
                    // beginning at that same location.
                    // -------------------------------------------------

                    labelList v57Prefix
                    (
                        v57NInternal + 1,
                        0
                    );

                    for
                    (
                        label faceI=0;
                        faceI<v57NInternal;
                        ++faceI
                    )
                    {
                        v57Prefix[faceI+1] =
                            v57Prefix[faceI]
                          + (
                                v57Selected[faceI]
                              ? label(1)
                              : label(0)
                            );
                    }

                    const label v57NFan =
                        v57Prefix[v57NInternal];

                    if( v57NFan != v57SelectedCount )
                    {
                        refinementValid_ = false;

                        WarningIn
                        (
                            "void refineBoundaryLayers::generateNewCells()"
                        )
                            << "CFMITCH V5.7a prefix mismatch:"
                            << " selected=" << v57SelectedCount
                            << " prefix=" << v57NFan
                            << endl;

                        return;
                    }

                    labelList v57OldToNew
                    (
                        v57OldFaceCount,
                        -1
                    );

                    labelList v57FanBase
                    (
                        v57NInternal,
                        -1
                    );

                    labelList v57FanPoint
                    (
                        v57NInternal,
                        -1
                    );

                    // -------------------------------------------------
                    // Append one fan point per selected quad.
                    // -------------------------------------------------

                    const label v57NewPointCount =
                        v57OldPointCount + v57NFan;

                    v57Points.setSize(v57NewPointCount);

                    label v57PointCursor =
                        v57OldPointCount;

                    for
                    (
                        label faceI=0;
                        faceI<v57NInternal;
                        ++faceI
                    )
                    {
                        if( !v57Selected[faceI] )
                            continue;

                        v57FanPoint[faceI] =
                            v57PointCursor;

                        v57Points[v57PointCursor] =
                            v57FaceCentres[faceI];

                        ++v57PointCursor;
                    }

                    if( v57PointCursor != v57NewPointCount )
                    {
                        refinementValid_ = false;

                        WarningIn
                        (
                            "void refineBoundaryLayers::generateNewCells()"
                        )
                            << "CFMITCH V5.7a point allocation mismatch"
                            << endl;

                        return;
                    }

                    // -------------------------------------------------
                    // Establish old -> new face labels.
                    // -------------------------------------------------

                    for
                    (
                        label faceI=0;
                        faceI<v57NInternal;
                        ++faceI
                    )
                    {
                        const label base =
                            faceI
                          + 3*v57Prefix[faceI];

                        v57OldToNew[faceI] = base;

                        if( v57Selected[faceI] )
                            v57FanBase[faceI] = base;
                    }

                    for
                    (
                        label faceI=v57NInternal;
                        faceI<v57OldFaceCount;
                        ++faceI
                    )
                    {
                        v57OldToNew[faceI] =
                            faceI + 3*v57NFan;
                    }

                    const label v57NewInternal =
                        v57NInternal + 3*v57NFan;

                    const label v57NewFaceCount =
                        v57OldFaceCount + 3*v57NFan;

                    // -------------------------------------------------
                    // Resize face array.
                    //
                    // Move boundary block first, from the back, so no
                    // source face is overwritten.
                    // -------------------------------------------------

                    faces.setSize(v57NewFaceCount);

                    for
                    (
                        label oldFaceI=v57OldFaceCount-1;
                        oldFaceI>=v57NInternal;
                        --oldFaceI
                    )
                    {
                        const label newFaceI =
                            v57OldToNew[oldFaceI];

                        if( newFaceI != oldFaceI )
                        {
                            faces[newFaceI].transfer
                            (
                                faces[oldFaceI]
                            );
                        }
                    }

                    // -------------------------------------------------
                    // Rebuild internal face block from the back.
                    // -------------------------------------------------

                    for
                    (
                        label oldFaceI=v57NInternal-1;
                        oldFaceI>=0;
                        --oldFaceI
                    )
                    {
                        const label newBase =
                            v57OldToNew[oldFaceI];

                        if( !v57Selected[oldFaceI] )
                        {
                            if( newBase != oldFaceI )
                            {
                                faces[newBase].transfer
                                (
                                    faces[oldFaceI]
                                );
                            }

                            continue;
                        }

                        const face oldFace
                        (
                            faces[oldFaceI]
                        );

                        if( oldFace.size() != 4 )
                        {
                            refinementValid_ = false;

                            WarningIn
                            (
                                "void refineBoundaryLayers::generateNewCells()"
                            )
                                << "CFMITCH V5.7a selected non-quad:"
                                << " face=" << oldFaceI
                                << " size=" << oldFace.size()
                                << endl;

                            return;
                        }

                        const label x =
                            v57FanPoint[oldFaceI];

                        // Triangle 0: p0 p1 x
                        faces[newBase+0].setSize(3);
                        faces[newBase+0][0] = oldFace[0];
                        faces[newBase+0][1] = oldFace[1];
                        faces[newBase+0][2] = x;

                        // Triangle 1: p1 p2 x
                        faces[newBase+1].setSize(3);
                        faces[newBase+1][0] = oldFace[1];
                        faces[newBase+1][1] = oldFace[2];
                        faces[newBase+1][2] = x;

                        // Triangle 2: p2 p3 x
                        faces[newBase+2].setSize(3);
                        faces[newBase+2][0] = oldFace[2];
                        faces[newBase+2][1] = oldFace[3];
                        faces[newBase+2][2] = x;

                        // Triangle 3: p3 p0 x
                        faces[newBase+3].setSize(3);
                        faces[newBase+3][0] = oldFace[3];
                        faces[newBase+3][1] = oldFace[0];
                        faces[newBase+3][2] = x;
                    }

                    // -------------------------------------------------
                    // Replace each selected old face by all four sibling
                    // triangles in every incident cell.
                    //
                    // Cell count is unchanged.
                    // -------------------------------------------------

                    forAll(cells, cellI)
                    {
                        const cell oldCell
                        (
                            cells[cellI]
                        );

                        label nSelectedInCell = 0;

                        forAll(oldCell, cfI)
                        {
                            const label oldFaceI =
                                oldCell[cfI];

                            if
                            (
                                oldFaceI >= 0
                             && oldFaceI < v57NInternal
                             && v57Selected[oldFaceI]
                            )
                            {
                                ++nSelectedInCell;
                            }
                        }

                        cell& c =
                            cells[cellI];

                        c.setSize
                        (
                            oldCell.size()
                          + 3*nSelectedInCell
                        );

                        label writeI = 0;

                        forAll(oldCell, cfI)
                        {
                            const label oldFaceI =
                                oldCell[cfI];

                            if
                            (
                                oldFaceI < 0
                             || oldFaceI >= v57OldFaceCount
                            )
                            {
                                refinementValid_ = false;

                                WarningIn
                                (
                                    "void refineBoundaryLayers::generateNewCells()"
                                )
                                    << "CFMITCH V5.7a bad old face ref:"
                                    << " cell=" << cellI
                                    << " face=" << oldFaceI
                                    << endl;

                                return;
                            }

                            if
                            (
                                oldFaceI < v57NInternal
                             && v57Selected[oldFaceI]
                            )
                            {
                                const label base =
                                    v57FanBase[oldFaceI];

                                c[writeI++] = base+0;
                                c[writeI++] = base+1;
                                c[writeI++] = base+2;
                                c[writeI++] = base+3;
                            }
                            else
                            {
                                c[writeI++] =
                                    v57OldToNew[oldFaceI];
                            }
                        }

                        if( writeI != c.size() )
                        {
                            refinementValid_ = false;

                            WarningIn
                            (
                                "void refineBoundaryLayers::generateNewCells()"
                            )
                                << "CFMITCH V5.7a cell rewrite mismatch:"
                                << " cell=" << cellI
                                << " expected=" << c.size()
                                << " wrote=" << writeI
                                << endl;

                            return;
                        }
                    }

                    // -------------------------------------------------
                    // Existing boundary faces were shifted en bloc by
                    // +3*nFan.  Patch sizes remain unchanged.
                    // -------------------------------------------------

                    forAll(boundaries, patchI)
                    {
                        boundaries[patchI].patchStart() +=
                            3*v57NFan;
                    }

                    // Existing face subsets must follow shifted labels.
                    // For a split face, the original subset lineage maps
                    // to the first sibling triangle in V5.7a.
                    mesh_.updateFaceSubsets(v57OldToNew);

                    // Existing V4.5 gate below checks this value as well.
                    currFace = faces.size();

                    // Invalidate owner/neighbour/geometric addressing for
                    // the new point/face/cell topology.
                    meshModifier.clearAll();

                    Info
                        << "CFMITCH V5.7a QUAD-FAN APPLY:"
                        << " applied=" << v57NFan
                        << " oldPoints=" << v57OldPointCount
                        << " newPoints=" << v57Points.size()
                        << " oldFaces=" << v57OldFaceCount
                        << " newFaces=" << faces.size()
                        << " oldInternal=" << v57NInternal
                        << " newInternal=" << v57NewInternal
                        << " cells=" << cells.size()
                        << " expectedFaceDelta=" << 3*v57NFan
                        << " expectedPointDelta=" << v57NFan
                        << endl;
                }
                else
                {
                    // We invalidated addressing before selection.
                    // No topology changed, but leave caches clean.
                    meshModifier.clearAll();
                }
            }
        }
    }

    part_.next("new cells: audits after");
    // REFINE_POST_RELABEL_CLOSURE_AUDIT
    // Diagnostic only. At this point cells reference the reconstructed
    // mesh face list, so test the actual committed cell shells.
    {
        labelLongList badCellIds;
        label nBadEdgesTotal = 0;
        label nBadFaceRefs = 0;
        label nDegenerateFaces = 0;

        for
        (
            const label cellI : openCells
            (
                faces.size(),
                [&](const label f) { return faces[f].size(); },
                [&](const label f, const label i) { return faces[f][i]; }
            )
        )
        {
            const cell& c = cells[cellI];

            edgeUse.clear();

            bool bad = false;
            label badEdgesThisCell = 0;

            forAll(c, cfI)
            {
                const label faceI = c[cfI];

                if( faceI < 0 || faceI >= faces.size() )
                {
                    bad = true;
                    ++nBadFaceRefs;
                    continue;
                }

                const face& f = faces[faceI];

                if( f.size() < 3 )
                {
                    bad = true;
                    ++nDegenerateFaces;
                    continue;
                }

                forAll(f, pI)
                {
                    const label a = f[pI];
                    const label b = f[(pI+1)%f.size()];

                    if( a == b )
                        bad = true;

                    edgeUse.add(a, b);
                }
            }

            edgeUse.forEach([&](const auto&, const label uses)
            {
                if( uses != 2 )
                {
                    bad = true;
                    ++badEdgesThisCell;
                }
            });

            if( bad )
            {
                badCellIds.append(cellI);
                nBadEdgesTotal += badEdgesThisCell;
            }
        }

        Info << "REFINE_POST_RELABEL_CLOSURE"
             << " cells=" << cells.size()
             << " badCells=" << badCellIds.size()
             << " badEdges=" << nBadEdgesTotal
             << " badFaceRefs=" << nBadFaceRefs
             << " degenerateFaces=" << nDegenerateFaces
             << endl;

        if( badCellIds.size() )
        {
            Info << "REFINE_POST_RELABEL_BAD_IDS ids=(";

            const label nPrint =
                Foam::min(label(badCellIds.size()), label(100));

            for(label i=0; i<nPrint; ++i)
            {
                if( i ) Info << ',';
                Info << badCellIds[i];
            }

            if( badCellIds.size() > nPrint )
                Info << ",...";

            Info << ')' << endl;
        }
    }

    # ifdef DEBUGLayer
    Pout << "Cleaning mesh " << endl;
    # endif

    //- delete all adressing which is no longer up-to-date

    part_.next("new cells: incidence gate");
    // ==================================================================
    // CFMITCH V4.5 FINAL FACE-INCIDENCE GATE
    //
    // Cell-shell closure alone does not prove that the final global
    // topology is valid.  Every final internal face must appear in
    // exactly two cells and every boundary face in exactly one.
    //
    // This check runs after final face relabeling and cell-face remapping
    // but before addressing caches are rebuilt from the committed mesh.
    // ==================================================================
    {
        labelLongList finalFaceUse(faces.size());
        labelLongList finalFirstCell(faces.size());

        forAll(finalFaceUse, faceI)
        {
            finalFaceUse[faceI] = 0;
            finalFirstCell[faceI] = -1;
        }

        label nBadCellFaceRefs = 0;

        forAll(cells, cellI)
        {
            const cell& c = cells[cellI];

            forAll(c, cfI)
            {
                const label faceI = c[cfI];

                if
                (
                    faceI < 0
                 || faceI >= label(faces.size())
                )
                {
                    ++nBadCellFaceRefs;
                    continue;
                }

                if( finalFaceUse[faceI] == 0 )
                    finalFirstCell[faceI] = cellI;

                ++finalFaceUse[faceI];
            }
        }

        const label finalBoundaryStart =
            boundaries.size()
          ? boundaries[0].patchStart()
          : label(faces.size());

        label nInternalUseBad = 0;
        label nBoundaryUseBad = 0;

        label nUse0 = 0;
        label nUse1 = 0;
        label nUse2 = 0;
        label nUse3Plus = 0;

        label nBadPrinted = 0;
        label firstBadInternalFace = -1;
        label firstBadBoundaryFace = -1;

        forAll(finalFaceUse, faceI)
        {
            const label nUse = finalFaceUse[faceI];

            if( nUse == 0 )
                ++nUse0;
            else if( nUse == 1 )
                ++nUse1;
            else if( nUse == 2 )
                ++nUse2;
            else
                ++nUse3Plus;

            const label expectedUse =
                faceI < finalBoundaryStart ? 2 : 1;

            if( nUse == expectedUse )
                continue;

            if( faceI < finalBoundaryStart )
            {
                ++nInternalUseBad;

                if( firstBadInternalFace < 0 )
                    firstBadInternalFace = faceI;
            }
            else
            {
                ++nBoundaryUseBad;

                if( firstBadBoundaryFace < 0 )
                    firstBadBoundaryFace = faceI;
            }

            if( nBadPrinted < 40 )
            {
                Info
                    << "CFMITCH V4.5 FACE INCIDENCE BAD:"
                    << " face=" << faceI
                    << " class="
                    << (
                           faceI < finalBoundaryStart
                         ? "internal"
                         : "boundary"
                       )
                    << " expectedUse=" << expectedUse
                    << " actualUse=" << nUse
                    << " firstCell=" << finalFirstCell[faceI]
                    << " points=" << faces[faceI]
                    << endl;

                ++nBadPrinted;
            }
        }

        const bool finalFaceIncidenceValid =
            nBadCellFaceRefs == 0
         && nInternalUseBad == 0
         && nBoundaryUseBad == 0
         && currFace == label(faces.size());

        Info
            << "CFMITCH V4.5 FINAL FACE INCIDENCE:"
            << " valid="
            << (finalFaceIncidenceValid ? "yes" : "no")
            << " faces=" << faces.size()
            << " currFace=" << currFace
            << " boundaryStart=" << finalBoundaryStart
            << " use0=" << nUse0
            << " use1=" << nUse1
            << " use2=" << nUse2
            << " use3plus=" << nUse3Plus
            << " badInternal=" << nInternalUseBad
            << " badBoundary=" << nBoundaryUseBad
            << " badCellFaceRefs=" << nBadCellFaceRefs
            << " firstBadInternal=" << firstBadInternalFace
            << " firstBadBoundary=" << firstBadBoundaryFace
            << endl;

        if( !finalFaceIncidenceValid )
        {
            refinementValid_ = false;

            WarningIn
            (
                "void refineBoundaryLayers::generateNewCells()"
            )
                << "CFMITCH V4.5 FINAL FACE INCIDENCE REJECT:"
                << " refusing to commit globally inconsistent "
                << "owner/neighbour topology"
                << endl;

            return;
        }
    }

    meshModifier.clearAll();
    deleteDemandDrivenData(msePtr_);

    part_.next("new cells: volume audit");
    // REFINE_EXACT_VOLUME_BIRTH_AUDIT
    //
    // Diagnostic only.
    //
    // Reproduce polyMeshGenChecks::checkCellVolumes() exactly, immediately
    // after generateNewCells() has finalized face labels, winding, and
    // owner/neighbour topology.
    //
    // This is deliberately NOT based on the positive/clamped addressing
    // cellVolumes() cache.
    {
        const vectorField& exactFCtrs =
            mesh_.addressingData().faceCentres();

        const vectorField& exactFAreas =
            mesh_.addressingData().faceAreas();

        const labelList& exactOwner =
            mesh_.owner();

        const cellListPMG& exactCells =
            mesh_.cells();

        label nBelowVSmall = 0;
        label nTrueNegative = 0;

        label nType1Checked = 0;
        label nType1BelowVSmall = 0;
        label nType1TrueNegative = 0;

        label nDetailedPrinted = 0;

        // BL_VALIDITY_REPAIR_V1C
        // True-negative generated type-1 children discovered by the
        // existing exact-volume parity scan.
        DynList<label, 32> blV1NegativeType1Cells;

        scalar minVolume = GREAT;
        scalar minType1Volume = GREAT;

        const auto childOfPrism = [&](const label cellI)
        {
            return cellI < label(exactVolumeRefType.size()) && exactVolumeRefType[cellI] == 1;
        };

        // (measured on all threads; the few without a volume are looked at one by one)
        std::vector<label> without;
        const label nExactCells = exactCells.size();
        # ifdef USE_OMP
        # pragma omp parallel for num_threads(listThreads(nExactCells)) schedule(static) \
            reduction(+ : nType1Checked) reduction(min : minVolume, minType1Volume)
        # endif
        for(label exactCellI=0; exactCellI<nExactCells; ++exactCellI)
        {
            const cell& ec = exactCells[exactCellI];
            if( ec.size() == 0 ) continue;

            vector cEst(vector::zero);
            forAll(ec, fI) cEst += exactFCtrs[ec[fI]];
            cEst /= ec.size();

            scalar cellVol = 0;
            forAll(ec, fI)
            {
                scalar pyr3Vol = exactFAreas[ec[fI]] & (exactFCtrs[ec[fI]] - cEst);
                if( exactOwner[ec[fI]] != exactCellI ) pyr3Vol *= scalar(-1);
                cellVol += pyr3Vol;
            }
            cellVol /= scalar(3);

            minVolume = Foam::min(minVolume, cellVol);
            if( childOfPrism(exactCellI) )
            {
                ++nType1Checked;
                minType1Volume = Foam::min(minType1Volume, cellVol);
            }
            if( cellVol < VSMALL )
            {
                # ifdef USE_OMP
                # pragma omp critical(cellsWithoutVolume)
                # endif
                without.push_back(exactCellI);
            }
        }
        std::sort(without.begin(), without.end());

        for(const label exactCellI : without)
        {
            const cell& ec = exactCells[exactCellI];

            vector cEst(vector::zero);

            forAll(ec, fI)
                cEst += exactFCtrs[ec[fI]];

            cEst /= ec.size();

            scalar cellVol = scalar(0);

            forAll(ec, fI)
            {
                scalar pyr3Vol =
                    exactFAreas[ec[fI]]
                  & (exactFCtrs[ec[fI]] - cEst);

                if( exactOwner[ec[fI]] != exactCellI )
                    pyr3Vol *= scalar(-1);

                cellVol += pyr3Vol;
            }

            cellVol /= scalar(3);

            if( cellVol < VSMALL )
                ++nBelowVSmall;

            if( cellVol < scalar(0) )
                ++nTrueNegative;


            const bool isGeneratedType1 = childOfPrism(exactCellI);

            if( !isGeneratedType1 )
                continue;

            if( cellVol < VSMALL )
                ++nType1BelowVSmall;

            if( cellVol < scalar(0) )
            {
                ++nType1TrueNegative;
                blV1NegativeType1Cells.append(exactCellI);
            }


            if
            (
                cellVol < VSMALL
             && nDetailedPrinted < 20
            )
            {
                ++nDetailedPrinted;

                const label parentCell =
                    exactVolumeParent[exactCellI];

                const label localChild =
                    exactVolumeLocalChild[exactCellI];

                label bfI = -1;

                if
                (
                    exactCellI >= 0
                 && exactCellI
                    < label(cellToBaseBndFace_.size())
                )
                    bfI =
                        cellToBaseBndFace_[exactCellI];

                label patchI = -1;

                if
                (
                    bfI >= 0
                 && bfI < label(exactVolumeFacePatch.size())
                )
                    patchI =
                        exactVolumeFacePatch[bfI];

                word patchName("?");

                if
                (
                    patchI >= 0
                 && patchI
                    < label(mesh_.boundaries().size())
                )
                    patchName =
                        mesh_.boundaries()[patchI].patchName();


                label nLayers = -1;

                if
                (
                    bfI >= 0
                 && bfI < label(nLayersAtBndFace_.size())
                )
                    nLayers =
                        nLayersAtBndFace_[bfI];


                Info
                    << "REFINE_EXACT_VOLUME_BAD"
                    << " cell=" << exactCellI
                    << " parent=" << parentCell
                    << " localChild=" << localChild
                    << " refType=1"
                    << " bfI=" << bfI
                    << " patch=" << patchName
                    << " nLayers=" << nLayers
                    << " volume=" << cellVol
                    << " nFaces=" << ec.size()
                    << " cEst=" << cEst
                    << endl;


                // Print the exact signed 3*pyramid contributions used in
                // checkCellVolumes().  Their sum / 3 is cellVol.
                Info
                    << "REFINE_EXACT_VOLUME_PYR3"
                    << " cell=" << exactCellI
                    << " contributions=(";

                forAll(ec, fI)
                {
                    const label faceI = ec[fI];

                    scalar pyr3Vol =
                        exactFAreas[faceI]
                      & (exactFCtrs[faceI] - cEst);

                    if( exactOwner[faceI] != exactCellI )
                        pyr3Vol *= scalar(-1);

                    if( fI )
                        Info << ' ';

                    Info
                        << faceI
                        << ':'
                        << pyr3Vol;
                }

                Info << ')' << endl;
            }
        }


        // Match checkCellVolumes() parallel semantics for the summary.
        reduce(minVolume, minOp<scalar>());
        reduce(nBelowVSmall, sumOp<label>());
        reduce(nTrueNegative, sumOp<label>());

        reduce(minType1Volume, minOp<scalar>());
        reduce(nType1Checked, sumOp<label>());
        reduce(nType1BelowVSmall, sumOp<label>());
        reduce(nType1TrueNegative, sumOp<label>());


        Info
            << "REFINE_EXACT_VOLUME_SUMMARY"
            << " allCells=" << exactCells.size()
            << " belowVSmall=" << nBelowVSmall
            << " trueNegative=" << nTrueNegative
            << " minVolume=" << minVolume
            << " type1Checked=" << nType1Checked
            << " type1BelowVSmall=" << nType1BelowVSmall
            << " type1TrueNegative=" << nType1TrueNegative
            << " minType1Volume=" << minType1Volume
            << endl;


        // ==============================================================
        // BL_VALIDITY_REPAIR_V1C
        //
        // Coherent split-edge chain repair.
        //
        // v0 moved individual generated row points independently.  That
        // can create a kink between adjacent BL rows and visually jagged
        // contact lines.
        //
        // v1c retains the v1b first-row-focused coherent hair repair:
        //
        //     deltaT(row) =
        //         amplitude * firstT
        //       * ((1-t)/(1-firstT))^4
        //
        // Therefore:
        //     wall endpoint t=0 is fixed
        //     first generated row receives maximum displacement
        //     deeper-row displacement monotonically decays
        //     BL/core endpoint t=1 is fixed
        //
        // v1c additionally evaluates every candidate using OpenFOAM-parity
        // face centres, face areas, signed cell centres, pyramids,
        // orthogonality and skewness.  All admissible candidate hairs and
        // amplitudes are searched before the best safe candidate is chosen.
        //
        // A complete split-edge chain is committed atomically.
        // ==============================================================

        label blV1InitialNegative =
            blV1NegativeType1Cells.size();

        label blV1Fixed = 0;
        label blV1Unresolved = 0;
        label blV1CommittedChains = 0;

        // CFMitch v2.5:
        //
        // V1C was historically gated by true-negative type-1 children.
        // That prevents positive-volume BL children with invalid oriented
        // face pyramids from ever reaching the quality-aware hair solver.
        //
        // Enter unconditionally so a repair population can also be built
        // from CURRENT bad-pyramid geometry once split-edge lineage exists.
        label blV25PyramidAdditionalSeeds = 0;
        label blV25RepairSeeds = 0;
        label blV25TargetPyrRejects = 0;

        // CFMitch v2.7 diagnostic:
        // classify the bad OpenFOAM pyramid faces belonging to unresolved
        // wall-adjacent type-1 children.
        //
        // No behaviour depends on these counters.
        label blV27WallChildCells = 0;
        label blV27WallChildBadFaces = 0;
        label blV27WallChildWallBaseBad = 0;
        label blV27WallChildInternalOuterBad = 0;
        label blV27WallChildLateralBad = 0;
        label blV27WallChildUnknownBad = 0;
        label blV27WallChildMultiBad = 0;

        // CFMitch v2.7.1:
        // bounded coherent wall-face repair for positive-volume,
        // type-1, wall-adjacent, WALL_BASE-only pyramid defects.
        label blV271FaceBreathEligible = 0;
        label blV271FaceBreathAttempted = 0;
        label blV271FaceBreathSkipped = 0;
        label blV271FaceBreathTrials = 0;
        label blV271FaceBreathVolumePass = 0;
        label blV271FaceBreathQualityPass = 0;
        label blV271FaceBreathTargetReject = 0;
        label blV271FaceBreathQualityReject = 0;
        label blV271FaceBreathFixed = 0;

        // Diagnostic-only quality-rejection classifier.
        label blV271RejectNewPyramid = 0;
        label blV271RejectWorsePyramid = 0;
        label blV271RejectNewSkew = 0;
        label blV271RejectWorseSkew = 0;
        label blV271RejectNewNonOrtho90 = 0;
        label blV271RejectWorseNonOrtho = 0;
        label blV271RejectOFGeometry = 0;
        label blV271RejectOther = 0;

        label blV271RejectOnTargetCellFace = 0;
        label blV271RejectOnOtherStarFace = 0;

        // Diagnostic-only:
        // one record for each unique
        //
        //     (repair target, moved split edge, worse pyramid face)
        //
        // No repair behavior depends on this state.
        std::set
        <
            std::pair
            <
                label,
                std::pair<label,label>
            >
        > blV1WorsePyrDiagSeen;

        {
            pointsOnTrial v1Points(mesh_.points());

        part_.stop();
        scopeTimer v1BlockTimer("generateNewCells: V1 birth-quality block (whole)");

            const faceListPMG& v1Faces =
                mesh_.faces();

            const cellListPMG& v1Cells =
                mesh_.cells();

            const labelList& v1Neighbour =
                mesh_.neighbour();


            // ----------------------------------------------------------
            // Exact local face-centre and area-vector calculation.
            // Mirrors polyMeshGenAddressing::makeFaceCentresAndAreas().
            // ----------------------------------------------------------

            auto v1FaceCentreArea =
            [&]
            (
                const face& f,
                vector& fCtr,
                vector& fArea
            )
            {
                const label nPoints = f.size();

                if( nPoints == 3 )
                {
                    const point& p0 = v1Points[f[0]];
                    const point& p1 = v1Points[f[1]];
                    const point& p2 = v1Points[f[2]];

                    fCtr =
                        (scalar(1)/scalar(3))
                       *(p0+p1+p2);

                    fArea =
                        scalar(0.5)
                       *((p1-p0)^(p2-p0));

                    return;
                }

                vector sumN(vector::zero);
                scalar sumA = scalar(0);
                vector sumAc(vector::zero);

                point fCentre =
                    v1Points[f[0]];

                for(label pi=1; pi<nPoints; ++pi)
                    fCentre += v1Points[f[pi]];

                fCentre /= scalar(nPoints);

                for(label pi=0; pi<nPoints; ++pi)
                {
                    const point& curr =
                        v1Points[f[pi]];

                    const point& next =
                        v1Points[f.nextLabel(pi)];

                    const vector c =
                        curr + next + fCentre;

                    const vector n =
                        (next-curr)^(fCentre-curr);

                    const scalar a =
                        mag(n);

                    sumN += n;
                    sumA += a;
                    sumAc += a*c;
                }

                fCtr =
                    (scalar(1)/scalar(3))
                   *sumAc
                   /(sumA + VSMALL);

                fArea =
                    scalar(0.5)*sumN;
            };


            // ----------------------------------------------------------
            // Exact local raw signed cell volume.
            // Mirrors polyMeshGenChecks::checkCellVolumes().
            // ----------------------------------------------------------

            // the same for a face of the mesh, kept while a trial does not move its points
            auto v1PlainFace = [&](const label faceI, vector& fCtr, vector& fArea, bool& any)
            {
                const pointsOnTrial::value v = v1Points.remembered(1, faceI, any, [&](pointsOnTrial::value& r, bool& moved)
                {
                    v1FaceCentreArea(v1Faces[faceI], r.a, r.b);
                    moved = v1Points.moved(v1Faces[faceI]);
                });
                fCtr = v.a;
                fArea = v.b;
            };

            auto v1CellVolumeNow =
            [&]
            (
                const label cellI,
                bool& moved
            ) -> scalar
            {
                if
                (
                    cellI < 0
                 || cellI >= label(v1Cells.size())
                )
                    return -GREAT;

                const cell& c =
                    v1Cells[cellI];

                if( c.size() == 0 )
                    return -GREAT;

                vector cEst(vector::zero);

                forAll(c, cfI)
                {
                    const label faceI =
                        c[cfI];

                    if
                    (
                        faceI < 0
                     || faceI >= label(v1Faces.size())
                    )
                        return -GREAT;

                    vector fc(vector::zero);
                    vector fa(vector::zero);

                    v1PlainFace(faceI, fc, fa, moved);

                    cEst += fc;
                }

                cEst /= scalar(c.size());

                scalar cellVol =
                    scalar(0);

                forAll(c, cfI)
                {
                    const label faceI =
                        c[cfI];

                    vector fc(vector::zero);
                    vector fa(vector::zero);

                    v1PlainFace(faceI, fc, fa, moved);

                    scalar pyr3Vol =
                        fa & (fc-cEst);

                    if( exactOwner[faceI] != cellI )
                        pyr3Vol *= scalar(-1);

                    cellVol += pyr3Vol;
                }

                return cellVol/scalar(3);
            };

            // (kept while a trial does not move its points)
            auto v1CellVolume = [&](const label cellI) -> scalar
            {
                bool any = false;
                return v1Points.remembered(2, cellI, any, [&](pointsOnTrial::value& v, bool& moved)
                {
                    v.s = v1CellVolumeNow(cellI, moved);
                }).s;
            };


            // ----------------------------------------------------------
            // OpenFOAM-parity local face centre and area vector.
            //
            // Mirrors face::areaAndCentre() used by primitiveMesh.
            //
            // This deliberately differs from v1FaceCentreArea() for
            // general polygon faces: OpenFOAM weights triangle centres
            // using signed area projected onto the resultant face normal,
            // not triangle-area magnitude.
            // ----------------------------------------------------------

            auto v1OFFaceCentreArea =
            [&]
            (
                const face& f,
                vector& fCtr,
                vector& fArea
            ) -> bool
            {
                const label nPoints = f.size();

                if( nPoints < 3 )
                    return false;

                if( nPoints == 3 )
                {
                    const point& p0 = v1Points[f[0]];
                    const point& p1 = v1Points[f[1]];
                    const point& p2 = v1Points[f[2]];

                    fArea =
                        scalar(0.5)
                       *((p1-p0)^(p2-p0));

                    fCtr =
                        (scalar(1)/scalar(3))
                       *(p0+p1+p2);

                    return true;
                }

                point pAvg(vector::zero);

                forAll(f, pi)
                    pAvg += v1Points[f[pi]];

                pAvg /= scalar(nPoints);

                vector sumA(vector::zero);

                forAll(f, pi)
                {
                    const point& fp =
                        v1Points[f[pi]];

                    const point& fpNext =
                        v1Points[f.nextLabel(pi)];

                    const vector a =
                        (fpNext-fp)^(pAvg-fp);

                    sumA += a;
                }

                const vector sumAHat =
                    normalised(sumA);

                scalar sumAn = scalar(0);
                vector sumAnc(vector::zero);

                forAll(f, pi)
                {
                    const point& fp =
                        v1Points[f[pi]];

                    const point& fpNext =
                        v1Points[f.nextLabel(pi)];

                    const vector a =
                        (fpNext-fp)^(pAvg-fp);

                    const vector c =
                        fp + fpNext + pAvg;

                    const scalar an =
                        a & sumAHat;

                    sumAn += an;
                    sumAnc += an*c;
                }

                fArea =
                    scalar(0.5)*sumA;

                if( sumAn > vSmall )
                {
                    fCtr =
                        (scalar(1)/scalar(3))
                       *sumAnc/sumAn;
                }
                else
                {
                    fCtr = pAvg;
                }

                return true;
            };


            // ----------------------------------------------------------
            // OpenFOAM-parity signed cell centre and volume.
            //
            // Mirrors primitiveMesh::makeCellCentresAndVols().
            //
            // IMPORTANT:
            // This is ONLY a local quality evaluator.  It must NOT replace
            // cfMesh's globally cached bounded surrogate cell centre,
            // which intentionally clamps negative pyramid weights to keep
            // defective intermediate meshes numerically finite.
            // ----------------------------------------------------------

            // the face for the label, kept while a trial does not move its points
            auto v1OFFace = [&](const label faceI, vector& fCtr, vector& fArea, bool& any) -> bool
            {
                const pointsOnTrial::value v = v1Points.remembered(3, faceI, any, [&](pointsOnTrial::value& r, bool& moved)
                {
                    r.sound = v1OFFaceCentreArea(v1Faces[faceI], r.a, r.b);
                    moved = v1Points.moved(v1Faces[faceI]);
                });
                if( !v.sound ) return false;
                fCtr = v.a;
                fArea = v.b;
                return true;
            };

            auto v1OFCellCentreVolumeNow =
            [&]
            (
                const label cellI,
                point& cellCtr,
                scalar& cellVol,
                bool& moved
            ) -> bool
            {
                if
                (
                    cellI < 0
                 || cellI >= label(v1Cells.size())
                )
                    return false;

                const cell& c =
                    v1Cells[cellI];

                if( c.empty() )
                    return false;

                point cEst(vector::zero);

                forAll(c, cfI)
                {
                    const label faceI =
                        c[cfI];

                    if
                    (
                        faceI < 0
                     || faceI >= label(v1Faces.size())
                    )
                        return false;

                    vector fc(vector::zero);
                    vector fa(vector::zero);

                    if
                    (
                        !v1OFFace(faceI, fc, fa, moved)
                    )
                        return false;

                    cEst += fc;
                }

                cEst /= scalar(c.size());

                vector weightedCentre(vector::zero);
                scalar vol3 = scalar(0);

                forAll(c, cfI)
                {
                    const label faceI =
                        c[cfI];

                    vector fc(vector::zero);
                    vector fa(vector::zero);

                    if
                    (
                        !v1OFFace(faceI, fc, fa, moved)
                    )
                        return false;

                    scalar pyr3Vol =
                        fa & (fc-cEst);

                    if( exactOwner[faceI] != cellI )
                        pyr3Vol *= scalar(-1);

                    const vector pc =
                        scalar(0.75)*fc
                      + scalar(0.25)*cEst;

                    weightedCentre +=
                        pyr3Vol*pc;

                    vol3 += pyr3Vol;
                }

                if( Foam::mag(vol3) > vSmall )
                    cellCtr = weightedCentre/vol3;
                else
                    cellCtr = cEst;

                cellVol =
                    vol3/scalar(3);

                return true;
            };

            // (kept while a trial does not move its points)
            auto v1OFCellCentreVolume = [&](const label cellI, point& cellCtr, scalar& cellVol) -> bool
            {
                bool any = false;
                const pointsOnTrial::value v = v1Points.remembered(4, cellI, any, [&](pointsOnTrial::value& r, bool& moved)
                {
                    r.sound = v1OFCellCentreVolumeNow(cellI, r.a, r.s, moved);
                });
                if( !v.sound ) return false;
                cellCtr = v.a;
                cellVol = v.s;
                return true;
            };


            // ----------------------------------------------------------
            // OpenFOAM-parity single-face finite-volume quality.
            //
            // Internal-face skew mirrors
            // meshCheck::faceSkewness().
            //
            // Boundary-face skew mirrors
            // meshCheck::boundaryFaceSkewness().
            //
            // pyrMargin:
            //     owner    = -ownerPyramidVolume
            //     neighbour= +neighbourPyramidVolume
            //
            // Larger pyrMargin is better.  checkMesh considers the face
            // bad when either oriented pyramid margin is below -SMALL.
            // ----------------------------------------------------------

            auto v1OFFaceQuality =
            [&]
            (
                const label faceI,
                scalar& skewness,
                scalar& orthogonality,
                scalar& pyrMargin,
                bool& badPyramid,
                scalar& ownerVol,
                scalar& neighbourVol
            ) -> bool
            {
                if
                (
                    faceI < 0
                 || faceI >= label(v1Faces.size())
                )
                    return false;

                bool any = false;
                vector fc(vector::zero);
                vector fa(vector::zero);

                if
                (
                    !v1OFFace(faceI, fc, fa, any)
                )
                    return false;

                const label ownCellI =
                    exactOwner[faceI];

                point ownCc(vector::zero);

                if
                (
                    !v1OFCellCentreVolume
                    (
                        ownCellI,
                        ownCc,
                        ownerVol
                    )
                )
                    return false;

                const scalar ownerPyrVol =
                    v1Points.pyramid(faceI, v1Faces[faceI], ownCc);

                pyrMargin =
                    -ownerPyrVol;

                badPyramid =
                    ownerPyrVol > SMALL;

                const label neiCellI =
                    v1Neighbour[faceI];

                if( neiCellI >= 0 )
                {
                    point neiCc(vector::zero);

                    if
                    (
                        !v1OFCellCentreVolume
                        (
                            neiCellI,
                            neiCc,
                            neighbourVol
                        )
                    )
                        return false;

                    const scalar neighbourPyrVol =
                        v1Points.pyramid(faceI, v1Faces[faceI], neiCc);

                    pyrMargin =
                        Foam::min
                        (
                            pyrMargin,
                            neighbourPyrVol
                        );

                    if( neighbourPyrVol < -SMALL )
                        badPyramid = true;

                    const vector Cpf =
                        fc-ownCc;

                    const vector d =
                        neiCc-ownCc;

                    const vector sv =
                        Cpf
                      - (
                            (fa & Cpf)
                           /((fa & d) + rootVSmall)
                        )*d;

                    const vector svHat =
                        sv/(mag(sv) + rootVSmall);

                    scalar fd =
                        scalar(0.2)*mag(d)
                      + rootVSmall;

                    const face& f =
                        v1Faces[faceI];

                    forAll(f, pi)
                    {
                        fd =
                            Foam::max
                            (
                                fd,
                                Foam::mag
                                (
                                    svHat
                                  & (
                                        v1Points[f[pi]]
                                       -fc
                                    )
                                )
                            );
                    }

                    skewness =
                        mag(sv)/fd;

                    orthogonality =
                        (d & fa)
                       /(mag(d)*mag(fa) + rootVSmall);
                }
                else
                {
                    neighbourVol = GREAT;

                    const vector Cpf =
                        fc-ownCc;

                    vector normal = fa;
                    normal /=
                        mag(normal) + rootVSmall;

                    const vector d =
                        normal*(normal & Cpf);

                    const vector sv =
                        Cpf
                      - (
                            (fa & Cpf)
                           /((fa & d) + rootVSmall)
                        )*d;

                    const vector svHat =
                        sv/(mag(sv) + rootVSmall);

                    scalar fd =
                        scalar(0.4)*mag(d)
                      + rootVSmall;

                    const face& f =
                        v1Faces[faceI];

                    forAll(f, pi)
                    {
                        fd =
                            Foam::max
                            (
                                fd,
                                Foam::mag
                                (
                                    svHat
                                  & (
                                        v1Points[f[pi]]
                                       -fc
                                    )
                                )
                            );
                    }

                    skewness =
                        mag(sv)/fd;

                    // Non-orthogonality is an owner-neighbour metric.
                    orthogonality = GREAT;
                }

                return true;
            };


            // ----------------------------------------------------------
            // point -> split-edge map for generated interior vertices.
            // Ambiguous points are not legal repair variables.
            // ----------------------------------------------------------

            std::map<label,label> v1PointEdge;
            std::set<label> v1AmbiguousPoints;

            for
            (
                label seI=0;
                seI<label(splitEdges_.size());
                ++seI
            )
            {
                const label rowSize =
                    newVerticesForSplitEdge_.
                        sizeOfRow(seI);

                for
                (
                    label rowI=1;
                    rowI<rowSize-1;
                    ++rowI
                )
                {
                    const label pointI =
                        newVerticesForSplitEdge_
                        (
                            seI,
                            rowI
                        );

                    // (mostly the largest so far)
                    if( v1PointEdge.emplace_hint(v1PointEdge.end(), pointI, seI)->second != seI )
                        v1AmbiguousPoints.insert(pointI);
                }
            }

            for
            (
                std::set<label>::const_iterator
                    it=v1AmbiguousPoints.begin();
                it!=v1AmbiguousPoints.end();
                ++it
            )
            {
                v1PointEdge.erase(*it);
            }


            // ----------------------------------------------------------
            // CFMitch v2.5 cell-side pyramid predicate.
            //
            // This deliberately tests the pyramid orientation relative to
            // THIS cell, rather than assigning both sides of a globally bad
            // face to the repair solver.
            //
            // owner:
            //     pyramidPointFaceRef(...).mag() > SMALL  => bad
            //
            // neighbour:
            //     pyramidPointFaceRef(...).mag() < -SMALL => bad
            //
            // This is the same orientation convention used by
            // v1OFFaceQuality() above.
            // ----------------------------------------------------------

            auto v1CellBadPyramidCount =
            [&]
            (
                const label cellI
            ) -> label
            {
                if
                (
                    cellI < 0
                 || cellI >= label(v1Cells.size())
                )
                    return labelMax;

                point cellCtr(vector::zero);
                scalar cellVol = -GREAT;

                if
                (
                    !v1OFCellCentreVolume
                    (
                        cellI,
                        cellCtr,
                        cellVol
                    )
                )
                    return labelMax;

                const cell& c =
                    v1Cells[cellI];

                label nBad = 0;

                forAll(c, cfI)
                {
                    const label faceI =
                        c[cfI];

                    if
                    (
                        faceI < 0
                     || faceI >= label(v1Faces.size())
                    )
                        return labelMax;

                    const scalar pyrVol =
                        v1Points.pyramid(faceI, v1Faces[faceI], cellCtr);

                    if
                    (
                        faceI < label(exactOwner.size())
                     && exactOwner[faceI] == cellI
                    )
                    {
                        if( pyrVol > SMALL )
                            ++nBad;
                    }
                    else if
                    (
                        faceI < label(v1Neighbour.size())
                     && v1Neighbour[faceI] == cellI
                    )
                    {
                        if( pyrVol < -SMALL )
                            ++nBad;
                    }
                    else
                    {
                        // Cell/face addressing disagreement means this is
                        // not a safe V1C quality target.
                        return labelMax;
                    }
                }

                return nBad;
            };


            // ----------------------------------------------------------
            // CFMitch v2.7 diagnostic:
            // face-role classification for an unresolved wall-adjacent
            // type-1 child.
            //
            // Hair orientation has already been established by
            // detectBoundaryLayers:
            //
            //     splitEdges_[seI].start() = boundary/root point
            //     splitEdges_[seI].end()   = interior/core-side point
            //
            // This diagnostic deliberately uses the same cell-side
            // OpenFOAM pyramid predicate as v1CellBadPyramidCount().
            // ----------------------------------------------------------

            labelHashSet v1HairStartPoints;

            forAll(splitEdges_, seI)
            {
                v1HairStartPoints.insert
                (
                    splitEdges_[seI].start()
                );
            }


            auto v1ReportWallChildBadFaceRoles =
            [&]
            (
                const label cellI
            )
            {
                if
                (
                    cellI < 0
                 || cellI >= label(v1Cells.size())
                 || cellI >= label(exactVolumeParent.size())
                 || cellI >= label(exactVolumeLocalChild.size())
                 || cellI >= label(exactVolumeRefType.size())
                )
                {
                    return;
                }

                if( exactVolumeRefType[cellI] != 1 )
                    return;

                const label parentI =
                    exactVolumeParent[cellI];

                const label localChildI =
                    exactVolumeLocalChild[cellI];

                if
                (
                    parentI < 0
                 || localChildI < 0
                )
                    return;

                point cellCtr(vector::zero);
                scalar cellVol = -GREAT;

                if
                (
                    !v1OFCellCentreVolume
                    (
                        cellI,
                        cellCtr,
                        cellVol
                    )
                )
                    return;

                const cell& c =
                    v1Cells[cellI];

                label nBadThisCell = 0;

                forAll(c, cfI)
                {
                    const label faceI =
                        c[cfI];

                    if
                    (
                        faceI < 0
                     || faceI >= label(v1Faces.size())
                     || faceI >= label(exactOwner.size())
                     || faceI >= label(v1Neighbour.size())
                    )
                        continue;

                    const scalar pyrVol =
                        v1Points.pyramid(faceI, v1Faces[faceI], cellCtr);

                    bool badForThisCell = false;
                    bool thisCellIsOwner = false;

                    if( exactOwner[faceI] == cellI )
                    {
                        thisCellIsOwner = true;

                        if( pyrVol > SMALL )
                            badForThisCell = true;
                    }
                    else if( v1Neighbour[faceI] == cellI )
                    {
                        if( pyrVol < -SMALL )
                            badForThisCell = true;
                    }
                    else
                    {
                        continue;
                    }

                    if( !badForThisCell )
                        continue;

                    ++nBadThisCell;
                    ++blV27WallChildBadFaces;

                    word role("UNKNOWN");

                    // First identify the actual wall/base face from
                    // topology: every point on it is a known hair root.
                    bool allHairStarts = true;

                    const face& f =
                        v1Faces[faceI];

                    forAll(f, fpI)
                    {
                        if
                        (
                            !v1HairStartPoints.found
                            (
                                f[fpI]
                            )
                        )
                        {
                            allHairStarts = false;
                            break;
                        }
                    }

                    if( allHairStarts )
                    {
                        role = "WALL_BASE";
                        ++blV27WallChildWallBaseBad;
                    }
                    else
                    {
                        label otherCellI = -1;

                        if( thisCellIsOwner )
                        {
                            otherCellI =
                                v1Neighbour[faceI];
                        }
                        else
                        {
                            otherCellI =
                                exactOwner[faceI];
                        }

                        bool classifiedInternalOuter =
                            false;

                        if
                        (
                            otherCellI >= 0
                         && otherCellI <
                            label(exactVolumeParent.size())
                         && otherCellI <
                            label(exactVolumeLocalChild.size())
                         && otherCellI <
                            label(exactVolumeRefType.size())
                         && exactVolumeRefType[otherCellI] == 1
                         && exactVolumeParent[otherCellI] ==
                            parentI
                         && exactVolumeLocalChild[otherCellI] ==
                            localChildI - 1
                        )
                        {
                            role = "INTERNAL_OUTER";
                            classifiedInternalOuter = true;
                            ++blV27WallChildInternalOuterBad;
                        }

                        if( !classifiedInternalOuter )
                        {
                            // For the first wall-adjacent child, every
                            // non-wall face other than its coreward sibling
                            // interface is a lateral face unless addressing
                            // says that another same-parent relationship
                            // exists unexpectedly.
                            if
                            (
                                otherCellI >= 0
                             && otherCellI <
                                label(exactVolumeParent.size())
                             && exactVolumeParent[otherCellI] ==
                                parentI
                            )
                            {
                                role = "UNKNOWN";
                                ++blV27WallChildUnknownBad;
                            }
                            else
                            {
                                role = "LATERAL";
                                ++blV27WallChildLateralBad;
                            }
                        }
                    }

                    DiagInfo
                        << "CFMITCH V2.7 WALLCHILD BADFACE:"
                        << " cell=" << cellI
                        << " parent=" << parentI
                        << " bfI="
                        << cellToBaseBndFace_[cellI]
                        << " localChild="
                        << localChildI
                        << " face=" << faceI
                        << " role=" << role
                        << " side="
                        << (
                            thisCellIsOwner
                          ? "owner"
                          : "neighbour"
                           )
                        << " pyrVol=" << pyrVol
                        << " nPts=" << f.size()
                        << endl;

                    if( role == "WALL_BASE" )
                    {
                        DiagInfo
                            << "CFMITCH V2.7.2 WALLBASE ROOTS:"
                            << " cell=" << cellI
                            << " parent=" << parentI
                            << " bfI="
                            << cellToBaseBndFace_[cellI]
                            << " face=" << faceI
                            << " roots=";

                        forAll(f, fpI)
                        {
                            if( fpI )
                                Info << ',';

                            Info << f[fpI];
                        }

                        Info << endl;
                    }
                }

                if( nBadThisCell > 0 )
                {
                    ++blV27WallChildCells;

                    if( nBadThisCell > 1 )
                        ++blV27WallChildMultiBad;

                    DiagInfo
                        << "CFMITCH V2.7 WALLCHILD CELL:"
                        << " cell=" << cellI
                        << " parent=" << parentI
                        << " bfI="
                        << cellToBaseBndFace_[cellI]
                        << " localChild="
                        << localChildI
                        << " badFaces="
                        << nBadThisCell
                        << endl;
                }
            };


            // ----------------------------------------------------------
            // Generalized repair seed population.
            //
            // Start with the historical negative-volume seeds.
            // ----------------------------------------------------------

            boolList v1RepairCellMask
            (
                v1Cells.size(),
                false
            );

            forAll(blV1NegativeType1Cells, negI)
            {
                const label cellI =
                    blV1NegativeType1Cells[negI];

                if
                (
                    cellI >= 0
                 && cellI < label(v1RepairCellMask.size())
                )
                {
                    v1RepairCellMask[cellI] = true;
                }
            }


            // ----------------------------------------------------------
            // Add positive/otherwise non-negative pyramid-defect cells,
            // but ONLY when the cell actually contains an unambiguous
            // generated split-edge point.  This establishes that V1C has
            // a legitimate construction degree of freedom for the cell.
            // ----------------------------------------------------------

            label nV25GeneratedEdgeCells = 0;
            label nV25PyramidEvalFailed = 0;

            // One pass over every cell of the mesh, each cell on its own
            // (reads only; writes its own mask entry): done in parallel,
            // with the generated split-edge points as a flag per point (a
            // map lookup per face point of every cell was most of the time
            // of this function on Rotor37).
            std::vector<unsigned char> v1IsGeneratedPoint(v1Points.size(), 0);
            for
            (
                std::map<label,label>::const_iterator pIt=v1PointEdge.begin();
                pIt!=v1PointEdge.end();
                ++pIt
            )
            {
                if( pIt->first >= 0 && pIt->first < label(v1Points.size()) )
                    v1IsGeneratedPoint[pIt->first] = 1;
            }
            const label v1NCellsScan = v1Cells.size();

            // Nearly all cells are sound, and that shows with the centre and
            // the area of every face made once for its two cells: every face
            // seen from the centre of the cell on the right side, by more
            // than rounding. Only the others are looked at one by one.
            struct faceShape { vector centre, area; bool valid; };
            rawList<faceShape> v1Shapes(v1Faces.size());
            # ifdef USE_OMP
            # pragma omp parallel for num_threads(listThreads(v1Faces.size())) schedule(static)
            # endif
            forAll(v1Faces, faceI)
            {
                faceShape& s = v1Shapes[faceI];
                s.valid = v1OFFaceCentreArea(v1Faces[faceI], s.centre, s.area);
            }
            const auto v1SurelySound = [&](const label cellI) -> bool
            {
                const cell& c = v1Cells[cellI];
                if( c.empty() ) return false;
                vector cEst(vector::zero);
                forAll(c, cfI)
                {
                    if( c[cfI] < 0 || c[cfI] >= label(v1Faces.size()) || !v1Shapes[c[cfI]].valid ) return false;
                    cEst += v1Shapes[c[cfI]].centre;
                }
                cEst /= scalar(c.size());
                vector weighted(vector::zero);
                scalar vol3 = 0;
                forAll(c, cfI)
                {
                    const faceShape& s = v1Shapes[c[cfI]];
                    const scalar pyr3 = (exactOwner[c[cfI]] == cellI ? 1 : -1)*(s.area & (s.centre - cEst));
                    weighted += pyr3*(scalar(0.75)*s.centre + scalar(0.25)*cEst);
                    vol3 += pyr3;
                }
                if( !(Foam::mag(vol3) > vSmall) ) return false;
                const vector centre = weighted/vol3;
                forAll(c, cfI)
                {
                    const label faceI = c[cfI];
                    const faceShape& s = v1Shapes[faceI];
                    const scalar pyramid = (s.area & (centre - s.centre))/3;
                    if( faceI < label(exactOwner.size()) && exactOwner[faceI] == cellI )
                    {
                        if( !(pyramid < -SMALL) ) return false;
                    }
                    else if( faceI < label(v1Neighbour.size()) && v1Neighbour[faceI] == cellI )
                    {
                        if( !(pyramid > SMALL) ) return false;
                    }
                    else return false;
                }
                return true;
            };

            // (on all threads; the few that are not surely sound one by one,
            // for these are measured through what the trials remember)
            std::vector<char> v1InDoubt(v1NCellsScan, 0);
            # ifdef USE_OMP
            # pragma omp parallel for num_threads(listThreads(v1NCellsScan)) schedule(dynamic, 1024) \
                reduction(+ : nV25GeneratedEdgeCells)
            # endif
            for(label cellI=0; cellI<v1NCellsScan; ++cellI)
            {
                const cell& c =
                    v1Cells[cellI];

                bool hasGeneratedSplitPoint = false;

                forAll(c, cfI)
                {
                    const label faceI =
                        c[cfI];

                    if
                    (
                        faceI < 0
                     || faceI >= label(v1Faces.size())
                    )
                        continue;

                    const face& f =
                        v1Faces[faceI];

                    forAll(f, fpI)
                    {
                        if
                        (
                            f[fpI] >= 0
                         && f[fpI] < label(v1IsGeneratedPoint.size())
                         && v1IsGeneratedPoint[f[fpI]]
                        )
                        {
                            hasGeneratedSplitPoint = true;
                            break;
                        }
                    }

                    if( hasGeneratedSplitPoint )
                        break;
                }

                if( !hasGeneratedSplitPoint )
                    continue;

                ++nV25GeneratedEdgeCells;

                v1InDoubt[cellI] = !v1SurelySound(cellI);
            }

            for(label cellI=0; cellI<v1NCellsScan; ++cellI)
            {
                if( !v1InDoubt[cellI] )
                    continue;

                const label nBadPyr = v1CellBadPyramidCount(cellI);

                if( nBadPyr == labelMax )
                {
                    ++nV25PyramidEvalFailed;
                    continue;
                }

                if
                (
                    nBadPyr > 0
                 && !v1RepairCellMask[cellI]
                )
                {
                    v1RepairCellMask[cellI] = true;
                    ++blV25PyramidAdditionalSeeds;
                }
            }


            // Deterministic ascending-cell repair order.
            DynList<label, 256> blV1RepairCells;

            forAll(v1RepairCellMask, cellI)
            {
                if( v1RepairCellMask[cellI] )
                    blV1RepairCells.append(cellI);
            }

            blV25RepairSeeds =
                blV1RepairCells.size();


            Info
                << "CFMITCH V2.5 BIRTH QUALITY SEEDS:"
                << " negative="
                << blV1InitialNegative
                << " pyramidAdditional="
                << blV25PyramidAdditionalSeeds
                << " totalRepairCells="
                << blV25RepairSeeds
                << " generatedEdgeCells="
                << nV25GeneratedEdgeCells
                << " pyramidEvalFailed="
                << nV25PyramidEvalFailed
                << endl;


            // ----------------------------------------------------------
            // Candidate split edges are those containing an interior
            // generated point belonging to a V1C repair cell.
            // ----------------------------------------------------------

            std::set<label> v1CandidateEdges;

            forAll(blV1RepairCells, badI)
            {
                const label badCellI =
                    blV1RepairCells[badI];

                if
                (
                    badCellI < 0
                 || badCellI >= label(v1Cells.size())
                )
                    continue;

                const cell& c =
                    v1Cells[badCellI];

                forAll(c, cfI)
                {
                    const face& f =
                        v1Faces[c[cfI]];

                    forAll(f, fpI)
                    {
                        std::map<label,label>::const_iterator
                            it =
                                v1PointEdge.find(f[fpI]);

                        if( it != v1PointEdge.end() )
                            v1CandidateEdges.insert(it->second);
                    }
                }
            }


            // ----------------------------------------------------------
            // Build complete incident-cell stars for all candidate
            // split-edge chains with ONE global cell scan.
            // ----------------------------------------------------------

            std::map<label,label> v1PointCandidateEdge;

            std::map<label, std::set<label> >
                v1EdgeCells;

            for
            (
                std::set<label>::const_iterator
                    eIt=v1CandidateEdges.begin();
                eIt!=v1CandidateEdges.end();
                ++eIt
            )
            {
                const label seI = *eIt;

                v1EdgeCells[seI];

                const label rowSize =
                    newVerticesForSplitEdge_.
                        sizeOfRow(seI);

                for
                (
                    label rowI=1;
                    rowI<rowSize-1;
                    ++rowI
                )
                {
                    const label pointI =
                        newVerticesForSplitEdge_
                        (
                            seI,
                            rowI
                        );

                    v1PointCandidateEdge[pointI] =
                        seI;
                }
            }


            // (the candidate edge of a point as an array: no map lookup per
            // face point of every cell)
            std::vector<label> v1CandidateEdgeOfPoint(v1Points.size(), -1);
            for
            (
                std::map<label,label>::const_iterator pIt=v1PointCandidateEdge.begin();
                pIt!=v1PointCandidateEdge.end();
                ++pIt
            )
            {
                if( pIt->first >= 0 && pIt->first < label(v1Points.size()) )
                    v1CandidateEdgeOfPoint[pIt->first] = pIt->second;
            }

            std::vector<std::pair<label, label>> edgeAndCell;
            gatherInOrder<std::pair<label, label>>(v1Cells.size(), edgeAndCell, [&](const label cellI, auto& mine)
            {
                const cell& c = v1Cells[cellI];
                forAll(c, cfI)
                {
                    const face& f = v1Faces[c[cfI]];
                    forAll(f, fpI)
                    {
                        const label edgeI =
                            f[fpI] >= 0 && f[fpI] < label(v1CandidateEdgeOfPoint.size())
                          ? v1CandidateEdgeOfPoint[f[fpI]] : -1;
                        if( edgeI >= 0 ) mine.push_back(std::make_pair(edgeI, cellI));
                    }
                }
            });
            for(const auto& ec : edgeAndCell)
            {
                std::set<label>& round = v1EdgeCells[ec.first];
                round.insert(round.end(), ec.second);
            }

            // Search smallest amplitudes first.
            static const scalar v1AmplitudeMag[] =
            {
                scalar(0.01),
                scalar(0.02),
                scalar(0.03),
                scalar(0.04),
                scalar(0.05),
                scalar(0.06),
                scalar(0.08),
                scalar(0.10),
                scalar(0.12),
                scalar(0.16),
                scalar(0.18),
                scalar(0.20),
                scalar(0.25),
                scalar(0.30),
                scalar(0.35),
                scalar(0.40),
                scalar(0.425),
                scalar(0.45),
                scalar(0.475),
                scalar(0.50)
            };

            static const label nV1AmplitudeMag =
                sizeof(v1AmplitudeMag)
               /sizeof(v1AmplitudeMag[0]);


            // ==========================================================
            // The repair search, several repair cells at once.
            //
            // A search reads the cells around the split edges of its cell
            // and moves points on those edges (trials, then the best one).
            // Most find nothing. So all are made at once, each on points of
            // its own (pointsOnTrial), and what one found is taken in the
            // order of the cells: inTurnAhead. The result is that of one
            // search after the other, at any number of threads.
            //
            // The body below is the original loop body. Inside it the
            // counters, the diagnostic set and Info are its own (same
            // names), added up and printed in the original order afterwards.
            // ==========================================================
            typedef std::set<std::pair<label, std::pair<label,label> > > v1DiagSet;
            struct v1ThreadState
            {
                label blV1CommittedChains;
                label blV1Fixed;
                label blV1Unresolved;
                label blV25TargetPyrRejects;
                label blV271FaceBreathAttempted;
                label blV271FaceBreathEligible;
                label blV271FaceBreathFixed;
                label blV271FaceBreathQualityPass;
                label blV271FaceBreathQualityReject;
                label blV271FaceBreathSkipped;
                label blV271FaceBreathTargetReject;
                label blV271FaceBreathTrials;
                label blV271FaceBreathVolumePass;
                label blV271RejectNewNonOrtho90;
                label blV271RejectNewPyramid;
                label blV271RejectNewSkew;
                label blV271RejectOFGeometry;
                label blV271RejectOnOtherStarFace;
                label blV271RejectOnTargetCellFace;
                label blV271RejectOther;
                label blV271RejectWorseNonOrtho;
                label blV271RejectWorsePyramid;
                label blV271RejectWorseSkew;
                v1DiagSet seen;
                v1ThreadState() : blV1CommittedChains(0), blV1Fixed(0), blV1Unresolved(0), blV25TargetPyrRejects(0), blV271FaceBreathAttempted(0), blV271FaceBreathEligible(0), blV271FaceBreathFixed(0), blV271FaceBreathQualityPass(0), blV271FaceBreathQualityReject(0), blV271FaceBreathSkipped(0), blV271FaceBreathTargetReject(0), blV271FaceBreathTrials(0), blV271FaceBreathVolumePass(0), blV271RejectNewNonOrtho90(0), blV271RejectNewPyramid(0), blV271RejectNewSkew(0), blV271RejectOFGeometry(0), blV271RejectOnOtherStarFace(0), blV271RejectOnTargetCellFace(0), blV271RejectOther(0), blV271RejectWorseNonOrtho(0), blV271RejectWorsePyramid(0), blV271RejectWorseSkew(0), seen() {}
            };
            std::vector<std::string> v1SearchLog(blV1RepairCells.size());

            auto v1ProcessRepairCell =
            [&]
            (
                const label badI,
                v1ThreadState& v1Mine
            )
            {
                label& blV1CommittedChains = v1Mine.blV1CommittedChains;
                label& blV1Fixed = v1Mine.blV1Fixed;
                label& blV1Unresolved = v1Mine.blV1Unresolved;
                label& blV25TargetPyrRejects = v1Mine.blV25TargetPyrRejects;
                label& blV271FaceBreathAttempted = v1Mine.blV271FaceBreathAttempted;
                label& blV271FaceBreathEligible = v1Mine.blV271FaceBreathEligible;
                label& blV271FaceBreathFixed = v1Mine.blV271FaceBreathFixed;
                label& blV271FaceBreathQualityPass = v1Mine.blV271FaceBreathQualityPass;
                label& blV271FaceBreathQualityReject = v1Mine.blV271FaceBreathQualityReject;
                label& blV271FaceBreathSkipped = v1Mine.blV271FaceBreathSkipped;
                label& blV271FaceBreathTargetReject = v1Mine.blV271FaceBreathTargetReject;
                label& blV271FaceBreathTrials = v1Mine.blV271FaceBreathTrials;
                label& blV271FaceBreathVolumePass = v1Mine.blV271FaceBreathVolumePass;
                label& blV271RejectNewNonOrtho90 = v1Mine.blV271RejectNewNonOrtho90;
                label& blV271RejectNewPyramid = v1Mine.blV271RejectNewPyramid;
                label& blV271RejectNewSkew = v1Mine.blV271RejectNewSkew;
                label& blV271RejectOFGeometry = v1Mine.blV271RejectOFGeometry;
                label& blV271RejectOnOtherStarFace = v1Mine.blV271RejectOnOtherStarFace;
                label& blV271RejectOnTargetCellFace = v1Mine.blV271RejectOnTargetCellFace;
                label& blV271RejectOther = v1Mine.blV271RejectOther;
                label& blV271RejectWorseNonOrtho = v1Mine.blV271RejectWorseNonOrtho;
                label& blV271RejectWorsePyramid = v1Mine.blV271RejectWorsePyramid;
                label& blV271RejectWorseSkew = v1Mine.blV271RejectWorseSkew;
                v1DiagSet& blV1WorsePyrDiagSeen = v1Mine.seen;
                OStringStream Info;

                // (a "continue" of the original loop ends this single turn)
                for(label v1Once=0; v1Once<1; ++v1Once)
                {
                    scopeTimer v1SearchTimer("generateNewCells: V1 repair search (per repair cell)");
                    const label badCellI =
                        blV1RepairCells[badI];

                    scalar badVolBefore =
                        v1CellVolume(badCellI);

                    label badPyrBefore = 0;

                    if( badVolBefore > scalar(0) )
                    {
                        badPyrBefore =
                            v1CellBadPyramidCount(badCellI);

                        if( badPyrBefore == labelMax )
                        {
                            ++blV1Unresolved;

                            Info
                                << "CFMITCH V2.5 BIRTH TARGET SKIP:"
                                << " cell=" << badCellI
                                << " reason=pyramidEvaluationFailed"
                                << endl;

                            continue;
                        }
                    }

                    // A previously committed shared-chain transaction may have
                    // fixed this positive-volume pyramid seed already.
                    if
                    (
                        badVolBefore > scalar(0)
                     && badPyrBefore == 0
                    )
                    {
                        ++blV1Fixed;
                        continue;
                    }

                    const bool requirePyramidRepair =
                        (
                            badVolBefore > scalar(0)
                         && badPyrBefore > 0
                        );


                    // Candidate split edges touching this bad child.
                    std::set<label> badEdges;

                    const cell& badCell =
                        v1Cells[badCellI];

                    forAll(badCell, cfI)
                    {
                        const face& f =
                            v1Faces[badCell[cfI]];

                        forAll(f, fpI)
                        {
                            std::map<label,label>::const_iterator it =
                                v1PointEdge.find(f[fpI]);

                            if( it != v1PointEdge.end() )
                                badEdges.insert(it->second);
                        }
                    }


                    bool found = false;

                    label bestEdge = -1;
                    scalar bestAmplitude = scalar(0);
                    scalar bestTargetVol = -GREAT;
                    scalar bestMinRatio = -GREAT;

                    List<point> bestPositions;

                    scalar bestTargetOFVol = -GREAT;
                    scalar bestMaxOFSkew = GREAT;
                    scalar bestMinOFOrtho = -GREAT;
                    scalar bestMinOFRatio = -GREAT;
                    scalar bestMaxMove = GREAT;
                    label bestBadPyrCount = labelMax;

                    // v1d fallback bookkeeping.  Stage 1 remains the existing
                    // exhaustive single-hair v1c search.  These fields are used
                    // only if Stage 1 finds no safe candidate and a face-derived
                    // two-hair transaction succeeds.
                    bool bestIsPair = false;

                    label bestEdgeA = -1;
                    label bestEdgeB = -1;

                    scalar bestAmplitudeA = scalar(0);
                    scalar bestAmplitudeB = scalar(0);

                    List<point> bestPositionsA;
                    List<point> bestPositionsB;


                    for
                    (
                        std::set<label>::const_iterator
                            eIt=badEdges.begin();
                        eIt!=badEdges.end();
                        ++eIt
                    )
                    {
                        const label seI = *eIt;

                        const edge& se =
                            splitEdges_[seI];

                        const point edgeStart =
                            v1Points[se.start()];

                        const point edgeEnd =
                            v1Points[se.end()];

                        const vector edgeVec =
                            edgeEnd-edgeStart;

                        const scalar edgeMagSqr =
                            magSqr(edgeVec);

                        if( edgeMagSqr <= VSMALL )
                            continue;


                        const label rowSize =
                            newVerticesForSplitEdge_.
                                sizeOfRow(seI);

                        if( rowSize < 3 )
                            continue;


                        List<point> originalPositions
                        (
                            rowSize-2
                        );

                        List<scalar> originalT
                        (
                            rowSize
                        );

                        originalT[0] = scalar(0);
                        originalT[rowSize-1] = scalar(1);

                        bool chainValid = true;

                        for
                        (
                            label rowI=1;
                            rowI<rowSize-1;
                            ++rowI
                        )
                        {
                            const label pointI =
                                newVerticesForSplitEdge_
                                (
                                    seI,
                                    rowI
                                );

                            originalPositions[rowI-1] =
                                v1Points[pointI];

                            originalT[rowI] =
                                (
                                    (v1Points[pointI]-edgeStart)
                                  & edgeVec
                                )
                               /(edgeMagSqr + VSMALL);

                            if
                            (
                                !(originalT[rowI] > originalT[rowI-1])
                             || !(originalT[rowI] < scalar(1))
                            )
                            {
                                chainValid = false;
                                break;
                            }
                        }

                        if( !chainValid )
                            continue;


                        std::map
                        <
                            label,
                            std::set<label>
                        >::const_iterator starIt =
                            v1EdgeCells.find(seI);

                        if
                        (
                            starIt == v1EdgeCells.end()
                         || starIt->second.empty()
                        )
                            continue;


                        // Baseline star volumes.
                        std::map<label,scalar> baselineVolumes;

                        for
                        (
                            std::set<label>::const_iterator
                                cIt=starIt->second.begin();
                            cIt!=starIt->second.end();
                            ++cIt
                        )
                        {
                            baselineVolumes[*cIt] =
                                v1CellVolume(*cIt);
                        }


                        // OpenFOAM-parity baseline cell volumes.
                        std::map<label,scalar> baselineOFVolumes;

                        for
                        (
                            std::set<label>::const_iterator
                                cIt=starIt->second.begin();
                            cIt!=starIt->second.end();
                            ++cIt
                        )
                        {
                            point cc(vector::zero);
                            scalar cv = -GREAT;

                            if
                            (
                                !v1OFCellCentreVolume
                                (
                                    *cIt,
                                    cc,
                                    cv
                                )
                            )
                            {
                                chainValid = false;
                                break;
                            }

                            baselineOFVolumes[*cIt] = cv;
                        }

                        if( !chainValid )
                            continue;


                        // Every face whose quality can change because this
                        // candidate hair moves either a face vertex or an
                        // incident cell centre.
                        std::set<label> affectedFaces;

                        for
                        (
                            std::set<label>::const_iterator
                                cIt=starIt->second.begin();
                            cIt!=starIt->second.end();
                            ++cIt
                        )
                        {
                            const cell& starCell =
                                v1Cells[*cIt];

                            forAll(starCell, cfI)
                                affectedFaces.insert(starCell[cfI]);
                        }


                        std::map<label,scalar> baselineOFSkew;
                        std::map<label,scalar> baselineOFOrtho;
                        std::map<label,scalar> baselineOFPyrMargin;
                        std::map<label,bool> baselineOFPyrBad;
                        std::map<label,bool> baselineOFEligible;

                        bool baselineQualityValid = true;

                        for
                        (
                            std::set<label>::const_iterator
                                fIt=affectedFaces.begin();
                            fIt!=affectedFaces.end();
                            ++fIt
                        )
                        {
                            const label faceI = *fIt;

                            scalar skew = GREAT;
                            scalar ortho = -GREAT;
                            scalar pyrMargin = -GREAT;
                            scalar ownVol = -GREAT;
                            scalar neiVol = -GREAT;
                            bool pyrBad = true;

                            if
                            (
                                !v1OFFaceQuality
                                (
                                    faceI,
                                    skew,
                                    ortho,
                                    pyrMargin,
                                    pyrBad,
                                    ownVol,
                                    neiVol
                                )
                            )
                            {
                                baselineQualityValid = false;
                                break;
                            }

                            baselineOFSkew[faceI] =
                                skew;

                            baselineOFOrtho[faceI] =
                                ortho;

                            baselineOFPyrMargin[faceI] =
                                pyrMargin;

                            baselineOFPyrBad[faceI] =
                                pyrBad;

                            baselineOFEligible[faceI] =
                                (
                                    ownVol > scalar(0)
                                 && (
                                        v1Neighbour[faceI] < 0
                                     || neiVol > scalar(0)
                                    )
                                );
                        }

                        if( !baselineQualityValid )
                            continue;


                        auto restoreChain =
                        [&]()
                        {
                            for
                            (
                                label rowI=1;
                                rowI<rowSize-1;
                                ++rowI
                            )
                            {
                                const label pointI =
                                    newVerticesForSplitEdge_
                                    (
                                        seI,
                                        rowI
                                    );

                                v1Points.at(pointI) =
                                    originalPositions[rowI-1];
                            }
                        };


                        auto applyAmplitude =
                        [&]
                        (
                            const scalar amplitude
                        ) -> bool
                        {
                            // BLValidityRepair v1b:
                            //
                            // amplitude is the RELATIVE correction applied to
                            // the first generated row.  That absolute shift is
                            // then monotonically tapered to zero towards the
                            // BL/core endpoint.
                            //
                            // Unlike v1a, no deeper point can move farther than
                            // the first generated row.
                            const scalar firstT =
                                originalT[1];

                            if
                            (
                                firstT <= scalar(0)
                             || firstT >= scalar(1)
                            )
                            {
                                restoreChain();
                                return false;
                            }

                            scalar prevT = scalar(0);

                            for
                            (
                                label rowI=1;
                                rowI<rowSize-1;
                                ++rowI
                            )
                            {
                                const scalar t =
                                    originalT[rowI];

                                const scalar decayBase =
                                    Foam::max
                                    (
                                        scalar(0),
                                        (scalar(1)-t)
                                       /(scalar(1)-firstT + VSMALL)
                                    );

                                const scalar deltaT =
                                    amplitude
                                   *firstT
                                   *Foam::pow
                                    (
                                        decayBase,
                                        scalar(4)
                                    );

                                const scalar warpedT =
                                    t + deltaT;

                                if
                                (
                                    !(warpedT > prevT)
                                 || !(warpedT < originalT[rowI+1])
                                )
                                {
                                    restoreChain();
                                    return false;
                                }

                                const label pointI =
                                    newVerticesForSplitEdge_
                                    (
                                        seI,
                                        rowI
                                    );

                                v1Points.at(pointI) =
                                    edgeStart
                                  + warpedT*edgeVec;

                                prevT = warpedT;
                            }

                            return true;
                        };


                        for
                        (
                            label ampI=0;
                            ampI<nV1AmplitudeMag;
                            ++ampI
                        )
                        {
                            for(label sign=-1; sign<=1; sign+=2)
                            {
                                restoreChain();

                                const scalar amplitude =
                                    scalar(sign)
                                   *v1AmplitudeMag[ampI];

                                if
                                (
                                    !applyAmplitude(amplitude)
                                )
                                    continue;


                                const scalar targetVol =
                                    v1CellVolume(badCellI);

                                // Require a meaningful positive margin, not
                                // merely a numerical sign crossing.
                                const scalar targetFloor =
                                    scalar(0.20)
                                   *Foam::mag(badVolBefore);

                                if( targetVol <= targetFloor )
                                    continue;


                                bool safe = true;
                                scalar minPositiveRatio = GREAT;

                                for
                                (
                                    std::set<label>::const_iterator
                                        cIt=starIt->second.begin();
                                    cIt!=starIt->second.end();
                                    ++cIt
                                )
                                {
                                    const label starCellI =
                                        *cIt;

                                    const scalar oldV =
                                        baselineVolumes[starCellI];

                                    const scalar newV =
                                        v1CellVolume(starCellI);


                                    if( oldV > scalar(0) )
                                    {
                                        // No neighbour is allowed to collapse
                                        // while fixing the target.
                                        if( newV <= scalar(0) )
                                        {
                                            safe = false;
                                            break;
                                        }

                                        const scalar ratio =
                                            newV
                                           /(oldV + VSMALL);

                                        minPositiveRatio =
                                            Foam::min
                                            (
                                                minPositiveRatio,
                                                ratio
                                            );

                                        if( ratio < scalar(0.75) )
                                        {
                                            safe = false;
                                            break;
                                        }
                                    }
                                    else
                                    {
                                        // Existing negative neighbours may
                                        // remain for their own later repair,
                                        // but this chain may not worsen them.
                                        if( newV < oldV )
                                        {
                                            safe = false;
                                            break;
                                        }
                                    }
                                }


                                if( !safe )
                                    continue;


                                // ------------------------------------------
                                // OpenFOAM-parity signed-volume star.
                                // ------------------------------------------

                                point targetOFCentre(vector::zero);
                                scalar targetOFVol = -GREAT;

                                if
                                (
                                    !v1OFCellCentreVolume
                                    (
                                        badCellI,
                                        targetOFCentre,
                                        targetOFVol
                                    )
                                )
                                    continue;

                                if( targetOFVol <= targetFloor )
                                    continue;


                                scalar minOFPositiveRatio = GREAT;

                                for
                                (
                                    std::set<label>::const_iterator
                                        cIt=starIt->second.begin();
                                    cIt!=starIt->second.end();
                                    ++cIt
                                )
                                {
                                    const label starCellI =
                                        *cIt;

                                    const scalar oldOFV =
                                        baselineOFVolumes[starCellI];

                                    point newOFCentre(vector::zero);
                                    scalar newOFV = -GREAT;

                                    if
                                    (
                                        !v1OFCellCentreVolume
                                        (
                                            starCellI,
                                            newOFCentre,
                                            newOFV
                                        )
                                    )
                                    {
                                        safe = false;
                                        break;
                                    }

                                    if( oldOFV > scalar(0) )
                                    {
                                        if( newOFV <= scalar(0) )
                                        {
                                            safe = false;
                                            break;
                                        }

                                        const scalar ratio =
                                            newOFV
                                           /(oldOFV + VSMALL);

                                        minOFPositiveRatio =
                                            Foam::min
                                            (
                                                minOFPositiveRatio,
                                                ratio
                                            );

                                        if( ratio < scalar(0.75) )
                                        {
                                            safe = false;
                                            break;
                                        }
                                    }
                                    else if( newOFV < oldOFV )
                                    {
                                        safe = false;
                                        break;
                                    }
                                }

                                if( !safe )
                                    continue;


                                // ------------------------------------------
                                // Solver-facing local quality.
                                //
                                // A face whose baseline owner/neighbour cell
                                // was already non-positive does not have a
                                // trustworthy baseline FV metric.  Once the
                                // trial makes that face fully positive, require
                                // absolute safe quality.
                                //
                                // For an already-valid baseline face, permit
                                // existing bad quality to remain only when it
                                // does not regress.
                                // ------------------------------------------

                                static const scalar v1CSkewLimit =
                                    scalar(4);

                                // Hard FV admissibility boundary:
                                // orthogonality < 0 corresponds to >90 deg.
                                // Faces in the 70-90 deg range remain eligible
                                // but are penalised by best-candidate ranking.
                                static const scalar v1COrtho90 =
                                    scalar(0);

                                bool ofSafe = true;
                                const char* rejectReason = "none";

                                scalar trialMaxSkew = scalar(0);
                                scalar trialMinOrtho = GREAT;
                                label trialBadPyrCount = 0;

                                for
                                (
                                    std::set<label>::const_iterator
                                        fIt=affectedFaces.begin();
                                    fIt!=affectedFaces.end();
                                    ++fIt
                                )
                                {
                                    const label faceI = *fIt;

                                    scalar trialSkew = GREAT;
                                    scalar trialOrtho = -GREAT;
                                    scalar trialPyrMargin = -GREAT;
                                    scalar trialOwnVol = -GREAT;
                                    scalar trialNeiVol = -GREAT;
                                    bool trialPyrBad = true;

                                    if
                                    (
                                        !v1OFFaceQuality
                                        (
                                            faceI,
                                            trialSkew,
                                            trialOrtho,
                                            trialPyrMargin,
                                            trialPyrBad,
                                            trialOwnVol,
                                            trialNeiVol
                                        )
                                    )
                                    {
                                        ofSafe = false;
                                        rejectReason = "ofGeometry";
                                        break;
                                    }

                                    const bool trialEligible =
                                        (
                                            trialOwnVol > scalar(0)
                                         && (
                                                v1Neighbour[faceI] < 0
                                             || trialNeiVol > scalar(0)
                                            )
                                        );

                                    // Faces still attached to an existing
                                    // negative cell are handled when that cell
                                    // receives its own repair.  Their skew and
                                    // orthogonality are not meaningful yet.
                                    if( !trialEligible )
                                        continue;

                                    if( trialPyrBad )
                                        ++trialBadPyrCount;

                                    trialMaxSkew =
                                        Foam::max
                                        (
                                            trialMaxSkew,
                                            trialSkew
                                        );

                                    if( v1Neighbour[faceI] >= 0 )
                                    {
                                        trialMinOrtho =
                                            Foam::min
                                            (
                                                trialMinOrtho,
                                                trialOrtho
                                            );
                                    }

                                    const bool baselineEligible =
                                        baselineOFEligible[faceI];

                                    if( !baselineEligible )
                                    {
                                        // The candidate has converted a face
                                        // next to an invalid cell into fully
                                        // positive FV geometry.  It must now
                                        // satisfy absolute production safety.
                                        if( trialPyrBad )
                                        {
                                            DiagInfo
                                                << "BL_VALIDITY_REPAIR_V1C_PYRFAIL"
                                                << " cell=" << badCellI
                                                << " parent="
                                                << exactVolumeParent[badCellI]
                                                << " localChild="
                                                << exactVolumeLocalChild[badCellI]
                                                << " splitEdge=" << seI
                                                << " amplitude=" << amplitude
                                                << " face=" << faceI
                                                << " owner="
                                                << exactOwner[faceI]
                                                << " neighbour="
                                                << v1Neighbour[faceI]
                                                << " baselineEligible="
                                                << baselineEligible
                                                << " baselinePyrBad="
                                                << baselineOFPyrBad[faceI]
                                                << " baselinePyrMargin="
                                                << baselineOFPyrMargin[faceI]
                                                << " trialPyrMargin="
                                                << trialPyrMargin
                                                << " trialSkew="
                                                << trialSkew
                                                << " trialOrtho="
                                                << trialOrtho
                                                << " facePoints="
                                                << v1Faces[faceI]
                                                << " pointEdges=(";

                                            const face& diagFace =
                                                v1Faces[faceI];

                                            forAll(diagFace, dpi)
                                            {
                                                const label pointI =
                                                    diagFace[dpi];

                                                std::map<label,label>::
                                                    const_iterator peIt =
                                                        v1PointEdge.find
                                                        (
                                                            pointI
                                                        );

                                                Info
                                                    << pointI
                                                    << ":";

                                                if
                                                (
                                                    peIt
                                                 != v1PointEdge.end()
                                                )
                                                {
                                                    Info << peIt->second;
                                                }
                                                else
                                                {
                                                    Info << -1;
                                                }

                                                if
                                                (
                                                    dpi
                                                  < diagFace.size()-1
                                                )
                                                    Info << ",";
                                            }

                                            Info << ")" << endl;

                                            ofSafe = false;
                                            rejectReason = "newPyramid";
                                            break;
                                        }

                                        if( trialSkew > v1CSkewLimit )
                                        {
                                            ofSafe = false;
                                            rejectReason = "newSkew";
                                            break;
                                        }

                                        if
                                        (
                                            v1Neighbour[faceI] >= 0
                                         && trialOrtho < v1COrtho90
                                        )
                                        {
                                            ofSafe = false;
                                            rejectReason = "newNonOrtho90";
                                            break;
                                        }

                                        continue;
                                    }


                                    const bool basePyrBad =
                                        baselineOFPyrBad[faceI];

                                    const scalar basePyrMargin =
                                        baselineOFPyrMargin[faceI];

                                    if
                                    (
                                        !basePyrBad
                                     && trialPyrBad
                                    )
                                    {
                                        DiagInfo
                                            << "BL_VALIDITY_REPAIR_V1C_PYRFAIL"
                                            << " cell=" << badCellI
                                            << " parent="
                                            << exactVolumeParent[badCellI]
                                            << " localChild="
                                            << exactVolumeLocalChild[badCellI]
                                            << " splitEdge=" << seI
                                            << " amplitude=" << amplitude
                                            << " face=" << faceI
                                            << " owner="
                                            << exactOwner[faceI]
                                            << " neighbour="
                                            << v1Neighbour[faceI]
                                            << " baselineEligible="
                                            << baselineEligible
                                            << " baselinePyrBad="
                                            << basePyrBad
                                            << " baselinePyrMargin="
                                            << basePyrMargin
                                            << " trialPyrMargin="
                                            << trialPyrMargin
                                            << " trialSkew="
                                            << trialSkew
                                            << " trialOrtho="
                                            << trialOrtho
                                            << " facePoints="
                                            << v1Faces[faceI]
                                            << " pointEdges=(";

                                        const face& diagFace =
                                            v1Faces[faceI];

                                        forAll(diagFace, dpi)
                                        {
                                            const label pointI =
                                                diagFace[dpi];

                                            std::map<label,label>::
                                                const_iterator peIt =
                                                    v1PointEdge.find
                                                    (
                                                        pointI
                                                    );

                                            Info
                                                << pointI
                                                << ":";

                                            if
                                            (
                                                peIt
                                             != v1PointEdge.end()
                                            )
                                            {
                                                Info << peIt->second;
                                            }
                                            else
                                            {
                                                Info << -1;
                                            }

                                            if
                                            (
                                                dpi
                                              < diagFace.size()-1
                                            )
                                                Info << ",";
                                        }

                                        Info << ")" << endl;

                                        ofSafe = false;
                                        rejectReason = "newPyramid";
                                        break;
                                    }

                                    if
                                    (
                                        basePyrBad
                                     && trialPyrBad
                                    )
                                    {
                                        const scalar pyrTol =
                                            scalar(1e-12)
                                           *(
                                                Foam::mag(basePyrMargin)
                                              + SMALL
                                            );

                                        if
                                        (
                                            trialPyrMargin
                                          < basePyrMargin-pyrTol
                                        )
                                        {
                                            // Diagnostic-only:
                                            // expose the EXISTING bad pyramid
                                            // which blocks this candidate.
                                            //
                                            // Deduplicate by:
                                            //
                                            //     target cell
                                            //     moved split edge
                                            //     blocking face
                                            //
                                            // so the amplitude sweep does not
                                            // emit thousands of equivalent lines.
                                            const std::pair
                                            <
                                                label,
                                                std::pair<label,label>
                                            > diagKey =
                                                std::make_pair
                                                (
                                                    badCellI,
                                                    std::make_pair
                                                    (
                                                        seI,
                                                        faceI
                                                    )
                                                );

                                            if
                                            (
                                                blV1WorsePyrDiagSeen.insert
                                                (
                                                    diagKey
                                                ).second
                                            )
                                            {
                                                const face& diagFace =
                                                    v1Faces[faceI];

                                                bool movedEdgeOnFace =
                                                    false;

                                                std::set<label>
                                                    generatedFaceEdges;

                                                forAll(diagFace, dpi)
                                                {
                                                    const label pointI =
                                                        diagFace[dpi];

                                                    std::map<label,label>::
                                                        const_iterator peIt =
                                                            v1PointEdge.find
                                                            (
                                                                pointI
                                                            );

                                                    if
                                                    (
                                                        peIt
                                                     != v1PointEdge.end()
                                                    )
                                                    {
                                                        generatedFaceEdges.insert
                                                        (
                                                            peIt->second
                                                        );

                                                        if
                                                        (
                                                            peIt->second
                                                         == seI
                                                        )
                                                        {
                                                            movedEdgeOnFace =
                                                                true;
                                                        }
                                                    }
                                                }

                                                const bool touchesTarget =
                                                    (
                                                        exactOwner[faceI]
                                                     == badCellI
                                                     || v1Neighbour[faceI]
                                                     == badCellI
                                                    );

                                                // CFMitch production-quiet:
                                                // per-trial PYRWORSE forensic
                                                // output suppressed.  Quality
                                                // rejection behavior unchanged.
                                                (void)touchesTarget;
                                                (void)movedEdgeOnFace;
                                                (void)generatedFaceEdges;
                                            }

                                            ofSafe = false;
                                            rejectReason = "worsePyramid";
                                            break;
                                        }
                                    }


                                    const scalar baseSkew =
                                        baselineOFSkew[faceI];

                                    const scalar skewTol =
                                        scalar(1e-10)
                                       *(
                                            scalar(1)
                                          + Foam::mag(baseSkew)
                                        );

                                    if( baseSkew <= v1CSkewLimit )
                                    {
                                        if( trialSkew > v1CSkewLimit )
                                        {
                                            ofSafe = false;
                                            rejectReason = "newSkew";
                                            break;
                                        }
                                    }
                                    else if
                                    (
                                        trialSkew
                                      > baseSkew+skewTol
                                    )
                                    {
                                        ofSafe = false;
                                        rejectReason = "worseSkew";
                                        break;
                                    }


                                    if( v1Neighbour[faceI] >= 0 )
                                    {
                                        const scalar baseOrtho =
                                            baselineOFOrtho[faceI];

                                        const scalar orthoTol =
                                            scalar(1e-12);

                                        if( baseOrtho >= v1COrtho90 )
                                        {
                                            if
                                            (
                                                trialOrtho < v1COrtho90
                                            )
                                            {
                                                ofSafe = false;
                                                rejectReason =
                                                    "newNonOrtho90";
                                                break;
                                            }
                                        }
                                        else if
                                        (
                                            trialOrtho
                                          < baseOrtho-orthoTol
                                        )
                                        {
                                            ofSafe = false;
                                            rejectReason =
                                                "worseNonOrtho";
                                            break;
                                        }
                                    }
                                }


                                if( !ofSafe )
                                {
                                    // CFMitch production-quiet:
                                    // per-trial reject output suppressed.
                                    // rejectReason and all acceptance logic
                                    // remain unchanged.

                                    (void)rejectReason;
                                    continue;
                                }


                                // CFMitch V2.5 target-pyramid admissibility.
                                //
                                // Existing V1C permits a pre-existing bad
                                // pyramid to remain when it does not worsen.
                                // That is appropriate while rescuing a negative
                                // cell, but it is insufficient when the pyramid
                                // itself is the reason this positive cell was
                                // seeded.
                                //
                                // For a quality-only target, require this trial
                                // to eliminate every bad pyramid side belonging
                                // to the target cell before it may enter the
                                // candidate ranking.
                                if( requirePyramidRepair )
                                {
                                    const label trialTargetBadPyr =
                                        v1CellBadPyramidCount(badCellI);

                                    if( trialTargetBadPyr != 0 )
                                    {
                                        ++blV25TargetPyrRejects;
                                        continue;
                                    }
                                }


                                scalar trialMaxMove = scalar(0);

                                for
                                (
                                    label rowI=1;
                                    rowI<rowSize-1;
                                    ++rowI
                                )
                                {
                                    const label pointI =
                                        newVerticesForSplitEdge_
                                        (
                                            seI,
                                            rowI
                                        );

                                    trialMaxMove =
                                        Foam::max
                                        (
                                            trialMaxMove,
                                            mag
                                            (
                                                v1Points[pointI]
                                              - originalPositions[rowI-1]
                                            )
                                        );
                                }


                                DiagInfo
                                    << "BL_VALIDITY_REPAIR_V1C_CANDIDATE"
                                    << " cell=" << badCellI
                                    << " splitEdge=" << seI
                                    << " amplitude=" << amplitude
                                    << " targetVol=" << targetVol
                                    << " targetOFVol=" << targetOFVol
                                    << " maxOFSkew=" << trialMaxSkew
                                    << " minOFOrtho=" << trialMinOrtho
                                    << " badOFPyr="
                                    << trialBadPyrCount
                                    << " maxPhysicalMove="
                                    << trialMaxMove
                                    << " minPositiveStarRatio="
                                    << minPositiveRatio
                                    << " minOFPositiveStarRatio="
                                    << minOFPositiveRatio
                                    << endl;


                                // Deterministic lexicographic quality ranking:
                                //
                                //   1) fewer bad OF pyramids
                                //   2) lower maximum OF skew
                                //   3) higher minimum OF orthogonality
                                //   4) smaller physical movement
                                //   5) better raw-volume star preservation
                                bool better = !found;

                                if( found )
                                {
                                    if
                                    (
                                        trialBadPyrCount
                                      < bestBadPyrCount
                                    )
                                    {
                                        better = true;
                                    }
                                    else if
                                    (
                                        trialBadPyrCount
                                     == bestBadPyrCount
                                    )
                                    {
                                        if
                                        (
                                            trialMaxSkew
                                          < bestMaxOFSkew
                                           - scalar(1e-12)
                                        )
                                        {
                                            better = true;
                                        }
                                        else if
                                        (
                                            Foam::mag
                                            (
                                                trialMaxSkew
                                              - bestMaxOFSkew
                                            )
                                          <= scalar(1e-12)
                                        )
                                        {
                                            if
                                            (
                                                trialMinOrtho
                                              > bestMinOFOrtho
                                               + scalar(1e-12)
                                            )
                                            {
                                                better = true;
                                            }
                                            else if
                                            (
                                                Foam::mag
                                                (
                                                    trialMinOrtho
                                                  - bestMinOFOrtho
                                                )
                                              <= scalar(1e-12)
                                            )
                                            {
                                                if
                                                (
                                                    trialMaxMove
                                                  < bestMaxMove
                                                   - scalar(1e-15)
                                                )
                                                {
                                                    better = true;
                                                }
                                                else if
                                                (
                                                    Foam::mag
                                                    (
                                                        trialMaxMove
                                                      - bestMaxMove
                                                    )
                                                  <= scalar(1e-15)
                                                 && minPositiveRatio
                                                  > bestMinRatio
                                                )
                                                {
                                                    better = true;
                                                }
                                            }
                                        }
                                    }
                                }


                                if( better )
                                {
                                    found = true;
                                    bestEdge = seI;
                                    bestAmplitude = amplitude;
                                    bestTargetVol = targetVol;
                                    bestTargetOFVol = targetOFVol;
                                    bestMinRatio = minPositiveRatio;
                                    bestMinOFRatio = minOFPositiveRatio;
                                    bestMaxOFSkew = trialMaxSkew;
                                    bestMinOFOrtho = trialMinOrtho;
                                    bestBadPyrCount =
                                        trialBadPyrCount;
                                    bestMaxMove =
                                        trialMaxMove;

                                    bestPositions.setSize(rowSize-2);

                                    for
                                    (
                                        label rowI=1;
                                        rowI<rowSize-1;
                                        ++rowI
                                    )
                                    {
                                        const label pointI =
                                            newVerticesForSplitEdge_
                                            (
                                                seI,
                                                rowI
                                            );

                                        bestPositions[rowI-1] =
                                            v1Points[pointI];
                                    }
                                }
                            }
                        }


                        restoreChain();
                    }


                    // ======================================================
                    // CFMITCH V2.7.1 WALL-FACE COHERENT REPAIR
                    //
                    // The v2.7 forensic classifier established that the
                    // dominant unresolved type-1 quality population is:
                    //
                    //   - positive volume
                    //   - wallLayer == 0
                    //   - exactly one bad pyramid face
                    //   - that face is the original WALL_BASE
                    //
                    // Existing V1C moves one complete hair at a time.  For a
                    // WALL_BASE-only failure that can unnecessarily twist an
                    // otherwise-valid first cross-section.
                    //
                    // This bounded stage moves every hair rooted on the actual
                    // wall/base face with the SAME normalized amplitude.
                    //
                    // There is therefore only one scalar search variable:
                    //
                    //     alpha
                    //
                    // rather than the combinatorial alphaA/alphaB search used
                    // by V1D_PAIR.
                    //
                    // Every candidate is evaluated over the union of all
                    // participating incident-cell stars with the same
                    // production safety policy as V1C/V1D:
                    //
                    //   * target raw/OF volume remains meaningful positive
                    //   * positive neighbour volumes remain positive
                    //   * no positive neighbour loses more than 25% volume
                    //   * no new/worse bad pyramid
                    //   * no new/worse skew
                    //   * no new/worse >90-degree nonorthogonality
                    //   * quality target reaches zero bad pyramid faces
                    //
                    // No topology or layer-count change occurs here.
                    // ======================================================

                    bool v271FaceBreathCommitted = false;

                    if
                    (
                        !found
                     && requirePyramidRepair
                     && badCellI >= 0
                     && badCellI < label(exactVolumeParent.size())
                     && badCellI < label(exactVolumeLocalChild.size())
                     && badCellI < label(exactVolumeRefType.size())
                     && exactVolumeRefType[badCellI] == 1
                    )
                    {
                        const label v271BfI =
                            cellToBaseBndFace_[badCellI];

                        const label v271LocalChild =
                            exactVolumeLocalChild[badCellI];

                        bool v271Eligible =
                            (
                                v271BfI >= 0
                             && v271BfI <
                                label(nLayersAtBndFace_.size())
                             && v271LocalChild >= 0
                            );

                        label v271N = -1;
                        label v271WallLayer = -1;

                        if( v271Eligible )
                        {
                            v271N =
                                nLayersAtBndFace_[v271BfI];

                            v271WallLayer =
                                v271N
                              - 1
                              - v271LocalChild;

                            if
                            (
                                v271N < 2
                             || v271WallLayer != 0
                            )
                                v271Eligible = false;
                        }


                        // --------------------------------------------------
                        // Find every pyramid-bad face belonging specifically
                        // to THIS target cell, using exactly the same owner /
                        // neighbour sign convention as
                        // v1CellBadPyramidCount().
                        //
                        // For this first experiment require exactly one bad
                        // face, and require every vertex of that face to be a
                        // known hair root.  That is our topology-derived
                        // WALL_BASE classification.
                        // --------------------------------------------------

                        label v271BadFaceI = -1;
                        label v271BadFaceCount = 0;
                        label v271WallBaseBadCount = 0;

                        point v271TargetCentre(vector::zero);
                        scalar v271TargetOFVolBefore = -GREAT;

                        if
                        (
                            v271Eligible
                         && !v1OFCellCentreVolume
                            (
                                badCellI,
                                v271TargetCentre,
                                v271TargetOFVolBefore
                            )
                        )
                        {
                            v271Eligible = false;
                        }

                        if( v271Eligible )
                        {
                            const cell& v271Cell =
                                v1Cells[badCellI];

                            forAll(v271Cell, cfI)
                            {
                                const label faceI =
                                    v271Cell[cfI];

                                if
                                (
                                    faceI < 0
                                 || faceI >= label(v1Faces.size())
                                 || faceI >= label(exactOwner.size())
                                 || faceI >= label(v1Neighbour.size())
                                )
                                {
                                    v271Eligible = false;
                                    break;
                                }

                                const scalar pyrVol =
                                    v1Points.pyramid(faceI, v1Faces[faceI], v271TargetCentre);

                                bool badForTarget = false;

                                if( exactOwner[faceI] == badCellI )
                                {
                                    if( pyrVol > SMALL )
                                        badForTarget = true;
                                }
                                else if
                                (
                                    v1Neighbour[faceI] == badCellI
                                )
                                {
                                    if( pyrVol < -SMALL )
                                        badForTarget = true;
                                }
                                else
                                {
                                    v271Eligible = false;
                                    break;
                                }

                                if( !badForTarget )
                                    continue;

                                ++v271BadFaceCount;

                                bool allHairStarts = true;

                                const face& f =
                                    v1Faces[faceI];

                                forAll(f, fpI)
                                {
                                    if
                                    (
                                        !v1HairStartPoints.found
                                        (
                                            f[fpI]
                                        )
                                    )
                                    {
                                        allHairStarts = false;
                                        break;
                                    }
                                }

                                if( allHairStarts )
                                {
                                    ++v271WallBaseBadCount;
                                    v271BadFaceI = faceI;
                                }
                            }
                        }

                        if
                        (
                            v271Eligible
                         && (
                                v271BadFaceCount != 1
                             || v271WallBaseBadCount != 1
                             || v271BadFaceI < 0
                            )
                        )
                        {
                            v271Eligible = false;
                        }


                        if( v271Eligible )
                        {
                            ++blV271FaceBreathEligible;

                            const face& v271WallFace =
                                v1Faces[v271BadFaceI];

                            labelHashSet v271BadCellPoints;

                            const cell& v271BadCell =
                                v1Cells[badCellI];

                            forAll(v271BadCell, cfI)
                            {
                                const face& f =
                                    v1Faces[v271BadCell[cfI]];

                                forAll(f, fpI)
                                    v271BadCellPoints.insert(f[fpI]);
                            }


                            // ----------------------------------------------
                            // Derive exactly one participating hair from each
                            // wall/base vertex.
                            //
                            // The hair must:
                            //   - start at this wall vertex
                            //   - contain generated rows
                            //   - have its first generated point in the target
                            //     first child
                            //
                            // Ambiguous mappings fail closed.
                            // ----------------------------------------------

                            std::set<label> v271Edges;
                            bool v271ParticipantsValid = true;

                            forAll(v271WallFace, fpI)
                            {
                                const label wallPointI =
                                    v271WallFace[fpI];

                                if
                                (
                                    wallPointI < 0
                                 || wallPointI >=
                                    label(splitEdgesAtPoint_.size())
                                )
                                {
                                    v271ParticipantsValid = false;
                                    break;
                                }

                                label matchedEdge = -1;
                                label nMatches = 0;

                                forAllRow
                                (
                                    splitEdgesAtPoint_,
                                    wallPointI,
                                    sepI
                                )
                                {
                                    const label seI =
                                        splitEdgesAtPoint_
                                        (
                                            wallPointI,
                                            sepI
                                        );

                                    if
                                    (
                                        seI < 0
                                     || seI >= label(splitEdges_.size())
                                    )
                                        continue;

                                    const edge& se =
                                        splitEdges_[seI];

                                    if( se.start() != wallPointI )
                                        continue;

                                    const label rowSize =
                                        newVerticesForSplitEdge_.
                                            sizeOfRow(seI);

                                    if( rowSize < 3 )
                                        continue;

                                    const label firstPointI =
                                        newVerticesForSplitEdge_
                                        (
                                            seI,
                                            1
                                        );

                                    if
                                    (
                                        !v271BadCellPoints.found
                                        (
                                            firstPointI
                                        )
                                    )
                                        continue;

                                    matchedEdge = seI;
                                    ++nMatches;
                                }

                                if( nMatches != 1 )
                                {
                                    v271ParticipantsValid = false;
                                    break;
                                }

                                v271Edges.insert(matchedEdge);
                            }

                            if
                            (
                                v271ParticipantsValid
                             && label(v271Edges.size()) !=
                                label(v271WallFace.size())
                            )
                            {
                                v271ParticipantsValid = false;
                            }


                            if( !v271ParticipantsValid )
                            {
                                ++blV271FaceBreathSkipped;

                                Info
                                    << "CFMITCH V2.7.1 WALLFACE SKIP:"
                                    << " cell=" << badCellI
                                    << " parent="
                                    << exactVolumeParent[badCellI]
                                    << " bfI=" << v271BfI
                                    << " localChild="
                                    << v271LocalChild
                                    << " reason=participantMapping"
                                    << " wallFacePts="
                                    << v271WallFace.size()
                                    << " mappedEdges="
                                    << v271Edges.size()
                                    << endl;
                            }
                            else
                            {
                                ++blV271FaceBreathAttempted;


                                // ------------------------------------------
                                // Capture every complete participating chain.
                                // ------------------------------------------

                                std::map<label,point>
                                    v271EdgeStart;

                                std::map<label,vector>
                                    v271EdgeVec;

                                std::map<label,label>
                                    v271RowSize;

                                std::map<label,List<point> >
                                    v271OriginalPositions;

                                std::map<label,List<scalar> >
                                    v271OriginalT;

                                // Generated point labels must be unique across
                                // participating hairs for this first prototype.
                                // Shared/degenerate chains fail closed.
                                std::map<label,label>
                                    v271GeneratedPointEdge;

                                bool v271CaptureValid = true;


                                for
                                (
                                    std::set<label>::const_iterator
                                        eIt=v271Edges.begin();
                                    eIt!=v271Edges.end();
                                    ++eIt
                                )
                                {
                                    const label edgeI = *eIt;

                                    const edge& se =
                                        splitEdges_[edgeI];

                                    const point edgeStart =
                                        v1Points[se.start()];

                                    const point edgeEnd =
                                        v1Points[se.end()];

                                    const vector edgeVec =
                                        edgeEnd-edgeStart;

                                    const scalar edgeMagSqr =
                                        magSqr(edgeVec);

                                    if( edgeMagSqr <= VSMALL )
                                    {
                                        v271CaptureValid = false;
                                        break;
                                    }

                                    const label rowSize =
                                        newVerticesForSplitEdge_.
                                            sizeOfRow(edgeI);

                                    if( rowSize < 3 )
                                    {
                                        v271CaptureValid = false;
                                        break;
                                    }

                                    List<point> originalPositions
                                    (
                                        rowSize-2
                                    );

                                    List<scalar> originalT
                                    (
                                        rowSize
                                    );

                                    originalT[0] =
                                        scalar(0);

                                    originalT[rowSize-1] =
                                        scalar(1);

                                    for
                                    (
                                        label rowI=1;
                                        rowI<rowSize-1;
                                        ++rowI
                                    )
                                    {
                                        const label pointI =
                                            newVerticesForSplitEdge_
                                            (
                                                edgeI,
                                                rowI
                                            );

                                        std::map<label,label>::
                                            iterator gpIt =
                                                v271GeneratedPointEdge.find
                                                (
                                                    pointI
                                                );

                                        if
                                        (
                                            gpIt !=
                                            v271GeneratedPointEdge.end()
                                         && gpIt->second != edgeI
                                        )
                                        {
                                            v271CaptureValid = false;
                                            break;
                                        }

                                        v271GeneratedPointEdge[pointI] =
                                            edgeI;

                                        originalPositions[rowI-1] =
                                            v1Points[pointI];

                                        originalT[rowI] =
                                            (
                                                (v1Points[pointI]-edgeStart)
                                              & edgeVec
                                            )
                                           /(edgeMagSqr + VSMALL);

                                        if
                                        (
                                            !(originalT[rowI] >
                                                originalT[rowI-1])
                                         || !(originalT[rowI] <
                                                scalar(1))
                                        )
                                        {
                                            v271CaptureValid = false;
                                            break;
                                        }
                                    }

                                    if( !v271CaptureValid )
                                        break;

                                    v271EdgeStart[edgeI] =
                                        edgeStart;

                                    v271EdgeVec[edgeI] =
                                        edgeVec;

                                    v271RowSize[edgeI] =
                                        rowSize;

                                    v271OriginalPositions[edgeI] =
                                        originalPositions;

                                    v271OriginalT[edgeI] =
                                        originalT;
                                }


                                if( !v271CaptureValid )
                                {
                                    ++blV271FaceBreathSkipped;

                                    Info
                                        << "CFMITCH V2.7.1 WALLFACE SKIP:"
                                        << " cell=" << badCellI
                                        << " parent="
                                        << exactVolumeParent[badCellI]
                                        << " bfI=" << v271BfI
                                        << " localChild="
                                        << v271LocalChild
                                        << " reason=chainCapture"
                                        << " edges="
                                        << v271Edges.size()
                                        << endl;
                                }
                                else
                                {
                                    auto v271Restore =
                                    [&]()
                                    {
                                        for
                                        (
                                            std::set<label>::const_iterator
                                                eIt=v271Edges.begin();
                                            eIt!=v271Edges.end();
                                            ++eIt
                                        )
                                        {
                                            const label edgeI =
                                                *eIt;

                                            const label rowSize =
                                                v271RowSize[edgeI];

                                            const List<point>&
                                                originalPositions =
                                                    v271OriginalPositions
                                                    [
                                                        edgeI
                                                    ];

                                            for
                                            (
                                                label rowI=1;
                                                rowI<rowSize-1;
                                                ++rowI
                                            )
                                            {
                                                const label pointI =
                                                    newVerticesForSplitEdge_
                                                    (
                                                        edgeI,
                                                        rowI
                                                    );

                                                v1Points.at(pointI) =
                                                    originalPositions
                                                    [
                                                        rowI-1
                                                    ];
                                            }
                                        }
                                    };


                                    auto v271Apply =
                                    [&]
                                    (
                                        const scalar amplitude
                                    ) -> bool
                                    {
                                        for
                                        (
                                            std::set<label>::const_iterator
                                                eIt=v271Edges.begin();
                                            eIt!=v271Edges.end();
                                            ++eIt
                                        )
                                        {
                                            const label edgeI =
                                                *eIt;

                                            const point& edgeStart =
                                                v271EdgeStart[edgeI];

                                            const vector& edgeVec =
                                                v271EdgeVec[edgeI];

                                            const label rowSize =
                                                v271RowSize[edgeI];

                                            const List<scalar>&
                                                originalT =
                                                    v271OriginalT[edgeI];

                                            const scalar firstT =
                                                originalT[1];

                                            if
                                            (
                                                firstT <= scalar(0)
                                             || firstT >= scalar(1)
                                            )
                                            {
                                                v271Restore();
                                                return false;
                                            }

                                            scalar prevT =
                                                scalar(0);

                                            for
                                            (
                                                label rowI=1;
                                                rowI<rowSize-1;
                                                ++rowI
                                            )
                                            {
                                                const scalar t =
                                                    originalT[rowI];

                                                const scalar decayBase =
                                                    Foam::max
                                                    (
                                                        scalar(0),
                                                        (scalar(1)-t)
                                                       /(
                                                            scalar(1)-firstT
                                                          + VSMALL
                                                        )
                                                    );

                                                const scalar deltaT =
                                                    amplitude
                                                   *firstT
                                                   *Foam::pow
                                                    (
                                                        decayBase,
                                                        scalar(4)
                                                    );

                                                const scalar warpedT =
                                                    t + deltaT;

                                                if
                                                (
                                                    !(warpedT > prevT)
                                                 || !(warpedT <
                                                        originalT[rowI+1])
                                                )
                                                {
                                                    v271Restore();
                                                    return false;
                                                }

                                                const label pointI =
                                                    newVerticesForSplitEdge_
                                                    (
                                                        edgeI,
                                                        rowI
                                                    );

                                                v1Points.at(pointI) =
                                                    edgeStart
                                                  + warpedT*edgeVec;

                                                prevT =
                                                    warpedT;
                                            }
                                        }

                                        return true;
                                    };


                                    // --------------------------------------
                                    // Union of all participating hair stars.
                                    // --------------------------------------

                                    std::set<label> v271UnionStar;
                                    bool v271BaselineValid = true;

                                    for
                                    (
                                        std::set<label>::const_iterator
                                            eIt=v271Edges.begin();
                                        eIt!=v271Edges.end();
                                        ++eIt
                                    )
                                    {
                                        std::map
                                        <
                                            label,
                                            std::set<label>
                                        >::const_iterator starIt =
                                            v1EdgeCells.find(*eIt);

                                        if
                                        (
                                            starIt == v1EdgeCells.end()
                                         || starIt->second.empty()
                                        )
                                        {
                                            v271BaselineValid = false;
                                            break;
                                        }

                                        v271UnionStar.insert
                                        (
                                            starIt->second.begin(),
                                            starIt->second.end()
                                        );
                                    }


                                    std::map<label,scalar>
                                        v271BaselineVolumes;

                                    std::map<label,scalar>
                                        v271BaselineOFVolumes;


                                    if( v271BaselineValid )
                                    {
                                        for
                                        (
                                            std::set<label>::const_iterator
                                                cIt=v271UnionStar.begin();
                                            cIt!=v271UnionStar.end();
                                            ++cIt
                                        )
                                        {
                                            v271BaselineVolumes[*cIt] =
                                                v1CellVolume(*cIt);

                                            point cc(vector::zero);
                                            scalar cv = -GREAT;

                                            if
                                            (
                                                !v1OFCellCentreVolume
                                                (
                                                    *cIt,
                                                    cc,
                                                    cv
                                                )
                                            )
                                            {
                                                v271BaselineValid = false;
                                                break;
                                            }

                                            v271BaselineOFVolumes[*cIt] =
                                                cv;
                                        }
                                    }


                                    std::set<label>
                                        v271AffectedFaces;

                                    if( v271BaselineValid )
                                    {
                                        for
                                        (
                                            std::set<label>::const_iterator
                                                cIt=v271UnionStar.begin();
                                            cIt!=v271UnionStar.end();
                                            ++cIt
                                        )
                                        {
                                            const cell& starCell =
                                                v1Cells[*cIt];

                                            forAll(starCell, sfI)
                                            {
                                                v271AffectedFaces.insert
                                                (
                                                    starCell[sfI]
                                                );
                                            }
                                        }
                                    }


                                    std::map<label,scalar>
                                        v271BaselineOFSkew;

                                    std::map<label,scalar>
                                        v271BaselineOFOrtho;

                                    std::map<label,scalar>
                                        v271BaselineOFPyrMargin;

                                    std::map<label,bool>
                                        v271BaselineOFPyrBad;

                                    std::map<label,bool>
                                        v271BaselineOFEligible;


                                    if( v271BaselineValid )
                                    {
                                        for
                                        (
                                            std::set<label>::const_iterator
                                                fIt=
                                                    v271AffectedFaces.begin();
                                            fIt!=
                                                v271AffectedFaces.end();
                                            ++fIt
                                        )
                                        {
                                            const label faceI =
                                                *fIt;

                                            scalar skew = GREAT;
                                            scalar ortho = -GREAT;
                                            scalar pyrMargin = -GREAT;
                                            scalar ownVol = -GREAT;
                                            scalar neiVol = -GREAT;
                                            bool pyrBad = true;

                                            if
                                            (
                                                !v1OFFaceQuality
                                                (
                                                    faceI,
                                                    skew,
                                                    ortho,
                                                    pyrMargin,
                                                    pyrBad,
                                                    ownVol,
                                                    neiVol
                                                )
                                            )
                                            {
                                                v271BaselineValid = false;
                                                break;
                                            }

                                            v271BaselineOFSkew[faceI] =
                                                skew;

                                            v271BaselineOFOrtho[faceI] =
                                                ortho;

                                            v271BaselineOFPyrMargin[faceI] =
                                                pyrMargin;

                                            v271BaselineOFPyrBad[faceI] =
                                                pyrBad;

                                            v271BaselineOFEligible[faceI] =
                                                (
                                                    ownVol > scalar(0)
                                                 && (
                                                        v1Neighbour[faceI] < 0
                                                     || neiVol > scalar(0)
                                                    )
                                                );
                                        }
                                    }


                                    if( !v271BaselineValid )
                                    {
                                        ++blV271FaceBreathSkipped;

                                        Info
                                            << "CFMITCH V2.7.1 WALLFACE SKIP:"
                                            << " cell=" << badCellI
                                            << " parent="
                                            << exactVolumeParent[badCellI]
                                            << " bfI=" << v271BfI
                                            << " localChild="
                                            << v271LocalChild
                                            << " reason=baseline"
                                            << " edges="
                                            << v271Edges.size()
                                            << endl;
                                    }
                                    else
                                    {
                                        const scalar v271TargetFloor =
                                            scalar(0.20)
                                           *Foam::mag(badVolBefore);

                                        static const scalar
                                            v271SkewLimit =
                                                scalar(4);

                                        static const scalar
                                            v271Ortho90 =
                                                scalar(0);


                                        bool v271Found = false;

                                        scalar v271BestAmplitude =
                                            scalar(0);

                                        scalar v271BestTargetVol =
                                            -GREAT;

                                        scalar v271BestTargetOFVol =
                                            -GREAT;

                                        scalar v271BestMinRatio =
                                            -GREAT;

                                        scalar v271BestMinOFRatio =
                                            -GREAT;

                                        scalar v271BestMaxSkew =
                                            GREAT;

                                        scalar v271BestMinOrtho =
                                            -GREAT;

                                        scalar v271BestMaxMove =
                                            GREAT;

                                        label v271BestBadPyrCount =
                                            labelMax;

                                        std::map
                                        <
                                            label,
                                            List<point>
                                        >
                                            v271BestPositions;


                                        label v271Trials = 0;
                                        label v271VolumePass = 0;
                                        label v271QualityPass = 0;
                                        label v271TargetReject = 0;
                                        label v271QualityReject = 0;


                                        for
                                        (
                                            label ampI=0;
                                            ampI<nV1AmplitudeMag;
                                            ++ampI
                                        )
                                        {
                                            for
                                            (
                                                label sign=-1;
                                                sign<=1;
                                                sign+=2
                                            )
                                            {
                                                v271Restore();

                                                const scalar amplitude =
                                                    scalar(sign)
                                                   *v1AmplitudeMag[ampI];

                                                if
                                                (
                                                    !v271Apply(amplitude)
                                                )
                                                    continue;

                                                ++v271Trials;
                                                ++blV271FaceBreathTrials;


                                                // --------------------------
                                                // Raw cfMesh volume gate.
                                                // --------------------------

                                                const scalar targetVol =
                                                    v1CellVolume
                                                    (
                                                        badCellI
                                                    );

                                                if
                                                (
                                                    targetVol
                                                 <= v271TargetFloor
                                                )
                                                    continue;

                                                bool safe = true;

                                                scalar minPositiveRatio =
                                                    GREAT;

                                                for
                                                (
                                                    std::set<label>::
                                                        const_iterator
                                                        cIt=
                                                            v271UnionStar.begin();
                                                    cIt!=
                                                        v271UnionStar.end();
                                                    ++cIt
                                                )
                                                {
                                                    const label starCellI =
                                                        *cIt;

                                                    const scalar oldV =
                                                        v271BaselineVolumes
                                                        [
                                                            starCellI
                                                        ];

                                                    const scalar newV =
                                                        v1CellVolume
                                                        (
                                                            starCellI
                                                        );

                                                    if
                                                    (
                                                        oldV > scalar(0)
                                                    )
                                                    {
                                                        if
                                                        (
                                                            newV <= scalar(0)
                                                        )
                                                        {
                                                            safe = false;
                                                            break;
                                                        }

                                                        const scalar ratio =
                                                            newV
                                                           /(oldV + VSMALL);

                                                        minPositiveRatio =
                                                            Foam::min
                                                            (
                                                                minPositiveRatio,
                                                                ratio
                                                            );

                                                        if
                                                        (
                                                            ratio
                                                          < scalar(0.75)
                                                        )
                                                        {
                                                            safe = false;
                                                            break;
                                                        }
                                                    }
                                                    else if
                                                    (
                                                        newV < oldV
                                                    )
                                                    {
                                                        safe = false;
                                                        break;
                                                    }
                                                }

                                                if( !safe )
                                                    continue;


                                                // --------------------------
                                                // OpenFOAM signed-volume gate.
                                                // --------------------------

                                                point targetOFCentre
                                                (
                                                    vector::zero
                                                );

                                                scalar targetOFVol =
                                                    -GREAT;

                                                if
                                                (
                                                    !v1OFCellCentreVolume
                                                    (
                                                        badCellI,
                                                        targetOFCentre,
                                                        targetOFVol
                                                    )
                                                )
                                                    continue;

                                                if
                                                (
                                                    targetOFVol
                                                 <= v271TargetFloor
                                                )
                                                    continue;

                                                scalar minOFPositiveRatio =
                                                    GREAT;

                                                for
                                                (
                                                    std::set<label>::
                                                        const_iterator
                                                        cIt=
                                                            v271UnionStar.begin();
                                                    cIt!=
                                                        v271UnionStar.end();
                                                    ++cIt
                                                )
                                                {
                                                    const label starCellI =
                                                        *cIt;

                                                    const scalar oldOFV =
                                                        v271BaselineOFVolumes
                                                        [
                                                            starCellI
                                                        ];

                                                    point newOFCentre
                                                    (
                                                        vector::zero
                                                    );

                                                    scalar newOFV =
                                                        -GREAT;

                                                    if
                                                    (
                                                        !v1OFCellCentreVolume
                                                        (
                                                            starCellI,
                                                            newOFCentre,
                                                            newOFV
                                                        )
                                                    )
                                                    {
                                                        safe = false;
                                                        break;
                                                    }

                                                    if
                                                    (
                                                        oldOFV > scalar(0)
                                                    )
                                                    {
                                                        if
                                                        (
                                                            newOFV <= scalar(0)
                                                        )
                                                        {
                                                            safe = false;
                                                            break;
                                                        }

                                                        const scalar ratio =
                                                            newOFV
                                                           /(oldOFV + VSMALL);

                                                        minOFPositiveRatio =
                                                            Foam::min
                                                            (
                                                                minOFPositiveRatio,
                                                                ratio
                                                            );

                                                        if
                                                        (
                                                            ratio
                                                          < scalar(0.75)
                                                        )
                                                        {
                                                            safe = false;
                                                            break;
                                                        }
                                                    }
                                                    else if
                                                    (
                                                        newOFV < oldOFV
                                                    )
                                                    {
                                                        safe = false;
                                                        break;
                                                    }
                                                }

                                                if( !safe )
                                                    continue;


                                                ++v271VolumePass;
                                                ++blV271FaceBreathVolumePass;


                                                // --------------------------
                                                // OpenFOAM-parity quality gate.
                                                // --------------------------

                                                bool ofSafe = true;

                                                const char* v271RejectReason =
                                                    "none";

                                                label v271RejectFace =
                                                    -1;

                                                scalar trialMaxSkew =
                                                    scalar(0);

                                                scalar trialMinOrtho =
                                                    GREAT;

                                                label trialBadPyrCount =
                                                    0;


                                                for
                                                (
                                                    std::set<label>::
                                                        const_iterator
                                                        fIt=
                                                            v271AffectedFaces.begin();
                                                    fIt!=
                                                        v271AffectedFaces.end();
                                                    ++fIt
                                                )
                                                {
                                                    const label faceI =
                                                        *fIt;

                                                    scalar trialSkew =
                                                        GREAT;

                                                    scalar trialOrtho =
                                                        -GREAT;

                                                    scalar trialPyrMargin =
                                                        -GREAT;

                                                    scalar trialOwnVol =
                                                        -GREAT;

                                                    scalar trialNeiVol =
                                                        -GREAT;

                                                    bool trialPyrBad =
                                                        true;


                                                    if
                                                    (
                                                        !v1OFFaceQuality
                                                        (
                                                            faceI,
                                                            trialSkew,
                                                            trialOrtho,
                                                            trialPyrMargin,
                                                            trialPyrBad,
                                                            trialOwnVol,
                                                            trialNeiVol
                                                        )
                                                    )
                                                    {
                                                        ofSafe = false;
                                                        v271RejectReason =
                                                            "ofGeometry";
                                                        v271RejectFace =
                                                            faceI;
                                                        break;
                                                    }


                                                    const bool trialEligible =
                                                        (
                                                            trialOwnVol
                                                          > scalar(0)
                                                         && (
                                                                v1Neighbour
                                                                [
                                                                    faceI
                                                                ] < 0
                                                             || trialNeiVol
                                                              > scalar(0)
                                                            )
                                                        );

                                                    if( !trialEligible )
                                                        continue;


                                                    if( trialPyrBad )
                                                    {
                                                        ++trialBadPyrCount;
                                                    }


                                                    trialMaxSkew =
                                                        Foam::max
                                                        (
                                                            trialMaxSkew,
                                                            trialSkew
                                                        );


                                                    if
                                                    (
                                                        v1Neighbour[faceI]
                                                      >= 0
                                                    )
                                                    {
                                                        trialMinOrtho =
                                                            Foam::min
                                                            (
                                                                trialMinOrtho,
                                                                trialOrtho
                                                            );
                                                    }


                                                    const bool
                                                        baselineEligible =
                                                            v271BaselineOFEligible
                                                            [
                                                                faceI
                                                            ];


                                                    if( !baselineEligible )
                                                    {
                                                        if( trialPyrBad )
                                                        {
                                                            ofSafe = false;
                                                            v271RejectReason =
                                                                "newPyramid";
                                                            v271RejectFace =
                                                                faceI;
                                                            break;
                                                        }

                                                        if
                                                        (
                                                            trialSkew
                                                          > v271SkewLimit
                                                        )
                                                        {
                                                            ofSafe = false;
                                                            v271RejectReason =
                                                                "newSkew";
                                                            v271RejectFace =
                                                                faceI;
                                                            break;
                                                        }

                                                        if
                                                        (
                                                            v1Neighbour[faceI]
                                                          >= 0
                                                         && trialOrtho
                                                          < v271Ortho90
                                                        )
                                                        {
                                                            ofSafe = false;
                                                            v271RejectReason =
                                                                "newNonOrtho90";
                                                            v271RejectFace =
                                                                faceI;
                                                            break;
                                                        }

                                                        continue;
                                                    }


                                                    const bool basePyrBad =
                                                        v271BaselineOFPyrBad
                                                        [
                                                            faceI
                                                        ];

                                                    const scalar
                                                        basePyrMargin =
                                                            v271BaselineOFPyrMargin
                                                            [
                                                                faceI
                                                            ];


                                                    if
                                                    (
                                                        !basePyrBad
                                                     && trialPyrBad
                                                    )
                                                    {
                                                        ofSafe = false;
                                                        v271RejectReason =
                                                            "newPyramid";
                                                        v271RejectFace =
                                                            faceI;
                                                        break;
                                                    }


                                                    if
                                                    (
                                                        basePyrBad
                                                     && trialPyrBad
                                                    )
                                                    {
                                                        const scalar pyrTol =
                                                            scalar(1e-12)
                                                           *(
                                                                Foam::mag
                                                                (
                                                                    basePyrMargin
                                                                )
                                                              + SMALL
                                                            );

                                                        if
                                                        (
                                                            trialPyrMargin
                                                          <
                                                            basePyrMargin
                                                           -pyrTol
                                                        )
                                                        {
                                                            ofSafe = false;
                                                            v271RejectReason =
                                                                "worsePyramid";
                                                            v271RejectFace =
                                                                faceI;
                                                            break;
                                                        }
                                                    }


                                                    const scalar baseSkew =
                                                        v271BaselineOFSkew
                                                        [
                                                            faceI
                                                        ];

                                                    const scalar skewTol =
                                                        scalar(1e-10)
                                                       *(
                                                            scalar(1)
                                                          + Foam::mag
                                                            (
                                                                baseSkew
                                                            )
                                                        );


                                                    if
                                                    (
                                                        baseSkew
                                                      <= v271SkewLimit
                                                    )
                                                    {
                                                        if
                                                        (
                                                            trialSkew
                                                          > v271SkewLimit
                                                        )
                                                        {
                                                            ofSafe = false;
                                                            v271RejectReason =
                                                                "newSkew";
                                                            v271RejectFace =
                                                                faceI;
                                                            break;
                                                        }
                                                    }
                                                    else if
                                                    (
                                                        trialSkew
                                                      > baseSkew+skewTol
                                                    )
                                                    {
                                                        ofSafe = false;
                                                        v271RejectReason =
                                                            "worseSkew";
                                                        v271RejectFace =
                                                            faceI;
                                                        break;
                                                    }


                                                    if
                                                    (
                                                        v1Neighbour[faceI]
                                                      >= 0
                                                    )
                                                    {
                                                        const scalar
                                                            baseOrtho =
                                                                v271BaselineOFOrtho
                                                                [
                                                                    faceI
                                                                ];

                                                        const scalar orthoTol =
                                                            scalar(1e-12);


                                                        if
                                                        (
                                                            baseOrtho
                                                          >= v271Ortho90
                                                        )
                                                        {
                                                            if
                                                            (
                                                                trialOrtho
                                                              < v271Ortho90
                                                            )
                                                            {
                                                                ofSafe = false;
                                                                v271RejectReason =
                                                                    "newNonOrtho90";
                                                                v271RejectFace =
                                                                    faceI;
                                                                break;
                                                            }
                                                        }
                                                        else if
                                                        (
                                                            trialOrtho
                                                          < baseOrtho
                                                           -orthoTol
                                                        )
                                                        {
                                                            ofSafe = false;
                                                            v271RejectReason =
                                                                "worseNonOrtho";
                                                            v271RejectFace =
                                                                faceI;
                                                            break;
                                                        }
                                                    }
                                                }


                                                if( !ofSafe )
                                                {
                                                    ++v271QualityReject;
                                                    ++blV271FaceBreathQualityReject;

                                                    if
                                                    (
                                                        std::strcmp
                                                        (
                                                            v271RejectReason,
                                                            "newPyramid"
                                                        ) == 0
                                                    )
                                                    {
                                                        ++blV271RejectNewPyramid;
                                                    }
                                                    else if
                                                    (
                                                        std::strcmp
                                                        (
                                                            v271RejectReason,
                                                            "worsePyramid"
                                                        ) == 0
                                                    )
                                                    {
                                                        ++blV271RejectWorsePyramid;
                                                    }
                                                    else if
                                                    (
                                                        std::strcmp
                                                        (
                                                            v271RejectReason,
                                                            "newSkew"
                                                        ) == 0
                                                    )
                                                    {
                                                        ++blV271RejectNewSkew;
                                                    }
                                                    else if
                                                    (
                                                        std::strcmp
                                                        (
                                                            v271RejectReason,
                                                            "worseSkew"
                                                        ) == 0
                                                    )
                                                    {
                                                        ++blV271RejectWorseSkew;
                                                    }
                                                    else if
                                                    (
                                                        std::strcmp
                                                        (
                                                            v271RejectReason,
                                                            "newNonOrtho90"
                                                        ) == 0
                                                    )
                                                    {
                                                        ++blV271RejectNewNonOrtho90;
                                                    }
                                                    else if
                                                    (
                                                        std::strcmp
                                                        (
                                                            v271RejectReason,
                                                            "worseNonOrtho"
                                                        ) == 0
                                                    )
                                                    {
                                                        ++blV271RejectWorseNonOrtho;
                                                    }
                                                    else if
                                                    (
                                                        std::strcmp
                                                        (
                                                            v271RejectReason,
                                                            "ofGeometry"
                                                        ) == 0
                                                    )
                                                    {
                                                        ++blV271RejectOFGeometry;
                                                    }
                                                    else
                                                    {
                                                        ++blV271RejectOther;
                                                    }


                                                    bool rejectOnTargetFace =
                                                        false;

                                                    if
                                                    (
                                                        v271RejectFace >= 0
                                                    )
                                                    {
                                                        const cell&
                                                            targetCell =
                                                                v1Cells
                                                                [
                                                                    badCellI
                                                                ];

                                                        forAll
                                                        (
                                                            targetCell,
                                                            tcfI
                                                        )
                                                        {
                                                            if
                                                            (
                                                                targetCell[tcfI]
                                                             ==
                                                                v271RejectFace
                                                            )
                                                            {
                                                                rejectOnTargetFace =
                                                                    true;
                                                                break;
                                                            }
                                                        }
                                                    }

                                                    if( rejectOnTargetFace )
                                                    {
                                                        ++blV271RejectOnTargetCellFace;
                                                    }
                                                    else
                                                    {
                                                        ++blV271RejectOnOtherStarFace;
                                                    }

                                                    continue;
                                                }


                                                // The quality-only target must
                                                // actually be repaired, not just
                                                // made "no worse".
                                                const label
                                                    trialTargetBadPyr =
                                                        v1CellBadPyramidCount
                                                        (
                                                            badCellI
                                                        );

                                                if
                                                (
                                                    trialTargetBadPyr != 0
                                                )
                                                {
                                                    ++v271TargetReject;
                                                    ++blV271FaceBreathTargetReject;
                                                    continue;
                                                }


                                                ++v271QualityPass;
                                                ++blV271FaceBreathQualityPass;


                                                // --------------------------
                                                // Maximum physical movement.
                                                // --------------------------

                                                scalar trialMaxMove =
                                                    scalar(0);

                                                for
                                                (
                                                    std::set<label>::
                                                        const_iterator
                                                        eIt=
                                                            v271Edges.begin();
                                                    eIt!=
                                                        v271Edges.end();
                                                    ++eIt
                                                )
                                                {
                                                    const label edgeI =
                                                        *eIt;

                                                    const label rowSize =
                                                        v271RowSize[edgeI];

                                                    const List<point>&
                                                        originalPositions =
                                                            v271OriginalPositions
                                                            [
                                                                edgeI
                                                            ];

                                                    for
                                                    (
                                                        label rowI=1;
                                                        rowI<rowSize-1;
                                                        ++rowI
                                                    )
                                                    {
                                                        const label pointI =
                                                            newVerticesForSplitEdge_
                                                            (
                                                                edgeI,
                                                                rowI
                                                            );

                                                        trialMaxMove =
                                                            Foam::max
                                                            (
                                                                trialMaxMove,
                                                                mag
                                                                (
                                                                    v1Points
                                                                    [
                                                                        pointI
                                                                    ]
                                                                  -
                                                                    originalPositions
                                                                    [
                                                                        rowI-1
                                                                    ]
                                                                )
                                                            );
                                                    }
                                                }


                                                // Same deterministic ranking
                                                // used by V1C/V1D.
                                                bool better =
                                                    !v271Found;

                                                if( v271Found )
                                                {
                                                    if
                                                    (
                                                        trialBadPyrCount
                                                      <
                                                        v271BestBadPyrCount
                                                    )
                                                    {
                                                        better = true;
                                                    }
                                                    else if
                                                    (
                                                        trialBadPyrCount
                                                     ==
                                                        v271BestBadPyrCount
                                                    )
                                                    {
                                                        if
                                                        (
                                                            trialMaxSkew
                                                          <
                                                            v271BestMaxSkew
                                                           -scalar(1e-12)
                                                        )
                                                        {
                                                            better = true;
                                                        }
                                                        else if
                                                        (
                                                            Foam::mag
                                                            (
                                                                trialMaxSkew
                                                              -
                                                                v271BestMaxSkew
                                                            )
                                                          <= scalar(1e-12)
                                                        )
                                                        {
                                                            if
                                                            (
                                                                trialMinOrtho
                                                              >
                                                                v271BestMinOrtho
                                                               +scalar(1e-12)
                                                            )
                                                            {
                                                                better = true;
                                                            }
                                                            else if
                                                            (
                                                                Foam::mag
                                                                (
                                                                    trialMinOrtho
                                                                  -
                                                                    v271BestMinOrtho
                                                                )
                                                              <= scalar(1e-12)
                                                            )
                                                            {
                                                                if
                                                                (
                                                                    trialMaxMove
                                                                  <
                                                                    v271BestMaxMove
                                                                   -scalar(1e-15)
                                                                )
                                                                {
                                                                    better = true;
                                                                }
                                                                else if
                                                                (
                                                                    Foam::mag
                                                                    (
                                                                        trialMaxMove
                                                                      -
                                                                        v271BestMaxMove
                                                                    )
                                                                  <= scalar(1e-15)
                                                                 &&
                                                                    minPositiveRatio
                                                                  >
                                                                    v271BestMinRatio
                                                                )
                                                                {
                                                                    better = true;
                                                                }
                                                            }
                                                        }
                                                    }
                                                }


                                                if( better )
                                                {
                                                    v271Found = true;

                                                    v271BestAmplitude =
                                                        amplitude;

                                                    v271BestTargetVol =
                                                        targetVol;

                                                    v271BestTargetOFVol =
                                                        targetOFVol;

                                                    v271BestMinRatio =
                                                        minPositiveRatio;

                                                    v271BestMinOFRatio =
                                                        minOFPositiveRatio;

                                                    v271BestMaxSkew =
                                                        trialMaxSkew;

                                                    v271BestMinOrtho =
                                                        trialMinOrtho;

                                                    v271BestBadPyrCount =
                                                        trialBadPyrCount;

                                                    v271BestMaxMove =
                                                        trialMaxMove;

                                                    v271BestPositions.clear();

                                                    for
                                                    (
                                                        std::set<label>::
                                                            const_iterator
                                                            eIt=
                                                                v271Edges.begin();
                                                        eIt!=
                                                            v271Edges.end();
                                                        ++eIt
                                                    )
                                                    {
                                                        const label edgeI =
                                                            *eIt;

                                                        const label rowSize =
                                                            v271RowSize
                                                            [
                                                                edgeI
                                                            ];

                                                        List<point>
                                                            positions
                                                            (
                                                                rowSize-2
                                                            );

                                                        for
                                                        (
                                                            label rowI=1;
                                                            rowI<rowSize-1;
                                                            ++rowI
                                                        )
                                                        {
                                                            const label pointI =
                                                                newVerticesForSplitEdge_
                                                                (
                                                                    edgeI,
                                                                    rowI
                                                                );

                                                            positions[rowI-1] =
                                                                v1Points[pointI];
                                                        }

                                                        v271BestPositions
                                                        [
                                                            edgeI
                                                        ] = positions;
                                                    }
                                                }
                                            }
                                        }


                                        // All trial geometry must be gone before
                                        // committing the selected transaction.
                                        v271Restore();


                                        DiagInfo
                                            << "CFMITCH V2.7.1 WALLFACE SEARCH:"
                                            << " cell=" << badCellI
                                            << " parent="
                                            << exactVolumeParent[badCellI]
                                            << " bfI=" << v271BfI
                                            << " localChild="
                                            << v271LocalChild
                                            << " wallLayer="
                                            << v271WallLayer
                                            << " edges="
                                            << v271Edges.size()
                                            << " trials="
                                            << v271Trials
                                            << " volumePass="
                                            << v271VolumePass
                                            << " qualityPass="
                                            << v271QualityPass
                                            << " rejectQuality="
                                            << v271QualityReject
                                            << " rejectTargetPyramid="
                                            << v271TargetReject
                                            << " found="
                                            << (
                                                v271Found
                                              ? "true"
                                              : "false"
                                               )
                                            << endl;


                                        if( v271Found )
                                        {
                                            scalar maxPhysicalMove =
                                                scalar(0);

                                            for
                                            (
                                                std::set<label>::
                                                    const_iterator
                                                    eIt=
                                                        v271Edges.begin();
                                                eIt!=
                                                    v271Edges.end();
                                                ++eIt
                                            )
                                            {
                                                const label edgeI =
                                                    *eIt;

                                                const label rowSize =
                                                    v271RowSize[edgeI];

                                                const List<point>&
                                                    bestPositions =
                                                        v271BestPositions
                                                        [
                                                            edgeI
                                                        ];

                                                for
                                                (
                                                    label rowI=1;
                                                    rowI<rowSize-1;
                                                    ++rowI
                                                )
                                                {
                                                    const label pointI =
                                                        newVerticesForSplitEdge_
                                                        (
                                                            edgeI,
                                                            rowI
                                                        );

                                                    maxPhysicalMove =
                                                        Foam::max
                                                        (
                                                            maxPhysicalMove,
                                                            mag
                                                            (
                                                                bestPositions
                                                                [
                                                                    rowI-1
                                                                ]
                                                              -
                                                                v1Points[pointI]
                                                            )
                                                        );

                                                    v1Points.at(pointI) =
                                                        bestPositions[rowI-1];
                                                }
                                            }


                                            const scalar committedVol =
                                                v1CellVolume(badCellI);

                                            const label committedBadPyr =
                                                v1CellBadPyramidCount
                                                (
                                                    badCellI
                                                );


                                            if
                                            (
                                                committedVol > scalar(0)
                                             && committedBadPyr == 0
                                            )
                                            {
                                                ++blV1Fixed;

                                                blV1CommittedChains +=
                                                    v271Edges.size();

                                                ++blV271FaceBreathFixed;

                                                v271FaceBreathCommitted =
                                                    true;

                                                Info
                                                    << "CFMITCH V2.7.1 WALLFACE MOVE:"
                                                    << " cell="
                                                    << badCellI
                                                    << " parent="
                                                    << exactVolumeParent
                                                       [
                                                           badCellI
                                                       ]
                                                    << " bfI="
                                                    << v271BfI
                                                    << " localChild="
                                                    << v271LocalChild
                                                    << " edges="
                                                    << v271Edges.size()
                                                    << " amplitude="
                                                    << v271BestAmplitude
                                                    << " maxPhysicalMove="
                                                    << maxPhysicalMove
                                                    << " oldCellVol="
                                                    << badVolBefore
                                                    << " targetVol="
                                                    << v271BestTargetVol
                                                    << " committedVol="
                                                    << committedVol
                                                    << " targetOFVol="
                                                    << v271BestTargetOFVol
                                                    << " maxOFSkew="
                                                    << v271BestMaxSkew
                                                    << " minOFOrtho="
                                                    << v271BestMinOrtho
                                                    << " badOFPyr="
                                                    << v271BestBadPyrCount
                                                    << " minPositiveStarRatio="
                                                    << v271BestMinRatio
                                                    << " minOFPositiveStarRatio="
                                                    << v271BestMinOFRatio
                                                    << endl;
                                            }
                                            else
                                            {
                                                // Defensive fail-closed restore.
                                                v271Restore();

                                                Info
                                                    << "CFMITCH V2.7.1 WALLFACE COMMIT_REJECT:"
                                                    << " cell="
                                                    << badCellI
                                                    << " committedVol="
                                                    << committedVol
                                                    << " committedBadPyr="
                                                    << committedBadPyr
                                                    << endl;
                                            }
                                        }
                                    }
                                }
                            }
                        }
                    }


                    // A successful coherent face transaction has already been
                    // committed atomically and accounted for.  Move directly
                    // to the next repair seed.
                    if( v271FaceBreathCommitted )
                        continue;


                    // ======================================================
                    // BL_VALIDITY_REPAIR_V1D_PAIR
                    //
                    // Stage 2 fallback: if no coherent single hair can make
                    // the negative child solver-safe, search pairs of hairs
                    // which actually occur together on a face of the bad
                    // child.
                    //
                    // No Rotor37 edge ids are encoded here.  Candidate pairs
                    // are derived entirely from topology + v1PointEdge.
                    //
                    // Each trial:
                    //   - restores BOTH complete chains
                    //   - moves BOTH complete chains coherently
                    //   - evaluates the UNION of their incident-cell stars
                    //   - evaluates every face of that union with the same
                    //     OpenFOAM-parity quality rules used by v1c
                    //   - survives only as an atomic two-chain transaction
                    // ======================================================

                    // CFMitch v2.6:
                    //
                    // The paired-hair fallback is now available to both:
                    //   - historical negative-volume repair seeds
                    //   - positive-volume bad-pyramid quality seeds
                    //
                    // Quality-only seeds receive an additional target-cell
                    // pyramid-elimination gate below before a pair candidate
                    // is permitted into ranking.
                    // CFMitch v2.7.1:
                    //
                    // Positive-volume pyramid-quality seeds do not enter the
                    // combinatorial paired-hair fallback.  Eligible type-1
                    // wall-adjacent WALL_BASE-only targets have already received
                    // the bounded coherent wall-face search above.
                    //
                    // Preserve V1D_PAIR only for its original negative-volume
                    // rescue role.
                    if( !found && !requirePyramidRepair )
                    {
                        std::set<std::pair<label,label> > pairEdges;


                        // --------------------------------------------------
                        // Discover hair pairs which share an actual face of
                        // the negative child.
                        // --------------------------------------------------

                        forAll(badCell, cfI)
                        {
                            const face& f =
                                v1Faces[badCell[cfI]];

                            std::set<label> faceEdges;

                            forAll(f, fpI)
                            {
                                std::map<label,label>::const_iterator peIt =
                                    v1PointEdge.find(f[fpI]);

                                if( peIt != v1PointEdge.end() )
                                    faceEdges.insert(peIt->second);
                            }

                            for
                            (
                                std::set<label>::const_iterator
                                    aIt=faceEdges.begin();
                                aIt!=faceEdges.end();
                                ++aIt
                            )
                            {
                                std::set<label>::const_iterator bIt = aIt;
                                ++bIt;

                                for
                                (
                                    ;
                                    bIt!=faceEdges.end();
                                    ++bIt
                                )
                                {
                                    pairEdges.insert
                                    (
                                        std::make_pair
                                        (
                                            *aIt,
                                            *bIt
                                        )
                                    );
                                }
                            }
                        }


                        // Keep the first paired search deliberately bounded.
                        // Both signs are tested for both hairs.
                        static const scalar v1DPairAmplitudeMag[] =
                        {
                            scalar(0.01),
                            scalar(0.02),
                            scalar(0.03),
                            scalar(0.04),
                            scalar(0.05),
                            scalar(0.06),
                            scalar(0.08),
                            scalar(0.10),
                            scalar(0.12),
                            scalar(0.16),
                            scalar(0.20),
                            scalar(0.25),
                            scalar(0.30),
                            scalar(0.35),
                            scalar(0.40),
                            scalar(0.425),
                            scalar(0.45),
                            scalar(0.475),
                            scalar(0.50)
                        };

                        static const label nV1DPairAmplitudeMag =
                            sizeof(v1DPairAmplitudeMag)
                           /sizeof(v1DPairAmplitudeMag[0]);

                        // At least one member of a pair must remain a
                        // compensating correction.  Either edge may be the
                        // large mover; no topology-specific ordering is used.
                        static const scalar v1DPairSecondaryMax =
                            scalar(0.20);


                        label v1DPairTrials = 0;
                        label v1DPairVolumePass = 0;
                        label v1DPairQualityPass = 0;

                        label v1DRejectNewPyramid = 0;
                        label v1DRejectWorsePyramid = 0;
                        label v1DRejectNewSkew = 0;
                        label v1DRejectWorseSkew = 0;
                        label v1DRejectNewNonOrtho90 = 0;
                        label v1DRejectWorseNonOrtho = 0;
                        label v1DRejectOFGeometry = 0;

                        // CFMitch v2.6:
                        // Pair candidate passed the ordinary union-star
                        // admissibility tests but failed to eliminate every
                        // bad pyramid side belonging to the quality target.
                        label v1DRejectTargetPyramid = 0;

                        label v1DRejectOther = 0;


                        // --------------------------------------------------
                        // Generic chain capture helper.
                        // --------------------------------------------------

                        auto capturePairChain =
                        [&]
                        (
                            const label edgeI,
                            point& edgeStart,
                            vector& edgeVec,
                            label& rowSize,
                            List<point>& originalPositions,
                            List<scalar>& originalT
                        ) -> bool
                        {
                            const edge& se =
                                splitEdges_[edgeI];

                            edgeStart =
                                v1Points[se.start()];

                            const point edgeEnd =
                                v1Points[se.end()];

                            edgeVec =
                                edgeEnd-edgeStart;

                            const scalar edgeMagSqr =
                                magSqr(edgeVec);

                            if( edgeMagSqr <= VSMALL )
                                return false;

                            rowSize =
                                newVerticesForSplitEdge_.
                                    sizeOfRow(edgeI);

                            if( rowSize < 3 )
                                return false;

                            originalPositions.setSize
                            (
                                rowSize-2
                            );

                            originalT.setSize
                            (
                                rowSize
                            );

                            originalT[0] =
                                scalar(0);

                            originalT[rowSize-1] =
                                scalar(1);

                            for
                            (
                                label rowI=1;
                                rowI<rowSize-1;
                                ++rowI
                            )
                            {
                                const label pointI =
                                    newVerticesForSplitEdge_
                                    (
                                        edgeI,
                                        rowI
                                    );

                                originalPositions[rowI-1] =
                                    v1Points[pointI];

                                originalT[rowI] =
                                    (
                                        (v1Points[pointI]-edgeStart)
                                      & edgeVec
                                    )
                                   /(edgeMagSqr + VSMALL);

                                if
                                (
                                    !(originalT[rowI] > originalT[rowI-1])
                                 || !(originalT[rowI] < scalar(1))
                                )
                                    return false;
                            }

                            return true;
                        };


                        // --------------------------------------------------
                        // Generic coherent-chain amplitude helper.
                        //
                        // Caller owns restoration if this returns false.
                        // --------------------------------------------------

                        auto applyPairChain =
                        [&]
                        (
                            const label edgeI,
                            const point& edgeStart,
                            const vector& edgeVec,
                            const label rowSize,
                            const List<scalar>& originalT,
                            const scalar amplitude
                        ) -> bool
                        {
                            const scalar firstT =
                                originalT[1];

                            if
                            (
                                firstT <= scalar(0)
                             || firstT >= scalar(1)
                            )
                                return false;

                            scalar prevT =
                                scalar(0);

                            for
                            (
                                label rowI=1;
                                rowI<rowSize-1;
                                ++rowI
                            )
                            {
                                const scalar t =
                                    originalT[rowI];

                                const scalar decayBase =
                                    Foam::max
                                    (
                                        scalar(0),
                                        (scalar(1)-t)
                                       /(scalar(1)-firstT + VSMALL)
                                    );

                                const scalar deltaT =
                                    amplitude
                                   *firstT
                                   *Foam::pow
                                    (
                                        decayBase,
                                        scalar(4)
                                    );

                                const scalar warpedT =
                                    t + deltaT;

                                if
                                (
                                    !(warpedT > prevT)
                                 || !(warpedT < originalT[rowI+1])
                                )
                                    return false;

                                const label pointI =
                                    newVerticesForSplitEdge_
                                    (
                                        edgeI,
                                        rowI
                                    );

                                v1Points.at(pointI) =
                                    edgeStart
                                  + warpedT*edgeVec;

                                prevT =
                                    warpedT;
                            }

                            return true;
                        };


                        for
                        (
                            std::set<std::pair<label,label> >::const_iterator
                                pairIt=pairEdges.begin();
                            pairIt!=pairEdges.end();
                            ++pairIt
                        )
                        {
                            const label edgeA =
                                pairIt->first;

                            const label edgeB =
                                pairIt->second;


                            std::map
                            <
                                label,
                                std::set<label>
                            >::const_iterator starAIt =
                                v1EdgeCells.find(edgeA);

                            std::map
                            <
                                label,
                                std::set<label>
                            >::const_iterator starBIt =
                                v1EdgeCells.find(edgeB);

                            if
                            (
                                starAIt == v1EdgeCells.end()
                             || starBIt == v1EdgeCells.end()
                             || starAIt->second.empty()
                             || starBIt->second.empty()
                            )
                                continue;


                            point edgeStartA(vector::zero);
                            point edgeStartB(vector::zero);

                            vector edgeVecA(vector::zero);
                            vector edgeVecB(vector::zero);

                            label rowSizeA = 0;
                            label rowSizeB = 0;

                            List<point> originalPositionsA;
                            List<point> originalPositionsB;

                            List<scalar> originalTA;
                            List<scalar> originalTB;


                            if
                            (
                                !capturePairChain
                                (
                                    edgeA,
                                    edgeStartA,
                                    edgeVecA,
                                    rowSizeA,
                                    originalPositionsA,
                                    originalTA
                                )
                             || !capturePairChain
                                (
                                    edgeB,
                                    edgeStartB,
                                    edgeVecB,
                                    rowSizeB,
                                    originalPositionsB,
                                    originalTB
                                )
                            )
                                continue;


                            auto restorePair =
                            [&]()
                            {
                                for
                                (
                                    label rowI=1;
                                    rowI<rowSizeA-1;
                                    ++rowI
                                )
                                {
                                    const label pointI =
                                        newVerticesForSplitEdge_
                                        (
                                            edgeA,
                                            rowI
                                        );

                                    v1Points.at(pointI) =
                                        originalPositionsA[rowI-1];
                                }

                                for
                                (
                                    label rowI=1;
                                    rowI<rowSizeB-1;
                                    ++rowI
                                )
                                {
                                    const label pointI =
                                        newVerticesForSplitEdge_
                                        (
                                            edgeB,
                                            rowI
                                        );

                                    v1Points.at(pointI) =
                                        originalPositionsB[rowI-1];
                                }
                            };


                            // ----------------------------------------------
                            // Union of both complete incident-cell stars.
                            // ----------------------------------------------

                            std::set<label> unionStar =
                                starAIt->second;

                            unionStar.insert
                            (
                                starBIt->second.begin(),
                                starBIt->second.end()
                            );


                            std::map<label,scalar>
                                pairBaselineVolumes;

                            std::map<label,scalar>
                                pairBaselineOFVolumes;


                            bool pairBaselineValid = true;

                            for
                            (
                                std::set<label>::const_iterator
                                    cIt=unionStar.begin();
                                cIt!=unionStar.end();
                                ++cIt
                            )
                            {
                                pairBaselineVolumes[*cIt] =
                                    v1CellVolume(*cIt);

                                point cc(vector::zero);
                                scalar cv = -GREAT;

                                if
                                (
                                    !v1OFCellCentreVolume
                                    (
                                        *cIt,
                                        cc,
                                        cv
                                    )
                                )
                                {
                                    pairBaselineValid = false;
                                    break;
                                }

                                pairBaselineOFVolumes[*cIt] =
                                    cv;
                            }

                            if( !pairBaselineValid )
                                continue;


                            // ----------------------------------------------
                            // All faces whose direct geometry OR owner/
                            // neighbour centre may change.
                            // ----------------------------------------------

                            std::set<label> pairAffectedFaces;

                            for
                            (
                                std::set<label>::const_iterator
                                    cIt=unionStar.begin();
                                cIt!=unionStar.end();
                                ++cIt
                            )
                            {
                                const cell& starCell =
                                    v1Cells[*cIt];

                                forAll(starCell, sfI)
                                    pairAffectedFaces.insert(starCell[sfI]);
                            }


                            std::map<label,scalar>
                                pairBaselineOFSkew;

                            std::map<label,scalar>
                                pairBaselineOFOrtho;

                            std::map<label,scalar>
                                pairBaselineOFPyrMargin;

                            std::map<label,bool>
                                pairBaselineOFPyrBad;

                            std::map<label,bool>
                                pairBaselineOFEligible;


                            for
                            (
                                std::set<label>::const_iterator
                                    fIt=pairAffectedFaces.begin();
                                fIt!=pairAffectedFaces.end();
                                ++fIt
                            )
                            {
                                const label faceI =
                                    *fIt;

                                scalar skew = GREAT;
                                scalar ortho = -GREAT;
                                scalar pyrMargin = -GREAT;
                                scalar ownVol = -GREAT;
                                scalar neiVol = -GREAT;
                                bool pyrBad = true;

                                if
                                (
                                    !v1OFFaceQuality
                                    (
                                        faceI,
                                        skew,
                                        ortho,
                                        pyrMargin,
                                        pyrBad,
                                        ownVol,
                                        neiVol
                                    )
                                )
                                {
                                    pairBaselineValid = false;
                                    break;
                                }

                                pairBaselineOFSkew[faceI] =
                                    skew;

                                pairBaselineOFOrtho[faceI] =
                                    ortho;

                                pairBaselineOFPyrMargin[faceI] =
                                    pyrMargin;

                                pairBaselineOFPyrBad[faceI] =
                                    pyrBad;

                                pairBaselineOFEligible[faceI] =
                                    (
                                        ownVol > scalar(0)
                                     && (
                                            v1Neighbour[faceI] < 0
                                         || neiVol > scalar(0)
                                        )
                                    );
                            }

                            if( !pairBaselineValid )
                                continue;


                            const scalar pairTargetFloor =
                                scalar(0.20)
                               *Foam::mag(badVolBefore);

                            static const scalar v1DPairSkewLimit =
                                scalar(4);

                            static const scalar v1DPairOrtho90 =
                                scalar(0);


                            for
                            (
                                label ampAI=0;
                                ampAI<nV1DPairAmplitudeMag;
                                ++ampAI
                            )
                            {
                                for
                                (
                                    label signA=-1;
                                    signA<=1;
                                    signA+=2
                                )
                                {
                                    const scalar amplitudeA =
                                        scalar(signA)
                                       *v1DPairAmplitudeMag[ampAI];


                                    for
                                    (
                                        label ampBI=0;
                                        ampBI<nV1DPairAmplitudeMag;
                                        ++ampBI
                                    )
                                    {
                                        const scalar pairMagA =
                                            v1DPairAmplitudeMag[ampAI];

                                        const scalar pairMagB =
                                            v1DPairAmplitudeMag[ampBI];

                                        if
                                        (
                                            pairMagA > v1DPairSecondaryMax
                                         && pairMagB > v1DPairSecondaryMax
                                        )
                                        {
                                            continue;
                                        }

                                        for
                                        (
                                            label signB=-1;
                                            signB<=1;
                                            signB+=2
                                        )
                                        {
                                            const scalar amplitudeB =
                                                scalar(signB)
                                               *v1DPairAmplitudeMag[ampBI];

                                            restorePair();


                                            if
                                            (
                                                !applyPairChain
                                                (
                                                    edgeA,
                                                    edgeStartA,
                                                    edgeVecA,
                                                    rowSizeA,
                                                    originalTA,
                                                    amplitudeA
                                                )
                                            )
                                            {
                                                restorePair();
                                                continue;
                                            }

                                            if
                                            (
                                                !applyPairChain
                                                (
                                                    edgeB,
                                                    edgeStartB,
                                                    edgeVecB,
                                                    rowSizeB,
                                                    originalTB,
                                                    amplitudeB
                                                )
                                            )
                                            {
                                                restorePair();
                                                continue;
                                            }


                                            ++v1DPairTrials;


                                            // ----------------------------------
                                            // Raw cfMesh signed-volume gate.
                                            // ----------------------------------

                                            const scalar targetVol =
                                                v1CellVolume(badCellI);

                                            if
                                            (
                                                targetVol
                                             <= pairTargetFloor
                                            )
                                                continue;


                                            bool safe = true;

                                            scalar minPositiveRatio =
                                                GREAT;


                                            for
                                            (
                                                std::set<label>::const_iterator
                                                    cIt=unionStar.begin();
                                                cIt!=unionStar.end();
                                                ++cIt
                                            )
                                            {
                                                const label starCellI =
                                                    *cIt;

                                                const scalar oldV =
                                                    pairBaselineVolumes
                                                    [
                                                        starCellI
                                                    ];

                                                const scalar newV =
                                                    v1CellVolume
                                                    (
                                                        starCellI
                                                    );

                                                if( oldV > scalar(0) )
                                                {
                                                    if( newV <= scalar(0) )
                                                    {
                                                        safe = false;
                                                        break;
                                                    }

                                                    const scalar ratio =
                                                        newV
                                                       /(oldV + VSMALL);

                                                    minPositiveRatio =
                                                        Foam::min
                                                        (
                                                            minPositiveRatio,
                                                            ratio
                                                        );

                                                    if
                                                    (
                                                        ratio
                                                      < scalar(0.75)
                                                    )
                                                    {
                                                        safe = false;
                                                        break;
                                                    }
                                                }
                                                else if( newV < oldV )
                                                {
                                                    safe = false;
                                                    break;
                                                }
                                            }

                                            if( !safe )
                                                continue;


                                            // ----------------------------------
                                            // OpenFOAM signed-volume gate.
                                            // ----------------------------------

                                            point targetOFCentre
                                            (
                                                vector::zero
                                            );

                                            scalar targetOFVol =
                                                -GREAT;

                                            if
                                            (
                                                !v1OFCellCentreVolume
                                                (
                                                    badCellI,
                                                    targetOFCentre,
                                                    targetOFVol
                                                )
                                            )
                                                continue;

                                            if
                                            (
                                                targetOFVol
                                             <= pairTargetFloor
                                            )
                                                continue;


                                            scalar minOFPositiveRatio =
                                                GREAT;


                                            for
                                            (
                                                std::set<label>::const_iterator
                                                    cIt=unionStar.begin();
                                                cIt!=unionStar.end();
                                                ++cIt
                                            )
                                            {
                                                const label starCellI =
                                                    *cIt;

                                                const scalar oldOFV =
                                                    pairBaselineOFVolumes
                                                    [
                                                        starCellI
                                                    ];

                                                point newOFCentre
                                                (
                                                    vector::zero
                                                );

                                                scalar newOFV =
                                                    -GREAT;

                                                if
                                                (
                                                    !v1OFCellCentreVolume
                                                    (
                                                        starCellI,
                                                        newOFCentre,
                                                        newOFV
                                                    )
                                                )
                                                {
                                                    safe = false;
                                                    break;
                                                }

                                                if
                                                (
                                                    oldOFV
                                                  > scalar(0)
                                                )
                                                {
                                                    if
                                                    (
                                                        newOFV
                                                     <= scalar(0)
                                                    )
                                                    {
                                                        safe = false;
                                                        break;
                                                    }

                                                    const scalar ratio =
                                                        newOFV
                                                       /(oldOFV + VSMALL);

                                                    minOFPositiveRatio =
                                                        Foam::min
                                                        (
                                                            minOFPositiveRatio,
                                                            ratio
                                                        );

                                                    if
                                                    (
                                                        ratio
                                                      < scalar(0.75)
                                                    )
                                                    {
                                                        safe = false;
                                                        break;
                                                    }
                                                }
                                                else if
                                                (
                                                    newOFV < oldOFV
                                                )
                                                {
                                                    safe = false;
                                                    break;
                                                }
                                            }

                                            if( !safe )
                                                continue;


                                            ++v1DPairVolumePass;


                                            // ----------------------------------
                                            // OpenFOAM-parity quality gate over
                                            // the ENTIRE union-star face set.
                                            // ----------------------------------

                                            bool ofSafe = true;

                                            scalar trialMaxSkew =
                                                scalar(0);

                                            scalar trialMinOrtho =
                                                GREAT;

                                            label trialBadPyrCount =
                                                0;

                                            label rejectFace =
                                                -1;

                                            const char* rejectReason =
                                                "none";


                                            for
                                            (
                                                std::set<label>::const_iterator
                                                    fIt=
                                                        pairAffectedFaces.begin();
                                                fIt!=
                                                    pairAffectedFaces.end();
                                                ++fIt
                                            )
                                            {
                                                const label faceI =
                                                    *fIt;

                                                scalar trialSkew =
                                                    GREAT;

                                                scalar trialOrtho =
                                                    -GREAT;

                                                scalar trialPyrMargin =
                                                    -GREAT;

                                                scalar trialOwnVol =
                                                    -GREAT;

                                                scalar trialNeiVol =
                                                    -GREAT;

                                                bool trialPyrBad =
                                                    true;


                                                if
                                                (
                                                    !v1OFFaceQuality
                                                    (
                                                        faceI,
                                                        trialSkew,
                                                        trialOrtho,
                                                        trialPyrMargin,
                                                        trialPyrBad,
                                                        trialOwnVol,
                                                        trialNeiVol
                                                    )
                                                )
                                                {
                                                    ofSafe = false;
                                                    rejectFace = faceI;
                                                    rejectReason =
                                                        "ofGeometry";
                                                    break;
                                                }


                                                const bool trialEligible =
                                                    (
                                                        trialOwnVol
                                                      > scalar(0)
                                                     && (
                                                            v1Neighbour
                                                            [
                                                                faceI
                                                            ] < 0
                                                         || trialNeiVol
                                                          > scalar(0)
                                                        )
                                                    );

                                                if( !trialEligible )
                                                    continue;


                                                if( trialPyrBad )
                                                    ++trialBadPyrCount;


                                                trialMaxSkew =
                                                    Foam::max
                                                    (
                                                        trialMaxSkew,
                                                        trialSkew
                                                    );


                                                if
                                                (
                                                    v1Neighbour[faceI]
                                                  >= 0
                                                )
                                                {
                                                    trialMinOrtho =
                                                        Foam::min
                                                        (
                                                            trialMinOrtho,
                                                            trialOrtho
                                                        );
                                                }


                                                const bool baselineEligible =
                                                    pairBaselineOFEligible
                                                    [
                                                        faceI
                                                    ];


                                                if( !baselineEligible )
                                                {
                                                    if( trialPyrBad )
                                                    {
                                                        ofSafe = false;
                                                        rejectFace = faceI;
                                                        rejectReason =
                                                            "newPyramid";
                                                        break;
                                                    }

                                                    if
                                                    (
                                                        trialSkew
                                                      > v1DPairSkewLimit
                                                    )
                                                    {
                                                        ofSafe = false;
                                                        rejectFace = faceI;
                                                        rejectReason =
                                                            "newSkew";
                                                        break;
                                                    }

                                                    if
                                                    (
                                                        v1Neighbour[faceI]
                                                      >= 0
                                                     && trialOrtho
                                                      < v1DPairOrtho90
                                                    )
                                                    {
                                                        ofSafe = false;
                                                        rejectFace = faceI;
                                                        rejectReason =
                                                            "newNonOrtho90";
                                                        break;
                                                    }

                                                    continue;
                                                }


                                                const bool basePyrBad =
                                                    pairBaselineOFPyrBad
                                                    [
                                                        faceI
                                                    ];

                                                const scalar basePyrMargin =
                                                    pairBaselineOFPyrMargin
                                                    [
                                                        faceI
                                                    ];


                                                if
                                                (
                                                    !basePyrBad
                                                 && trialPyrBad
                                                )
                                                {
                                                    ofSafe = false;
                                                    rejectFace = faceI;
                                                    rejectReason =
                                                        "newPyramid";
                                                    break;
                                                }


                                                if
                                                (
                                                    basePyrBad
                                                 && trialPyrBad
                                                )
                                                {
                                                    const scalar pyrTol =
                                                        scalar(1e-12)
                                                       *(
                                                            Foam::mag
                                                            (
                                                                basePyrMargin
                                                            )
                                                          + SMALL
                                                        );

                                                    if
                                                    (
                                                        trialPyrMargin
                                                      < basePyrMargin-pyrTol
                                                    )
                                                    {
                                                        ofSafe = false;
                                                        rejectFace = faceI;
                                                        rejectReason =
                                                            "worsePyramid";
                                                        break;
                                                    }
                                                }


                                                const scalar baseSkew =
                                                    pairBaselineOFSkew
                                                    [
                                                        faceI
                                                    ];

                                                const scalar skewTol =
                                                    scalar(1e-10)
                                                   *(
                                                        scalar(1)
                                                      + Foam::mag(baseSkew)
                                                    );


                                                if
                                                (
                                                    baseSkew
                                                  <= v1DPairSkewLimit
                                                )
                                                {
                                                    if
                                                    (
                                                        trialSkew
                                                      > v1DPairSkewLimit
                                                    )
                                                    {
                                                        ofSafe = false;
                                                        rejectFace = faceI;
                                                        rejectReason =
                                                            "newSkew";
                                                        break;
                                                    }
                                                }
                                                else if
                                                (
                                                    trialSkew
                                                  > baseSkew+skewTol
                                                )
                                                {
                                                    ofSafe = false;
                                                    rejectFace = faceI;
                                                    rejectReason =
                                                        "worseSkew";
                                                    break;
                                                }


                                                if
                                                (
                                                    v1Neighbour[faceI]
                                                  >= 0
                                                )
                                                {
                                                    const scalar baseOrtho =
                                                        pairBaselineOFOrtho
                                                        [
                                                            faceI
                                                        ];

                                                    const scalar orthoTol =
                                                        scalar(1e-12);


                                                    if
                                                    (
                                                        baseOrtho
                                                      >= v1DPairOrtho90
                                                    )
                                                    {
                                                        if
                                                        (
                                                            trialOrtho
                                                          < v1DPairOrtho90
                                                        )
                                                        {
                                                            ofSafe = false;
                                                            rejectFace = faceI;
                                                            rejectReason =
                                                                "newNonOrtho90";
                                                            break;
                                                        }
                                                    }
                                                    else if
                                                    (
                                                        trialOrtho
                                                      < baseOrtho-orthoTol
                                                    )
                                                    {
                                                        ofSafe = false;
                                                        rejectFace = faceI;
                                                        rejectReason =
                                                            "worseNonOrtho";
                                                        break;
                                                    }
                                                }
                                            }


                                            (void)rejectFace;
                                            if( !ofSafe )
                                            {
                                                if
                                                (
                                                    std::strcmp
                                                    (
                                                        rejectReason,
                                                        "newPyramid"
                                                    ) == 0
                                                )
                                                {
                                                    ++v1DRejectNewPyramid;
                                                }
                                                else if
                                                (
                                                    std::strcmp
                                                    (
                                                        rejectReason,
                                                        "worsePyramid"
                                                    ) == 0
                                                )
                                                {
                                                    ++v1DRejectWorsePyramid;
                                                }
                                                else if
                                                (
                                                    std::strcmp
                                                    (
                                                        rejectReason,
                                                        "newSkew"
                                                    ) == 0
                                                )
                                                {
                                                    ++v1DRejectNewSkew;
                                                }
                                                else if
                                                (
                                                    std::strcmp
                                                    (
                                                        rejectReason,
                                                        "worseSkew"
                                                    ) == 0
                                                )
                                                {
                                                    ++v1DRejectWorseSkew;
                                                }
                                                else if
                                                (
                                                    std::strcmp
                                                    (
                                                        rejectReason,
                                                        "newNonOrtho90"
                                                    ) == 0
                                                )
                                                {
                                                    ++v1DRejectNewNonOrtho90;
                                                }
                                                else if
                                                (
                                                    std::strcmp
                                                    (
                                                        rejectReason,
                                                        "worseNonOrtho"
                                                    ) == 0
                                                )
                                                {
                                                    ++v1DRejectWorseNonOrtho;
                                                }
                                                else if
                                                (
                                                    std::strcmp
                                                    (
                                                        rejectReason,
                                                        "ofGeometry"
                                                    ) == 0
                                                )
                                                {
                                                    ++v1DRejectOFGeometry;
                                                }
                                                else
                                                {
                                                    ++v1DRejectOther;
                                                }

                                                continue;
                                            }


                                            // CFMitch v2.6:
                                            // For a positive-volume quality
                                            // seed, the target pyramid defect
                                            // itself must be completely removed.
                                            //
                                            // The ordinary V1D face gate above
                                            // protects the full union star from
                                            // NEW or WORSE quality.  This extra
                                            // predicate makes the repair
                                            // objective explicit for the target
                                            // cell rather than merely allowing
                                            // its existing bad pyramid to remain.
                                            if( requirePyramidRepair )
                                            {
                                                const label
                                                    trialTargetBadPyr =
                                                        v1CellBadPyramidCount
                                                        (
                                                            badCellI
                                                        );

                                                if( trialTargetBadPyr != 0 )
                                                {
                                                    ++v1DRejectTargetPyramid;

                                                    // Aggregate with the v2.5
                                                    // single-hair target reject
                                                    // count for the final V1C
                                                    // summary as well.
                                                    ++blV25TargetPyrRejects;

                                                    continue;
                                                }
                                            }


                                            ++v1DPairQualityPass;


                                            // ----------------------------------
                                            // Candidate motion magnitude.
                                            // ----------------------------------

                                            scalar trialMaxMove =
                                                scalar(0);


                                            for
                                            (
                                                label rowI=1;
                                                rowI<rowSizeA-1;
                                                ++rowI
                                            )
                                            {
                                                const label pointI =
                                                    newVerticesForSplitEdge_
                                                    (
                                                        edgeA,
                                                        rowI
                                                    );

                                                trialMaxMove =
                                                    Foam::max
                                                    (
                                                        trialMaxMove,
                                                        mag
                                                        (
                                                            v1Points[pointI]
                                                          - originalPositionsA
                                                            [
                                                                rowI-1
                                                            ]
                                                        )
                                                    );
                                            }


                                            for
                                            (
                                                label rowI=1;
                                                rowI<rowSizeB-1;
                                                ++rowI
                                            )
                                            {
                                                const label pointI =
                                                    newVerticesForSplitEdge_
                                                    (
                                                        edgeB,
                                                        rowI
                                                    );

                                                trialMaxMove =
                                                    Foam::max
                                                    (
                                                        trialMaxMove,
                                                        mag
                                                        (
                                                            v1Points[pointI]
                                                          - originalPositionsB
                                                            [
                                                                rowI-1
                                                            ]
                                                        )
                                                    );
                                            }


                                            // Same deterministic ranking as
                                            // v1c, now over paired candidates.
                                            bool better =
                                                !found;


                                            if( found )
                                            {
                                                if
                                                (
                                                    trialBadPyrCount
                                                  < bestBadPyrCount
                                                )
                                                {
                                                    better = true;
                                                }
                                                else if
                                                (
                                                    trialBadPyrCount
                                                 == bestBadPyrCount
                                                )
                                                {
                                                    if
                                                    (
                                                        trialMaxSkew
                                                      < bestMaxOFSkew
                                                       - scalar(1e-12)
                                                    )
                                                    {
                                                        better = true;
                                                    }
                                                    else if
                                                    (
                                                        Foam::mag
                                                        (
                                                            trialMaxSkew
                                                          - bestMaxOFSkew
                                                        )
                                                      <= scalar(1e-12)
                                                    )
                                                    {
                                                        if
                                                        (
                                                            trialMinOrtho
                                                          > bestMinOFOrtho
                                                           + scalar(1e-12)
                                                        )
                                                        {
                                                            better = true;
                                                        }
                                                        else if
                                                        (
                                                            Foam::mag
                                                            (
                                                                trialMinOrtho
                                                              - bestMinOFOrtho
                                                            )
                                                          <= scalar(1e-12)
                                                        )
                                                        {
                                                            if
                                                            (
                                                                trialMaxMove
                                                              < bestMaxMove
                                                               - scalar(1e-15)
                                                            )
                                                            {
                                                                better = true;
                                                            }
                                                            else if
                                                            (
                                                                Foam::mag
                                                                (
                                                                    trialMaxMove
                                                                  - bestMaxMove
                                                                )
                                                              <= scalar(1e-15)
                                                             && minPositiveRatio
                                                              > bestMinRatio
                                                            )
                                                            {
                                                                better = true;
                                                            }
                                                        }
                                                    }
                                                }
                                            }


                                            if( better )
                                            {
                                                found = true;
                                                bestIsPair = true;

                                                bestEdgeA =
                                                    edgeA;

                                                bestEdgeB =
                                                    edgeB;

                                                bestAmplitudeA =
                                                    amplitudeA;

                                                bestAmplitudeB =
                                                    amplitudeB;

                                                bestTargetVol =
                                                    targetVol;

                                                bestTargetOFVol =
                                                    targetOFVol;

                                                bestMinRatio =
                                                    minPositiveRatio;

                                                bestMinOFRatio =
                                                    minOFPositiveRatio;

                                                bestMaxOFSkew =
                                                    trialMaxSkew;

                                                bestMinOFOrtho =
                                                    trialMinOrtho;

                                                bestBadPyrCount =
                                                    trialBadPyrCount;

                                                bestMaxMove =
                                                    trialMaxMove;


                                                bestPositionsA.setSize
                                                (
                                                    rowSizeA-2
                                                );

                                                for
                                                (
                                                    label rowI=1;
                                                    rowI<rowSizeA-1;
                                                    ++rowI
                                                )
                                                {
                                                    const label pointI =
                                                        newVerticesForSplitEdge_
                                                        (
                                                            edgeA,
                                                            rowI
                                                        );

                                                    bestPositionsA[rowI-1] =
                                                        v1Points[pointI];
                                                }


                                                bestPositionsB.setSize
                                                (
                                                    rowSizeB-2
                                                );

                                                for
                                                (
                                                    label rowI=1;
                                                    rowI<rowSizeB-1;
                                                    ++rowI
                                                )
                                                {
                                                    const label pointI =
                                                        newVerticesForSplitEdge_
                                                        (
                                                            edgeB,
                                                            rowI
                                                        );

                                                    bestPositionsB[rowI-1] =
                                                        v1Points[pointI];
                                                }


                                                Info
                                                    << "BL_VALIDITY_REPAIR_V1D_PAIR_CANDIDATE"
                                                    << " cell="
                                                    << badCellI
                                                    << " parent="
                                                    << exactVolumeParent
                                                       [
                                                           badCellI
                                                       ]
                                                    << " localChild="
                                                    << exactVolumeLocalChild
                                                       [
                                                           badCellI
                                                       ]
                                                    << " edgeA="
                                                    << edgeA
                                                    << " amplitudeA="
                                                    << amplitudeA
                                                    << " edgeB="
                                                    << edgeB
                                                    << " amplitudeB="
                                                    << amplitudeB
                                                    << " targetVol="
                                                    << targetVol
                                                    << " targetOFVol="
                                                    << targetOFVol
                                                    << " maxOFSkew="
                                                    << trialMaxSkew
                                                    << " minOFOrtho="
                                                    << trialMinOrtho
                                                    << " badOFPyr="
                                                    << trialBadPyrCount
                                                    << " maxPhysicalMove="
                                                    << trialMaxMove
                                                    << " minPositiveStarRatio="
                                                    << minPositiveRatio
                                                    << " minOFPositiveStarRatio="
                                                    << minOFPositiveRatio
                                                    << endl;
                                            }
                                        }
                                    }
                                }
                            }


                            restorePair();
                        }


                        Info
                            << "BL_VALIDITY_REPAIR_V1D_PAIR_SUMMARY"
                            << " cell=" << badCellI
                            << " parent="
                            << exactVolumeParent[badCellI]
                            << " localChild="
                            << exactVolumeLocalChild[badCellI]
                            << " candidatePairs="
                            << pairEdges.size()
                            << " trials="
                            << v1DPairTrials
                            << " volumePass="
                            << v1DPairVolumePass
                            << " qualityPass="
                            << v1DPairQualityPass
                            << " rejectNewPyramid="
                            << v1DRejectNewPyramid
                            << " rejectWorsePyramid="
                            << v1DRejectWorsePyramid
                            << " rejectNewSkew="
                            << v1DRejectNewSkew
                            << " rejectWorseSkew="
                            << v1DRejectWorseSkew
                            << " rejectNewNonOrtho90="
                            << v1DRejectNewNonOrtho90
                            << " rejectWorseNonOrtho="
                            << v1DRejectWorseNonOrtho
                            << " rejectOFGeometry="
                            << v1DRejectOFGeometry
                            << " rejectTargetPyramid="
                            << v1DRejectTargetPyramid
                            << " rejectOther="
                            << v1DRejectOther
                            << " found="
                            << (bestIsPair ? "true" : "false")
                            << endl;
                    }


                    if( found && bestIsPair )
                    {
                        const label rowSizeA =
                            newVerticesForSplitEdge_.
                                sizeOfRow(bestEdgeA);

                        const label rowSizeB =
                            newVerticesForSplitEdge_.
                                sizeOfRow(bestEdgeB);


                        scalar maxPhysicalMove =
                            scalar(0);


                        for
                        (
                            label rowI=1;
                            rowI<rowSizeA-1;
                            ++rowI
                        )
                        {
                            const label pointI =
                                newVerticesForSplitEdge_
                                (
                                    bestEdgeA,
                                    rowI
                                );

                            maxPhysicalMove =
                                Foam::max
                                (
                                    maxPhysicalMove,
                                    mag
                                    (
                                        bestPositionsA[rowI-1]
                                      - v1Points[pointI]
                                    )
                                );

                            v1Points.at(pointI) =
                                bestPositionsA[rowI-1];
                        }


                        for
                        (
                            label rowI=1;
                            rowI<rowSizeB-1;
                            ++rowI
                        )
                        {
                            const label pointI =
                                newVerticesForSplitEdge_
                                (
                                    bestEdgeB,
                                    rowI
                                );

                            maxPhysicalMove =
                                Foam::max
                                (
                                    maxPhysicalMove,
                                    mag
                                    (
                                        bestPositionsB[rowI-1]
                                      - v1Points[pointI]
                                    )
                                );

                            v1Points.at(pointI) =
                                bestPositionsB[rowI-1];
                        }


                        const scalar committedVol =
                            v1CellVolume(badCellI);


                        Info
                            << "BL_VALIDITY_REPAIR_V1D_PAIR_MOVE"
                            << " cell=" << badCellI
                            << " parent="
                            << exactVolumeParent[badCellI]
                            << " localChild="
                            << exactVolumeLocalChild[badCellI]
                            << " bfI="
                            << cellToBaseBndFace_[badCellI]
                            << " edgeA="
                            << bestEdgeA
                            << " amplitudeA="
                            << bestAmplitudeA
                            << " edgeB="
                            << bestEdgeB
                            << " amplitudeB="
                            << bestAmplitudeB
                            << " maxPhysicalMove="
                            << maxPhysicalMove
                            << " oldCellVol="
                            << badVolBefore
                            << " targetVol="
                            << bestTargetVol
                            << " committedVol="
                            << committedVol
                            << " minPositiveStarRatio="
                            << bestMinRatio
                            << " targetOFVol="
                            << bestTargetOFVol
                            << " maxOFSkew="
                            << bestMaxOFSkew
                            << " minOFOrtho="
                            << bestMinOFOrtho
                            << " badOFPyr="
                            << bestBadPyrCount
                            << " minOFPositiveStarRatio="
                            << bestMinOFRatio
                            << endl;


                        if( committedVol > scalar(0) )
                        {
                            ++blV1Fixed;

                            // This transaction commits two coherent chains.
                            blV1CommittedChains += 2;
                        }
                        else
                        {
                            ++blV1Unresolved;
                        }
                    }
                    else if( found )
                    {
                        const label rowSize =
                            newVerticesForSplitEdge_.
                                sizeOfRow(bestEdge);

                        scalar maxPhysicalMove = scalar(0);

                        for
                        (
                            label rowI=1;
                            rowI<rowSize-1;
                            ++rowI
                        )
                        {
                            const label pointI =
                                newVerticesForSplitEdge_
                                (
                                    bestEdge,
                                    rowI
                                );

                            maxPhysicalMove =
                                Foam::max
                                (
                                    maxPhysicalMove,
                                    mag
                                    (
                                        bestPositions[rowI-1]
                                      - v1Points[pointI]
                                    )
                                );

                            v1Points.at(pointI) =
                                bestPositions[rowI-1];
                        }


                        const scalar committedVol =
                            v1CellVolume(badCellI);


                        DiagInfo
                            << "BL_VALIDITY_REPAIR_V1C_MOVE"
                            << " cell=" << badCellI
                            << " parent="
                            << exactVolumeParent[badCellI]
                            << " localChild="
                            << exactVolumeLocalChild[badCellI]
                            << " bfI="
                            << cellToBaseBndFace_[badCellI]
                            << " splitEdge="
                            << bestEdge
                            << " amplitude="
                            << bestAmplitude
                            << " maxPhysicalMove="
                            << maxPhysicalMove
                            << " oldCellVol="
                            << badVolBefore
                            << " targetVol="
                            << bestTargetVol
                            << " committedVol="
                            << committedVol
                            << " minPositiveStarRatio="
                            << bestMinRatio
                            << " targetOFVol="
                            << bestTargetOFVol
                            << " maxOFSkew="
                            << bestMaxOFSkew
                            << " minOFOrtho="
                            << bestMinOFOrtho
                            << " badOFPyr="
                            << bestBadPyrCount
                            << " minOFPositiveStarRatio="
                            << bestMinOFRatio
                            << endl;


                        if( committedVol > scalar(0) )
                        {
                            ++blV1Fixed;
                            ++blV1CommittedChains;
                        }
                        else
                        {
                            ++blV1Unresolved;
                        }
                    }
                    else
                    {
                        ++blV1Unresolved;

                        // CFMitch v2.7 diagnostic:
                        // classify the actual OpenFOAM-bad face(s) only when
                        // this is an unresolved positive-pyramid type-1 child
                        // at wallLayer zero.
                        if
                        (
                            requirePyramidRepair
                         && badCellI >= 0
                         && badCellI <
                            label(exactVolumeRefType.size())
                         && exactVolumeRefType[badCellI] == 1
                         && badCellI <
                            label(exactVolumeLocalChild.size())
                        )
                        {
                            const label diagnosticBfI =
                                cellToBaseBndFace_[badCellI];

                            if
                            (
                                diagnosticBfI >= 0
                             && diagnosticBfI <
                                label(nLayersAtBndFace_.size())
                            )
                            {
                                const label diagnosticN =
                                    nLayersAtBndFace_
                                    [
                                        diagnosticBfI
                                    ];

                                const label diagnosticLocalChild =
                                    exactVolumeLocalChild
                                    [
                                        badCellI
                                    ];

                                const label diagnosticWallLayer =
                                    diagnosticN
                                  - 1
                                  - diagnosticLocalChild;

                                if( diagnosticWallLayer == 0 )
                                {
                                    # ifdef USE_OMP
                                    # pragma omp critical(v1ReportWallChild)
                                    # endif
                                    {
                                    v1ReportWallChildBadFaceRoles
                                    (
                                        badCellI
                                    );
                                    }
                                }
                            }
                        }

                        // CFMitch v2.7.1:
                        //
                        // v2.7 quality-derived N retreat is intentionally
                        // disabled.
                        //
                        // Source forensics established that type-1 localChild
                        // numbering runs from the core side toward the wall:
                        //
                        //     localChild = 0      -> outer/core-side child
                        //     localChild = N - 1  -> wall-adjacent child
                        //
                        // Therefore the former
                        //
                        //     proposedCap = localChild
                        //
                        // did not represent a safe wall-side prefix and must
                        // not generate planner constraints.
                        //
                        // qualityMaxLayersAtFace_ remains available for a future
                        // correctly-defined front/termination policy.

                        DiagInfo
                            << "BL_VALIDITY_REPAIR_V1C_UNRESOLVED"
                            << " cell=" << badCellI
                            << " parent="
                            << exactVolumeParent[badCellI]
                            << " localChild="
                            << exactVolumeLocalChild[badCellI]
                            << " bfI="
                            << cellToBaseBndFace_[badCellI]
                            << " volume="
                            << badVolBefore
                            << " candidateEdges="
                            << badEdges.size()
                            << endl;
                    }
                }

                v1SearchLog[badI] = Info.str();
            };

            // ---- the cells a repair cell reads or writes: the cells at its
            // split edges, and the face neighbours of those (face
            // quality reads the cell on the other side of every face)
            const label v1NRepair = blV1RepairCells.size();
            const label v1NThreads = threadBudget::requested();
            std::vector<v1ThreadState> v1States(v1NRepair);
            std::vector<pointsOnTrial::trial> v1Trials(v1NThreads);
            std::vector<pointsOnTrial::moves> v1Moves(v1NRepair);

            // A search moves the points of the split edges of its cell, and reads the cells round these and
            // their neighbours. Few searches move anything in the end (15 of 300 on Rotor 37).
            inTurnAhead
            (
                v1NRepair,
                [&](const label badI, const auto& add)
                {
                    const label badCellI = blV1RepairCells[badI];
                    if( badCellI < 0 || badCellI >= label(v1Cells.size()) ) return;

                    std::vector<label> region(1, badCellI);
                    const cell& bc = v1Cells[badCellI];
                    forAll(bc, cfI)
                    {
                        const face& f = v1Faces[bc[cfI]];
                        forAll(f, fpI)
                        {
                            const auto edgeAt = v1PointEdge.find(f[fpI]);
                            if( edgeAt == v1PointEdge.end() ) continue;
                            const auto round = v1EdgeCells.find(edgeAt->second);
                            if( round != v1EdgeCells.end() )
                                region.insert(region.end(), round->second.begin(), round->second.end());
                        }
                    }
                    std::sort(region.begin(), region.end());
                    region.erase(std::unique(region.begin(), region.end()), region.end());

                    for(const label cellI : region)
                    {
                        add(cellI, true);
                        const cell& c = v1Cells[cellI];
                        forAll(c, cfI)
                        {
                            const label faceI = c[cfI];
                            if( faceI < 0 || faceI >= label(exactOwner.size()) ) continue;
                            const label other =
                                exactOwner[faceI] != cellI ? exactOwner[faceI]
                              : faceI < label(v1Neighbour.size()) ? v1Neighbour[faceI] : -1;
                            if( other >= 0 ) add(other, false);
                        }
                    }
                },
                [&](const label badI, const int threadI)
                {
                    v1States[badI] = v1ThreadState();
                    v1Points.start(v1Trials[threadI]);
                    v1ProcessRepairCell(badI, v1States[badI]);
                    v1Moves[badI] = v1Points.stop();
                    return !v1Moves[badI].empty();
                },
                [&](const label badI) { v1Points.make(v1Moves[badI]); }
            );

            for(const v1ThreadState& v1Of : v1States)
            {
                blV1CommittedChains += v1Of.blV1CommittedChains;
                blV1Fixed += v1Of.blV1Fixed;
                blV1Unresolved += v1Of.blV1Unresolved;
                blV25TargetPyrRejects += v1Of.blV25TargetPyrRejects;
                blV271FaceBreathAttempted += v1Of.blV271FaceBreathAttempted;
                blV271FaceBreathEligible += v1Of.blV271FaceBreathEligible;
                blV271FaceBreathFixed += v1Of.blV271FaceBreathFixed;
                blV271FaceBreathQualityPass += v1Of.blV271FaceBreathQualityPass;
                blV271FaceBreathQualityReject += v1Of.blV271FaceBreathQualityReject;
                blV271FaceBreathSkipped += v1Of.blV271FaceBreathSkipped;
                blV271FaceBreathTargetReject += v1Of.blV271FaceBreathTargetReject;
                blV271FaceBreathTrials += v1Of.blV271FaceBreathTrials;
                blV271FaceBreathVolumePass += v1Of.blV271FaceBreathVolumePass;
                blV271RejectNewNonOrtho90 += v1Of.blV271RejectNewNonOrtho90;
                blV271RejectNewPyramid += v1Of.blV271RejectNewPyramid;
                blV271RejectNewSkew += v1Of.blV271RejectNewSkew;
                blV271RejectOFGeometry += v1Of.blV271RejectOFGeometry;
                blV271RejectOnOtherStarFace += v1Of.blV271RejectOnOtherStarFace;
                blV271RejectOnTargetCellFace += v1Of.blV271RejectOnTargetCellFace;
                blV271RejectOther += v1Of.blV271RejectOther;
                blV271RejectWorseNonOrtho += v1Of.blV271RejectWorseNonOrtho;
                blV271RejectWorsePyramid += v1Of.blV271RejectWorsePyramid;
                blV271RejectWorseSkew += v1Of.blV271RejectWorseSkew;
                blV1WorsePyrDiagSeen.insert
                (
                    v1Of.seen.begin(),
                    v1Of.seen.end()
                );
            }

            // the output of the searches, in the original order
            for(label badI=0; badI<v1NRepair; ++badI)
            {
                if( !v1SearchLog[badI].empty() )
                    Info<< v1SearchLog[badI].c_str();
            }



            Info
                << "CFMITCH V2.7.1 WALLFACE REPAIR SUMMARY:"
                << " eligible="
                << blV271FaceBreathEligible
                << " attempted="
                << blV271FaceBreathAttempted
                << " skipped="
                << blV271FaceBreathSkipped
                << " trials="
                << blV271FaceBreathTrials
                << " volumePass="
                << blV271FaceBreathVolumePass
                << " qualityPass="
                << blV271FaceBreathQualityPass
                << " rejectQuality="
                << blV271FaceBreathQualityReject
                << " rejectTargetPyramid="
                << blV271FaceBreathTargetReject
                << " fixed="
                << blV271FaceBreathFixed
                << " rejectNewPyramid="
                << blV271RejectNewPyramid
                << " rejectWorsePyramid="
                << blV271RejectWorsePyramid
                << " rejectNewSkew="
                << blV271RejectNewSkew
                << " rejectWorseSkew="
                << blV271RejectWorseSkew
                << " rejectNewNonOrtho90="
                << blV271RejectNewNonOrtho90
                << " rejectWorseNonOrtho="
                << blV271RejectWorseNonOrtho
                << " rejectOFGeometry="
                << blV271RejectOFGeometry
                << " rejectOther="
                << blV271RejectOther
                << " rejectOnTargetFace="
                << blV271RejectOnTargetCellFace
                << " rejectOnOtherStarFace="
                << blV271RejectOnOtherStarFace
                << endl;


            if( blV1CommittedChains )
            {
                // Coordinates changed; force all normal downstream checks
                // to rebuild exact geometry from the committed positions.
                mesh_.clearAddressingData();
            }
        }


        Info
            << "BL_VALIDITY_REPAIR_V1C_SUMMARY"
            << " initialNegative="
            << blV1InitialNegative
            << " pyramidAdditional="
            << blV25PyramidAdditionalSeeds
            << " repairSeeds="
            << blV25RepairSeeds
            << " fixed="
            << blV1Fixed
            << " unresolved="
            << blV1Unresolved
            << " committedChains="
            << blV1CommittedChains
            << " targetPyrRejects="
            << blV25TargetPyrRejects
            << endl;


        label blV27ZeroLayerFaces = 0;
        label blV27MinCap = labelMax;
        label blV27MaxCap = -1;

        forAllConstIter
        (
            Map<label>,
            qualityMaxLayersAtFace_,
            qIt
        )
        {
            const label cap = qIt();

            blV27MinCap =
                Foam::min(blV27MinCap, cap);

            blV27MaxCap =
                Foam::max(blV27MaxCap, cap);

            if( cap == 0 )
                ++blV27ZeroLayerFaces;
        }

        if( qualityMaxLayersAtFace_.empty() )
            blV27MinCap = -1;

        Info
            << "CFMITCH V2.7 QUALITY LAYER CAPS:"
            << " faces="
            << qualityMaxLayersAtFace_.size()
            << " zeroLayerFaces="
            << blV27ZeroLayerFaces
            << " minCap="
            << blV27MinCap
            << " maxCap="
            << blV27MaxCap
            << endl;

        Info
            << "CFMITCH V2.7 WALLCHILD FACE SUMMARY:"
            << " cells="
            << blV27WallChildCells
            << " badFaces="
            << blV27WallChildBadFaces
            << " wallBase="
            << blV27WallChildWallBaseBad
            << " internalOuter="
            << blV27WallChildInternalOuterBad
            << " lateral="
            << blV27WallChildLateralBad
            << " unknown="
            << blV27WallChildUnknownBad
            << " multiBadCells="
            << blV27WallChildMultiBad
            << endl;

    }

    # ifdef DEBUGLayer
    for(label procI=0;procI<Pstream::nProcs();++procI)
    {
        if( procI == Pstream::myProcNo() )
        {
            forAll(cells, cellI)
            {
                const cell& c = cells[cellI];

                DynList<edge> edges;
                DynList<label> nAppearances;
                forAll(c, fI)
                {
                    const face& f = faces[c[fI]];

                    forAll(f, eI)
                    {
                        const edge e = f.faceEdge(eI);

                        const label pos = edges.containsAtPosition(e);

                        if( pos < 0 )
                        {
                            edges.append(e);
                            nAppearances.append(1);
                        }
                        else
                        {
                            ++nAppearances[pos];
                        }
                    }
                }

                bool badCell(false);
                forAll(nAppearances, i)
                    if( nAppearances[i] != 2 )
                    {
                        badCell = true;
                        break;

                    }

                if( badCell )
                {
                    Pout << "Cell " << cellI
                         << " is not topologically closed" << endl;

                    forAll(c, fI)
                        Pout << "Face " << c[fI] << " with points "
                             << faces[c[fI]] << endl;
                    Pout << "Cell edges " << edges << endl;
                    Pout << "nAppearances " << nAppearances << endl;
                    ::exit(1);
                }
            }
        }

        returnReduce(1, sumOp<label>());
    }

    const labelList& owner = mesh_.owner();
    const labelList& neighbour = mesh_.neighbour();
    const label nInternalFaces = mesh_.nInternalFaces();

    for(label procI=0;procI<Pstream::nProcs();++procI)
    {
        if( procI == Pstream::myProcNo() )
        {
            forAll(faces, faceI)
            {
                if( faceI < nInternalFaces && neighbour[faceI] < 0 )
                {
                    Pout << "Num interface faces " << nInternalFaces
                         << " current face " << faceI
                         << " face points " << faces[faceI] << endl;
                    ::exit(1);
                }
                Pout << "Face " << faceI << " owner " << owner[faceI]
                     << " neighbour " << neighbour[faceI]
                     << " face points " << faces[faceI] << endl;
            }

            forAll(cells, cellI)
                Pout << "Cell " << cellI << " has faces "
                     << cells[cellI] << endl;
        }

        returnReduce(procI, maxOp<label>());
    }
    # endif

    Info << "Finished generating new cells " << endl;

    Info
        << "BL_CHILD_SWEEP_SUMMARY"
        << " triParentsChecked="
        << swept.parents
        << " childrenChecked="
        << swept.children
        << " badChildren="
        << swept.bad
        << " parentUnsafe="
        << swept.unsafe
        << " skippedParents="
        << swept.skipped
        << endl;
}

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace Foam

// ************************************************************************* //
