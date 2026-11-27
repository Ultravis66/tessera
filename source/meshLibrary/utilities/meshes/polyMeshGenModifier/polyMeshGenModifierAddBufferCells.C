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

#include "polyMeshGenModifier.H"
#include "polyMeshGenAddressing.H"
#include "demandDrivenData.H"
#include "labelledPoint.H"
#include "helperFunctions.H"

// #define DEBUGSearch

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

void polyMeshGenModifier::addBufferCells()
{
    if( !Pstream::parRun() )
        return;

    Info << "Adding buffer layers" << endl;

    const labelList& owner = mesh_.owner();
    pointFieldPMG& points = mesh_.points();
    faceListPMG& faces = facesAccess();
    const cellListPMG& cells = mesh_.cells();
    const PtrList<processorBoundaryPatch>& procBoundaries = mesh_.procBoundaries();
    const polyMeshGenAddressing& addressing = mesh_.addressingData();
    const labelLongList& globalPointLabel = addressing.globalPointLabel();
    const Map<label>& globalToLocal = addressing.globalToLocalPointAddressing();

    //- receive vertices
    forAll(procBoundaries, patchI)
    {
        labelHashSet pointsToSend;

        label faceI = procBoundaries[patchI].patchStart();
        const label end = faceI + procBoundaries[patchI].patchSize();
        for(;faceI<end;++faceI)
        {
            const cell& c = cells[owner[faceI]];
            forAll(c, fI)
            {
                const face& f = faces[c[fI]];

                forAll(f, pI)
                    pointsToSend.insert(f[pI]);
            }
        }

        faceI = 0;
        List<labelledPoint> ptsToSend(pointsToSend.size());
        forAllConstIter(labelHashSet, pointsToSend, it)
            ptsToSend[faceI++] =
            labelledPoint
            (
                globalPointLabel[it.key()],
                points[it.key()]
            );

        OPstream toOtherProc
        (
            Pstream::commsTypes::blocking,
            procBoundaries[patchI].neiProcNo()
        );

        toOtherProc << ptsToSend;
    }

    Map<label> globalToLocalReceived;
    forAll(procBoundaries, patchI)
    {
        List<labelledPoint> receivedPoints;
        IPstream fromOtherProc
        (
            IPstream::commsTypes::blocking,
            procBoundaries[patchI].neiProcNo()
        );

        fromOtherProc >> receivedPoints;

        forAll(receivedPoints, i)
        {
            // CFMitch CodeAudit Safety31:
            // Typed point records cannot desynchronise the stream, but
            // their global labels are still addressing data.
            const label globalPointI =
                receivedPoints[i].pointLabel();

            if( globalPointI < 0 )
            {
                FatalErrorIn
                (
                    "void polyMeshGenModifier::addBufferCells()"
                )
                    << "Received invalid global point label "
                    << globalPointI
                    << " from processor "
                    << procBoundaries[patchI].neiProcNo()
                    << abort(FatalError);
            }

            if( globalToLocal.found(globalPointI) )
                continue;

            if( globalToLocalReceived.found(globalPointI) )
                continue;

            globalToLocalReceived.insert
            (
                globalPointI,
                points.size()
            );

            points.append(receivedPoints[i].coordinates());
        }
    }

    //- send cells to other processors
    forAll(procBoundaries, patchI)
    {
        labelHashSet cellsToSend;

        label faceI = procBoundaries[patchI].patchStart();
        const label end = faceI + procBoundaries[patchI].patchSize();
        for(;faceI<end;++faceI)
            cellsToSend.insert(owner[faceI]);

        labelLongList flattenedCells;
        forAllConstIter(labelHashSet, cellsToSend, it)
        {
            const cell& c = cells[it.key()];

            //- the number of faces in the cell
            flattenedCells.append(c.size());

            //- add faces
            forAll(c, fI)
            {
                const face& f = faces[c[fI]];

                //- the number of vertices in the face
                flattenedCells.append(f.size());
                forAll(f, pI)
                    flattenedCells.append(globalPointLabel[f[pI]]);
            }
        }

        OPstream toOtherProc
        (
            Pstream::commsTypes::blocking,
            procBoundaries[patchI].neiProcNo()
        );

        toOtherProc << flattenedCells;
    }

    forAll(procBoundaries, patchI)
    {
        word subsetName = "processor_";
        subsetName += help::scalarToText(procBoundaries[patchI].neiProcNo());
        const label subsetID = mesh_.addCellSubset(subsetName);

        labelList receivedCells;

        IPstream fromOtherProc
        (
            Pstream::commsTypes::blocking,
            procBoundaries[patchI].neiProcNo()
        );

        fromOtherProc >> receivedCells;

        label counter(0);

        // Safety31 nested variable-length processor record:
        //
        //   nFaces,
        //       nFacePoints, globalPoint[0..nFacePoints-1],
        //       ... repeated nFaces times
        //
        // Validate every count before allocation or cursor movement.
        while( counter < receivedCells.size() )
        {
            if( receivedCells.size() - counter < 1 )
            {
                FatalErrorIn
                (
                    "void polyMeshGenModifier::addBufferCells()"
                )
                    << "Malformed buffer-cell stream: "
                    << "missing cell face count at "
                    << counter << " of "
                    << receivedCells.size()
                    << abort(FatalError);
            }

            const label nFaces =
                receivedCells[counter++];

            // Every declared face requires at least one face-size
            // field in the remaining stream.
            if
            (
                nFaces < 0 ||
                nFaces > receivedCells.size() - counter
            )
            {
                FatalErrorIn
                (
                    "void polyMeshGenModifier::addBufferCells()"
                )
                    << "Invalid received cell face count "
                    << nFaces
                    << ": only "
                    << (receivedCells.size() - counter)
                    << " labels remain"
                    << abort(FatalError);
            }

            faceList c(nFaces);

            forAll(c, fI)
            {
                if( receivedCells.size() - counter < 1 )
                {
                    FatalErrorIn
                    (
                        "void polyMeshGenModifier::addBufferCells()"
                    )
                        << "Malformed buffer-cell stream: "
                        << "missing size for face "
                        << fI
                        << " of cell with "
                        << nFaces << " faces"
                        << abort(FatalError);
                }

                const label nFacePoints =
                    receivedCells[counter++];

                if
                (
                    nFacePoints < 0 ||
                    nFacePoints >
                        receivedCells.size() - counter
                )
                {
                    FatalErrorIn
                    (
                        "void polyMeshGenModifier::addBufferCells()"
                    )
                        << "Invalid received face size "
                        << nFacePoints
                        << " for face " << fI
                        << " of cell with " << nFaces
                        << " faces: only "
                        << (receivedCells.size() - counter)
                        << " point labels remain"
                        << abort(FatalError);
                }

                c[fI].setSize(nFacePoints);

                forAll(c[fI], pI)
                {
                    const label gpI =
                        receivedCells[counter++];

                    if( gpI < 0 )
                    {
                        FatalErrorIn
                        (
                            "void polyMeshGenModifier::addBufferCells()"
                        )
                            << "Invalid received global point label "
                            << gpI
                            << " in face " << fI
                            << abort(FatalError);
                    }

                    label localPointI(-1);

                    if( globalToLocal.found(gpI) )
                    {
                        localPointI =
                            globalToLocal[gpI];
                    }
                    else if
                    (
                        globalToLocalReceived.found(gpI)
                    )
                    {
                        // Safe after the found() check above.
                        localPointI =
                            globalToLocalReceived[gpI];
                    }
                    else
                    {
                        FatalErrorIn
                        (
                            "void polyMeshGenModifier::addBufferCells()"
                        )
                            << "Received buffer cell references "
                            << "global point " << gpI
                            << " which was not supplied locally "
                            << "or by the received point exchange"
                            << abort(FatalError);
                    }

                    if
                    (
                        localPointI < 0 ||
                        localPointI >= points.size()
                    )
                    {
                        FatalErrorIn
                        (
                            "void polyMeshGenModifier::addBufferCells()"
                        )
                            << "Resolved invalid local point "
                            << localPointI
                            << " for received global point "
                            << gpI
                            << ", points size="
                            << points.size()
                            << abort(FatalError);
                    }

                    c[fI][pI] = localPointI;
                }
            }

            mesh_.addCellToSubset
            (
                subsetID,
                cells.size()
            );

            addCell(c);
        }
    }

    mesh_.clearOut();

    Info << "Finished adding buffer layers" << endl;
}

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace Foam

// ************************************************************************* //
