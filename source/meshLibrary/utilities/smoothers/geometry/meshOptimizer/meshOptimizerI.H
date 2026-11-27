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

#include "meshOptimizer.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

template<class labelListType>
inline void meshOptimizer::lockCells(const labelListType& l)
{
    boolList lockedFace(mesh_.faces().size(), false);
    const cellListPMG& cells = mesh_.cells();

    // CFMitch CodeAudit Safety8:
    // Caller-supplied cell labels must be validated before indexing.
    forAll(l, lcI)
    {
        const label cellI = l[lcI];

        if( cellI < 0 || cellI >= label(cells.size()) )
        {
            FatalErrorIn
            (
                "meshOptimizer::lockCells(const labelListType&)"
            )
                << "Invalid cell label " << cellI
                << " at input position " << lcI
                << "; valid range is [0, "
                << cells.size() << ')'
                << exit(FatalError);
        }

        const cell& c = cells[cellI];

        forAll(c, fI)
            lockedFace[c[fI]] = true;
    }

    if( Pstream::parRun() )
    {
        const PtrList<processorBoundaryPatch>& procBoundaries =
            mesh_.procBoundaries();

        forAll(procBoundaries, patchI)
        {
            labelLongList dataToSend;

            const label start = procBoundaries[patchI].patchStart();
            const label end = start+procBoundaries[patchI].patchSize();

            for(label faceI=start;faceI<end;++faceI)
                if( lockedFace[faceI] )
                    dataToSend.append(faceI-start);

            OPstream toOtherProc
            (
                Pstream::commsTypes::blocking,
                procBoundaries[patchI].neiProcNo(),
                dataToSend.byteSize()
            );

            toOtherProc << dataToSend;
        }

        forAll(procBoundaries, patchI)
        {
            const label start = procBoundaries[patchI].patchStart();

            IPstream fromOtherProc
            (
                Pstream::commsTypes::blocking,
                procBoundaries[patchI].neiProcNo()
            );

            labelList receivedData;
            fromOtherProc >> receivedData;

            forAll(receivedData, i)
            {
                const label fIdx = receivedData[i];
                const label patchSize =
                    procBoundaries[patchI].patchSize();

                if( fIdx < 0 || fIdx >= patchSize )
                {
                    FatalErrorIn
                    (
                        "meshOptimizer::lockCells(const labelListType&)"
                    )
                        << "Received invalid processor-patch face index "
                        << fIdx << " on patch " << patchI
                        << "; patchSize=" << patchSize
                        << exit(FatalError);
                }

                lockedFace[start+fIdx] = true;
            }
        }
    }

    //- Finally, mark locked points and faces
    const faceListPMG& faces = mesh_.faces();
    forAll(lockedFace, faceI)
    {
        if( lockedFace[faceI] )
        {
            lockedFaces_.append(faceI);

            const face& f = faces[faceI];

            forAll(f, pI)
                vertexLocation_[f[pI]] |= LOCKED;
        }
    }

    # ifdef DEBUGSmoothing
    const label lockedFacesI = mesh_.addFaceSubset("lockedFaces");
    forAll(lockedFaces_, lfI)
        mesh_.addFaceToSubset(lockedFacesI, lockedFaces_[lfI]);

    const label lockPointsI = mesh_.addPointSubset("lockedPoints");
    forAll(vertexLocation_, pointI)
        if( vertexLocation_[pointI] & LOCKED )
            mesh_.addPointToSubset(lockPointsI, pointI);
    # endif
}

template<class labelListType>
inline void meshOptimizer::lockFaces(const labelListType& lf)
{
    boolList lockedFace(mesh_.faces().size(), false);

    // CFMitch CodeAudit Safety7:
    // Caller-supplied topology labels must be validated before indexing.
    forAll(lf, lfI)
    {
        const label faceI = lf[lfI];

        if( faceI < 0 || faceI >= label(lockedFace.size()) )
        {
            FatalErrorIn
            (
                "meshOptimizer::lockFaces(const labelListType&)"
            )
                << "Invalid face label " << faceI
                << " at input position " << lfI
                << "; valid range is [0, "
                << lockedFace.size() << ')'
                << exit(FatalError);
        }

        lockedFace[faceI] = true;
    }

    if( Pstream::parRun() )
    {
        const PtrList<processorBoundaryPatch>& procBoundaries =
            mesh_.procBoundaries();

        forAll(procBoundaries, patchI)
        {
            labelLongList dataToSend;

            const label start = procBoundaries[patchI].patchStart();
            const label end = start+procBoundaries[patchI].patchSize();

            for(label faceI=start;faceI<end;++faceI)
                if( lockedFace[faceI] )
                    dataToSend.append(faceI-start);

            OPstream toOtherProc
            (
                Pstream::commsTypes::blocking,
                procBoundaries[patchI].neiProcNo(),
                dataToSend.byteSize()
            );

            toOtherProc << dataToSend;
        }

        forAll(procBoundaries, patchI)
        {
            const label start = procBoundaries[patchI].patchStart();

            IPstream fromOtherProc
            (
                Pstream::commsTypes::blocking,
                procBoundaries[patchI].neiProcNo()
            );

            labelList receivedData;
            fromOtherProc >> receivedData;

            forAll(receivedData, i)
            {
                const label fIdx = receivedData[i];
                const label patchSize =
                    procBoundaries[patchI].patchSize();

                if( fIdx < 0 || fIdx >= patchSize )
                {
                    FatalErrorIn
                    (
                        "meshOptimizer::lockFaces(const labelListType&)"
                    )
                        << "Received invalid processor-patch face index "
                        << fIdx << " on patch " << patchI
                        << "; patchSize=" << patchSize
                        << exit(FatalError);
                }

                lockedFace[start+fIdx] = true;
            }
        }
    }

    //- Finally, mark locked points and faces
    const faceListPMG& faces = mesh_.faces();
    forAll(lockedFace, faceI)
    {
        if( lockedFace[faceI] )
        {
            lockedFaces_.append(faceI);

            const face& f = faces[faceI];

            forAll(f, pI)
                vertexLocation_[f[pI]] |= LOCKED;
        }
    }

    # ifdef DEBUGSmoothing
    const label lockedFacesI = mesh_.addFaceSubset("lockedFaces");
    forAll(lockedFaces_, lfI)
        mesh_.addFaceToSubset(lockedFacesI, lockedFaces_[lfI]);

    const label lockPointsI = mesh_.addPointSubset("lockedPoints");
    forAll(vertexLocation_, pointI)
        if( vertexLocation_[pointI] & LOCKED )
            mesh_.addPointToSubset(lockPointsI, pointI);
    # endif
}

template<class labelListType>
inline void meshOptimizer::lockPoints(const labelListType& lp)
{
    // CFMitch CodeAudit Safety7:
    // A stale point label must fail closed instead of becoming an
    // out-of-bounds vertexLocation_ write.
    forAll(lp, lpI)
    {
        const label pointI = lp[lpI];

        if
        (
            pointI < 0
         || pointI >= label(vertexLocation_.size())
        )
        {
            FatalErrorIn
            (
                "meshOptimizer::lockPoints(const labelListType&)"
            )
                << "Invalid point label " << pointI
                << " at input position " << lpI
                << "; valid range is [0, "
                << vertexLocation_.size() << ')'
                << exit(FatalError);
        }

        vertexLocation_[pointI] |= LOCKED;
    }

    if( Pstream::parRun() )
    {
        const PtrList<processorBoundaryPatch>& procBoundaries =
            mesh_.procBoundaries();
        const faceListPMG& faces = mesh_.faces();

        forAll(procBoundaries, patchI)
        {
            labelLongList dataToSend;

            const label start = procBoundaries[patchI].patchStart();
            const label end = start+procBoundaries[patchI].patchSize();

            for(label faceI=start;faceI<end;++faceI)
            {
                const face& f = faces[faceI];

                forAll(f, pI)
                {
                    if( vertexLocation_[f[pI]] & LOCKED )
                    {
                        // send the face label and the location in the face
                        dataToSend.append(faceI-start);
                        dataToSend.append((f.size()-pI)%f.size());
                    }
                }
            }

            OPstream toOtherProc
            (
                Pstream::commsTypes::blocking,
                procBoundaries[patchI].neiProcNo(),
                dataToSend.byteSize()
            );

            toOtherProc << dataToSend;
        }

        forAll(procBoundaries, patchI)
        {
            const label start = procBoundaries[patchI].patchStart();

            IPstream fromOtherProc
            (
                Pstream::commsTypes::blocking,
                procBoundaries[patchI].neiProcNo()
            );

            labelList receivedData;
            fromOtherProc >> receivedData;

            if( receivedData.size() % 2 )
            {
                FatalErrorIn
                (
                    "meshOptimizer::lockPoints(const labelListType&)"
                )
                    << "Received malformed processor lock payload on patch "
                    << patchI
                    << ": expected face/point pairs but received "
                    << receivedData.size() << " labels"
                    << exit(FatalError);
            }

            label counter(0);
            while( counter < receivedData.size() )
            {
                const label fIdx = receivedData[counter++];
                const label pIdx = receivedData[counter++];
                const label patchSize =
                    procBoundaries[patchI].patchSize();

                if( fIdx < 0 || fIdx >= patchSize )
                {
                    FatalErrorIn
                    (
                        "meshOptimizer::lockPoints(const labelListType&)"
                    )
                        << "Received invalid processor-patch face index "
                        << fIdx << " on patch " << patchI
                        << "; patchSize=" << patchSize
                        << exit(FatalError);
                }

                const face& f = faces[start+fIdx];

                if( pIdx < 0 || pIdx >= label(f.size()) )
                {
                    FatalErrorIn
                    (
                        "meshOptimizer::lockPoints(const labelListType&)"
                    )
                        << "Received invalid point position " << pIdx
                        << " for processor face " << fIdx
                        << " on patch " << patchI
                        << "; faceSize=" << f.size()
                        << exit(FatalError);
                }

                const label pointI = f[pIdx];

                if
                (
                    pointI < 0
                 || pointI >= label(vertexLocation_.size())
                )
                {
                    FatalErrorIn
                    (
                        "meshOptimizer::lockPoints(const labelListType&)"
                    )
                        << "Processor face references invalid mesh point "
                        << pointI
                        << "; nPoints=" << vertexLocation_.size()
                        << exit(FatalError);
                }

                vertexLocation_[pointI] |= LOCKED;
            }
        }
    }

    # ifdef DEBUGSmoothing
    const label lockPointsI = mesh_.addPointSubset("lockedPoints");
    forAll(vertexLocation_, pointI)
        if( vertexLocation_[pointI] & LOCKED )
            mesh_.addPointToSubset(lockPointsI, pointI);
    # endif
}

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace Foam

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //
