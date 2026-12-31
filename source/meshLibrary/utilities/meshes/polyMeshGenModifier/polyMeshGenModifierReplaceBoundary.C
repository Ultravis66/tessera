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

#include "scopeTimer.H"
#include "threadBudget.H"
#include "diagnosticLog.H"
#include "polyMeshGenModifier.H"
#include "demandDrivenData.H"
#include "DynList.H"
#include "parallelLists.H"
#include <set>
#include <stdexcept>

// #define DEBUGSearch

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

void polyMeshGenModifier::replaceBoundary
(
    const wordList& patchNames,
    const VRWGraph& boundaryFaces,
    const labelLongList& faceOwners,
    const labelLongList& facePatches,
    const labelLongList* boundaryOrigins
)
{
    scopeTimer timer_("polyMeshGenModifier::replaceBoundary");

    // Producer-issued origins authenticate copied, consistently oriented rows.
    // Preflight the entire descriptor before any topology or subset write.
    if(boundaryOrigins){
        if(Pstream::parRun())throw std::runtime_error("BOUNDARY_SUBSET_ORIGINS_SERIAL_ONLY");
        if(boundaryOrigins->size()!=boundaryFaces.size()||faceOwners.size()!=boundaryFaces.size()||facePatches.size()!=boundaryFaces.size())throw std::runtime_error("BOUNDARY_SUBSET_ORIGIN_SHAPE");
        const label oldStart=mesh_.nInternalFaces();
        const auto& oldFaces=mesh_.faces();const auto& oldOwner=mesh_.owner();
        std::set<label> claimed;
        forAll(*boundaryOrigins,row){
            const label origin=(*boundaryOrigins)[row];
            if(facePatches[row]<0||facePatches[row]>=patchNames.size()||faceOwners[row]<0||faceOwners[row]>=mesh_.cells().size())throw std::runtime_error("BOUNDARY_SUBSET_ORIGIN_DOMAIN");
            if(origin==-1)continue; // no asserted surviving identity; no membership inheritance
            if(origin<oldStart||origin>=oldFaces.size())throw std::runtime_error("BOUNDARY_SUBSET_ORIGIN_RANGE");
            if(!claimed.insert(origin).second)throw std::runtime_error("BOUNDARY_SUBSET_AMBIGUOUS_ORIGIN");
            const auto& original=oldFaces[origin];bool oriented=false;
            if(original.size()==boundaryFaces.sizeOfRow(row))forAll(original,offset){bool same=true;forAll(original,i)if(original[(i+offset)%original.size()]!=boundaryFaces(row,i)){same=false;break;}if(same){oriented=true;break;}}
            if(!oriented||oldOwner[origin]!=faceOwners[row])throw std::runtime_error("BOUNDARY_SUBSET_ORIGIN_ROW_OR_OWNER_MISMATCH");
        }
    }

    const label nIntFaces = mesh_.nInternalFaces();

    faceListPMG& faces = this->facesAccess();
    cellListPMG& cells = this->cellsAccess();

    rawList<label> newFaceLabel(faces.size());
    # ifdef USE_OMP
    # pragma omp parallel for num_threads(listThreads(faces.size())) \
        schedule(static)
    # endif
    for(label faceI = 0; faceI < faces.size(); ++faceI)
        newFaceLabel[faceI] = faceI < nIntFaces ? faceI : label(-1);

    if( Pstream::parRun() )
    {
        //- shift processor faces
        PtrList<processorBoundaryPatch>& procBoundaries =
            mesh_.procBoundaries_;

        label nProcFaces(0);
        forAll(procBoundaries, patchI)
            nProcFaces += procBoundaries[patchI].patchSize();

        const label procStart = nIntFaces + boundaryFaces.size();
        const label shift = procStart - procBoundaries[0].patchStart();

        if( shift > 0 )
        {
            faces.setSize(procStart+nProcFaces);
            forAllReverse(procBoundaries, patchI)
            {
                const label start = procBoundaries[patchI].patchStart();
                const label end = procBoundaries[patchI].patchSize() + start;
                for(label faceI=end-1;faceI>=start;--faceI)
                {
                    faces[faceI+shift].transfer(faces[faceI]);
                    newFaceLabel[faceI] = faceI+shift;
                }

                procBoundaries[patchI].patchStart() += shift;
            }
        }
        else if( shift < 0 )
        {
            forAll(procBoundaries, patchI)
            {
                const label start = procBoundaries[patchI].patchStart();
                const label end = procBoundaries[patchI].patchSize() + start;
                for(label faceI=start;faceI<end;++faceI)
                {
                    faces[faceI+shift].transfer(faces[faceI]);
                    newFaceLabel[faceI] = faceI+shift;
                }

                procBoundaries[patchI].patchStart() += shift;
            }

            faces.setSize(procStart+nProcFaces);
        }
        else
        {
            //- processor faces are not moved
            for(label fI=0;fI<nProcFaces;++fI)
                newFaceLabel[procStart+fI] = procStart+fI;
        }
    }
    else
    {
        faces.setSize(nIntFaces + boundaryFaces.size());
    }

    //- where each boundary face goes: the faces of each patch together, in
    //- the order of the rows. (The rows in pieces: the faces of each patch
    //- counted by piece, and every piece's put after those before it.)
    const label nRows = boundaryFaces.size();
    const label nNewPatches = patchNames.size();
    const label nPieces = listThreads(nRows) > 1 ? 4*listThreads(nRows) : 1;
    const auto rowOfPiece = [&](const label p)
    {
        return label((long long)(nRows)*p/nPieces);
    };
    labelList newPatchStart(nNewPatches);
    labelList newPatchSize(nNewPatches, 0);
    rawList<label> labelOfRow(nRows);
    {
        std::vector<label> next(size_t(nPieces)*nNewPatches, 0);
        # ifdef USE_OMP
        # pragma omp parallel for num_threads(listThreads(nRows)) \
            schedule(static)
        # endif
        for(label p = 0; p < nPieces; ++p)
            for(label row = rowOfPiece(p); row < rowOfPiece(p + 1); ++row)
                ++next[size_t(p)*nNewPatches + facePatches[row]];

        label start = nIntFaces;
        forAll(newPatchStart, patchI)
        {
            newPatchStart[patchI] = start;
            for(label p = 0; p < nPieces; ++p)
            {
                label& n = next[size_t(p)*nNewPatches + patchI];
                const label nHere = n;
                n = start;
                start += nHere;
            }
            newPatchSize[patchI] = start - newPatchStart[patchI];
        }

        # ifdef USE_OMP
        # pragma omp parallel for num_threads(listThreads(nRows)) \
            schedule(static)
        # endif
        for(label p = 0; p < nPieces; ++p)
            for(label row = rowOfPiece(p); row < rowOfPiece(p + 1); ++row)
                labelOfRow[row] = next[size_t(p)*nNewPatches + facePatches[row]]++;
    }

    //- the rows of each cell, in their order
    flatLists<label> rowsOfCell;
    rowsOfCell.make
    (
        cells.size(), nRows,
        [&](const label row, const auto& put) { put(faceOwners[row], row); },
        [](const label a, const label b) { return a < b; }
    );

    //- change cells according to the new face ordering: the faces that stay,
    //- then the new boundary faces
    // (A cell may have more than 255 faces: with retreating layers some do.)
    label maxOriginalFacesInCell = 0;
    label nOriginalCellsAbove255 = 0;

    // (each cell on its own: on several threads; a maximum and a count)
    # ifdef USE_OMP
    # pragma omp parallel for num_threads(threadBudget::requested()) \
        schedule(static, 4096) reduction(max : maxOriginalFacesInCell) \
        reduction(+ : nOriginalCellsAbove255)
    # endif
    for(label cellI = 0; cellI < cells.size(); ++cellI)
    {
        const cell& c = cells[cellI];

        if( c.size() > maxOriginalFacesInCell )
            maxOriginalFacesInCell = c.size();

        if( c.size() > 255 )
            ++nOriginalCellsAbove255;

        const auto rows = rowsOfCell[cellI];
        label nFaces = rows.size();
        forAll(c, fI)
            if( newFaceLabel[c[fI]] != -1 )
                ++nFaces;

        cell newC(nFaces);
        nFaces = 0;
        forAll(c, fI)
            if( newFaceLabel[c[fI]] != -1 )
                newC[nFaces++] = newFaceLabel[c[fI]];
        for(const label row : rows)
            newC[nFaces++] = labelOfRow[row];

        cells[cellI].transfer(newC);
    }

    DiagInfo
        << "CFMITCH V4.7 REPLACEBOUNDARY WIDE COUNTER:"
        << " maxOriginalFaces=" << maxOriginalFacesInCell
        << " cellsAbove255=" << nOriginalCellsAbove255
        << " counterType=label"
        << endl;

    //- store boundary faces
    # ifdef USE_OMP
    # pragma omp parallel for num_threads(listThreads(nRows)) schedule(static)
    # endif
    for(label row = 0; row < nRows; ++row)
    {
        face& f = faces[labelOfRow[row]];
        f.setSize(boundaryFaces.sizeOfRow(row));
        forAllRow(boundaryFaces, row, pI)
            f[pI] = boundaryFaces(row, pI);
    }

    //- the subsets keep the internal faces and those a new row came from
    if( boundaryOrigins )
        forAll(*boundaryOrigins, row)
            if( (*boundaryOrigins)[row] >= 0 )
                newFaceLabel[(*boundaryOrigins)[row]] = labelOfRow[row];

    mesh_.updateFaceSubsets(newFaceLabel);

    PtrList<boundaryPatch>& boundaries = mesh_.boundaries_;
    if( boundaries.size() == patchNames.size() )
    {
        forAll(boundaries, patchI)
        {
            boundaries[patchI].patchName() = patchNames[patchI];
            boundaries[patchI].patchStart() = newPatchStart[patchI];
            boundaries[patchI].patchSize() = newPatchSize[patchI];
        }
    }
    else
    {
        boundaries.clear();
        boundaries.setSize(patchNames.size());
        forAll(boundaries, patchI)
            boundaries.set
            (
                patchI,
                new boundaryPatch
                (
                    patchNames[patchI],
                    "patch",
                    newPatchSize[patchI],
                    newPatchStart[patchI]
                )
            );
    }

    mesh_.clearOut();
    this->clearOut();
}

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace Foam

// ************************************************************************* //
