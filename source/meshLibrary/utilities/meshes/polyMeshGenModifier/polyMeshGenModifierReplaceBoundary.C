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
#include "diagnosticLog.H"
#include "polyMeshGenModifier.H"
#include "demandDrivenData.H"
#include "DynList.H"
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

    labelLongList newFaceLabel(faces.size(), -1);
    for(label faceI=0;faceI<nIntFaces;++faceI)
        newFaceLabel[faceI] = faceI;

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

    //- change cells according to the new face ordering
    //
    // CFMitch V4.7:
    // direction is an 8-bit counter and silently wraps after 255.
    // Variable-layer retreat can legitimately create retained polyhedral
    // cells with more than 255 faces.  Use label so boundary replacement
    // cannot truncate those cells modulo 256.
    List<label> nFacesInCell(cells.size(), label(0));

    label maxOriginalFacesInCell = 0;
    label nOriginalCellsAbove255 = 0;

    forAll(cells, cellI)
    {
        const cell& c = cells[cellI];

        if( c.size() > maxOriginalFacesInCell )
            maxOriginalFacesInCell = c.size();

        if( c.size() > 255 )
            ++nOriginalCellsAbove255;

        cell newC(c.size());
        forAll(c, fI)
        {
            if( newFaceLabel[c[fI]] != -1 )
                newC[nFacesInCell[cellI]++] = newFaceLabel[c[fI]];
        }

        cells[cellI].transfer(newC);
    }

    DiagInfo
        << "CFMITCH V4.7 REPLACEBOUNDARY WIDE COUNTER:"
        << " maxOriginalFaces=" << maxOriginalFacesInCell
        << " cellsAbove255=" << nOriginalCellsAbove255
        << " counterType=label"
        << endl;

    // Keep the cell-filter map unchanged: original boundary rows must still
    // be removed from each cell before the supplied rows are appended.
    labelLongList subsetFaceLabels(newFaceLabel);
    newFaceLabel.setSize(0);

    //- store boundary faces
    labelList newPatchStart(patchNames.size());
    labelList newPatchSize(patchNames.size(), 0);
    forAll(facePatches, bfI)
        ++newPatchSize[facePatches[bfI]];

    newPatchStart[0] = nIntFaces;
    for(label i=1;i<newPatchSize.size();++i)
        newPatchStart[i] = newPatchStart[i-1] + newPatchSize[i-1];

    //- store boundary faces
    newPatchSize = 0;
    forAll(boundaryFaces, faceI)
    {
        const label fPatch = facePatches[faceI];
        const label fOwn = faceOwners[faceI];

        const label fLabel = newPatchStart[fPatch] + newPatchSize[fPatch]++;
        if(boundaryOrigins&&(*boundaryOrigins)[faceI]>=0)subsetFaceLabels[(*boundaryOrigins)[faceI]]=fLabel;

        cells[fOwn].newElmt(nFacesInCell[fOwn]++) = fLabel;
        faces[fLabel].setSize(boundaryFaces.sizeOfRow(faceI));
        forAllRow(boundaryFaces, faceI, pI)
            faces[fLabel][pI] = boundaryFaces(faceI, pI);
    }

    mesh_.updateFaceSubsets(subsetFaceLabels);

    forAll(cells, cellI)
        cells[cellI].setSize(nFacesInCell[cellI]);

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
