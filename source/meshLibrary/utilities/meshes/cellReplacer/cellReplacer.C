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
    cellReplacer: see cellReplacer.H
\*---------------------------------------------------------------------------*/

#include "cellReplacer.H"
#include "threadBudget.H"
#include "polyMeshGenModifier.H"
#include "polyMeshGenAddressing.H"
#include "VRWGraph.H"

namespace Foam
{

label cellReplacer::replace
(
    const boolList& removeCell,
    const LongList<faceList>& newCells,
    const std::map<label, faceList>& boundarySplit
)
{
    // Boundary before the change, with split faces replaced
    const PtrList<boundaryPatch>& patches = mesh_.boundaries();
    wordList patchNames(patches.size()), patchTypes(patches.size());
    forAll(patches, patchI)
    {
        patchNames[patchI] = patches[patchI].patchName();
        patchTypes[patchI] = patches[patchI].patchType();
    }

    VRWGraph bFaces;
    labelLongList bPatches;
    {
        const faceListPMG& faces = mesh_.faces();
        forAll(patches, patchI)
        {
            const label start = patches[patchI].patchStart();
            const label end = start + patches[patchI].patchSize();
            for(label faceI = start; faceI < end; ++faceI)
            {
                const auto it = boundarySplit.find(faceI);
                if( it == boundarySplit.end() )
                {
                    bFaces.appendList(faces[faceI]);
                    bPatches.append(patchI);
                }
                else
                {
                    forAll(it->second, i)
                    {
                        bFaces.appendList(it->second[i]);
                        bPatches.append(patchI);
                    }
                }
            }
        }
    }

    polyMeshGenModifier modifier(mesh_);
    modifier.removeCells(removeCell, false);
    const label firstNewCell = mesh_.cells().size();
    modifier.addCells(newCells);
    modifier.reorderBoundaryFaces();
    mesh_.clearAddressingData();

    // Owner of each boundary face, found by its points
    labelLongList bOwners(bFaces.size(), -1);
    {
        const faceListPMG& faces = mesh_.faces();
        const labelList& owner = mesh_.owner();
        const labelList& neighbour = mesh_.neighbour();
        const VRWGraph& pointFaces = mesh_.addressingData().pointFaces();
        // (each face on its own, on several threads; a face not found
        // stops the run below, the first one in order as before)
        # ifdef USE_OMP
        # pragma omp parallel for num_threads(threadBudget::requested()) schedule(static, 1024)
        # endif
        for(label bfI = 0; bfI < bFaces.size(); ++bfI)
        {
            face bf(bFaces.sizeOfRow(bfI));
            forAll(bf, i)
                bf[i] = bFaces(bfI, i);
            forAllRow(pointFaces, bf[0], pfI)
            {
                const label faceI = pointFaces(bf[0], pfI);
                if( neighbour[faceI] >= 0 )
                    continue;
                // Where a part has no thickness two wall faces have the same
                // points, back to back: they are told apart by their
                // direction (else one cell gets both, the other is open)
                const int same = face::compare(faces[faceI], bf);
                if( same > 0 || (same < 0 && bOwners[bfI] < 0) )
                    bOwners[bfI] = owner[faceI];
                if( same > 0 )
                    break;
            }
        }
        forAll(bFaces, bfI)
        {
            if( bOwners[bfI] < 0 )
            {
                face bf(bFaces.sizeOfRow(bfI));
                forAll(bf, i)
                    bf[i] = bFaces(bfI, i);
                FatalErrorInFunction
                    << "Boundary face " << bf << " not found after replacing cells"
                    << exit(FatalError);
            }
        }
    }

    modifier.replaceBoundary(patchNames, bFaces, bOwners, bPatches);
    PtrList<boundaryPatch>& bnd = modifier.boundariesAccess();
    forAll(bnd, patchI)
        bnd[patchI].patchType() = patchTypes[patchI];
    modifier.clearAll();

    return firstNewCell;
}

} // End namespace Foam
