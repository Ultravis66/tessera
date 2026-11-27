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

#include "decomposeCells.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{

decomposeCells::decomposeCells(polyMeshGen& mesh)
:
    mesh_(mesh),
    patchNames_(mesh.boundaries().size()),
    patchTypes_(mesh.boundaries().size()),
    newBoundaryFaces_(),
    newBoundaryPatches_(),
    facesOfNewCells_()
{
    const PtrList<boundaryPatch>& boundaries = mesh_.boundaries();
    forAll(boundaries, patchI)
    {
        patchNames_[patchI] = boundaries[patchI].patchName();
        patchTypes_[patchI] = boundaries[patchI].patchType();
    }
}

//- Destructor
decomposeCells::~decomposeCells()
{}

bool decomposeCells::stageExplicitPyramids
(
    const boolList& selected,
    VRWGraphList& children,
    labelList& childParents,
    labelList& childBaseFaces,
    labelList& apexLabels,
    label& refusedCell
)
{
    if (selected.size() != mesh_.cells().size())
        FatalErrorInFunction << "Explicit mask size mismatch" << abort(FatalError);
    refusedCell = -1;
    // Every gate runs before the first new point. Parameters and guards are
    // exactly those used by the existing repair path.
    forAll(selected, c)
    {
        if (!selected[c]) continue;
        point apex(point::zero);
        scalar margin = -GREAT, minimum = GREAT;
        if (!findValidPyramidApex(c, apex, margin)
         || !exactPyramidChildrenPositive(c, apex, minimum))
        { refusedCell = c; return false; }
    }
    facesOfNewCells_.clear();
    childParents.clear(); childBaseFaces.clear();
    apexLabels.setSize(selected.size()); apexLabels = -1;
    forAll(selected, c)
    {
        if (!selected[c]) continue;
        const label first = facesOfNewCells_.size();
        apexLabels[c] = mesh_.points().size();
        decomposeCellIntoPyramids(c);
        if (mesh_.points().size() != apexLabels[c] + 1
         || facesOfNewCells_.size() - first != mesh_.cells()[c].size())
            FatalErrorInFunction << "Explicit emitter receipt mismatch" << abort(FatalError);
        forAll(mesh_.cells()[c], j)
        {
            childParents.append(c);
            childBaseFaces.append(mesh_.cells()[c][j]);
        }
    }
    children = facesOfNewCells_;
    facesOfNewCells_.clear();
    return true;
}

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * *//

} // End namespace Foam

// ************************************************************************* //
