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

\*---------------------------------------------------------------------------*/

#include "polyMeshGenAddressing.H"
#include "demandDrivenData.H"
#include "helperFunctions.H"

# ifdef USE_OMP
#include <omp.h>
#endif

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{

// * * * * * * * * * * * * * * * Member Functions  * * * * * * * * * * * * * //

void polyMeshGenAddressing::updateFace(const label faceI)
{
    const pointFieldPMG& p = mesh_.points();
    const faceListPMG& faces = mesh_.faces();
    vectorField& fCtrs = *faceCentresPtr_;
    vectorField& fAreas = *faceAreasPtr_;

    const face& f = faces[faceI];
    const label nPoints = f.size();
    if( nPoints < 3 ) return;

    // Check all points are finite and reasonable before computation.
    // Use GREAT (1e15) not VGREAT (1e37) -- large-but-finite coordinates
    // can still overflow to inf during cross-product/magnitude ops.
    bool anyInfPt = false;
    for(label pI=0;pI<nPoints;++pI)
    {
        const point& pt = p[f[pI]];
        const scalar px = pt.x(), py = pt.y(), pz = pt.z();
        // NaN check: NaN != NaN; overflow check: component-wise, no sqrt
        if( px != px || py != py || pz != pz ||
            px > GREAT || px < -GREAT ||
            py > GREAT || py < -GREAT ||
            pz > GREAT || pz < -GREAT )
            { anyInfPt = true; break; }
    }
    if( anyInfPt )
    {
        fCtrs[faceI] = vector::zero;
        fAreas[faceI] = vector::zero;
        return;
    }

    if (nPoints == 3)
    {
        fCtrs[faceI] = (1.0/3.0)*(p[f[0]] + p[f[1]] + p[f[2]]);
        fAreas[faceI] =
            0.5*((p[f[1]] - p[f[0]])^(p[f[2]] - p[f[0]]));
    }
    else
    {
        vector sumN = vector::zero;
        scalar sumA = 0.0;
        vector sumAc = vector::zero;

        point fCentre = p[f[0]];
        for(label pI=1;pI<nPoints;++pI)
            fCentre += p[f[pI]];
        fCentre /= nPoints;

        for(label pI=0;pI<nPoints;++pI)
        {
            const point& nextPoint = p[f.nextLabel(pI)];
            vector c = p[f[pI]] + nextPoint + fCentre;
            vector n = (nextPoint - p[f[pI]])^(fCentre - p[f[pI]]);
            scalar a = mag(n);
            sumN += n;
            sumA += a;
            sumAc += a*c;
        }

        if( sumA > SMALL )
            fCtrs[faceI] = (1.0/3.0)*sumAc/sumA;
        else
            fCtrs[faceI] = fCentre;
        fAreas[faceI] = 0.5*sumN;
    }
}

void polyMeshGenAddressing::updateCell(const label cellI)
{
    const vectorField& fCtrs = *faceCentresPtr_;
    const vectorField& fAreas = *faceAreasPtr_;
    vectorField& cellCtrs = *cellCentresPtr_;
    scalarField& cellVols = *cellVolumesPtr_;
    const labelList& own = mesh_.owner();
    const cell& c = mesh_.cells()[cellI];

    cellCtrs[cellI] = vector::zero;
    cellVols[cellI] = 0.0;

    //- estimate position of cell centre
    vector cEst(vector::zero);
    label nFiniteFaces = 0;
    forAll(c, fI)
    {
        const vector& fc = fCtrs[c[fI]];
        if( help::isnan(fc) || Foam::mag(fc) > GREAT )
            continue;
        cEst += fc;
        ++nFiniteFaces;
    }
    if( nFiniteFaces == 0 ) return;
    cEst /= nFiniteFaces;

    forAll(c, fI)
    {
        // Skip degenerate faces with non-finite or oversized geometry
        const vector& fa = fAreas[c[fI]];
        const vector& fc = fCtrs[c[fI]];
        if( Foam::mag(fa) > GREAT || help::isnan(fAreas[c[fI]]) ) continue;
        if( Foam::mag(fc) > GREAT || help::isnan(fCtrs[c[fI]]) ) continue;

        if( own[c[fI]] == cellI )
        {
            // Calculate 3*face-pyramid volume
            const scalar pyr3Vol =
                max
                (
                    fAreas[c[fI]] &
                    (
                        fCtrs[c[fI]] -
                        cEst
                    ),
                    VSMALL
                );

            // Calculate face-pyramid centre
            const vector pc =
                (3.0/4.0)*fCtrs[c[fI]] + (1.0/4.0)*cEst;

            // Accumulate volume-weighted face-pyramid centre
            cellCtrs[cellI] += pyr3Vol*pc;

            // Accumulate face-pyramid volume
            cellVols[cellI] += pyr3Vol;
        }
        else
        {
            // Calculate 3*face-pyramid volume
            const scalar pyr3Vol =
                max
                (
                    fAreas[c[fI]] &
                    (
                        cEst - fCtrs[c[fI]]
                    ),
                    VSMALL
                );

            // Calculate face-pyramid centre
            const vector pc =
                (3.0/4.0)*fCtrs[c[fI]] + (1.0/4.0)*cEst;

            // Accumulate volume-weighted face-pyramid centre
            cellCtrs[cellI] += pyr3Vol*pc;

            // Accumulate face-pyramid volume
            cellVols[cellI] += pyr3Vol;
        }
    }

    const scalar cellVolGuard = Foam::max(cellVols[cellI], VSMALL);
    cellCtrs[cellI] /= cellVolGuard;
    cellVols[cellI] = cellVolGuard / 3.0;
}

void polyMeshGenAddressing::updateGeometry
(
    const boolList& changedFace
)
{
    std::vector<label> changed;
    gatherInOrder<label>
    (
        Foam::min(changedFace.size(), mesh_.faces().size()),
        changed,
        [&](const label faceI, std::vector<label>& mine)
        {
            if( changedFace[faceI] )
                mine.push_back(faceI);
        }
    );
    updateGeometry(changed);
}

void polyMeshGenAddressing::updateGeometry
(
    const std::vector<label>& changedFaces
)
{
    //- face centres and face areas, then the centres and volumes of the
    //- cells beside these faces: each written once, from what does not
    //- change meanwhile
    if( faceCentresPtr_ && faceAreasPtr_ )
        eachItem(changedFaces, [&](const label faceI) { updateFace(faceI); });

    if( cellCentresPtr_ && cellVolumesPtr_ && faceCentresPtr_ && faceAreasPtr_ )
    {
        const labelList& own = mesh_.owner();
        const labelList& nei = mesh_.neighbour();
        std::vector<label> cells;
        cellsMet_
        (
            changedFaces.size(),
            mesh_.cells().size(),
            cells,
            [&](const label i, const auto& met)
            {
                const label faceI = changedFaces[i];
                if( faceI < own.size() && own[faceI] >= 0 )
                    met(own[faceI]);
                if( faceI < nei.size() && nei[faceI] >= 0 )
                    met(nei[faceI]);
            }
        );
        eachItem(cells, [&](const label cellI) { updateCell(cellI); }, 1000);
    }
}

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace Foam

// ************************************************************************* //
