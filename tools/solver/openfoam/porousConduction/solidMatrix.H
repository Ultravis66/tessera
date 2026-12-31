/*---------------------------------------------------------------------------*\
  Tessera: add-on library for OpenFOAM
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
Class
    Foam::solidMatrix

Description
    The heat that the solid of a porous zone conducts (the fins of a heat sink,
    the grains of a packed bed), for a fluid and a solid that have one
    temperature between them.

    Each zone has a conductivity of its solid as it acts on the zone as a
    whole (that of the solid times its share, for straight fins along them), as
    a symmetric tensor xx xy xz yy yz zz in W/m/K. It comes on top of what the
    fluid conducts. In constant/thermophysicalTransport:

        laminar { model porousFourier; }          // or RAS { model porousEddyDiffusivity; }
        solidMatrix
        {
            fins { cellZone fins; kappa (200 0 0 10 0 200); }
        }

    The solid ends where the zone ends. In a cell the solid and the fluid act
    side by side, over a face the two cells act in series: a face at the edge
    of the zone gets fluid and solid on one half of the way, fluid alone on
    the other. At a wall the solid touches it: the wall gets the conductivity
    across it, so heat passes to a solid region through fluid and matrix.

    A conductivity whose axes stand askew to a face gives a part of the flux
    along it; that part is added explicitly inside the mesh and left out at
    walls (there it vanishes with the cell size).

    The heat stored in the solid is not modelled: meant for steady runs, and
    for changes slow against the time the solid takes to follow.
\*---------------------------------------------------------------------------*/

#ifndef solidMatrix_H
#define solidMatrix_H

#include "fvMesh.H"
#include "volFields.H"
#include "surfaceFields.H"
#include "fvMatrices.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{

class solidMatrix
{
    // Private Data

        const fvMesh& mesh_;

        //- The entry solidMatrix
        const dictionary dict_;

        //- Conductivity across each face on its owner's side
        mutable autoPtr<surfaceScalarField> kappaO_;

        //- And on its neighbour's side
        mutable autoPtr<surfaceScalarField> kappaN_;

        //- The rest, which carries heat along the face, if any [W/m/K]
        mutable autoPtr<surfaceVectorField> kappaT_;

        //- The heat along the faces in the iteration before (steady runs)
        mutable autoPtr<surfaceScalarField> along_;


    // Private Member Functions

        void make() const;

        void update() const;

        //- What the solid adds across each face to the conductivity of the fluid
        tmp<surfaceScalarField> across(const volScalarField& kappaFluid) const;


public:

    solidMatrix(const fvMesh& mesh, const dictionary& dict);

    solidMatrix(const solidMatrix&) = delete;

    void operator=(const solidMatrix&) = delete;

    //- Conductivity across the faces of a patch [W/m/K]
    tmp<scalarField> kappa(const label patchi) const;

    //- The heat flux the solid carries [W/m^2]
    tmp<surfaceScalarField> q
    (
        const volScalarField& kappaFluid,
        const volScalarField& T
    ) const;

    //- Its divergence, as a correction in the energy he to the flux by T
    tmp<fvScalarMatrix> divq
    (
        const volScalarField& kappaFluid,
        const volScalarField& T,
        const volScalarField& Cpv,
        const volScalarField& he
    ) const;
};

} // End namespace Foam

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

#endif

// ************************************************************************* //
