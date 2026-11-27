/*---------------------------------------------------------------------------*\
  Tessera: add-on library for OpenFOAM
  Derived from OpenFOAM's MRFnoSlipFvPatchVectorField,
      Copyright (C) The OpenFOAM Foundation
  Modifications Copyright (C) 2026 Mitchell Stolk
  SPDX-License-Identifier: GPL-3.0-or-later
-------------------------------------------------------------------------------
License
    This file is part of Tessera. It is a modified version of a file of
    OpenFOAM, which is free software under the same licence.

    This file is free software: you can redistribute it and/or modify it
    under the terms of the GNU General Public License as published by
    the Free Software Foundation, either version 3 of the License, or
    (at your option) any later version.

    This file is distributed in the hope that it will be useful, but
    WITHOUT ANY WARRANTY; without even the implied warranty of
    MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the GNU
    General Public License for more details.

    You should have received a copy of the GNU General Public License
    along with this file.  If not, see <http://www.gnu.org/licenses/>.
\*---------------------------------------------------------------------------*/

/*---------------------------------------------------------------------------*\
    MRFstationaryWall: a wall that stands still inside a rotating frame (MRF)
    with exactly no flow through it.

    A stationary wall in an MRF zone must be a surface of revolution; the
    facets of a mesh are not one exactly, and with velocity zero the solver
    sees a small flow through every face that is not (3 % of the mass flow
    through the Rotor37 shroud on a coarse mesh). This condition gives each
    face the part of the frame velocity normal to it: no relative flow through
    the face, no velocity along it.

        shroud { type MRFstationaryWall; libs ("librotatingFrameWork.so"); }
\*---------------------------------------------------------------------------*/
#ifndef MRFstationaryWallFvPatchVectorField_H
#define MRFstationaryWallFvPatchVectorField_H

#include "ofCompat.H"
#include "MRFnoSlipFvPatchVectorField.H"

namespace Foam
{

class MRFstationaryWallFvPatchVectorField
:
    public MRFnoSlipFvPatchVectorField
{
public:

    TypeName("MRFstationaryWall");

    MRFstationaryWallFvPatchVectorField
    (
        const fvPatch& p,
        const DimensionedField<vector, internalFieldMesh>& iF,
        const dictionary& dict
    )
    :
        MRFnoSlipFvPatchVectorField(p, iF, dict)
    {}

    MRFstationaryWallFvPatchVectorField
    (
        const MRFstationaryWallFvPatchVectorField& pvf,
        const fvPatch& p,
        const DimensionedField<vector, internalFieldMesh>& iF,
        const fieldMapper& mapper
    )
    :
        MRFnoSlipFvPatchVectorField(pvf, p, iF, mapper)
    {}

    MRFstationaryWallFvPatchVectorField
    (
        const MRFstationaryWallFvPatchVectorField& pvf,
        const DimensionedField<vector, internalFieldMesh>& iF
    )
    :
        MRFnoSlipFvPatchVectorField(pvf, iF)
    {}

    virtual tmp<fvPatchVectorField> clone
    (
        const DimensionedField<vector, internalFieldMesh>& iF
    ) const
    {
        return tmp<fvPatchVectorField>
        (
            new MRFstationaryWallFvPatchVectorField(*this, iF)
        );
    }

    virtual void updateCoeffs();
};

}

#endif
