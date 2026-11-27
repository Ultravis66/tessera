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

#include "MRFstationaryWallFvPatchVectorField.H"
#include "volFields.H"
#include "addToRunTimeSelectionTable.H"

void Foam::MRFstationaryWallFvPatchVectorField::updateCoeffs()
{
    if (updated())
    {
        return;
    }

    // the frame velocity at the faces ...
    fvPatchField<vector>::operator=(Zero);
    makeAbsolute(*this);

    // ... and of it only the part normal to each face
    const vectorField n(patch().nf());
    vectorField& U = *this;
    forAll(U, i)
    {
        U[i] = (U[i] & n[i])*n[i];
    }

    fixedValueFvPatchVectorField::updateCoeffs();
}

namespace Foam
{
    makePatchTypeField
    (
        fvPatchVectorField,
        MRFstationaryWallFvPatchVectorField
    );
}
