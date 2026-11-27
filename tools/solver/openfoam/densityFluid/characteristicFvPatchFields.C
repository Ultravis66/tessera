/*---------------------------------------------------------------------------*\
  Tessera: add-on library for OpenFOAM
  Derived from OpenFOAM's advectiveFvPatchFields,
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
    type characteristic; for p (scalar) and U (vector): see
    characteristicFvPatchField.H.
\*---------------------------------------------------------------------------*/

#include "characteristicFvPatchField.H"
#include "addToRunTimeSelectionTable.H"

namespace Foam
{
    typedef characteristicFvPatchField<scalar> characteristicFvPatchScalarField;
    typedef characteristicFvPatchField<vector> characteristicFvPatchVectorField;

    makeTemplatePatchTypeField(scalar, characteristic);
    makeTemplatePatchTypeField(vector, characteristic);
}
