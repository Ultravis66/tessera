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
    Wall conditions jointOmegaWallFunction and jointEpsilonWallFunction: OpenFOAM's
    omegaWallFunction and epsilonWallFunction for a fluid whose mesh does not match
    that of the solid it touches (non-conformal couples).

    OpenFOAM sets omega (epsilon) in a cell at a wall by the share f of the cell's wall
    area that is wall: f = (wall area after the couples are made)/(area of its wall faces).
    Where two meshes that differ meet in a thin wedge, the couples can give a tiny cell
    several times its own area. f is then above 1, both (1 - f)*omega + f*omegaWall and the
    coefficient f/(1 - f) in the matrix act the wrong way round, and omega grows by the
    same factor in every step until the run ends with a floating point exception. (A water
    block, 618,000 cut cells: 1.4 times per step in one cell; the end came at step 522, with
    temperatures that had looked calm.) Here f is not more than 1; everything else is OpenFOAM's.

    To be given to all walls of the region: OpenFOAM keeps the shares at the first of them.
    With a mesh that moves OpenFOAM works out the shares anew in every step, after this
    correction: there these conditions are the same as OpenFOAM's.
\*---------------------------------------------------------------------------*/

#include "omegaWallFunctionFvPatchScalarField.H"
#include "epsilonWallFunctionFvPatchScalarField.H"
#include "fieldMapper.H"
#include "volFields.H"
#include "addToRunTimeSelectionTable.H"
#include "ofCompat.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

#define makeJointWallFunction(Type, Base, Name)                                \
                                                                               \
class Type                                                                     \
:                                                                              \
    public Base                                                                \
{                                                                              \
public:                                                                        \
                                                                               \
    TypeName(Name);                                                            \
                                                                               \
    Type                                                                       \
    (                                                                          \
        const fvPatch& p,                                                      \
        const DimensionedField<scalar, internalFieldMesh>& iF,                 \
        const dictionary& dict                                                 \
    )                                                                          \
    :                                                                          \
        Base(p, iF, dict)                                                      \
    {}                                                                         \
                                                                               \
    Type                                                                       \
    (                                                                          \
        const Type& pf,                                                        \
        const fvPatch& p,                                                      \
        const DimensionedField<scalar, internalFieldMesh>& iF,                 \
        const fieldMapper& mapper                                              \
    )                                                                          \
    :                                                                          \
        Base(pf, p, iF, mapper)                                                \
    {}                                                                         \
                                                                               \
    Type(const Type&) = delete;                                                \
                                                                               \
    Type                                                                       \
    (                                                                          \
        const Type& pf,                                                        \
        const DimensionedField<scalar, internalFieldMesh>& iF                  \
    )                                                                          \
    :                                                                          \
        Base(pf, iF)                                                           \
    {}                                                                         \
                                                                               \
    virtual tmp<fvPatchScalarField> clone                                      \
    (                                                                          \
        const DimensionedField<scalar, internalFieldMesh>& iF                  \
    ) const                                                                    \
    {                                                                          \
        return tmp<fvPatchScalarField>(new Type(*this, iF));                   \
    }                                                                          \
                                                                               \
    virtual void updateCoeffs()                                                \
    {                                                                          \
        if (updated())                                                         \
        {                                                                      \
            return;                                                            \
        }                                                                      \
                                                                               \
        initMaster();                                                          \
                                                                               \
        if (patch().index() == masterPatchIndex())                             \
        {                                                                      \
            scalarField& f = const_cast<scalarField&>(wallCellFraction());     \
            f = min(f, scalar(1));                                             \
        }                                                                      \
                                                                               \
        Base::updateCoeffs();                                                  \
    }                                                                          \
};                                                                             \
                                                                               \
makePatchTypeField(fvPatchScalarField, Type)


namespace Foam
{
    makeJointWallFunction
    (
        jointOmegaWallFunctionFvPatchScalarField,
        omegaWallFunctionFvPatchScalarField,
        "jointOmegaWallFunction"
    );

    makeJointWallFunction
    (
        jointEpsilonWallFunctionFvPatchScalarField,
        epsilonWallFunctionFvPatchScalarField,
        "jointEpsilonWallFunction"
    );
}


// ************************************************************************* //
