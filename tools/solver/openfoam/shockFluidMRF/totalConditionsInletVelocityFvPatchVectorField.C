/*---------------------------------------------------------------------------*\
  Tessera: add-on library for OpenFOAM
  Derived from OpenFOAM's pressureDirectedInletVelocityFvPatchVectorField,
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

#include "totalConditionsInletVelocityFvPatchVectorField.H"
#include "addToRunTimeSelectionTable.H"
#include "fieldMapper.H"
#include "volFields.H"
#include "surfaceFields.H"

// * * * * * * * * * * * * * * * * Constructors  * * * * * * * * * * * * * * //

Foam::totalConditionsInletVelocityFvPatchVectorField::
totalConditionsInletVelocityFvPatchVectorField
(
    const fvPatch& p,
    const DimensionedField<vector, internalFieldMesh>& iF,
    const dictionary& dict
)
:
    fixedValueFvPatchVectorField(p, iF, dict, false),
    T0_(dict.lookup<scalar>("T0")),
    gamma_(dict.lookupOrDefault<scalar>("gamma", 1.4)),
    relax_(dict.lookupOrDefault<scalar>("relax", 1.0)),
    psiName_(dict.lookupOrDefault<word>("psi", "psi")),
    TName_(dict.lookupOrDefault<word>("T", "T")),
    hasDir_(dict.found("inletDirection")),
    inletDir_()
{
    if (hasDir_)
    {
        inletDir_ = vectorField("inletDirection", dimless, dict, p.size());
        inletDir_ /= max(mag(inletDir_), vSmall);
    }

    fvPatchVectorField::operator=
    (
        vectorField("value", iF.dimensions(), dict, p.size())
    );
}


Foam::totalConditionsInletVelocityFvPatchVectorField::
totalConditionsInletVelocityFvPatchVectorField
(
    const totalConditionsInletVelocityFvPatchVectorField& ptf,
    const fvPatch& p,
    const DimensionedField<vector, internalFieldMesh>& iF,
    const fieldMapper& mapper
)
:
    fixedValueFvPatchVectorField(ptf, p, iF, mapper),
    T0_(ptf.T0_),
    gamma_(ptf.gamma_),
    relax_(ptf.relax_),
    psiName_(ptf.psiName_),
    TName_(ptf.TName_),
    hasDir_(ptf.hasDir_),
    // (a patch can have no faces on a processor: the flag, not the size,
    // says whether a direction is given)
    inletDir_(ptf.hasDir_ ? mapper(ptf.inletDir_) : tmp<vectorField>(new vectorField()))
{}


Foam::totalConditionsInletVelocityFvPatchVectorField::
totalConditionsInletVelocityFvPatchVectorField
(
    const totalConditionsInletVelocityFvPatchVectorField& ptf,
    const DimensionedField<vector, internalFieldMesh>& iF
)
:
    fixedValueFvPatchVectorField(ptf, iF),
    T0_(ptf.T0_),
    gamma_(ptf.gamma_),
    relax_(ptf.relax_),
    psiName_(ptf.psiName_),
    TName_(ptf.TName_),
    hasDir_(ptf.hasDir_),
    inletDir_(ptf.inletDir_)
{}


// * * * * * * * * * * * * * * * Member Functions  * * * * * * * * * * * * * //

void Foam::totalConditionsInletVelocityFvPatchVectorField::map
(
    const fvPatchVectorField& ptf,
    const fieldMapper& mapper
)
{
    fixedValueFvPatchVectorField::map(ptf, mapper);

    const totalConditionsInletVelocityFvPatchVectorField& tiptf =
        refCast<const totalConditionsInletVelocityFvPatchVectorField>(ptf);

    if (hasDir_)
    {
        mapper(inletDir_, tiptf.inletDir_);
    }
}


void Foam::totalConditionsInletVelocityFvPatchVectorField::reset
(
    const fvPatchVectorField& ptf
)
{
    fixedValueFvPatchVectorField::reset(ptf);

    const totalConditionsInletVelocityFvPatchVectorField& tiptf =
        refCast<const totalConditionsInletVelocityFvPatchVectorField>(ptf);

    hasDir_ = tiptf.hasDir_;
    inletDir_.reset(tiptf.inletDir_);
}


void Foam::totalConditionsInletVelocityFvPatchVectorField::updateCoeffs()
{
    if (updated())
    {
        return;
    }

    const fvPatchField<scalar>& psip =
        patch().lookupPatchField<volScalarField, scalar>(psiName_);
    const fvPatchField<scalar>& Tp =
        patch().lookupPatchField<volScalarField, scalar>(TName_);

    const scalarField psic(psip.patchInternalField());
    const scalarField Tc(Tp.patchInternalField());
    const vectorField Uc(patchInternalField());
    const vectorField n(patch().nf());          // out of the domain

    const scalar g1 = gamma_ - 1;
    vectorField Unew(n.size(), Zero);

    forAll(n, i)
    {
        const vector dir = hasDir_ ? inletDir_[i] : vector(-n[i]);
        // the flow enters at this angle to the inward normal
        const scalar cosA = max(-(dir & n[i]), scalar(0.05));

        // speed of sound in the cell, and at the total temperature
        // (perfect gas: psi = 1/(R T))
        const scalar cc = sqrt(gamma_/max(psic[i], vSmall));
        const scalar c0Sqr = gamma_*T0_/max(psic[i]*Tc[i], vSmall);

        // the wave leaving through the inlet: u_n + 2c/(gamma - 1)
        const scalar J = (Uc[i] & n[i]) + 2*cc/g1;

        // total enthalpy  c^2/(g-1) + q^2/2 = c0^2/(g-1)  with the speed
        // q = (2c/(g-1) - J)/cosA : a quadratic for the speed of sound c
        const scalar A = 1/g1 + 2/(sqr(g1)*sqr(cosA));
        const scalar B = -2*J/(g1*sqr(cosA));
        const scalar C = sqr(J)/(2*sqr(cosA)) - c0Sqr/g1;
        const scalar disc = max(sqr(B) - 4*A*C, scalar(0));
        const scalar cb = (-B + sqrt(disc))/(2*A);

        scalar q = (2*cb/g1 - J)/cosA;
        // subsonic inflow only: none out, and no faster than sound
        q = min(max(q, scalar(0)), 0.99*sqrt(2*c0Sqr/(gamma_ + 1)));

        Unew[i] = q*dir;
    }

    const vectorField& Uold = *this;
    operator==(Uold + relax_*(Unew - Uold));

    fixedValueFvPatchVectorField::updateCoeffs();
}


void Foam::totalConditionsInletVelocityFvPatchVectorField::write
(
    Ostream& os
) const
{
    fvPatchVectorField::write(os);
    writeEntry(os, "T0", T0_);
    writeEntry(os, "gamma", gamma_);
    writeEntryIfDifferent<scalar>(os, "relax", 1.0, relax_);
    writeEntryIfDifferent<word>(os, "psi", "psi", psiName_);
    writeEntryIfDifferent<word>(os, "T", "T", TName_);
    if (hasDir_)
    {
        writeEntry(os, "inletDirection", inletDir_);
    }
    writeEntry(os, "value", *this);
}


// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{
    makePatchTypeField
    (
        fvPatchVectorField,
        totalConditionsInletVelocityFvPatchVectorField
    );
}
