/*---------------------------------------------------------------------------*\
  Tessera: add-on library for OpenFOAM
  Derived from OpenFOAM's angularOscillatingVelocityPointPatchVectorField,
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
    prescribedBodyVelocity: see the header
\*---------------------------------------------------------------------------*/
#include "prescribedBodyVelocityPointPatchVectorField.H"
#include "pointPatchFields.H"
#include "addToRunTimeSelectionTable.H"
#include "Time.H"
#include "polyMesh.H"
#include "mathematicalConstants.H"

namespace Foam
{

scalar prescribedBodyVelocityPointPatchVectorField::angle(const scalar t) const
{
    return
        omega_*t
      + amplitude_*sin(constant::mathematical::twoPi*frequency_*t);
}


vector prescribedBodyVelocityPointPatchVectorField::travel(const scalar t) const
{
    return
        velocity_*t
      + travelAmplitude_
       *sin(constant::mathematical::twoPi*travelFrequency_*t);
}


prescribedBodyVelocityPointPatchVectorField::
prescribedBodyVelocityPointPatchVectorField
(
    const pointPatch& p,
    const DimensionedField<vector, pointMesh>& iF,
    const dictionary& dict
)
:
    fixedValuePointPatchVectorField(p, iF, dict),
    origin_(dict.lookup("origin")),
    axis_(dict.lookup("axis")),
    omega_(dict.lookupOrDefault<scalar>("omega", 0)),
    amplitude_(dict.lookupOrDefault<scalar>("amplitude", 0)),
    frequency_(dict.lookupOrDefault<scalar>("frequency", 0)),
    velocity_(dict.lookupOrDefault<vector>("velocity", vector::zero)),
    travelAmplitude_
    (
        dict.lookupOrDefault<vector>("travelAmplitude", vector::zero)
    ),
    travelFrequency_(dict.lookupOrDefault<scalar>("travelFrequency", 0))
{
    if (mag(axis_) < small)
    {
        FatalIOErrorInFunction(dict)
            << "the axis has no length" << exit(FatalIOError);
    }
    axis_ /= mag(axis_);

    if (!dict.found("value"))
    {
        updateCoeffs();
    }
}


prescribedBodyVelocityPointPatchVectorField::
prescribedBodyVelocityPointPatchVectorField
(
    const prescribedBodyVelocityPointPatchVectorField& ptf,
    const pointPatch& p,
    const DimensionedField<vector, pointMesh>& iF,
    const fieldMapper& mapper
)
:
    fixedValuePointPatchVectorField(ptf, p, iF, mapper),
    origin_(ptf.origin_),
    axis_(ptf.axis_),
    omega_(ptf.omega_),
    amplitude_(ptf.amplitude_),
    frequency_(ptf.frequency_),
    velocity_(ptf.velocity_),
    travelAmplitude_(ptf.travelAmplitude_),
    travelFrequency_(ptf.travelFrequency_)
{}


prescribedBodyVelocityPointPatchVectorField::
prescribedBodyVelocityPointPatchVectorField
(
    const prescribedBodyVelocityPointPatchVectorField& ptf,
    const DimensionedField<vector, pointMesh>& iF
)
:
    fixedValuePointPatchVectorField(ptf, iF),
    origin_(ptf.origin_),
    axis_(ptf.axis_),
    omega_(ptf.omega_),
    amplitude_(ptf.amplitude_),
    frequency_(ptf.frequency_),
    velocity_(ptf.velocity_),
    travelAmplitude_(ptf.travelAmplitude_),
    travelFrequency_(ptf.travelFrequency_)
{}


void prescribedBodyVelocityPointPatchVectorField::updateCoeffs()
{
    if (this->updated())
    {
        return;
    }

    const polyMesh& mesh = this->internalField().mesh()();
    const Time& time = mesh.time();

    // The step from the old time, where the points are, to the new one
    const scalar t1 = time.value();
    const scalar dt = time.deltaTValue();
    const scalar t0 = t1 - dt;

    const scalar dTheta = angle(t1) - angle(t0);
    const vector dTravel = travel(t1) - travel(t0);
    const point o0 = origin_ + travel(t0);

    // each point turned by dTheta about the axis through o0, and carried
    // on by dTravel: (new place - old place)/dt
    const vectorField r(this->patch().localPoints() - o0);

    vectorField::operator=
    (
        (
            r*(cos(dTheta) - 1)
          + (axis_ ^ r)*sin(dTheta)
          + (axis_ & r)*(1 - cos(dTheta))*axis_
          + dTravel
        )/dt
    );

    fixedValuePointPatchVectorField::updateCoeffs();
}


void prescribedBodyVelocityPointPatchVectorField::write(Ostream& os) const
{
    pointPatchVectorField::write(os);
    writeEntry(os, "origin", origin_);
    writeEntry(os, "axis", axis_);
    writeEntry(os, "omega", omega_);
    writeEntry(os, "amplitude", amplitude_);
    writeEntry(os, "frequency", frequency_);
    writeEntry(os, "velocity", velocity_);
    writeEntry(os, "travelAmplitude", travelAmplitude_);
    writeEntry(os, "travelFrequency", travelFrequency_);
    writeEntry(os, "value", *this);
}


makePointPatchTypeField
(
    pointPatchVectorField,
    prescribedBodyVelocityPointPatchVectorField
);

} // End namespace Foam
