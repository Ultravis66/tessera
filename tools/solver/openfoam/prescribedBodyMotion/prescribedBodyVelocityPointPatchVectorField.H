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
    prescribedBodyVelocity: the velocity of the mesh points on the walls of a
    rigid body whose motion is given: turning about an axis and travelling,
    each steady, oscillating, or both.

    For the velocity-based mesh motion solvers (velocityLaplacian, field
    pointMotionU). OpenFOAM's own conditions of this kind (oscillating ones)
    place the points from where they were when the case started. This one
    takes the points where they are and gives each the velocity that carries
    it, over the time step, exactly where the rigid motion puts it: the body
    keeps its shape however long it moves, and nothing is stored about a
    starting position, so the mesh can be replaced on the way by one made
    with the body further on (the mesh-to-mesh mapping of the case's
    topoChanger) and the motion goes on from there.

    The motion, as functions of time t:

        angle(t)  = omega t + amplitude sin(2 pi frequency t)     [rad]
        travel(t) = velocity t + travelAmplitude sin(2 pi travelFrequency t)

    The body turns by angle(t) about the axis through the point
    origin + travel(t) and has travelled by travel(t).

    Usage, 0/pointMotionU:

        body
        {
            type            prescribedBodyVelocity;
            origin          (0 0 0);     // a point of the axis at time 0
            axis            (0 0 1);
            omega           3.14;        // rad/s; optional (0)
            amplitude       0;           // rad; optional
            frequency       0;           // Hz
            velocity        (1 0 0);     // m/s; optional (0 0 0)
            travelAmplitude (0 0 0);     // m; optional
            travelFrequency 0;           // Hz
            value           uniform (0 0 0);
        }

    The library is named in the case's libs:

        libs ("<prefix>/lib-of$WM_PROJECT_VERSION/libprescribedBodyMotion.so");
\*---------------------------------------------------------------------------*/
#ifndef prescribedBodyVelocityPointPatchVectorField_H
#define prescribedBodyVelocityPointPatchVectorField_H

#include "pointPatchFields.H"
#include "fixedValuePointPatchFields.H"

namespace Foam
{

class prescribedBodyVelocityPointPatchVectorField
:
    public fixedValuePointPatchVectorField
{
    //- A point of the axis at time 0
    point origin_;

    //- The axis
    vector axis_;

    //- Steady rate of turning [rad/s]
    scalar omega_;

    //- Oscillation of the angle: amplitude [rad] and frequency [Hz]
    scalar amplitude_;
    scalar frequency_;

    //- Steady velocity of travel
    vector velocity_;

    //- Oscillation of the travel: amplitude [m] and frequency [Hz]
    vector travelAmplitude_;
    scalar travelFrequency_;

    //- The angle turned by, and the travel, at time t
    scalar angle(const scalar t) const;
    vector travel(const scalar t) const;

public:

    //- Runtime type information
    TypeName("prescribedBodyVelocity");

    //- Construct from patch, internal field and dictionary
    prescribedBodyVelocityPointPatchVectorField
    (
        const pointPatch&,
        const DimensionedField<vector, pointMesh>&,
        const dictionary&
    );

    //- Construct by mapping given patch field onto a new patch
    prescribedBodyVelocityPointPatchVectorField
    (
        const prescribedBodyVelocityPointPatchVectorField&,
        const pointPatch&,
        const DimensionedField<vector, pointMesh>&,
        const fieldMapper&
    );

    //- Copy constructor setting internal field reference
    prescribedBodyVelocityPointPatchVectorField
    (
        const prescribedBodyVelocityPointPatchVectorField&,
        const DimensionedField<vector, pointMesh>&
    );

    //- Construct and return a clone setting internal field reference
    virtual autoPtr<pointPatchVectorField> clone
    (
        const DimensionedField<vector, pointMesh>& iF
    ) const
    {
        return autoPtr<pointPatchVectorField>
        (
            new prescribedBodyVelocityPointPatchVectorField(*this, iF)
        );
    }

    //- Update the coefficients associated with the patch field
    virtual void updateCoeffs();

    //- Write
    virtual void write(Ostream&) const;

    using fixedValuePointPatchVectorField::operator=;
};

} // End namespace Foam

#endif
