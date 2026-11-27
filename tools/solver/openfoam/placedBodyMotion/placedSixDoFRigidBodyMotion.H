/*---------------------------------------------------------------------------*\
  Tessera: add-on library for OpenFOAM
  Derived from OpenFOAM's pointMeshMovers::sixDoFRigidBodyMotion (OpenFOAM 14),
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
    placedSixDoFRigidBodyMotion: OpenFOAM 14's mesh mover for a rigid body
    moved by the flow (sixDoFRigidBodyMotion), with the body's mesh points
    put where the body's state says the body is.

    OpenFOAM 14's own mover builds the transformation of the mesh points
    from the body's state as

        translation  t = R c0 - c,   rotation R       (R = Q Q0^T)

    and applies it as R (p0 - t): a point p0 of the body goes to
    R (p0 - R c0 + c). The body's state means c + R (p0 - c0): the body's
    centre c0 at c, the rest turned about it. The two agree for a body
    that only travels, or only turns about a centre at the origin; a body
    that turns and travels, or turns about a centre away from the origin,
    is put somewhere else in the mesh than its state says (measured: a
    flap turned by 23 degrees and moved 59 mm stood 23 mm aside, and left
    the line it was held on). The forces are then taken on walls that are
    not where the body is.

    This mover is OpenFOAM's with that transformation taken from the
    body's own, exact, transformation of a point (which OpenFOAM 13 used
    for the body's points): t = -R^T b with b the place of the origin.
    Everything else (the forces, the test mode, the state it writes, the
    weights of the mesh between the body and the rest) is inherited.

    Usage, constant/dynamicMeshDict: as sixDoFRigidBodyMotion, with

        type    placedSixDoFRigidBodyMotion;
        libs    ("libsixDoFRigidBodyMotion_pointMeshMovers.so");

    and this library in the case's libs. OpenFOAM 14 only.
\*---------------------------------------------------------------------------*/
#ifndef placedSixDoFRigidBodyMotion_H
#define placedSixDoFRigidBodyMotion_H

#include "sixDoFRigidBodyMotion_pointMeshMover.H"

namespace Foam
{
namespace pointMeshMovers
{

class placedSixDoFRigidBodyMotion
:
    public sixDoFRigidBodyMotion
{
    //- The transformation of the body's points from time 0, and of the
    //  points outside (none)
    virtual List<septernion> transforms0() const;

public:

    //- Runtime type information
    TypeName("placedSixDoFRigidBodyMotion");

    //- Construct from polyMesh and dictionary
    placedSixDoFRigidBodyMotion(const polyMesh&, const dictionary& dict);

    //- Destructor
    virtual ~placedSixDoFRigidBodyMotion();
};

} // End namespace pointMeshMovers
} // End namespace Foam

#endif
