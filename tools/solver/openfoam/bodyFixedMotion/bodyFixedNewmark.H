/*---------------------------------------------------------------------------*\
  Tessera: add-on library for OpenFOAM
  Derived from OpenFOAM's sixDoFSolvers::Newmark,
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
    bodyFixedNewmark: OpenFOAM's Newmark solver for the six degrees of freedom
    of a rigid body (sixDoFRigidBodyMotion), with the directions the body may
    travel in fixed to the body instead of fixed in space.

    OpenFOAM's own constraints (line, plane) are worked out once, when the
    case starts, and then hold in space: a body free to travel "along its own
    x axis" keeps travelling along where that axis pointed at the start,
    however far it has turned since. Here the directions turn with the body.

    The free directions are given as a tensor in the body's frame (the frame
    of the mover's "orientation"): T = d d for travel along the one direction
    d, T = I - n n for travel in the plane with normal n. In the model's axes
    the tensor at any time is Q T Q^T with the body's orientation Q.

    A direction that turns takes the velocity with it. The force that keeps
    the body on its line (or in its plane) is square to the velocity, so it
    changes the velocity's direction and not the speed. Over a step, what
    the body had along its free directions at the start is carried into the
    directions at the end: along a line, the same amount along the turned
    line; in a plane, turned by the smallest rotation that takes the old
    plane into the new one (turning about the plane's own normal carries
    nothing: a body free in a plane moves straight on while it spins). The
    new velocity is the old one carried, plus the step's acceleration, the
    old part of it carried likewise; the travel is the time step times the
    mean of the old and the new velocity for the default coefficients.
    With the body not turning this is OpenFOAM's Newmark solver to the last
    digit.

    Usage, in the mover of constant/dynamicMeshDict (the flow setup writes
    it where the free directions are given in a body-fixed system and the
    body may turn them):

        solver
        {
            type    bodyFixedNewmark;
            travel  (1 0 0  0 0 0  0 0 0);   // T in the body's frame
            // gamma 0.5; beta 0.25;         // as for Newmark
        }

    and no line or plane among the constraints (they would hold in space as
    well). The library is named in the case's libs:

        libs ("<prefix>/lib-of$WM_PROJECT_VERSION/libbodyFixedMotion.so");
\*---------------------------------------------------------------------------*/
#ifndef bodyFixedNewmark_H
#define bodyFixedNewmark_H

#include "sixDoFSolver.H"

namespace Foam
{
namespace sixDoFSolvers
{

class bodyFixedNewmark
:
    public sixDoFSolver
{
    //- Coefficient for velocity integration (default: 0.5)
    const scalar gamma_;

    //- Coefficient for position and orientation integration (default: 0.25)
    const scalar beta_;

    //- The directions the body may travel in, in the body's frame
    const tensor travel_;

    //- How many they are: 0 (held), 1 (a line), 2 (a plane), 3 (free)
    label nFree_;

    //- In the body's frame: the line's direction (1), the plane's normal (2)
    vector axis_;

    //- What the body had along its free directions at the start of the
    //  step (x), carried into the directions at its end
    vector carried(const vector& x, const tensor& Q0, const tensor& Q1) const;

public:

    //- Runtime type information
    TypeName("bodyFixedNewmark");

    //- Construct from a dictionary and the body
    bodyFixedNewmark(const dictionary& dict, sixDoFRigidBodyMotion& body);

    //- Destructor
    virtual ~bodyFixedNewmark();

    //- Drag the body to a new position and integrate forward in time
    virtual void solve
    (
        bool firstIter,
        const vector& fGlobal,
        const vector& tauGlobal,
        scalar deltaT,
        scalar deltaT0
    );
};

} // End namespace sixDoFSolvers
} // End namespace Foam

#endif
