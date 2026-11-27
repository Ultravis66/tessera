/*---------------------------------------------------------------------------*\
  Tessera: add-on library for OpenFOAM
  Derived from OpenFOAM's sixDoFRigidBodyMotionSolver (OpenFOAM 13),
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
    placedSixDoFRigidBodyMotion (OpenFOAM 13): OpenFOAM 13's mesh mover for a
    rigid body moved by the flow (motionSolver sixDoFRigidBodyMotion), with
    the mesh between the body and the rest turned the way the body turns.

    OpenFOAM 13's own mover puts the body's mesh points where the body's
    state says (c + R (p0 - c0), R = Q Q0^T; c0, c: the centre of rotation
    at the start and now; Q0, Q: the body's frame at the start and now).
    The points between the body and the rest (0 < scale < 1, between
    innerDistance and outerDistance) it moves by a septernion built from
    the quaternion of Q^T Q0 and applied with invTransformPoint, which turns
    them by (Q^T Q0)^T = Q0^T Q (sixDoFRigidBodyMotion::transform(points,
    scale)). Q0^T Q = Q0^T R Q0 turns by the body's angle but about the axis
    Q0^T a where the body turns about a: the same rotation only when Q0 is
    the unit matrix or a turn about the body's axis. With any other start
    frame (a body free about all three axes whose principal axes are not
    along x, y, z) the band is turned about another axis than the body, and
    the mesh folds where it meets the body (629 cells of negative volume
    after 11 degrees of turning were measured).

    This mover is OpenFOAM 13's, with the points recomputed from the body's
    state after OpenFOAM's own step, the way OpenFOAM 14's mover (with the
    corrected body transformation of the add-on for 14) places them:

        scale 1:        p = c + R (p0 - c0)                 (the body)
        0 < scale < 1:  p = average((t, q), I; W, 1 - W) applied to p0
        scale 0:        p = p0                              (the rest)

    (t, q) is the body's transformation as a septernion (p = q (p0 - t)),
    the average weights t and the quaternion and normalises the latter, and
    W is OpenFOAM 14's weight: OpenFOAM's cosine weight s (1 within
    innerDistance of the body's walls, 0 beyond outerDistance) limited as
    s/(1 - s)^0.62 against the rest's 1 and normalised. OpenFOAM 13's own
    weight s used directly, with the rotation interpolated about the body's
    centre, folded the band of a flap carried 0.107 m across a stream while
    it turned 22 degrees (tests/solver/remesh/body_flow.py --free; checkMesh
    of that motion replayed on the mesh: inverted faces from 0.198 s, the
    Courant number rising from 0.19 s, the solver failing at 0.212 s); with
    OpenFOAM 14's weights the same motion keeps the mesh valid (largest
    non-orthogonality 80 degrees at 0.212 s), as it did in the flow run on
    OpenFOAM 14. Points of the other boundaries in the band stay where
    their pointDisplacement conditions hold them (OpenFOAM 14 moves them).
    Everything else (the forces, the test mode, the constraints and
    restraints, the solver, the state it writes) is inherited.

    Usage, constant/dynamicMeshDict: as sixDoFRigidBodyMotion, with

        type            motionSolver;
        libs            ("libsixDoFRigidBodyMotion.so");
        motionSolver    placedSixDoFRigidBodyMotion;

    and this library in the case's libs. OpenFOAM 13 only (OpenFOAM 14 has
    another class layout; its add-on of the same name is in
    ../placedBodyMotion).
\*---------------------------------------------------------------------------*/
#ifndef placedSixDoFRigidBodyMotionSolver_H
#define placedSixDoFRigidBodyMotionSolver_H

#include "sixDoFRigidBodyMotionSolver.H"

namespace Foam
{

class placedSixDoFRigidBodyMotionSolver
:
    public sixDoFRigidBodyMotionSolver
{
    //- OpenFOAM's weights of the motion (1 at the body, 0 beyond
    //  outerDistance); the base class keeps its own copy private
    scalarField scale_;

    //- The mesh points for the body's present state
    tmp<pointField> placedPoints() const;

public:

    //- Runtime type information
    TypeName("placedSixDoFRigidBodyMotion");

    //- Construct from polyMesh and dictionary
    placedSixDoFRigidBodyMotionSolver
    (
        const word& name,
        const polyMesh&,
        const dictionary& dict
    );

    //- Destructor
    virtual ~placedSixDoFRigidBodyMotionSolver();

    //- Solve for the motion: OpenFOAM's step, then the points placed
    virtual void solve();
};

} // End namespace Foam

#endif
