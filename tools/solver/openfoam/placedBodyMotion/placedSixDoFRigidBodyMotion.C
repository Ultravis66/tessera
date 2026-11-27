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
    placedSixDoFRigidBodyMotion: see the header
\*---------------------------------------------------------------------------*/
#include "placedSixDoFRigidBodyMotion.H"
#include "addToRunTimeSelectionTable.H"

namespace Foam
{
namespace pointMeshMovers
{
    defineTypeNameAndDebug(placedSixDoFRigidBodyMotion, 0);
    addToRunTimeSelectionTable
    (
        pointMeshMover,
        placedSixDoFRigidBodyMotion,
        dictionary
    );
}
}


Foam::List<Foam::septernion>
Foam::pointMeshMovers::placedSixDoFRigidBodyMotion::transforms0() const
{
    // The body's own transformation of a point of time 0: p = b + A p0.
    // b is where the origin goes, the columns of A where the axes go.
    const point b(Foam::sixDoFRigidBodyMotion::transform(point::zero));
    const vector ax(Foam::sixDoFRigidBodyMotion::transform(point(1, 0, 0)) - b);
    const vector ay(Foam::sixDoFRigidBodyMotion::transform(point(0, 1, 0)) - b);
    const vector az(Foam::sixDoFRigidBodyMotion::transform(point(0, 0, 1)) - b);
    const tensor A
    (
        ax.x(), ay.x(), az.x(),
        ax.y(), ay.y(), az.y(),
        ax.z(), ay.z(), az.z()
    );
    const quaternion q(A);

    // a septernion (t, q) takes p0 to q (p0 - t): t = -q^-1 b
    return List<septernion>
    (
        {septernion(-q.invTransform(b), q), septernion::I}
    );
}


Foam::pointMeshMovers::placedSixDoFRigidBodyMotion::placedSixDoFRigidBodyMotion
(
    const polyMesh& mesh,
    const dictionary& dict
)
:
    sixDoFRigidBodyMotion(mesh, dict)
{}


Foam::pointMeshMovers::placedSixDoFRigidBodyMotion::
~placedSixDoFRigidBodyMotion()
{}
