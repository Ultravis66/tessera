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
    placedSixDoFRigidBodyMotion (OpenFOAM 13): see the header
\*---------------------------------------------------------------------------*/
#include "placedSixDoFRigidBodyMotionSolver.H"
#include "pointDist.H"
#include "pointConstraints.H"
#include "quaternion.H"
#include "mathematicalConstants.H"
#include "addToRunTimeSelectionTable.H"

namespace Foam
{
    defineTypeNameAndDebug(placedSixDoFRigidBodyMotionSolver, 0);
    addToRunTimeSelectionTable
    (
        motionSolver,
        placedSixDoFRigidBodyMotionSolver,
        dictionary
    );
}


Foam::placedSixDoFRigidBodyMotionSolver::placedSixDoFRigidBodyMotionSolver
(
    const word& name,
    const polyMesh& mesh,
    const dictionary& dict
)
:
    sixDoFRigidBodyMotionSolver(name, mesh, dict),
    scale_(mesh.nPoints(), 0)
{
    // The weights exactly as OpenFOAM 13's sixDoFRigidBodyMotionSolver
    // makes them: 1 up to innerDistance, then a cosine down to 0 at
    // outerDistance, with the point constraints applied
    const wordReList patches(dict.lookup("patches"));
    const labelHashSet patchSet(mesh.boundaryMesh().patchSet(patches));
    const scalar di = dict.lookup<scalar>("innerDistance");
    const scalar dout = dict.lookup<scalar>("outerDistance");

    const pointMesh& pMesh = pointMesh::New(mesh);
    pointDist pDist(pMesh, patchSet, points0(), dout);

    pointScalarField scale
    (
        IOobject
        (
            "placedMotionScale",
            mesh.time().name(),
            mesh,
            IOobject::NO_READ,
            IOobject::NO_WRITE,
            false
        ),
        pMesh,
        dimensionedScalar(dimless, 0)
    );

    scale.primitiveFieldRef() =
        min(max((dout - pDist.primitiveField())/(dout - di), scalar(0)), scalar(1));

    scale.primitiveFieldRef() =
        min
        (
            max
            (
                0.5
              - 0.5*cos(scale.primitiveField()*constant::mathematical::pi),
                scalar(0)
            ),
            scalar(1)
        );

    pointConstraints::New(pMesh).constrain(scale);

    scale_ = scale.primitiveField();
}


Foam::placedSixDoFRigidBodyMotionSolver::~placedSixDoFRigidBodyMotionSolver()
{}


Foam::tmp<Foam::pointField>
Foam::placedSixDoFRigidBodyMotionSolver::placedPoints() const
{
    const pointField& p0 = points0();

    // The body's own transformation of a point of the start, p = b + R p0
    // (the start frame and centre are private to OpenFOAM's class; its
    // public transformation of a point carries them): b is where the origin
    // goes, the columns of R where the axes go. R = Q Q0^T, the body's
    // rotation since the start.
    const point b(transform(point::zero));
    const vector ax(transform(point(1, 0, 0)) - b);
    const vector ay(transform(point(0, 1, 0)) - b);
    const vector az(transform(point(0, 0, 1)) - b);
    const tensor R
    (
        ax.x(), ay.x(), az.x(),
        ax.y(), ay.y(), az.y(),
        ax.z(), ay.z(), az.z()
    );
    const quaternion qR(R);

    // The body's transformation as a septernion (t, q), which takes p0 to
    // q (p0 - t): t = -q^-1 b. The band: OpenFOAM 14's weighted average of
    // it and of no motion (the septernion of the rest), as its mover
    // (pointMeshMovers::multiRigidBody with the corrected transforms0() of
    // the add-on for 14)
    const List<septernion> transforms0
    ({
        septernion(-qR.invTransform(b), qR),
        septernion::I
    });
    List<scalar> w(2);

    tmp<pointField> tpoints(new pointField(p0));
    pointField& points = tpoints.ref();

    forAll(points, pointi)
    {
        const scalar s = scale_[pointi];

        if (s > small)
        {
            if (s > 1 - small)
            {
                // the body: its own exact transformation (as OpenFOAM)
                points[pointi] = transform(p0[pointi]);
            }
            else
            {
                // OpenFOAM 14's weights: the cosine weight s limited as
                // s/(1 - s)^0.62 against the rest's 1 and normalised
                const scalar ws = s/pow(max(1 - s, small), 0.62);
                w[0] = ws/(1 + ws);
                w[1] = 1 - w[0];
                points[pointi] =
                    average(transforms0, w).transformPoint(p0[pointi]);
            }
        }
    }

    return tpoints;
}


void Foam::placedSixDoFRigidBodyMotionSolver::solve()
{
    // OpenFOAM's step: the forces, the body's new state, its points
    sixDoFRigidBodyMotionSolver::solve();

    // the points again from the body's state, the band turned as the body
    pointDisplacement_.primitiveFieldRef() = placedPoints() - points0();

    pointConstraints::New
    (
        pointDisplacement_.mesh()
    ).constrainDisplacement(pointDisplacement_);
}
