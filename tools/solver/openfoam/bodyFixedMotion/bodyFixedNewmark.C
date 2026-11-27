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
    bodyFixedNewmark: see bodyFixedNewmark.H
\*---------------------------------------------------------------------------*/
#include "bodyFixedNewmark.H"
#include "sixDoFRigidBodyMotion.H"
#include "addToRunTimeSelectionTable.H"

namespace Foam
{
namespace sixDoFSolvers
{
    defineTypeNameAndDebug(bodyFixedNewmark, 0);
    addToRunTimeSelectionTable(sixDoFSolver, bodyFixedNewmark, dictionary);
}
}


Foam::sixDoFSolvers::bodyFixedNewmark::bodyFixedNewmark
(
    const dictionary& dict,
    sixDoFRigidBodyMotion& body
)
:
    sixDoFSolver(body),
    gamma_(dict.lookupOrDefault<scalar>("gamma", 0.5)),
    beta_
    (
        max
        (
            0.25*sqr(gamma_ + 0.5),
            dict.lookupOrDefault<scalar>("beta", 0.25)
        )
    ),
    travel_(dict.lookup("travel")),
    nFree_(0),
    axis_(vector::zero)
{
    // a projection: symmetric, and applied twice the same as once
    if
    (
        mag(travel_ - travel_.T()) > 1e-8
     || mag((travel_ & travel_) - travel_) > 1e-8
    )
    {
        FatalIOErrorInFunction(dict)
            << "travel " << travel_ << " is not the tensor of free directions:"
            << " d d for travel along the direction d, I - n n for travel in"
            << " the plane with normal n, in the body's frame"
            << exit(FatalIOError);
    }
    // a line: travel = d d; a plane: travel = I - n n. The largest column
    // of d d (of n n) is along d (n).
    nFree_ = label(tr(travel_) + 0.5);
    if (nFree_ == 1 || nFree_ == 2)
    {
        const tensor dd(nFree_ == 1 ? travel_ : tensor(tensor::I - travel_));
        const vector cols[3] =
        {
            vector(dd.xx(), dd.yx(), dd.zx()),
            vector(dd.xy(), dd.yy(), dd.zy()),
            vector(dd.xz(), dd.yz(), dd.zz())
        };
        label best = 0;
        for (label i = 1; i < 3; ++i)
        {
            if (mag(cols[i]) > mag(cols[best])) best = i;
        }
        axis_ = cols[best]/mag(cols[best]);
    }
    Info<< "bodyFixedNewmark: the body travels along directions fixed to it: "
        << (
               nFree_ == 0 ? "none"
             : nFree_ == 1 ? "a line along"
             : nFree_ == 2 ? "a plane with normal"
             : "all"
           );
    if (nFree_ == 1 || nFree_ == 2)
    {
        Info<< " " << axis_ << " in its own frame";
    }
    Info<< endl;
}


Foam::vector Foam::sixDoFSolvers::bodyFixedNewmark::carried
(
    const vector& x,
    const tensor& Q0,
    const tensor& Q1
) const
{
    if (nFree_ == 3)
    {
        return x;
    }
    else if (nFree_ == 1)
    {
        // the same amount along the turned line
        return ((Q0 & axis_) & x)*(Q1 & axis_);
    }
    else if (nFree_ == 2)
    {
        // the part in the old plane, turned by the smallest rotation that
        // takes the old normal into the new one
        const vector n0 = Q0 & axis_;
        const vector n1 = Q1 & axis_;
        const vector y = x - n0*(n0 & x);
        const vector k = n0 ^ n1;
        const scalar c = n0 & n1;
        return y + (k ^ y) + (k ^ (k ^ y))/(1 + c);
    }
    return vector::zero;
}


Foam::sixDoFSolvers::bodyFixedNewmark::~bodyFixedNewmark()
{}


void Foam::sixDoFSolvers::bodyFixedNewmark::solve
(
    bool firstIter,
    const vector& fGlobal,
    const vector& tauGlobal,
    scalar deltaT,
    scalar deltaT0
)
{
    // Update the linear acceleration and torque
    updateAcceleration(fGlobal, tauGlobal);

    // The turning first, as in Newmark: it does not depend on the travel
    pi() =
        rConstraints()
      & (pi0() + aDamp()*deltaT*(gamma_*tau() + (1 - gamma_)*tau0()));

    const vector piDeltaT =
        rConstraints()
      & (
            deltaT*pi0()
          + aDamp()*sqr(deltaT)*(beta_*tau() + (0.5 - beta_)*tau0())
        );

    const Tuple2<tensor, vector> Qpi = rotate(Q0(), piDeltaT, 1);
    Q() = Qpi.first();

    // The free directions in the model's axes as the body stands at the
    // end of the step
    const tensor T1 = Q() & travel_ & Q().T();

    // What the body had at the start of the step, carried into them
    const vector vOld = carried(v0(), Q0(), Q0());
    const vector vCarried = carried(v0(), Q0(), Q());
    const vector aCarried = carried(a0(), Q0(), Q());

    // Correct linear velocity
    v() =
        vCarried
      + aDamp()*deltaT*(gamma_*(T1 & a()) + (1 - gamma_)*aCarried);

    // Correct position (for gamma 0.5, beta 0.25: the time step times the
    // mean of the old and the new velocity)
    centreOfRotation() =
        centreOfRotation0()
      + 0.5*deltaT*(vOld + vCarried)
      + aDamp()*sqr(deltaT)*(beta_*(T1 & a()) + (0.5 - beta_)*aCarried);
}
