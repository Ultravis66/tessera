/*---------------------------------------------------------------------------*\
  =========                 |
  \\      /  F ield         | OpenFOAM: The Open Source CFD Toolbox
   \\    /   O peration     | Website:  https://openfoam.org
    \\  /    A nd           | Copyright (C) 2023-2024 OpenFOAM Foundation
     \\/     M anipulation  |
-------------------------------------------------------------------------------
License
    This file is part of OpenFOAM.

    OpenFOAM is free software: you can redistribute it and/or modify it
    under the terms of the GNU General Public License as published by
    the Free Software Foundation, either version 3 of the License, or
    (at your option) any later version.

    OpenFOAM is distributed in the hope that it will be useful, but WITHOUT
    ANY WARRANTY; without even the implied warranty of MERCHANTABILITY or
    FITNESS FOR A PARTICULAR PURPOSE.  See the GNU General Public License
    for more details.

    You should have received a copy of the GNU General Public License
    along with OpenFOAM.  If not, see <http://www.gnu.org/licenses/>.

\*---------------------------------------------------------------------------*/

#include "shockFluidMRF.H"
#include "fvConstraints.H"

// * * * * * * * * * * * * * * Member Functions  * * * * * * * * * * * * * * //

void Foam::solvers::shockFluidMRF::pressureCorrector()
{
    // Two stages per step (PIMPLE nOuterCorrectors 2). Each outer iteration
    // is a whole forward step from the old values with the fluxes of the
    // latest ones: stage 1 gives Q1 = Q + dt R(Q), stage 2 Q + dt R(Q1). The
    // step taken is their mean, Q + dt (R(Q) + R(Q1))/2: the two-stage
    // second-order scheme (Heun). The single forward step amplifies a wave
    // that the flux scheme does not damp by (w dt)^2/2 each step; in a
    // rotating frame at supersonic frame speed such waves travel round the
    // annulus for ever, and second-order reconstruction lets them grow
    // (ring duct, 17188.7 rpm: +-3.5 % in pressure from rounding in 8000
    // steps, +-20 % with viscous walls). With the mean the factor is
    // (w dt)^4/8, hundreds of times smaller, at the same step limit.
    if (pimple.nCorr() == 2)
    {
        volScalarField& e = thermo_.he();

        if (pimple.firstIter())
        {
            stageRho_ = rho_.primitiveField();
            stageRhoU_ = rho_.primitiveField()*U_.primitiveField();
            stageRhoE_ =
                rho_.primitiveField()
               *(e.primitiveField() + 0.5*magSqr(U_.primitiveField()));
        }
        else if (stageRho_.size() == rho_.primitiveField().size())
        {
            const scalarField rho2(rho_.primitiveField());
            const vectorField rhoU2(rho2*U_.primitiveField());
            const scalarField rhoE2
            (
                rho2*(e.primitiveField() + 0.5*magSqr(U_.primitiveField()))
            );

            rho_.primitiveFieldRef() = 0.5*(stageRho_ + rho2);
            U_.primitiveFieldRef() =
                0.5*(stageRhoU_ + rhoU2)/rho_.primitiveField();
            U_.correctBoundaryConditions();
            fvConstraints().constrain(U_);
            e.primitiveFieldRef() =
                0.5*(stageRhoE_ + rhoE2)/rho_.primitiveField()
              - 0.5*magSqr(U_.primitiveField());
            e.correctBoundaryConditions();
            fvConstraints().constrain(e);
            K = 0.5*magSqr(U_);
            thermo_.correct();
        }
    }

    const volScalarField& psi = thermo.psi();
    p_.internalFieldRef() = rho()/psi();
    p_.correctBoundaryConditions();
    rho_.boundaryFieldRef() == psi.boundaryField()*p.boundaryField();
}


// ************************************************************************* //
