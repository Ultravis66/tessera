/*---------------------------------------------------------------------------*\
  =========                 |
  \\      /  F ield         | OpenFOAM: The Open Source CFD Toolbox
   \\    /   O peration     | Website:  https://openfoam.org
    \\  /    A nd           | Copyright (C) 2023-2025 OpenFOAM Foundation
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

#include "densityFluid.H"
#include "fvmDdt.H"
#include "fvcDiv.H"
#include "fvcDdt.H"
#include "fvConstraints.H"

// The explicit step: shockFluid's equations with the face fluxes of the
// selected scheme (fluxPredictor). Density, then momentum, then energy, each
// a forward step from the old value with the fluxes of the current one; the
// viscous stress and the heat flux are taken implicitly, as in shockFluid.

// * * * * * * * * * * * * * * * Member Functions  * * * * * * * * * * * * * //

void Foam::solvers::densityFluid::correctDensity()
{
    volScalarField& rho(rho_);

    fvScalarMatrix rhoEqn
    (
        fvm::ddt(rho) + fvc::div(phi)
      ==
        fvModels().source(rho)
    );

    fvConstraints().constrain(rhoEqn);

    rhoEqn.solve();

    fvConstraints().constrain(rho);
}


void Foam::solvers::densityFluid::momentumPredictor()
{
    if (implicit_)
    {
        return;
    }

    volVectorField& U(U_);

    // Construct the divDevTau matrix first
    // so that the maxwellSlipU BC can access the explicit part
    tmp<fvVectorMatrix> divDevTau;

    if (!inviscid)
    {
        divDevTau = momentumTransport->divDevTau(U);
    }

    fvVectorMatrix UEqn
    (
        fvm::ddt(rho, U) + fvc::div(phiUp_())
     ==
        fvModels().source(rho, U)
    );

    if (hasFrame_)
    {
        // the turning of the velocity components with the frame
        UEqn += rho*(frameOmega_ ^ U);
    }

    if (!inviscid)
    {
        UEqn += divDevTau();
    }

    UEqn.relax();

    fvConstraints().constrain(UEqn);

    solve(UEqn);

    fvConstraints().constrain(U);

    K = 0.5*magSqr(U);

    if (!inviscid)
    {
        devTau = divDevTau->flux();
    }
}


void Foam::solvers::densityFluid::thermophysicalPredictor()
{
    if (implicit_)
    {
        return;
    }

    volScalarField& e = thermo_.he();

    fvScalarMatrix EEqn
    (
        fvm::ddt(rho, e) + fvc::div(phiEp_())
      + fvc::ddt(rho, K)
     ==
        fvModels().source(rho, e)
    );

    if (!inviscid)
    {
        const surfaceScalarField devTauDotU
        (
            "devTauDotU",
            devTau() & Uf_()
        );

        EEqn += thermophysicalTransport->divq(e) + fvc::div(devTauDotU);
    }

    EEqn.relax();

    fvConstraints().constrain(EEqn);

    EEqn.solve();

    fvConstraints().constrain(e);

    thermo_.correct();
}


void Foam::solvers::densityFluid::pressureCorrector()
{
    // Two stages per step (PIMPLE nOuterCorrectors 2), as in shockFluidMRF.
    // Each outer iteration is a whole forward step from the old values with
    // the fluxes of the latest ones: stage 1 gives Q1 = Q + dt R(Q), stage 2
    // Q + dt R(Q1). The step taken is their mean, Q + dt (R(Q) + R(Q1))/2:
    // the two-stage second-order scheme of Heun. The single forward step
    // amplifies a wave the flux scheme does not damp; see
    // tools/solver/openfoam/README.md for the rotating-ring numbers.
    if (pimple.nCorr() == 2 && !implicit_)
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
