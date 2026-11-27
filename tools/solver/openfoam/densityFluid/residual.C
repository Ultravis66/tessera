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
#include "fvcDiv.H"

// * * * * * * * * * * * * * * * Member Functions  * * * * * * * * * * * * * //

void Foam::solvers::densityFluid::residual
(
    volScalarField& Rrho,
    volVectorField& RrhoU,
    volScalarField& RrhoE
)
{
    // The semi-discrete equations d(W)/dt = R(W), per unit volume, from the
    // face fluxes of the last fluxPredictor():
    //
    //   R(rho)   = -div(phi)
    //   R(rho U) = -div(phiUp) - rho Omega x U + div(devTau)
    //   R(rho E) = -div(phiEp) - div(q) + div(devTau . Uf)
    //
    // The explicit step (momentumPredictor, thermophysicalPredictor) forms
    // the same terms, but takes the viscous stress and the heat flux
    // implicitly (fvm laplacians inside divDevTau, divq).

    Rrho = -fvc::div(phi_);

    RrhoU = -fvc::div(phiUp_());
    if (hasFrame_)
    {
        RrhoU -= rho_*(frameOmega_ ^ U_);
    }

    RrhoE = -fvc::div(phiEp_());

    if (!inviscid)
    {
        tmp<fvVectorMatrix> divDevTau(momentumTransport->divDevTau(U_));
        RrhoU -= (divDevTau() & U_);
        devTau = divDevTau->flux();

        const surfaceScalarField devTauDotU
        (
            "devTauDotU",
            devTau() & Uf_()
        );
        volScalarField& e = thermo_.he();
        RrhoE -= (thermophysicalTransport->divq(e) & e) + fvc::div(devTauDotU);
    }
}


// ************************************************************************* //
