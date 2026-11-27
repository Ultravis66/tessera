/*---------------------------------------------------------------------------*\
  Tessera: add-on library for OpenFOAM
  Copyright (C) 2026 Mitchell Stolk
  SPDX-License-Identifier: GPL-3.0-or-later
-------------------------------------------------------------------------------
License
    This file is part of Tessera.

    Tessera is free software; you can redistribute it and/or modify it
    under the terms of the GNU General Public License as published by the
    Free Software Foundation; either version 3 of the License, or (at your
    option) any later version.

    Tessera is distributed in the hope that it will be useful, but WITHOUT
    ANY WARRANTY; without even the implied warranty of MERCHANTABILITY or
    FITNESS FOR A PARTICULAR PURPOSE.  See the GNU General Public License
    for more details.

    You should have received a copy of the GNU General Public License
    along with Tessera.  If not, see <http://www.gnu.org/licenses/>.
\*---------------------------------------------------------------------------*/

/*---------------------------------------------------------------------------*\
    The implicit step of shockFluidMRF (PIMPLE { implicit yes; }).

    The stock solver advances every cell on its own from the fluxes of the
    current fields, which holds the Courant number to about 0.5. Here the
    conserved variables W = (rho, rho U, rho E) are advanced with the
    backward Euler step

        (V/dt) dW + sum over faces of the change of the flux = V R(W)

    where R is the solver's own residual (central fluxes with second-order
    reconstruction, the rotating frame, the viscous terms) and the change of
    the flux across a face is linearised in the simplest upwind form,

        1/2 [ F(W_j + dW_j) - F(W_j) ] . S  -  1/2 lambda (dW_j - dW_i)

    with lambda the largest wave speed through the face times its area
    (plus the viscous one). The system is not assembled. It is solved
    approximately by one sweep forward and one sweep backward through the
    cells (LU-SGS, Yoon and Jameson 1988): the forward sweep uses the
    updated neighbours of lower number, the backward sweep those of higher
    number, and each needs only flux differences. The turning of the
    velocity components in the rotating frame is in the diagonal block
    (a 3 x 3 rotation solved in closed form). Cells on other processors
    and across non-conformal couples count as unchanged within the step.

    The steady state is that of the explicit solver, R(W) = 0: only the path
    to it differs. Not for time-accurate runs (first order in time).
\*---------------------------------------------------------------------------*/

#include "shockFluidMRF.H"
#include "fvcDiv.H"
#include "fvConstraints.H"

// * * * * * * * * * * * * * * Member Functions  * * * * * * * * * * * * * * //

void Foam::solvers::shockFluidMRF::implicitStep()
{
    volScalarField& rho = rho_;
    volVectorField& U = U_;
    volScalarField& e = thermo_.he();
    const volScalarField& p = p_;

    // ---- the residual per unit volume, as the explicit solver forms it

    volScalarField Rrho("Rrho", -fvc::div(phi_));

    const surfaceVectorField phiUp
    (
        (aphiv_pos()*rhoU_pos() + aphiv_neg()*rhoU_neg())
      + (a_pos()*p_pos() + a_neg()*p_neg())*mesh.Sf()
    );
    volVectorField RU("RU", -fvc::div(phiUp) - rho*(frameOmega_ ^ U));

    const surfaceScalarField e_pos(interpolate(e, pos, thermo.T().name()));
    const surfaceScalarField e_neg(interpolate(e, neg, thermo.T().name()));
    surfaceScalarField phiEp
    (
        "phiEp",
        aphiv_pos()*(rho_pos()*(e_pos + 0.5*magSqr(U_pos())) + p_pos())
      + aphiv_neg()*(rho_neg()*(e_neg + 0.5*magSqr(U_neg())) + p_neg())
      + aSf()*(p_pos() - p_neg())
    );
    phiEp += framePhi_*(a_pos()*p_pos() + a_neg()*p_neg());
    volScalarField RE("RE", -fvc::div(phiEp));

    if (!inviscid)
    {
        tmp<fvVectorMatrix> divDevTau(momentumTransport->divDevTau(U));
        RU -= (divDevTau() & U);
        devTau = divDevTau->flux();

        const surfaceScalarField devTauDotU
        (
            "devTauDotU",
            devTau() & (a_pos()*U_pos() + a_neg()*U_neg())
        );
        RE -= (thermophysicalTransport->divq(e) & e) + fvc::div(devTauDotU);
    }

    // ---- cell values

    const label nCells = mesh.nCells();
    const scalarField& V = mesh.V();
    const scalarField& rhoI = rho.primitiveField();
    const vectorField& UI = U.primitiveField();
    const scalarField& eI = e.primitiveField();
    const scalarField& pI = p.primitiveField();

    const volScalarField gammaF("gammaF", thermo.Cp()/thermo.Cv());
    const scalarField& g = gammaF.primitiveField();

    // p = (gamma - 1) (rho E - rho |U|^2/2 - rho e0): e0 is whatever
    // reference the energy of this thermo type carries
    const scalarField e0(eI - pI/((g - 1.0)*rhoI));
    const scalarField c(sqrt(g*pI/rhoI));
    const vectorField mI(rhoI*UI);
    const scalarField EI(rhoI*(eI + 0.5*magSqr(UI)));

    const dictionary& pimpleDict = pimple.dict();
    const scalar lamFactor =
        pimpleDict.lookupOrDefault<scalar>("implicitWaveSpeedFactor", 1.0);

    scalarField rDt(nCells, 1.0/runTime.deltaTValue());
    if (LTS)
    {
        rDt = trDeltaT().primitiveField();
    }

    // ---- wave speed x area of every face; the diagonal

    const lduAddressing& addr = mesh.lduAddr();
    const labelUList& own = addr.lowerAddr();
    const labelUList& nei = addr.upperAddr();
    const labelUList& ownStart = addr.ownerStartAddr();
    const labelUList& losort = addr.losortAddr();
    const labelUList& losortStart = addr.losortStartAddr();

    const vectorField& Sf = mesh.Sf().primitiveField();
    const scalarField& magSf = mesh.magSf().primitiveField();
    const scalarField& fPhi = framePhi_.primitiveField();
    const scalarField& dCoeffs = mesh.deltaCoeffs().primitiveField();

    tmp<volScalarField> tnuEff;
    if (!inviscid)
    {
        tnuEff = momentumTransport->nuEff();
    }

    scalarField D(V*rDt);
    scalarField lam(own.size());
    forAll(lam, f)
    {
        const label P = own[f], N = nei[f];
        const scalar q = 0.5*((UI[P] + UI[N]) & Sf[f]) - fPhi[f];
        lam[f] = lamFactor*(mag(q) + max(c[P], c[N])*magSf[f]);
        if (!inviscid)
        {
            const scalarField& nuEff = tnuEff().primitiveField();
            lam[f] += 2.0*(nuEff[P] + nuEff[N])*magSf[f]*dCoeffs[f];
        }
        D[P] += 0.5*lam[f];
        D[N] += 0.5*lam[f];
    }
    forAll(mesh.boundary(), patchi)
    {
        const fvPatch& pp = mesh.boundary()[patchi];
        const labelUList& fc = pp.faceCells();
        const vectorField& Sfb = pp.Sf();
        const scalarField& magSfb = pp.magSf();
        const vectorField& Ub = U.boundaryField()[patchi];
        const scalarField& fPhib = framePhi_.boundaryField()[patchi];
        forAll(fc, k)
        {
            const scalar q = (Ub[k] & Sfb[k]) - fPhib[k];
            D[fc[k]] += 0.5*lamFactor*(mag(q) + c[fc[k]]*magSfb[k]);
        }
    }

    // ---- the flux of a cell's state through a face (area vector S, the
    // frame's volume flux through it fphi)

    auto flux = [&]
    (
        const scalar r, const vector& m, const scalar E, const label j,
        const vector& S, const scalar fphi,
        scalar& Fr, vector& Fm, scalar& FE
    )
    {
        const vector u(m/r);
        const scalar pj = (g[j] - 1.0)*(E - 0.5*(m & u) - r*e0[j]);
        const scalar qa = u & S;
        const scalar q = qa - fphi;
        Fr = r*q;
        Fm = m*q + pj*S;
        FE = E*q + pj*qa;
    };

    // the diagonal block: D x + V Omega x x for the momentum, D for the rest
    const vector Om(frameOmega_.value());
    const scalar magOm = mag(Om);
    const vector kOm(magOm > vSmall ? Om/magOm : vector(0, 0, 1));
    auto solveMomentum = [&](const label i, const vector& r) -> vector
    {
        const scalar a = V[i]*magOm;
        const scalar Di = D[i];
        return (Di*r + (sqr(a)/Di)*kOm*(kOm & r) - a*(kOm ^ r))/(sqr(Di) + sqr(a));
    };

    scalarField dR(nCells, 0);
    vectorField dM(nCells, Zero);
    scalarField dE(nCells, 0);

    const scalarField& RrhoI = Rrho.primitiveField();
    const vectorField& RUI = RU.primitiveField();
    const scalarField& REI = RE.primitiveField();

    // ---- forward sweep: the neighbours of lower number are known
    for (label i = 0; i < nCells; i++)
    {
        scalar br = RrhoI[i]*V[i];
        vector bm = RUI[i]*V[i];
        scalar bE = REI[i]*V[i];

        for (label k = losortStart[i]; k < losortStart[i + 1]; k++)
        {
            const label f = losort[k];
            const label j = own[f];
            const vector S(-Sf[f]);
            const scalar fphi = -fPhi[f];
            scalar F0r, F1r, F0E, F1E;
            vector F0m, F1m;
            flux(rhoI[j], mI[j], EI[j], j, S, fphi, F0r, F0m, F0E);
            flux(rhoI[j] + dR[j], mI[j] + dM[j], EI[j] + dE[j], j, S, fphi, F1r, F1m, F1E);
            br -= 0.5*(F1r - F0r - lam[f]*dR[j]);
            bm -= 0.5*(F1m - F0m - lam[f]*dM[j]);
            bE -= 0.5*(F1E - F0E - lam[f]*dE[j]);
        }

        dR[i] = br/D[i];
        dM[i] = solveMomentum(i, bm);
        dE[i] = bE/D[i];
    }

    // ---- backward sweep: the neighbours of higher number
    for (label i = nCells - 1; i >= 0; i--)
    {
        scalar br = 0;
        vector bm(Zero);
        scalar bE = 0;

        for (label f = ownStart[i]; f < ownStart[i + 1]; f++)
        {
            const label j = nei[f];
            const vector& S = Sf[f];
            const scalar fphi = fPhi[f];
            scalar F0r, F1r, F0E, F1E;
            vector F0m, F1m;
            flux(rhoI[j], mI[j], EI[j], j, S, fphi, F0r, F0m, F0E);
            flux(rhoI[j] + dR[j], mI[j] + dM[j], EI[j] + dE[j], j, S, fphi, F1r, F1m, F1E);
            br += 0.5*(F1r - F0r - lam[f]*dR[j]);
            bm += 0.5*(F1m - F0m - lam[f]*dM[j]);
            bE += 0.5*(F1E - F0E - lam[f]*dE[j]);
        }

        dR[i] -= br/D[i];
        dM[i] -= solveMomentum(i, bm);
        dE[i] -= bE/D[i];
    }

    // ---- update, keeping density and pressure positive: a change that
    // would take either below a fifth of its value is halved until it does not
    label nLimited = 0;
    scalar maxRel = 0;
    scalarField rhoNew(nCells);
    vectorField UNew(nCells);
    scalarField eNew(nCells);
    forAll(rhoNew, i)
    {
        scalar w = 1;
        scalar r = 0, pj = 0;
        vector m(Zero);
        scalar E = 0;
        for (label it = 0; it < 6; it++)
        {
            r = rhoI[i] + w*dR[i];
            m = mI[i] + w*dM[i];
            E = EI[i] + w*dE[i];
            pj = r > 0 ? (g[i] - 1.0)*(E - 0.5*(m & m)/r - r*e0[i]) : -1;
            if (r > 0.2*rhoI[i] && pj > 0.2*pI[i]) break;
            w = (it == 4) ? 0 : 0.5*w;
        }
        if (w < 1) nLimited++;
        maxRel = max(maxRel, mag(w*dR[i])/rhoI[i]);
        rhoNew[i] = r;
        UNew[i] = m/r;
        eNew[i] = E/r - 0.5*magSqr(UNew[i]);
    }

    // what is still left of the steady equations (per unit volume, L2)
    const scalar nAll = returnReduce(scalar(nCells), sumOp<scalar>());
    Info<< "Implicit step: residual rho = "
        << Foam::sqrt(gSumSqr(RrhoI)/nAll)
        << ", rhoU = " << Foam::sqrt(gSum(magSqr(RUI))/nAll)
        << ", rhoE = " << Foam::sqrt(gSumSqr(REI)/nAll)
        << "; largest density change "
        << returnReduce(maxRel, maxOp<scalar>())
        << "; changes held back in "
        << returnReduce(nLimited, sumOp<label>()) << " cells" << endl;

    rho.primitiveFieldRef() = rhoNew;
    U.primitiveFieldRef() = UNew;
    U.correctBoundaryConditions();
    fvConstraints().constrain(U);
    e.primitiveFieldRef() = eNew;
    e.correctBoundaryConditions();
    fvConstraints().constrain(e);
    K = 0.5*magSqr(U);
    thermo_.correct();
}


// ************************************************************************* //
