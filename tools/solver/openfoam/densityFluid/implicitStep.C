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
    The implicit step of densityFluid (PIMPLE { implicit yes; }).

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
    (a 3 x 3 rotation solved in closed form). Faces of coupled patches
    (processor, cyclic, non-conformal) are treated as internal faces: the
    neighbours' changes are exchanged after the forward sweep and taken as
    known in the backward sweep (implicitCoupling, below). A neighbour's
    provisional state that is not physical is not used as it is
    (fluxChangeG below).

    The steady state is that of the explicit solver, R(W) = 0: only the path
    to it differs. Not for time-accurate runs (first order in time).
\*---------------------------------------------------------------------------*/

#include "densityFluid.H"
#include "fvcDiv.H"
#include "fvConstraints.H"

// * * * * * * * * * * * * * * Member Functions  * * * * * * * * * * * * * * //

// The implicit step (PIMPLE { implicit yes; }), as in shockFluidMRF: the
// conserved variables W = (rho, rho U, rho E) are advanced by one backward
// Euler step
//
//     V (W_new - W)/dt = V R(W_new) ~ V R(W) + (dR/dW) dW
//
// solved approximately by one forward and one backward sweep through the
// cells (LU-SGS). Matrix-free: the change of the flux through a face caused
// by a change in the neighbour is taken from the physical (central) flux of
// the changed and unchanged state plus the largest wave speed (a Rusanov
// approximation of the flux Jacobian), whichever flux scheme forms R(W).
// The steady state is R(W) = 0 with the residual of residual(); only the
// path to it depends on this approximation. Neighbours across coupled
// patches enter the backward sweep with the change the forward sweep gave
// them (exchanged between the sweeps).


void Foam::solvers::densityFluid::implicitStep()
{
    volScalarField& rho = rho_;
    volVectorField& U = U_;
    volScalarField& e = thermo_.he();
    const volScalarField& p = p_;

    // ---- the residual per unit volume: the one the explicit step and any
    // pseudo-time loop use (residual.C), from the fluxes of fluxPredictor()

    volScalarField Rrho
    (
        volScalarField::New("Rrho", mesh, dimensionedScalar(dimDensity/dimTime, 0))
    );
    volVectorField RU
    (
        volVectorField::New
        (
            "RU",
            mesh,
            dimensionedVector(dimDensity*dimVelocity/dimTime, Zero)
        )
    );
    volScalarField RE
    (
        volScalarField::New
        (
            "RE",
            mesh,
            dimensionedScalar(dimDensity*dimVelocity*dimVelocity/dimTime, 0)
        )
    );
    residual(Rrho, RU, RE);

    // (to see where a residual that does not fall sits: PIMPLE
    // { writeResidual yes; } writes it with the fields)
    if
    (
        runTime.writeTime()
     && pimple.dict().lookupOrDefault<Switch>("writeResidual", false)
    )
    {
        Rrho.write();
        RU.write();
        RE.write();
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

    // ---- coupled patches (processor, cyclic, non-conformal cyclic).
    // implicitCoupling exchange (the default): a face of a coupled patch
    // is treated as an internal face. Its wave speed is formed from both
    // sides as on an internal face (so both processors add the same amount
    // to their diagonals), and the neighbours' changes are exchanged
    // after every sweep and taken as known in the next one: the backward
    // sweep then sees the change the forward sweep made on the other side
    // of the cut. lagged: what was done before, the neighbour across a
    // coupled patch counts as unchanged within the step and the face's
    // wave speed is formed as on a boundary face. A mesh without coupled
    // patches gives the same numbers either way.
    // implicitSweeps n (default 1): n symmetric Gauss-Seidel sweep pairs;
    // the first pair is LU-SGS as before.
    const word coupling =
        pimpleDict.lookupOrDefault<word>("implicitCoupling", "exchange");
    if (coupling != "exchange" && coupling != "lagged")
    {
        FatalIOErrorInFunction(pimpleDict)
            << "implicitCoupling " << coupling
            << ": exchange (default) or lagged" << exit(FatalIOError);
    }
    const label nSweeps =
        max(pimpleDict.lookupOrDefault<label>("implicitSweeps", 1), label(1));

    DynamicList<label> coupledPatches;
    if (coupling == "exchange")
    {
        forAll(mesh.boundary(), patchi)
        {
            if (mesh.boundary()[patchi].coupled())
            {
                coupledPatches.append(patchi);
            }
        }
    }
    // (the same answer on every processor: a sweep pair exchanges only
    // where some processor has a coupled patch)
    const bool anyCoupled =
        returnReduce(coupledPatches.size() > 0, orOp<bool>());
    boolList isCoupled(mesh.boundary().size(), false);
    forAll(coupledPatches, i)
    {
        isCoupled[coupledPatches[i]] = true;
    }

    // the values of the cells on the other side of every coupled face, in
    // this side's coordinates (vectors turned by the patch's transform)
    auto nbrValues = [&](const auto& cellValues, const word& name)
    {
        typedef typename std::decay<decltype(cellValues[0])>::type Type;
        tmp<VolField<Type>> tvf
        (
            VolField<Type>::New
            (
                name,
                mesh,
                dimensioned<Type>(dimless, Zero)
            )
        );
        VolField<Type>& vf = tvf.ref();
        vf.primitiveFieldRef() = cellValues;
        vf.correctBoundaryConditions();
        List<Field<Type>> nbr(mesh.boundary().size());
        forAll(coupledPatches, i)
        {
            const label patchi = coupledPatches[i];
            nbr[patchi] = vf.boundaryField()[patchi].patchNeighbourField();
        }
        return nbr;
    };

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

    // an upwind flux may damp faster than the acoustic speed (AUSM+-up's
    // pressure diffusion at low Mach): its own largest speed (fluxPredictor)
    // then bounds the face's wave speed from below. The central fluxes keep
    // shockFluidMRF's estimate unchanged.
    const bool upwind =
        fluxType_ == fluxType::AUSMPlusUp || fluxType_ == fluxType::HLLC
     || fluxType_ == fluxType::Roe;
    const scalarField& amaxSfI = amaxSf_().primitiveField();

    scalarField D(V*rDt);
    scalarField lam(own.size());
    forAll(lam, f)
    {
        const label P = own[f], N = nei[f];
        const scalar q = 0.5*((UI[P] + UI[N]) & Sf[f]) - fPhi[f];
        lam[f] = lamFactor*(mag(q) + max(c[P], c[N])*magSf[f]);
        if (upwind)
        {
            lam[f] = max(lam[f], lamFactor*amaxSfI[f]);
        }
        if (!inviscid)
        {
            const scalarField& nuEff = tnuEff().primitiveField();
            lam[f] += 2.0*(nuEff[P] + nuEff[N])*magSf[f]*dCoeffs[f];
        }
        D[P] += 0.5*lam[f];
        D[N] += 0.5*lam[f];
    }
    // the neighbours' state across coupled faces
    List<scalarField> rhoN, EN, gN, e0N, cN, nuN;
    List<vectorField> mN, UN;
    if (anyCoupled)
    {
        rhoN = nbrValues(rhoI, "lusgsRho");
        mN = nbrValues(mI, "lusgsM");
        EN = nbrValues(EI, "lusgsE");
        gN = nbrValues(g, "lusgsGamma");
        e0N = nbrValues(e0, "lusgsE0");
        cN = nbrValues(c, "lusgsC");
        UN = nbrValues(UI, "lusgsU");
        if (!inviscid)
        {
            nuN = nbrValues(tnuEff().primitiveField(), "lusgsNu");
        }
    }

    List<scalarField> lamB(mesh.boundary().size());
    forAll(mesh.boundary(), patchi)
    {
        const fvPatch& pp = mesh.boundary()[patchi];
        const labelUList& fc = pp.faceCells();
        const vectorField& Sfb = pp.Sf();
        const scalarField& magSfb = pp.magSf();
        const vectorField& Ub = U.boundaryField()[patchi];
        const scalarField& fPhib = framePhi_.boundaryField()[patchi];
        if (isCoupled[patchi])
        {
            // as an internal face, from the cells on both sides
            const scalarField& amaxSfb = amaxSf_().boundaryField()[patchi];
            const scalarField& dCb = pp.deltaCoeffs();
            scalarField& lb = lamB[patchi];
            lb.setSize(fc.size());
            forAll(fc, k)
            {
                const label P = fc[k];
                const scalar q =
                    0.5*((UI[P] + UN[patchi][k]) & Sfb[k]) - fPhib[k];
                lb[k] =
                    lamFactor
                   *(mag(q) + max(c[P], cN[patchi][k])*magSfb[k]);
                if (upwind)
                {
                    lb[k] = max(lb[k], lamFactor*amaxSfb[k]);
                }
                if (!inviscid)
                {
                    const scalarField& nuEff = tnuEff().primitiveField();
                    lb[k] +=
                        2.0*(nuEff[P] + nuN[patchi][k])*magSfb[k]*dCb[k];
                }
                D[P] += 0.5*lb[k];
            }
            continue;
        }
        forAll(fc, k)
        {
            const scalar q = (Ub[k] & Sfb[k]) - fPhib[k];
            D[fc[k]] += 0.5*lamFactor*(mag(q) + c[fc[k]]*magSfb[k]);
        }
    }

    // ---- the flux of a cell's state through a face (area vector S, the
    // frame's volume flux through it fphi)

    // (gj, e0j: the cell's ratio of heats and energy reference)
    auto fluxG = [&]
    (
        const scalar r, const vector& m, const scalar E,
        const scalar gj, const scalar e0j,
        const vector& S, const scalar fphi,
        scalar& Fr, vector& Fm, scalar& FE
    )
    {
        const vector u(m/r);
        const scalar pj = (gj - 1.0)*(E - 0.5*(m & u) - r*e0j);
        const scalar qa = u & S;
        const scalar q = qa - fphi;
        Fr = r*q;
        Fm = m*q + pj*S;
        FE = E*q + pj*qa;
    };

    // the change of the flux of neighbour j's state through S caused by
    // its provisional change (dR, dM, dE)[j]. A provisional state whose
    // density or pressure is not above a tenth of the cell's present value
    // (a large change early in a violent start) is not used as it is: the
    // change is scaled by theta (halved until the state is physical) and
    // the flux difference of the whole change taken as
    // (F(W + theta dW) - F(W))/theta, exact for a linear flux. Where the
    // state is physical theta is 1 and the arithmetic is what it was. (A
    // tenth: the update itself keeps a fifth of the present density and
    // pressure, so a provisional state below a tenth would be cut back
    // anyway; above it u = m/rho, p and the flux stay finite.) Such cells
    // are counted (guarded) and the controller treats them as a step too
    // long.
    boolList guarded(nCells, false);
    const scalar physFrac = 0.1;
    // (the state of the neighbour: r0, m0, E0, its gamma gj, energy
    // reference e0j and present pressure p0; returns whether its change
    // had to be scaled)
    auto fluxChangeG = [&]
    (
        const scalar r0, const vector& m0, const scalar E0,
        const scalar gj, const scalar e0j, const scalar p0,
        const scalar dRj, const vector& dMj, const scalar dEj,
        const vector& S, const scalar fphi,
        scalar& dFr, vector& dFm, scalar& dFE
    ) -> bool
    {
        scalar F0r, F1r, F0E, F1E;
        vector F0m, F1m;
        fluxG(r0, m0, E0, gj, e0j, S, fphi, F0r, F0m, F0E);
        scalar theta = 1;
        for (label it = 0; it < 40; it++)
        {
            const scalar r1 = r0 + theta*dRj;
            if (r1 > physFrac*r0)
            {
                const vector m1(m0 + theta*dMj);
                const scalar p1 =
                    (gj - 1.0)*(E0 + theta*dEj - 0.5*(m1 & m1)/r1 - r1*e0j);
                if (p1 > physFrac*p0)
                {
                    break;
                }
            }
            theta *= 0.5;
        }
        if (theta < 1)
        {
            fluxG
            (
                r0 + theta*dRj, m0 + theta*dMj, E0 + theta*dEj,
                gj, e0j, S, fphi, F1r, F1m, F1E
            );
            dFr = (F1r - F0r)/theta;
            dFm = (F1m - F0m)/theta;
            dFE = (F1E - F0E)/theta;
            return true;
        }
        fluxG(r0 + dRj, m0 + dMj, E0 + dEj, gj, e0j, S, fphi, F1r, F1m, F1E);
        dFr = F1r - F0r;
        dFm = F1m - F0m;
        dFE = F1E - F0E;
        return false;
    };
    // (a neighbour j inside this mesh)
    auto fluxChange = [&]
    (
        const label j, const scalar dRj, const vector& dMj,
        const scalar dEj, const vector& S, const scalar fphi,
        scalar& dFr, vector& dFm, scalar& dFE
    )
    {
        if
        (
            fluxChangeG
            (
                rhoI[j], mI[j], EI[j], g[j], e0[j], pI[j], dRj, dMj, dEj,
                S, fphi, dFr, dFm, dFE
            )
        )
        {
            guarded[j] = true;
        }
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

    // the off-diagonal term of cell i's row from its neighbour j across
    // internal face f, with the area vector S out of cell i: added to
    // (br, bm, bE)
    auto offDiag = [&]
    (
        const label f, const label j, const vector& S, const scalar fphi,
        scalar& br, vector& bm, scalar& bE
    )
    {
        scalar dFr, dFE;
        vector dFm;
        fluxChange(j, dR[j], dM[j], dE[j], S, fphi, dFr, dFm, dFE);
        br += 0.5*(dFr - lam[f]*dR[j]);
        bm += 0.5*(dFm - lam[f]*dM[j]);
        bE += 0.5*(dFE - lam[f]*dE[j]);
    };

    // the same terms from the neighbours across coupled faces, from their
    // changes as they stand now (exchanged), summed per cell
    scalarField cR, cE;
    vectorField cM;
    auto coupledTerms = [&]()
    {
        const List<scalarField> dRN(nbrValues(dR, "lusgsdRho"));
        const List<vectorField> dMN(nbrValues(dM, "lusgsdM"));
        const List<scalarField> dEN(nbrValues(dE, "lusgsdE"));
        cR.setSize(nCells);
        cM.setSize(nCells);
        cE.setSize(nCells);
        cR = 0;
        cM = Zero;
        cE = 0;
        forAll(coupledPatches, pi)
        {
            const label patchi = coupledPatches[pi];
            const fvPatch& pp = mesh.boundary()[patchi];
            const labelUList& fc = pp.faceCells();
            const vectorField& Sfb = pp.Sf();
            const scalarField& fPhib = framePhi_.boundaryField()[patchi];
            const scalarField& lb = lamB[patchi];
            forAll(fc, k)
            {
                const label i = fc[k];
                const scalar r0 = rhoN[patchi][k];
                const vector& m0 = mN[patchi][k];
                const scalar E0 = EN[patchi][k];
                const scalar gk = gN[patchi][k], e0k = e0N[patchi][k];
                const scalar p0 =
                    (gk - 1.0)*(E0 - 0.5*(m0 & m0)/r0 - r0*e0k);
                scalar dFr, dFE;
                vector dFm;
                if
                (
                    fluxChangeG
                    (
                        r0, m0, E0, gk, e0k, p0, dRN[patchi][k],
                        dMN[patchi][k], dEN[patchi][k], Sfb[k], fPhib[k],
                        dFr, dFm, dFE
                    )
                )
                {
                    // (counted on this side, at the cell beside the face)
                    guarded[i] = true;
                }
                cR[i] += 0.5*(dFr - lb[k]*dRN[patchi][k]);
                cM[i] += 0.5*(dFm - lb[k]*dMN[patchi][k]);
                cE[i] += 0.5*(dFE - lb[k]*dEN[patchi][k]);
            }
        }
    };

    // ---- forward sweep: the neighbours of lower number are known
    // (those across coupled faces have not changed yet: zero)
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
            scalar dFr, dFE;
            vector dFm;
            fluxChange(j, dR[j], dM[j], dE[j], S, fphi, dFr, dFm, dFE);
            br -= 0.5*(dFr - lam[f]*dR[j]);
            bm -= 0.5*(dFm - lam[f]*dM[j]);
            bE -= 0.5*(dFE - lam[f]*dE[j]);
        }

        dR[i] = br/D[i];
        dM[i] = solveMomentum(i, bm);
        dE[i] = bE/D[i];
    }

    // the forward sweep's changes across the coupled faces
    if (anyCoupled)
    {
        coupledTerms();
    }

    // ---- backward sweep: the neighbours of higher number, and those
    // across coupled faces as the forward sweep left them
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
            scalar dFr, dFE;
            vector dFm;
            fluxChange(j, dR[j], dM[j], dE[j], S, fphi, dFr, dFm, dFE);
            br += 0.5*(dFr - lam[f]*dR[j]);
            bm += 0.5*(dFm - lam[f]*dM[j]);
            bE += 0.5*(dFE - lam[f]*dE[j]);
        }
        if (anyCoupled)
        {
            br += cR[i];
            bm += cM[i];
            bE += cE[i];
        }

        dR[i] -= br/D[i];
        dM[i] -= solveMomentum(i, bm);
        dE[i] -= bE/D[i];
    }

    // ---- further sweep pairs (implicitSweeps > 1): symmetric
    // Gauss-Seidel on the same linear system, every neighbour at its
    // latest value (across coupled faces: as exchanged before the sweep).
    // bL keeps the right-hand side less the lower neighbours' terms of the
    // forward sweep, which the backward sweep reuses.
    if (nSweeps > 1)
    {
        scalarField bLr(nCells), bLE(nCells);
        vectorField bLm(nCells);
        for (label sweep = 1; sweep < nSweeps; sweep++)
        {
            if (anyCoupled)
            {
                coupledTerms();
            }
            for (label i = 0; i < nCells; i++)
            {
                scalar br = 0;
                vector bm(Zero);
                scalar bE = 0;
                for (label k = losortStart[i]; k < losortStart[i + 1]; k++)
                {
                    const label f = losort[k];
                    offDiag(f, own[f], -Sf[f], -fPhi[f], br, bm, bE);
                }
                bLr[i] = RrhoI[i]*V[i] - br;
                bLm[i] = RUI[i]*V[i] - bm;
                bLE[i] = REI[i]*V[i] - bE;
                br = 0;
                bm = Zero;
                bE = 0;
                for (label f = ownStart[i]; f < ownStart[i + 1]; f++)
                {
                    offDiag(f, nei[f], Sf[f], fPhi[f], br, bm, bE);
                }
                if (anyCoupled)
                {
                    br += cR[i];
                    bm += cM[i];
                    bE += cE[i];
                }
                dR[i] = (bLr[i] - br)/D[i];
                dM[i] = solveMomentum(i, bLm[i] - bm);
                dE[i] = (bLE[i] - bE)/D[i];
            }
            if (anyCoupled)
            {
                coupledTerms();
            }
            for (label i = nCells - 1; i >= 0; i--)
            {
                scalar br = 0;
                vector bm(Zero);
                scalar bE = 0;
                for (label f = ownStart[i]; f < ownStart[i + 1]; f++)
                {
                    offDiag(f, nei[f], Sf[f], fPhi[f], br, bm, bE);
                }
                if (anyCoupled)
                {
                    br += cR[i];
                    bm += cM[i];
                    bE += cE[i];
                }
                dR[i] = (bLr[i] - br)/D[i];
                dM[i] = solveMomentum(i, bLm[i] - bm);
                dE[i] = (bLE[i] - bE)/D[i];
            }
        }
    }

    // ---- update. With the automatic Courant number no cell's density or
    // pressure changes by more than maxUpdate (a fifth) of its value in one
    // step: a larger change is scaled back in that cell (the steady state
    // is not touched by it), and how many cells wanted more tells the
    // controller whether the step was too long (updateCfl). In every case
    // density and pressure stay positive: a change that would take either
    // below a fifth of its value is halved until it does not.
    const scalar maxUpd = autoCfl_ ? maxUpdate_ : 0;
    label nLimited = 0, nDanger = 0, nBig = 0, nMid = 0;
    scalar maxRel = 0, chgMax = 0;
    scalarField rhoNew(nCells);
    vectorField UNew(nCells);
    scalarField eNew(nCells);
    forAll(rhoNew, i)
    {
        scalar w = 1;
        scalar r = 0, pj = 0;
        vector m(Zero);
        scalar E = 0;
        if (maxUpd > 0)
        {
            // what the whole change would do to density and pressure
            const scalar r1 = rhoI[i] + dR[i];
            const vector m1(mI[i] + dM[i]);
            const scalar E1 = EI[i] + dE[i];
            // (a density that is all but gone: no pressure from it, |m|^2/r
            // would overflow)
            const scalar p1 =
                r1 > small*rhoI[i]
              ? (g[i] - 1.0)*(E1 - 0.5*(m1 & m1)/r1 - r1*e0[i])
              : -great;
            const scalar chg =
                max(mag(dR[i])/rhoI[i], mag(p1 - pI[i])/pI[i]);
            chgMax = max(chgMax, chg);
            if (!(r1 > 0.2*rhoI[i] && p1 > 0.2*pI[i])) nDanger++;
            if (chg > maxUpd)
            {
                nBig++;
                w = maxUpd/chg;
            }
            else if (chg > 0.5*maxUpd)
            {
                nMid++;
            }
        }
        for (label it = 0; it < 6; it++)
        {
            r = rhoI[i] + w*dR[i];
            m = mI[i] + w*dM[i];
            E = EI[i] + w*dE[i];
            pj =
                r > small*rhoI[i]
              ? (g[i] - 1.0)*(E - 0.5*(m & m)/r - r*e0[i])
              : -1;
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
    const scalar resRho = Foam::sqrt(gSumSqr(RrhoI)/nAll);
    const scalar resU = Foam::sqrt(gSum(magSqr(RUI))/nAll);
    // (the energy above its reference: with OpenFOAM's reference energy the
    // residual of rho E is e0 times the mass residual and little else)
    const scalar resEs = Foam::sqrt(gSumSqr(scalarField(REI - e0*RrhoI))/nAll);
    label nGuarded = 0;
    forAll(guarded, i)
    {
        if (guarded[i]) nGuarded++;
    }
    reduce(nGuarded, sumOp<label>());
    reduce(nLimited, sumOp<label>());
    reduce(nDanger, sumOp<label>());
    reduce(nBig, sumOp<label>());
    reduce(nMid, sumOp<label>());
    reduce(chgMax, maxOp<scalar>());
    if (maxUpd <= 0)
    {
        // (no limit on the change: only the cells held back to stay positive)
        nDanger = nLimited;
    }
    Info<< "Implicit step: residual rho = " << resRho
        << ", rhoU = " << resU
        << ", rhoE = " << Foam::sqrt(gSumSqr(REI)/nAll)
        << ", rhoE above its reference = " << resEs
        << "; largest density change "
        << returnReduce(maxRel, maxOp<scalar>())
        << "; changes held back in "
        << nLimited << " cells";
    if (maxUpd > 0)
    {
        Info<< "; largest change of density or pressure wanted " << chgMax
            << " (" << nBig << " cells above " << maxUpd << ", "
            << nDanger << " of them to stay positive)";
    }
    if (nGuarded > 0)
    {
        Info<< "; provisional states not physical in " << nGuarded
            << " cells (their change scaled in the sweeps)";
    }
    Info<< endl;

    updateCfl
    (
        resRho, resU, resEs, nDanger, nBig, nMid, chgMax, label(nAll + 0.5),
        nGuarded
    );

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
