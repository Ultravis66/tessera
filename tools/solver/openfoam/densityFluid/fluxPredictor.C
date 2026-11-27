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
#include "gradScheme.H"
#include "IStringStream.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace
{
    using namespace Foam;

    // ---- Venkatakrishnan's reconstruction (fvSchemes reconstruction
    // Venkatakrishnan)
    //
    // V. Venkatakrishnan, Convergence to steady state solutions of the Euler
    // equations on unstructured grids with limiters. J. Comput. Phys. 118
    // (1995) 120-130.

    //- The limiter of one face of a cell: d2 the unlimited change from the
    //  cell centre to the face centre, d1 the room to the largest (d2 > 0)
    //  or smallest (d2 < 0) value of the cell and its neighbours, eps2 the
    //  threshold (K h)^3. The published form
    //      [(d1^2 + eps2) d2 + 2 d2^2 d1] / [d2 (d1^2 + 2 d2^2 + d1 d2 + eps2)]
    //  with d2 cancelled (d1 and d2 have the same sign or d1 is 0, so the
    //  denominator is at least 2 d2^2), held to 1 (it exceeds 1 a little
    //  where d1 > 2 d2)
    inline scalar venkatakrishnan
    (
        const scalar d1,
        const scalar d2,
        const scalar eps2
    )
    {
        const scalar den = sqr(d1) + 2*sqr(d2) + d1*d2 + eps2;
        return den > 0 ? min((sqr(d1) + eps2 + 2*d2*d1)/den, scalar(1)) : 1;
    }

    //- The gradient scaled by the limiter: a scalar's by its factor; a
    //  vector's column by column, column j (d(U_j)/dx_i) by the factor of
    //  component j
    inline vector limitGrad(const vector& g, const scalar psi)
    {
        return psi*g;
    }

    inline tensor limitGrad(const tensor& g, const vector& psi)
    {
        return tensor
        (
            g.xx()*psi.x(), g.xy()*psi.y(), g.xz()*psi.z(),
            g.yx()*psi.x(), g.yy()*psi.y(), g.yz()*psi.z(),
            g.zx()*psi.x(), g.zy()*psi.y(), g.zz()*psi.z()
        );
    }

    //- The limited gradient psi grad q of every cell. The threshold eps2 is
    //  the cell's (K h)^3, or where rangeFraction > 0 the same for all cells,
    //  (rangeFraction (max - min))^2 per component with max and min over
    //  the whole mesh (Wang's form: free of units and of the mesh's size).
    //  qmin and qmax are
    //  taken over the cell, its face neighbours (across processor and
    //  cyclic patches too) and the values on its boundary faces; psi is the
    //  smallest factor of the cell's faces (1 where the change to a face is
    //  at the level of rounding). The result's coupled patches are
    //  evaluated, so a processor patch holds the neighbour's limited
    //  gradient.
    template<class Type>
    tmp<VolField<typename outerProduct<vector, Type>::type>>
    venkatakrishnanGrad
    (
        const VolField<Type>& vf,
        const VolField<typename outerProduct<vector, Type>::type>& grad,
        const scalarField& eps2,
        const scalar rangeFraction
    )
    {
        typedef typename outerProduct<vector, Type>::type GradType;

        const fvMesh& mesh = vf.mesh();
        const labelUList& own = mesh.owner();
        const labelUList& nei = mesh.neighbour();
        const vectorField& C = mesh.C().primitiveField();
        const vectorField& Cf = mesh.Cf().primitiveField();
        const scalarField& magSf = mesh.magSf().primitiveField();
        const Field<Type>& q = vf.primitiveField();
        const Field<GradType>& g = grad.primitiveField();

        // the extremes over each cell and its neighbours
        Field<Type> qMin(q);
        Field<Type> qMax(q);
        forAll(own, f)
        {
            if (magSf[f] < vSmall) continue;
            const label P = own[f], N = nei[f];
            qMin[P] = min(qMin[P], q[N]);
            qMax[P] = max(qMax[P], q[N]);
            qMin[N] = min(qMin[N], q[P]);
            qMax[N] = max(qMax[N], q[P]);
        }
        forAll(mesh.boundary(), patchi)
        {
            const fvPatch& pp = mesh.boundary()[patchi];
            const labelUList& fc = pp.faceCells();
            const scalarField& magSfb = pp.magSf();
            const Field<Type> qb
            (
                pp.coupled()
              ? vf.boundaryField()[patchi].patchNeighbourField()
              : tmp<Field<Type>>(vf.boundaryField()[patchi])
            );
            forAll(fc, k)
            {
                // (zero-area faces: the original faces of a non-conformal
                // couple carry no flux)
                if (magSfb[k] < vSmall) continue;
                qMin[fc[k]] = min(qMin[fc[k]], qb[k]);
                qMax[fc[k]] = max(qMax[fc[k]], qb[k]);
            }
        }

        // a change to a face below this counts as rounding
        const scalar tiny =
            1e-12*max(gMax(mag(q)()), rootVSmall);

        // Wang's threshold: from the range of each component over the mesh
        Type range2(pTraits<Type>::zero);
        if (rangeFraction > 0)
        {
            const Type qTop(gMax(q)), qBottom(gMin(q));
            for (direction c = 0; c < pTraits<Type>::nComponents; c++)
            {
                setComponent(range2, c) = sqr
                (
                    rangeFraction
                   *(component(qTop, c) - component(qBottom, c))
                );
            }
        }

        Field<Type> psi(q.size(), pTraits<Type>::one);

        auto limit = [&](const label i, const vector& d)
        {
            const Type d2(d & g[i]);
            for (direction c = 0; c < pTraits<Type>::nComponents; c++)
            {
                const scalar d2c = component(d2, c);
                if (mag(d2c) <= tiny) continue;
                const scalar d1c =
                    d2c > 0
                  ? component(qMax[i], c) - component(q[i], c)
                  : component(qMin[i], c) - component(q[i], c);
                scalar& psic = setComponent(psi[i], c);
                psic = min
                (
                    psic,
                    venkatakrishnan
                    (
                        d1c,
                        d2c,
                        rangeFraction > 0 ? component(range2, c) : eps2[i]
                    )
                );
            }
        };

        forAll(own, f)
        {
            if (magSf[f] < vSmall) continue;
            limit(own[f], Cf[f] - C[own[f]]);
            limit(nei[f], Cf[f] - C[nei[f]]);
        }
        forAll(mesh.boundary(), patchi)
        {
            const fvPatch& pp = mesh.boundary()[patchi];
            const labelUList& fc = pp.faceCells();
            const vectorField& Cfb = pp.Cf();
            const scalarField& magSfb = pp.magSf();
            forAll(fc, k)
            {
                if (magSfb[k] < vSmall) continue;
                limit(fc[k], Cfb[k] - C[fc[k]]);
            }
        }

        tmp<VolField<GradType>> tlg
        (
            VolField<GradType>::New
            (
                "limitedGrad(" + vf.name() + ')',
                mesh,
                dimensioned<GradType>(grad.dimensions(), Zero)
            )
        );
        VolField<GradType>& lg = tlg.ref();
        forAll(g, i)
        {
            lg.primitiveFieldRef()[i] = limitGrad(g[i], psi[i]);
        }
        lg.correctBoundaryConditions();

        return tlg;
    }

    //- The two states of every face: the value of the cell on each side plus
    //  its limited gradient times the distance from its centre to the face
    //  centre (without a gradient: the cell values). On a coupled patch
    //  (processor, cyclic, non-conformal) the neighbour side is formed from
    //  the neighbour cell's value, limited gradient and centre as on an
    //  internal face (delta() is the vector from the owner's centre to the
    //  neighbour's, transformed to this side); on any other patch both
    //  sides are the boundary value.
    template<class Type>
    void faceStates
    (
        const VolField<Type>& vf,
        const VolField<typename outerProduct<vector, Type>::type>* lgPtr,
        SurfaceField<Type>& L,
        SurfaceField<Type>& R
    )
    {
        typedef typename outerProduct<vector, Type>::type GradType;

        const fvMesh& mesh = vf.mesh();
        const labelUList& own = mesh.owner();
        const labelUList& nei = mesh.neighbour();
        const vectorField& C = mesh.C().primitiveField();
        const vectorField& Cf = mesh.Cf().primitiveField();
        const Field<Type>& q = vf.primitiveField();

        Field<Type>& LI = L.primitiveFieldRef();
        Field<Type>& RI = R.primitiveFieldRef();
        forAll(own, f)
        {
            const label P = own[f], N = nei[f];
            LI[f] = q[P];
            RI[f] = q[N];
            if (lgPtr)
            {
                const Field<GradType>& lg = lgPtr->primitiveField();
                LI[f] += (Cf[f] - C[P]) & lg[P];
                RI[f] += (Cf[f] - C[N]) & lg[N];
            }
        }

        forAll(mesh.boundary(), patchi)
        {
            const fvPatch& pp = mesh.boundary()[patchi];
            Field<Type>& Lb = L.boundaryFieldRef()[patchi];
            Field<Type>& Rb = R.boundaryFieldRef()[patchi];
            const fvPatchField<Type>& pvf = vf.boundaryField()[patchi];

            if (pp.coupled())
            {
                Lb = pvf.patchInternalField();
                Rb = pvf.patchNeighbourField();
                if (lgPtr)
                {
                    const labelUList& fc = pp.faceCells();
                    const Field<GradType>& lg = lgPtr->primitiveField();
                    const Field<GradType> lgN
                    (
                        lgPtr->boundaryField()[patchi].patchNeighbourField()
                    );
                    const vectorField dOwn(pp.Cf() - pp.Cn());
                    const vectorField dNei(dOwn - pp.delta());
                    forAll(fc, k)
                    {
                        Lb[k] += dOwn[k] & lg[fc[k]];
                        Rb[k] += dNei[k] & lgN[k];
                    }
                }
            }
            else
            {
                Lb = pvf;
                Rb = pvf;
            }
        }
    }

    //- Where the reconstructed density or temperature of a face side is
    //  not positive, that side takes the cell's values (rho, U, T); returns
    //  the number of such sides
    label keepPositive
    (
        scalarField& r, vectorField& u, scalarField& t,
        const scalarField& r0, const vectorField& u0, const scalarField& t0
    )
    {
        label n = 0;
        forAll(r, f)
        {
            if (r[f] <= 0 || t[f] <= 0)
            {
                r[f] = r0[f];
                u[f] = u0[f];
                t[f] = t0[f];
                n++;
            }
        }
        return n;
    }

    //- The upwind fluxes of one set of faces (internal or one patch): the
    //  states on either side, the face area vectors and the normal flux of
    //  the face's own velocity (frame and mesh motion, m3/s)
    template<class Scheme>
    void upwindFaces
    (
        const Scheme& scheme,
        const scalarField& rhoL, const scalarField& rhoR,
        const vectorField& UL, const vectorField& UR,
        const scalarField& pL, const scalarField& pR,
        const scalarField& cL, const scalarField& cR,
        const scalarField& gL, const scalarField& gR,
        const scalarField& eL, const scalarField& eR,
        const vectorField& Sf, const scalarField& magSf,
        const scalarField& facePhi,
        const scalarField& shock,
        scalarField& phi, vectorField& phiUp, scalarField& phiEp,
        vectorField& Uf, scalarField& amaxSf
    )
    {
        forAll(Sf, f)
        {
            const scalar A = magSf[f];
            if (A < vSmall)
            {
                phi[f] = 0;
                phiUp[f] = Zero;
                phiEp[f] = 0;
                Uf[f] = 0.5*(UL[f] + UR[f]);
                amaxSf[f] = 0;
                continue;
            }
            const vector n(Sf[f]/A);
            const scalar w = facePhi[f]/A;

            const densityFluxes::faceState L
            {rhoL[f], UL[f], pL[f], cL[f], gL[f], eL[f]};
            const densityFluxes::faceState R
            {rhoR[f], UR[f], pR[f], cR[f], gR[f], eR[f]};

            const densityFluxes::faceFlux F(scheme(L, R, n, w, shock[f]));

            phi[f] = F.mass*A;
            phiUp[f] = F.momentum*A;
            phiEp[f] = F.energy*A;
            Uf[f] = 0.5*(UL[f] + UR[f]);
            amaxSf[f] = F.waveSpeed*A;
        }
    }
}


// * * * * * * * * * * * * * Private Member Functions  * * * * * * * * * * * //

template<class Type>
Foam::tmp<Foam::VolField<typename Foam::outerProduct<Foam::vector, Type>::type>>
Foam::solvers::densityFluid::reconstructionGrad(const VolField<Type>& vf) const
{
    const word name("reconstructionGrad(" + vf.name() + ')');

    if (reconstructionGradNamed_)
    {
        return fv::gradScheme<Type>::New
        (
            mesh,
            mesh.schemes().grad("grad(reconstruction)")
        )().grad(vf, name);
    }

    IStringStream scheme("leastSquares");
    return fv::gradScheme<Type>::New(mesh, scheme)().grad(vf, name);
}


// * * * * * * * * * * * * * * * Member Functions  * * * * * * * * * * * * * //

void Foam::solvers::densityFluid::fluxPredictor()
{
    if (!pos.valid())
    {
        pos = surfaceScalarField::New
        (
            "pos",
            mesh,
            dimensionedScalar(dimless, 1)
        );

        neg = surfaceScalarField::New
        (
            "neg",
            mesh,
            dimensionedScalar(dimless, -1.0)
        );
    }

    const bool upwind =
        fluxType_ == fluxType::AUSMPlusUp || fluxType_ == fluxType::HLLC
     || fluxType_ == fluxType::Roe;

    const volScalarField& T = thermo.T();
    const volScalarField rPsi("rPsi", 1.0/thermo.psi());
    const volScalarField gamma("gamma", thermo.Cp()/thermo.Cv());
    const volScalarField& e = thermo.he();

    // ---- the left (pos) and right (neg) states

    tmp<surfaceScalarField> trho_pos, trho_neg, trPsi_pos, trPsi_neg;
    tmp<surfaceScalarField> te_pos, te_neg, tc_pos, tc_neg;
    tmp<surfaceScalarField> tgamma_pos, tgamma_neg;
    tmp<surfaceVectorField> trhoU_pos, trhoU_neg, tU_pos, tU_neg;

    if (reconstruction_ == reconstructionType::faceLimited)
    {
        // those of shockFluid: OpenFOAM's limited interpolation schemes
        trho_pos = interpolate(rho, pos());
        trho_neg = interpolate(rho, neg());

        const volVectorField rhoU(rho*U);
        trhoU_pos = interpolate(rhoU, pos(), U.name());
        trhoU_neg = interpolate(rhoU, neg(), U.name());

        tU_pos = surfaceVectorField::New("U_pos", trhoU_pos()/trho_pos());
        tU_neg = surfaceVectorField::New("U_neg", trhoU_neg()/trho_neg());

        trPsi_pos = interpolate(rPsi, pos(), T.name());
        trPsi_neg = interpolate(rPsi, neg(), T.name());

        const volScalarField c("c", sqrt(gamma*rPsi));
        tc_pos = interpolate(c, pos(), T.name());
        tc_neg = interpolate(c, neg(), T.name());

        te_pos = interpolate(e, pos(), T.name());
        te_neg = interpolate(e, neg(), T.name());

        if (upwind)
        {
            tgamma_pos = interpolate(gamma, pos(), T.name());
            tgamma_neg = interpolate(gamma, neg(), T.name());
        }
    }
    else
    {
        // Venkatakrishnan: rho, U and p from the cell values and their
        // limited gradients. The pressure, not the temperature, is
        // reconstructed: at a contact (p and U uniform, rho and T jump) its
        // gradient is zero, so p is exact on both sides and AUSM+-up and
        // HLLC keep the contact at rest exactly; with rho and T reconstructed
        // separately, p_face = rho_face R T_face is off wherever the smooth
        // limiter leaves a slope (measured: |u|/c 2.5e-3 after 200 steps).
        // The rest follows on each side from 1/psi = p/rho:
        //   T      = T_cell (1/psi)/(1/psi)_cell     (exact for a perfect gas)
        //   e      = e_cell + Cv_cell (T - T_cell)    (exact for constant Cv)
        //   gamma  = gamma_cell
        //   c      = sqrt(gamma 1/psi)
        // On boundaries that are not coupled both sides are the boundary
        // values, as with faceLimited.

        const scalarField& V = mesh.V();
        scalarField eps2(V.size());
        forAll(eps2, i)
        {
            eps2[i] = pow3(venkatK_*Foam::cbrt(V[i]));
        }

        const volVectorField lgRho
        (
            venkatakrishnanGrad
            (
                rho, reconstructionGrad(rho)(), eps2, venkatRange_
            )
        );
        const volTensorField lgU
        (
            venkatakrishnanGrad(U, reconstructionGrad(U)(), eps2, venkatRange_)
        );
        const volVectorField lgP
        (
            venkatakrishnanGrad(p, reconstructionGrad(p)(), eps2, venkatRange_)
        );

        auto sides = [&](const volScalarField& vf, const volVectorField* lg)
        {
            Pair<tmp<surfaceScalarField>> s
            (
                surfaceScalarField::New
                (
                    vf.name() + "_pos",
                    mesh,
                    dimensioned<scalar>(vf.dimensions(), 0)
                ),
                surfaceScalarField::New
                (
                    vf.name() + "_neg",
                    mesh,
                    dimensioned<scalar>(vf.dimensions(), 0)
                )
            );
            faceStates(vf, lg, s.first().ref(), s.second().ref());
            return s;
        };

        Pair<tmp<surfaceScalarField>> rhoLR(sides(rho, &lgRho));
        Pair<tmp<surfaceScalarField>> pLR(sides(p, &lgP));
        const Pair<tmp<surfaceScalarField>> rho0(sides(rho, nullptr));
        const Pair<tmp<surfaceScalarField>> p0(sides(p, nullptr));

        Pair<tmp<surfaceVectorField>> ULR, U0;
        forAll(ULR, s)
        {
            const word side(s == 0 ? "_pos" : "_neg");
            ULR[s] = surfaceVectorField::New
            (
                "U" + side,
                mesh,
                dimensionedVector(dimVelocity, Zero)
            );
            U0[s] = surfaceVectorField::New
            (
                "U0" + side,
                mesh,
                dimensionedVector(dimVelocity, Zero)
            );
        }
        faceStates(U, &lgU, ULR.first().ref(), ULR.second().ref());
        faceStates
        (
            U,
            static_cast<const volTensorField*>(nullptr),
            U0.first().ref(),
            U0.second().ref()
        );

        // positivity: a side whose density or pressure (so temperature)
        // would not be positive takes the cell's values
        label nHeld = 0;
        forAll(rhoLR, s)
        {
            surfaceScalarField& r = rhoLR[s].ref();
            surfaceVectorField& u = ULR[s].ref();
            surfaceScalarField& pp = pLR[s].ref();
            nHeld += keepPositive
            (
                r.primitiveFieldRef(), u.primitiveFieldRef(),
                pp.primitiveFieldRef(),
                rho0[s]().primitiveField(), U0[s]().primitiveField(),
                p0[s]().primitiveField()
            );
            forAll(mesh.boundary(), patchi)
            {
                nHeld += keepPositive
                (
                    r.boundaryFieldRef()[patchi],
                    u.boundaryFieldRef()[patchi],
                    pp.boundaryFieldRef()[patchi],
                    rho0[s]().boundaryField()[patchi],
                    U0[s]().boundaryField()[patchi],
                    p0[s]().boundaryField()[patchi]
                );
            }
        }
        reduce(nHeld, sumOp<label>());
        if (nHeld > 0)
        {
            Info<< "densityFluid: reconstruction: cell values taken at "
                << nHeld << " face sides (density or pressure would not"
                << " be positive)" << endl;
        }

        const volScalarField TByRPsi("TByRPsi", T/rPsi);
        const volScalarField Cv("Cv", thermo.Cv());
        const Pair<tmp<surfaceScalarField>> TByRPsiLR(sides(TByRPsi, nullptr));
        const Pair<tmp<surfaceScalarField>> T0(sides(T, nullptr));
        const Pair<tmp<surfaceScalarField>> eLR(sides(e, nullptr));
        const Pair<tmp<surfaceScalarField>> CvLR(sides(Cv, nullptr));
        Pair<tmp<surfaceScalarField>> gammaLR(sides(gamma, nullptr));

        Pair<tmp<surfaceScalarField>> rPsiLR, eFaceLR, cLR;
        forAll(rPsiLR, s)
        {
            const word side(s == 0 ? "_pos" : "_neg");
            rPsiLR[s] = surfaceScalarField::New
            (
                "rPsi" + side,
                pLR[s]()/rhoLR[s]()
            );
            eFaceLR[s] = surfaceScalarField::New
            (
                "e" + side,
                eLR[s]()
              + CvLR[s]()*(TByRPsiLR[s]()*rPsiLR[s]() - T0[s]())
            );
            cLR[s] = surfaceScalarField::New
            (
                "c" + side,
                sqrt(gammaLR[s]()*rPsiLR[s]())
            );

            // boundaries that are not coupled: the boundary values, as the
            // face-limited interpolation gives them
            forAll(mesh.boundary(), patchi)
            {
                if (!mesh.boundary()[patchi].coupled())
                {
                    rPsiLR[s].ref().boundaryFieldRef()[patchi] =
                        rPsi.boundaryField()[patchi];
                    eFaceLR[s].ref().boundaryFieldRef()[patchi] =
                        e.boundaryField()[patchi];
                    cLR[s].ref().boundaryFieldRef()[patchi] =
                        sqrt
                        (
                            gamma.boundaryField()[patchi]
                           *rPsi.boundaryField()[patchi]
                        );
                }
            }
        }

        trho_pos = rhoLR.first();
        trho_neg = rhoLR.second();
        tU_pos = ULR.first();
        tU_neg = ULR.second();
        trhoU_pos = surfaceVectorField::New("rhoU_pos", trho_pos()*tU_pos());
        trhoU_neg = surfaceVectorField::New("rhoU_neg", trho_neg()*tU_neg());
        trPsi_pos = rPsiLR.first();
        trPsi_neg = rPsiLR.second();
        te_pos = eFaceLR.first();
        te_neg = eFaceLR.second();
        tgamma_pos = gammaLR.first();
        tgamma_neg = gammaLR.second();
        tc_pos = cLR.first();
        tc_neg = cLR.second();
    }

    const surfaceScalarField& rho_pos = trho_pos();
    const surfaceScalarField& rho_neg = trho_neg();
    const surfaceVectorField& rhoU_pos = trhoU_pos();
    const surfaceVectorField& rhoU_neg = trhoU_neg();
    const surfaceVectorField& U_pos = tU_pos();
    const surfaceVectorField& U_neg = tU_neg();
    const surfaceScalarField& rPsi_pos = trPsi_pos();
    const surfaceScalarField& rPsi_neg = trPsi_neg();
    const surfaceScalarField& e_pos = te_pos();
    const surfaceScalarField& e_neg = te_neg();
    const surfaceScalarField& c_pos = tc_pos();
    const surfaceScalarField& c_neg = tc_neg();

    const surfaceScalarField p_pos("p_pos", rho_pos*rPsi_pos);
    const surfaceScalarField p_neg("p_neg", rho_neg*rPsi_neg);

    // the normal flux of the faces' own velocity: mesh motion and frame
    surfaceScalarField facePhi("facePhi", framePhi_);
    if (mesh.moving())
    {
        facePhi += mesh.phi();
    }

    if (fluxType_ == fluxType::Kurganov || fluxType_ == fluxType::Tadmor)
    {
        // ---- shockFluid's central fluxes, unchanged

        surfaceScalarField phiv_pos("phiv_pos", U_pos & mesh.Sf());
        surfaceScalarField phiv_neg("phiv_neg", U_neg & mesh.Sf());

        // Make fluxes relative to mesh-motion and to the frame
        phiv_pos -= facePhi;
        phiv_neg -= facePhi;

        const surfaceScalarField cSf_pos("cSf_pos", c_pos*mesh.magSf());
        const surfaceScalarField cSf_neg("cSf_neg", c_neg*mesh.magSf());

        const dimensionedScalar v_zero("v_zero", dimVolume/dimTime, 0);

        const surfaceScalarField ap
        (
            "ap",
            max(max(phiv_pos + cSf_pos, phiv_neg + cSf_neg), v_zero)
        );

        const surfaceScalarField am
        (
            "am",
            min(min(phiv_pos - cSf_pos, phiv_neg - cSf_neg), v_zero)
        );

        const bool tadmor = fluxType_ == fluxType::Tadmor;

        const surfaceScalarField a_pos
        (
            "a_pos",
            tadmor
          ? surfaceScalarField::New("a_pos", mesh, 0.5)
          : ap/(ap - am)
        );

        const surfaceScalarField a_neg("a_neg", 1.0 - a_pos);

        phiv_pos *= a_pos;
        phiv_neg *= a_neg;

        const surfaceScalarField aSf
        (
            "aSf",
            tadmor
          ? -0.5*max(mag(am), mag(ap))
          : am*a_pos
        );

        const surfaceScalarField aphiv_pos("aphiv_pos", phiv_pos - aSf);
        const surfaceScalarField aphiv_neg("aphiv_neg", phiv_neg + aSf);

        phi_ = aphiv_pos*rho_pos + aphiv_neg*rho_neg;

        const surfaceScalarField p12("p12", a_pos*p_pos + a_neg*p_neg);

        phiUp_ = surfaceVectorField::New
        (
            "phiUp",
            (aphiv_pos*rhoU_pos + aphiv_neg*rhoU_neg) + p12*mesh.Sf()
        );

        // with the pressure work made absolute (mesh motion, frame)
        phiEp_ = surfaceScalarField::New
        (
            "phiEp",
            aphiv_pos*(rho_pos*(e_pos + 0.5*magSqr(U_pos)) + p_pos)
          + aphiv_neg*(rho_neg*(e_neg + 0.5*magSqr(U_neg)) + p_neg)
          + aSf*(p_pos - p_neg)
          + facePhi*p12
        );

        Uf_ = surfaceVectorField::New("Uf", a_pos*U_pos + a_neg*U_neg);

        amaxSf_ = surfaceScalarField::New
        (
            "amaxSf",
            max(mag(aphiv_pos), mag(aphiv_neg))
        );

        return;
    }

    // ---- upwind fluxes, face by face (faceFluxes.H)

    const surfaceScalarField& gamma_pos = tgamma_pos();
    const surfaceScalarField& gamma_neg = tgamma_neg();

    phiUp_ = surfaceVectorField::New
    (
        "phiUp",
        mesh,
        dimensionedVector(phi_.dimensions()*dimVelocity, Zero)
    );
    phiEp_ = surfaceScalarField::New
    (
        "phiEp",
        mesh,
        dimensionedScalar(phi_.dimensions()*dimVelocity*dimVelocity, 0)
    );
    Uf_ = surfaceVectorField::New
    (
        "Uf",
        mesh,
        dimensionedVector(dimVelocity, Zero)
    );
    amaxSf_ = surfaceScalarField::New
    (
        "amaxSf",
        mesh,
        dimensionedScalar(dimVolume/dimTime, 0)
    );

    surfaceVectorField& phiUp = phiUp_.ref();
    surfaceScalarField& phiEp = phiEp_.ref();
    surfaceVectorField& Uf = Uf_.ref();
    surfaceScalarField& amaxSf = amaxSf_.ref();

    // Roe's carbuncle fix: the faces where HLLE is taken (1), else 0
    const tmp<surfaceScalarField> tshock
    (
        fluxType_ == fluxType::Roe && carbuncleFix_
      ? shockFaces()
      : surfaceScalarField::New
        (
            "shockFaces",
            mesh,
            dimensionedScalar(dimless, 0)
        )
    );
    const surfaceScalarField& shock = tshock();

    auto apply = [&](const auto& scheme)
    {
        upwindFaces
        (
            scheme,
            rho_pos.primitiveField(), rho_neg.primitiveField(),
            U_pos.primitiveField(), U_neg.primitiveField(),
            p_pos.primitiveField(), p_neg.primitiveField(),
            c_pos.primitiveField(), c_neg.primitiveField(),
            gamma_pos.primitiveField(), gamma_neg.primitiveField(),
            e_pos.primitiveField(), e_neg.primitiveField(),
            mesh.Sf().primitiveField(), mesh.magSf().primitiveField(),
            facePhi.primitiveField(), shock.primitiveField(),
            phi_.primitiveFieldRef(), phiUp.primitiveFieldRef(),
            phiEp.primitiveFieldRef(), Uf.primitiveFieldRef(),
            amaxSf.primitiveFieldRef()
        );

        // boundary faces: on a coupled patch (processor, cyclic) pos and
        // neg are the two sides; elsewhere both are the boundary value,
        // and the flux is the physical flux of the boundary state
        forAll(mesh.boundary(), patchi)
        {
            upwindFaces
            (
                scheme,
                rho_pos.boundaryField()[patchi],
                rho_neg.boundaryField()[patchi],
                U_pos.boundaryField()[patchi], U_neg.boundaryField()[patchi],
                p_pos.boundaryField()[patchi], p_neg.boundaryField()[patchi],
                c_pos.boundaryField()[patchi], c_neg.boundaryField()[patchi],
                gamma_pos.boundaryField()[patchi],
                gamma_neg.boundaryField()[patchi],
                e_pos.boundaryField()[patchi], e_neg.boundaryField()[patchi],
                mesh.Sf().boundaryField()[patchi],
                mesh.magSf().boundaryField()[patchi],
                facePhi.boundaryField()[patchi],
                shock.boundaryField()[patchi],
                phi_.boundaryFieldRef()[patchi],
                phiUp.boundaryFieldRef()[patchi],
                phiEp.boundaryFieldRef()[patchi],
                Uf.boundaryFieldRef()[patchi],
                amaxSf.boundaryFieldRef()[patchi]
            );
        }
    };

    if (fluxType_ == fluxType::AUSMPlusUp)
    {
        const densityFluxes::AUSMPlusUpCoeffs& k = ausmCoeffs_;
        apply
        (
            [&k]
            (
                const densityFluxes::faceState& L,
                const densityFluxes::faceState& R,
                const vector& n,
                const scalar w,
                const scalar
            )
            {
                return densityFluxes::AUSMPlusUp(L, R, n, w, k);
            }
        );
    }
    else if (fluxType_ == fluxType::Roe)
    {
        const densityFluxes::RoeCoeffs& k = roeCoeffs_;
        apply
        (
            [&k]
            (
                const densityFluxes::faceState& L,
                const densityFluxes::faceState& R,
                const vector& n,
                const scalar w,
                const scalar shock
            )
            {
                return shock > 0.5
                  ? densityFluxes::HLLE(L, R, n, w)
                  : densityFluxes::Roe(L, R, n, w, k);
            }
        );
    }
    else
    {
        apply
        (
            []
            (
                const densityFluxes::faceState& L,
                const densityFluxes::faceState& R,
                const vector& n,
                const scalar w,
                const scalar
            )
            {
                return densityFluxes::HLLC(L, R, n, w);
            }
        );
    }
}


Foam::tmp<Foam::surfaceScalarField>
Foam::solvers::densityFluid::shockFaces() const
{
    // Quirk's cure of the carbuncle (1994): Roe's flux has no dissipation of
    // its own on the faces that lie across a shock's front (they see no jump),
    // and a strong shock aligned with the mesh then breaks up. Every face of a
    // cell next to a strong pressure jump takes HLLE instead, whose
    // dissipation does not depend on the jump across the face. The sensor of a
    // cell is the largest |p_N - p_P|/min(p_N, p_P) over its faces (cell
    // values); a face is flagged where the sensor of either of its cells
    // exceeds shockSensor_. Smooth flow, contacts and boundary layers have no
    // pressure jump between neighbours and keep Roe's flux.

    const volScalarField& p = p_;
    const labelUList& own = mesh.owner();
    const labelUList& nei = mesh.neighbour();
    const scalarField& pI = p.primitiveField();

    tmp<volScalarField> tsensor
    (
        volScalarField::New
        (
            "shockSensor",
            mesh,
            dimensionedScalar(dimless, 0)
        )
    );
    volScalarField& sensor = tsensor.ref();
    scalarField& sI = sensor.primitiveFieldRef();

    forAll(nei, f)
    {
        const scalar pP = pI[own[f]], pN = pI[nei[f]];
        const scalar j = mag(pN - pP)/max(min(pP, pN), vSmall);
        sI[own[f]] = max(sI[own[f]], j);
        sI[nei[f]] = max(sI[nei[f]], j);
    }
    forAll(mesh.boundary(), patchi)
    {
        const fvPatchScalarField& pp = p.boundaryField()[patchi];
        if (pp.coupled())
        {
            const scalarField pN(pp.patchNeighbourField());
            const labelUList& fc = mesh.boundary()[patchi].faceCells();
            forAll(fc, i)
            {
                const scalar pP = pI[fc[i]];
                const scalar j = mag(pN[i] - pP)/max(min(pP, pN[i]), vSmall);
                sI[fc[i]] = max(sI[fc[i]], j);
            }
        }
    }
    sensor.correctBoundaryConditions();

    tmp<surfaceScalarField> tflag
    (
        surfaceScalarField::New
        (
            "shockFaces",
            mesh,
            dimensionedScalar(dimless, 0)
        )
    );
    surfaceScalarField& flag = tflag.ref();
    scalarField& flagI = flag.primitiveFieldRef();

    forAll(nei, f)
    {
        flagI[f] =
            max(sI[own[f]], sI[nei[f]]) > shockSensor_ ? 1 : 0;
    }
    forAll(mesh.boundary(), patchi)
    {
        const fvPatchScalarField& sp = sensor.boundaryField()[patchi];
        scalarField& fp = flag.boundaryFieldRef()[patchi];
        const labelUList& fc = mesh.boundary()[patchi].faceCells();
        if (sp.coupled())
        {
            const scalarField sN(sp.patchNeighbourField());
            forAll(fc, i)
            {
                fp[i] = max(sI[fc[i]], sN[i]) > shockSensor_ ? 1 : 0;
            }
        }
        else
        {
            // (both sides are the boundary value there: Roe and HLLE give
            // the same physical flux)
            forAll(fc, i)
            {
                fp[i] = sI[fc[i]] > shockSensor_ ? 1 : 0;
            }
        }
    }

    return tflag;
}


// ************************************************************************* //
