/*---------------------------------------------------------------------------*\
  =========                 |
  \\      /  F ield         | OpenFOAM: The Open Source CFD Toolbox
   \\    /   O peration     | Website:  https://openfoam.org
    \\  /    A nd           |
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

Description
    Upwind face fluxes of the compressible Euler equations for densityFluid:
    AUSM+-up (Liou 2006), HLLC (Toro, Spruce and Speares 1994), Roe's
    flux-difference splitting (Roe 1981) and HLLE (Einfeldt 1988, Roe's
    fallback at strong shocks), each one plain function of the two states
    either side of a face.

    The face may move with normal speed w (a rotating frame, a moving mesh):
    the normal velocities q = U.n - w are relative to the face, the velocity
    carried is the absolute one, and the energy flux carries the pressure
    work with the absolute normal velocity, p (q + w). This is the form
    shockFluid uses for a moving mesh.

    Everything is per unit face area; the caller multiplies by |Sf|.

    The internal energy e may carry any reference (e0 of the thermo type):
    both fluxes carry e like a passive scalar (mass flux x e on the upwind
    side), so a constant offset only adds e0 x mass flux to the energy flux,
    exactly as it does in the energy equation. Where a sound speed is built
    from an enthalpy (AUSM+-up's critical sound speed, HLLC's Roe average)
    the sensible enthalpy c^2/(gamma - 1) + |U|^2/2 is used, which has no
    reference. Roe's energy eigenvectors carry the Roe average of the
    reference, e0 = e - p/((gamma - 1) rho) on each side, so a constant
    reference again only adds e0 x mass flux.

    References
        M.-S. Liou, A sequel to AUSM, Part II: AUSM+-up for all speeds.
        J. Comput. Phys. 214 (2006) 137-170.
        E.F. Toro, M. Spruce, W. Speares, Restoration of the contact surface
        in the HLL-Riemann solver. Shock Waves 4 (1994) 25-34.
        B. Einfeldt, On Godunov-type methods for gas dynamics.
        SIAM J. Numer. Anal. 25 (1988) 294-318 (wave speed estimates).
        P.L. Roe, Approximate Riemann solvers, parameter vectors, and
        difference schemes. J. Comput. Phys. 43 (1981) 357-372.
        A. Harten, J.M. Hyman, Self adjusting grid methods for
        one-dimensional hyperbolic conservation laws. J. Comput. Phys. 50
        (1983) 235-269 (the entropy fix).
        F. Rieper, A low-Mach number fix for Roe's approximate Riemann
        solver. J. Comput. Phys. 230 (2011) 5263-5287.
        J.J. Quirk, A contribution to the great Riemann solver debate.
        Int. J. Numer. Meth. Fluids 18 (1994) 555-574 (the carbuncle and
        the switch to a dissipative flux at shocks).

\*---------------------------------------------------------------------------*/

#ifndef densityFluidFaceFluxes_H
#define densityFluidFaceFluxes_H

#include "vector.H"
#include "scalar.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{
namespace densityFluxes
{

//- The state on one side of a face (reconstructed)
struct faceState
{
    scalar rho;     //- density
    vector U;       //- absolute velocity
    scalar p;       //- pressure
    scalar c;       //- speed of sound
    scalar gamma;   //- ratio of specific heats
    scalar e;       //- internal energy per unit mass (any reference)
};

//- The flux through a face per unit area
struct faceFlux
{
    scalar mass;        //- kg/(m2 s)
    vector momentum;    //- the flux of absolute momentum, pressure included
    scalar energy;      //- the flux of total energy, pressure work included
    scalar waveSpeed;   //- largest |q| + c either side (for the time step)
};

//- Coefficients of AUSM+-up (Liou 2006, section 3.3; the values there)
struct AUSMPlusUpCoeffs
{
    scalar MachInf;     //- reference (free-stream) Mach number, M_inf
    scalar Kp;          //- pressure diffusion in the mass flux, 0.25
    scalar Ku;          //- velocity diffusion in the pressure flux, 0.75
    scalar sigma;       //- 1.0
    bool critical;      //- interface sound speed from the critical speed
                        //  (Liou's choice, exact stationary normal shocks;
                        //  needs a face that does not move) or else the
                        //  mean of the two speeds of sound
};

//- Coefficients of Roe's flux
struct RoeCoeffs
{
    scalar entropyFix;       //- Harten's threshold on the two acoustic
                             //  waves as a fraction of |q| + c (0.1; 0 off)
    scalar entropyFixLinear; //- the same on the contact and shear waves
                             //  (0: untouched, contacts stay sharp)
    bool lowMachFix;         //- Rieper's: the jump of the normal velocity
                             //  in the acoustic waves times min(1, M)
};


// * * * * * * * * * * * * * AUSM+-up split functions * * * * * * * * * * * //

namespace AUSM
{
    inline scalar M1p(const scalar M) { return 0.5*(M + mag(M)); }
    inline scalar M1m(const scalar M) { return 0.5*(M - mag(M)); }
    inline scalar M2p(const scalar M) { return 0.25*sqr(M + 1); }
    inline scalar M2m(const scalar M) { return -0.25*sqr(M - 1); }

    //- 4th-degree split Mach numbers, beta = 1/8
    inline scalar M4p(const scalar M)
    {
        return mag(M) >= 1 ? M1p(M) : M2p(M)*(1 - 2*M2m(M));
    }
    inline scalar M4m(const scalar M)
    {
        return mag(M) >= 1 ? M1m(M) : M2m(M)*(1 + 2*M2p(M));
    }

    //- 5th-degree split pressure functions with alpha
    inline scalar P5p(const scalar M, const scalar alpha)
    {
        return mag(M) >= 1
          ? M1p(M)/M
          : M2p(M)*((2 - M) - 16*alpha*M*M2m(M));
    }
    inline scalar P5m(const scalar M, const scalar alpha)
    {
        return mag(M) >= 1
          ? M1m(M)/M
          : M2m(M)*((-2 - M) + 16*alpha*M*M2p(M));
    }
}


//- The physical flux of one state through a face moving with normal speed w
inline faceFlux physicalFlux
(
    const faceState& s,
    const vector& n,
    const scalar w
)
{
    const scalar q = (s.U & n) - w;
    const scalar eps = s.e + 0.5*magSqr(s.U);
    faceFlux F;
    F.mass = s.rho*q;
    F.momentum = F.mass*s.U + s.p*n;
    F.energy = F.mass*eps + s.p*(q + w);
    F.waveSpeed = mag(q) + s.c;
    return F;
}


// * * * * * * * * * * * * * * * * AUSM+-up  * * * * * * * * * * * * * * * //

inline faceFlux AUSMPlusUp
(
    const faceState& L,
    const faceState& R,
    const vector& n,
    const scalar w,
    const AUSMPlusUpCoeffs& k
)
{
    const scalar qL = (L.U & n) - w;
    const scalar qR = (R.U & n) - w;

    // interface speed of sound
    scalar a12;
    if (k.critical)
    {
        // a*^2 = 2 (gamma - 1)/(gamma + 1) H with the sensible total enthalpy
        const scalar as2L =
            (2*sqr(L.c) + (L.gamma - 1)*magSqr(L.U))/(L.gamma + 1);
        const scalar as2R =
            (2*sqr(R.c) + (R.gamma - 1)*magSqr(R.U))/(R.gamma + 1);
        const scalar ahL = as2L/max(sqrt(as2L), qL);
        const scalar ahR = as2R/max(sqrt(as2R), -qR);
        a12 = min(ahL, ahR);
    }
    else
    {
        a12 = 0.5*(L.c + R.c);
    }

    const scalar ML = qL/a12;
    const scalar MR = qR/a12;

    // the all-speed scaling
    const scalar Mbar2 = (sqr(qL) + sqr(qR))/(2*sqr(a12));
    const scalar Mo2 = min(scalar(1), max(Mbar2, sqr(k.MachInf)));
    const scalar Mo = sqrt(Mo2);
    const scalar fa = Mo*(2 - Mo);
    const scalar alpha = 3.0/16.0*(-4 + 5*sqr(fa));

    const scalar rho12 = 0.5*(L.rho + R.rho);

    // interface Mach number with the pressure diffusion term
    const scalar M12 =
        AUSM::M4p(ML) + AUSM::M4m(MR)
      - k.Kp/fa*max(1 - k.sigma*Mbar2, scalar(0))
       *(R.p - L.p)/(rho12*sqr(a12));

    // interface pressure with the velocity diffusion term
    const scalar PL = AUSM::P5p(ML, alpha);
    const scalar PR = AUSM::P5m(MR, alpha);
    const scalar p12 =
        PL*L.p + PR*R.p
      - k.Ku*PL*PR*(L.rho + R.rho)*(fa*a12)*(qR - qL);

    const faceState& up = M12 > 0 ? L : R;
    const scalar mdot = a12*M12*up.rho;
    const scalar Hup = up.e + 0.5*magSqr(up.U) + up.p/up.rho;

    faceFlux F;
    F.mass = mdot;
    F.momentum = mdot*up.U + p12*n;
    F.energy = mdot*Hup + p12*w;

    // The speed the time step must allow for: the acoustic one, or the
    // pressure diffusion of the mass flux where that is larger. At low Mach
    // that term is a diffusion of density with coefficient (Kp/fa) a12 dx
    // (1/fa ~ 1/(2 MachInf)): its fastest mode decays at 4 (Kp/fa) a12/dx,
    // which a forward or two-stage step at an acoustic Courant number of
    // 0.5 does not survive (a contact at rest blew up from rounding at
    // MachInf 0.1). Counted as the speed 2 (Kp/fa) a12, a Courant number of
    // 1 just keeps the two-stage step stable for it.
    F.waveSpeed = max
    (
        max(mag(qL) + L.c, mag(qR) + R.c),
        2*k.Kp/fa*max(1 - k.sigma*Mbar2, scalar(0))*a12
    );
    return F;
}


// * * * * * * * * * * * * * * * * * HLLC  * * * * * * * * * * * * * * * * //

//- The HLLC star-state flux on side K: F_K + S_K (U*_K - U_K)
inline faceFlux HLLCStarFlux
(
    const faceState& s,
    const faceFlux& F,
    const vector& n,
    const scalar w,
    const scalar q,
    const scalar S,
    const scalar Ss
)
{
    const scalar eps = s.e + 0.5*magSqr(s.U);
    const scalar rs = s.rho*(S - q)/(S - Ss);
    const vector ms = rs*(s.U + (Ss - q)*n);
    const scalar Es = rs*(eps + (Ss - q)*(Ss + w + s.p/(s.rho*(S - q))));

    faceFlux Fs;
    Fs.mass = F.mass + S*(rs - s.rho);
    Fs.momentum = F.momentum + S*(ms - s.rho*s.U);
    Fs.energy = F.energy + S*(Es - s.rho*eps);
    Fs.waveSpeed = F.waveSpeed;
    return Fs;
}

inline faceFlux HLLC
(
    const faceState& L,
    const faceState& R,
    const vector& n,
    const scalar w
)
{
    const scalar qL = (L.U & n) - w;
    const scalar qR = (R.U & n) - w;

    // Roe averages (sensible enthalpy) for Einfeldt's wave speed estimates
    const scalar sL = sqrt(L.rho), sR = sqrt(R.rho);
    const scalar wL = sL/(sL + sR), wR = 1 - wL;
    const vector Ut(wL*L.U + wR*R.U);
    const scalar HL = sqr(L.c)/(L.gamma - 1) + 0.5*magSqr(L.U);
    const scalar HR = sqr(R.c)/(R.gamma - 1) + 0.5*magSqr(R.U);
    const scalar gt = 0.5*(L.gamma + R.gamma);
    const scalar ct =
        sqrt(max((gt - 1)*(wL*HL + wR*HR - 0.5*magSqr(Ut)), small));
    const scalar qt = (Ut & n) - w;

    const scalar SL = min(qL - L.c, qt - ct);
    const scalar SR = max(qR + R.c, qt + ct);

    // the speed of the contact
    const scalar Ss =
        (R.p - L.p + L.rho*qL*(SL - qL) - R.rho*qR*(SR - qR))
       /(L.rho*(SL - qL) - R.rho*(SR - qR));

    const faceFlux FL(physicalFlux(L, n, w));
    const faceFlux FR(physicalFlux(R, n, w));

    faceFlux F;
    if (SL >= 0)
    {
        F = FL;
    }
    else if (Ss >= 0)
    {
        F = HLLCStarFlux(L, FL, n, w, qL, SL, Ss);
    }
    else if (SR > 0)
    {
        F = HLLCStarFlux(R, FR, n, w, qR, SR, Ss);
    }
    else
    {
        F = FR;
    }
    F.waveSpeed = max(FL.waveSpeed, FR.waveSpeed);
    return F;
}


// * * * * * * * * * * * * * * * Roe and HLLE  * * * * * * * * * * * * * * //

//- Roe's average of the two states, seen from a face moving with normal
//  speed w (the gas model as in HLLC: sensible enthalpy, mean gamma)
struct roeAverage
{
    scalar rho;     //- sqrt(rhoL rhoR)
    vector U;       //- absolute velocity
    scalar Hs;      //- sensible total enthalpy c^2/(gamma - 1) + |U|^2/2
    scalar e0;      //- the energy's reference, e - p/((gamma - 1) rho)
    scalar c;       //- speed of sound
    scalar un;      //- absolute normal velocity U.n
    scalar q;       //- normal velocity relative to the face, U.n - w

    roeAverage
    (
        const faceState& L,
        const faceState& R,
        const vector& n,
        const scalar w
    )
    {
        const scalar sL = sqrt(L.rho), sR = sqrt(R.rho);
        const scalar wL = sL/(sL + sR), wR = 1 - wL;
        rho = sL*sR;
        U = wL*L.U + wR*R.U;
        const scalar HL = sqr(L.c)/(L.gamma - 1) + 0.5*magSqr(L.U);
        const scalar HR = sqr(R.c)/(R.gamma - 1) + 0.5*magSqr(R.U);
        Hs = wL*HL + wR*HR;
        e0 =
            wL*(L.e - L.p/((L.gamma - 1)*L.rho))
          + wR*(R.e - R.p/((R.gamma - 1)*R.rho));
        const scalar gt = 0.5*(L.gamma + R.gamma);
        c = sqrt(max((gt - 1)*(Hs - 0.5*magSqr(U)), small));
        un = U & n;
        q = un - w;
    }
};

//- Harten's entropy fix: |lambda| held to at least (lambda^2 + d^2)/(2 d)
//  below d (d = 0: |lambda|)
inline scalar hartenAbs(const scalar lambda, const scalar d)
{
    const scalar a = mag(lambda);
    return a < d ? (sqr(lambda) + sqr(d))/(2*d) : a;
}

//- Roe's flux-difference splitting: the mean of the two physical fluxes
//  minus half the sum over the waves of |eigenvalue| x strength x right
//  eigenvector, all of the Roe-averaged Jacobian. On a moving face the
//  flux is F0 - w W (F0 the flux through a face at rest), so the Jacobian
//  is A0 - w I: the eigenvectors are those of the face at rest (absolute
//  velocity, absolute normal velocity un) and the eigenvalues are relative
//  to the face, q - c, q, q + c.
inline faceFlux Roe
(
    const faceState& L,
    const faceState& R,
    const vector& n,
    const scalar w,
    const RoeCoeffs& k
)
{
    const roeAverage a(L, R, n, w);

    const scalar dp = R.p - L.p;
    const scalar drho = R.rho - L.rho;
    const vector dU = R.U - L.U;
    const scalar dun = dU & n;
    const vector dUt = dU - dun*n;

    // Rieper (2011): at low Mach the acoustic waves' share of the jump of
    // the normal velocity gives a pressure dissipation of order rho c du,
    // 1/M times too large; scaled by the local Mach number (relative to
    // the face's normal speed) it is of order rho |U| du
    scalar z = 1;
    if (k.lowMachFix)
    {
        z = min
        (
            scalar(1),
            max(mag(L.U - w*n)/L.c, mag(R.U - w*n)/R.c)
        );
    }

    // wave strengths
    const scalar c2 = sqr(a.c);
    const scalar aM = (dp - a.rho*a.c*z*dun)/(2*c2);     // q - c
    const scalar aP = (dp + a.rho*a.c*z*dun)/(2*c2);     // q + c
    const scalar a0 = drho - dp/c2;                      // contact

    // |eigenvalues| with Harten's entropy fix
    const scalar spec = mag(a.q) + a.c;
    const scalar lM = hartenAbs(a.q - a.c, k.entropyFix*spec);
    const scalar lP = hartenAbs(a.q + a.c, k.entropyFix*spec);
    const scalar l0 = hartenAbs(a.q, k.entropyFixLinear*spec);

    const scalar Ht = a.Hs + a.e0;

    const scalar Dmass = lM*aM + lP*aP + l0*a0;
    const vector Dmom =
        lM*aM*(a.U - a.c*n) + lP*aP*(a.U + a.c*n)
      + l0*(a0*a.U + a.rho*dUt);
    const scalar Denergy =
        lM*aM*(Ht - a.un*a.c) + lP*aP*(Ht + a.un*a.c)
      + l0*(a0*(0.5*magSqr(a.U) + a.e0) + a.rho*(a.U & dUt));

    const faceFlux FL(physicalFlux(L, n, w));
    const faceFlux FR(physicalFlux(R, n, w));

    faceFlux F;
    F.mass = 0.5*(FL.mass + FR.mass - Dmass);
    F.momentum = 0.5*(FL.momentum + FR.momentum - Dmom);
    F.energy = 0.5*(FL.energy + FR.energy - Denergy);
    F.waveSpeed = max(FL.waveSpeed, FR.waveSpeed);
    return F;
}

//- HLLE (Harten, Lax, van Leer with Einfeldt's wave speeds, the same as
//  HLLC's): two waves and one averaged state between them, no contact.
//  Roe's flux switches to it at faces near a strong shock.
inline faceFlux HLLE
(
    const faceState& L,
    const faceState& R,
    const vector& n,
    const scalar w
)
{
    const roeAverage a(L, R, n, w);
    const scalar qL = (L.U & n) - w;
    const scalar qR = (R.U & n) - w;
    const scalar SL = min(min(qL - L.c, a.q - a.c), scalar(0));
    const scalar SR = max(max(qR + R.c, a.q + a.c), scalar(0));

    const faceFlux FL(physicalFlux(L, n, w));
    const faceFlux FR(physicalFlux(R, n, w));

    const scalar r = 1/(SR - SL);
    const scalar EL = L.rho*(L.e + 0.5*magSqr(L.U));
    const scalar ER = R.rho*(R.e + 0.5*magSqr(R.U));

    faceFlux F;
    F.mass = r*(SR*FL.mass - SL*FR.mass + SL*SR*(R.rho - L.rho));
    F.momentum =
        r*(SR*FL.momentum - SL*FR.momentum + SL*SR*(R.rho*R.U - L.rho*L.U));
    F.energy = r*(SR*FL.energy - SL*FR.energy + SL*SR*(ER - EL));
    F.waveSpeed = max(FL.waveSpeed, FR.waveSpeed);
    return F;
}


// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace densityFluxes
} // End namespace Foam

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

#endif

// ************************************************************************* //
