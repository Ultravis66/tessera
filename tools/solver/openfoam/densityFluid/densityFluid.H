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

Class
    Foam::solvers::densityFluid

Description
    Density-based solver module for compressible flow, stationary or in one
    steady rotating frame, with a selectable face flux. Built from OpenFOAM's
    shockFluid and our shockFluidMRF (design note:
    docs/design/density_based_solver.md).

    Face flux, system/fvSchemes:

        fluxScheme  AUSMPlusUp;     // Kurganov | Tadmor | AUSMPlusUp | HLLC | Roe

        AUSMPlusUpCoeffs            // optional except MachInf
        {
            MachInf     0.3;        // reference (free-stream) Mach number
            Kp          0.25;
            Ku          0.75;
            sigma       1;
            soundSpeed  critical;   // critical | mean
        }

        RoeCoeffs                   // optional
        {
            entropyFix       0.1;   // Harten's, acoustic waves (0: off)
            entropyFixLinear 0;     // the same on contact and shear waves
            lowMachFix       no;    // Rieper's low-Mach fix
            carbuncleFix     yes;   // HLLE near strong shocks
            shockSensor      0.5;   // ... where |p_N - p_P|/min > this
        }

    Kurganov and Tadmor are shockFluid's central schemes, unchanged.

    Left and right states of every face, system/fvSchemes:

        reconstruction  faceLimited;        // (default) | Venkatakrishnan

        VenkatakrishnanCoeffs { K 5; }      // optional, K 5 by default
        // or VenkatakrishnanCoeffs { rangeFraction 0.05; }  (see below)
        gradSchemes { grad(reconstruction) leastSquares; }  // optional

    faceLimited: those of shockFluid: rho, rho U (scheme of U), and 1/psi,
    c, e, gamma (scheme of T), reconstructed by OpenFOAM's limited
    interpolation schemes reconstruct(rho), reconstruct(U), reconstruct(T).

    Venkatakrishnan: a cell-based reconstruction. rho, U and T get an
    unlimited gradient per cell (grad(reconstruction), leastSquares when
    the entry is absent), scaled by Venkatakrishnan's smooth limiter (one
    factor per cell and variable, per component for U); the face state of
    each side is the cell value plus the limited gradient times the
    distance from the cell centre to the face centre. 1/psi, e, c and gamma
    follow from p/rho (see fluxPredictor.C). The limiter's threshold is the
    published eps^2 = (K h)^3, h = V^(1/3), which depends on the units and
    on the size of the cells in metres (on a mesh of millimetre cells it is
    nil, and the residual stalls as with a sharp limiter), or with
    rangeFraction f > 0 eps = f (max - min) of each variable over the mesh
    (Wang's form), the same for any size and units. Smooth limiters let the residual of
    a steady run with shocks fall to rounding where the face limiters keep
    switching.

    Rotating frame: constant/MRFProperties with one zone over the whole mesh
    (as shockFluidMRF); without the file the frame is off.

    Time stepping, system/fvSolution PIMPLE:
        (default)              one forward step per time step
        nOuterCorrectors 2     two stages (Heun), see pressureCorrector.C
        implicit yes           one matrix-free LU-SGS step, see implicitStep.C

    The residual of the steady equations, R(W) for W = (rho, rho U, rho E),
    is assembled in one place, residual(), from the face fluxes of
    fluxPredictor(); the implicit step and any pseudo-time loop call these
    two.

SourceFiles
    densityFluid.C
    fluxPredictor.C
    residual.C
    implicitStep.C

\*---------------------------------------------------------------------------*/

#ifndef densityFluid_H
#define densityFluid_H

#include "ofCompat.H"
#if OF_VERSION >= 14
    #include "basicFluidSolver.H"
    #include "MRFZones.H"
#else
    #include "fluidSolver.H"
    #include "IOMRFZoneList.H"
#endif
#include "psiThermo.H"
#include "compressibleMomentumTransportModel.H"
#include "fluidThermoThermophysicalTransportModel.H"
#include "faceFluxes.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{
namespace solvers
{

#if OF_VERSION >= 14
    typedef basicFluidSolver densityFluidBase;
    typedef const MRFZones& densityFluidFrames;
#else
    typedef fluidSolver densityFluidBase;
    typedef IOMRFZoneList densityFluidFrames;
#endif

/*---------------------------------------------------------------------------*\
                          Class densityFluid Declaration
\*---------------------------------------------------------------------------*/

class densityFluid
:
    public densityFluidBase
{
public:

    //- The face flux schemes
    enum class fluxType { Kurganov, Tadmor, AUSMPlusUp, HLLC, Roe };

    //- How the left and right states of a face are formed
    enum class reconstructionType { faceLimited, Venkatakrishnan };


protected:

    // Thermophysical properties

        autoPtr<psiThermo> thermoPtr_;
        psiThermo& thermo_;
        volScalarField& p_;

        //- The continuity density field
        volScalarField rho_;


    // Kinematic properties

        volVectorField U_;

        //- Mass flux through the faces (relative to the frame)
        surfaceScalarField phi_;

        //- Kinetic energy, used in the energy equation
        volScalarField K;


    // Transport

        bool inviscid;
        autoPtr<compressible::momentumTransportModel> momentumTransport;
        autoPtr<fluidThermoThermophysicalTransportModel>
            thermophysicalTransport;


    // Controls

        //- The face flux scheme (fvSchemes fluxScheme)
        fluxType fluxType_;

        //- Its name, as given
        word fluxSchemeName_;

        //- AUSM+-up coefficients (fvSchemes AUSMPlusUpCoeffs)
        densityFluxes::AUSMPlusUpCoeffs ausmCoeffs_;

        //- Roe coefficients (fvSchemes RoeCoeffs)
        densityFluxes::RoeCoeffs roeCoeffs_;

        //- Roe: HLLE at the faces of cells next to a strong pressure jump
        //  (RoeCoeffs carbuncleFix), and the jump that counts as strong:
        //  |p_N - p_P|/min(p_N, p_P) between a cell and a face neighbour
        //  (RoeCoeffs shockSensor)
        bool carbuncleFix_;
        scalar shockSensor_;

        //- The reconstruction of the face states (fvSchemes reconstruction)
        reconstructionType reconstruction_;

        //- Venkatakrishnan's K (fvSchemes VenkatakrishnanCoeffs): the
        //  limiter leaves differences below about (K h)^(3/2) alone, h the
        //  cell size V^(1/3)
        scalar venkatK_;

        //- Or the threshold as a fraction of each variable's range over
        //  the mesh (VenkatakrishnanCoeffs rangeFraction; 0: the K form)
        scalar venkatRange_;

        //- The gradient scheme is grad(reconstruction) of gradSchemes
        //  (else leastSquares)
        bool reconstructionGradNamed_;


    // The face fluxes of the current state (set by fluxPredictor)

        //- Left (owner side, "pos") and right (neighbour side, "neg")
        //  directions for the limited interpolation
        tmp<surfaceScalarField> pos;
        tmp<surfaceScalarField> neg;

        //- Momentum flux, pressure included
        tmp<surfaceVectorField> phiUp_;

        //- Total-energy flux, pressure work included
        tmp<surfaceScalarField> phiEp_;

        //- Face velocity for the work of the viscous stress
        tmp<surfaceVectorField> Uf_;

        //- Largest wave speed x face area, for the time step
        tmp<surfaceScalarField> amaxSf_;

        //- Viscous stress flux (set by momentumPredictor or residual)
        tmp<surfaceVectorField> devTau;

        //- Optional LTS reciprocal time-step field
        tmp<volScalarField> trDeltaT;


    // Rotating frame

        densityFluidFrames MRF;

        //- There is a frame (constant/MRFProperties with one zone)
        bool hasFrame_;

        //- Volumetric flux of the frame's velocity, (Omega x r) & Sf
        surfaceScalarField framePhi_;

        //- The frame's angular velocity
        dimensionedVector frameOmega_;


    // Time stepping

        //- Two stages per step: the conserved values after the first
        scalarField stageRho_;
        vectorField stageRhoU_;
        scalarField stageRhoE_;

        //- The implicit step is used (PIMPLE { implicit yes; })
        bool implicit_;

        //- The Courant number of the implicit step is set by the solver
        //  (PIMPLE { cflStart; cflMin; cflMax; }): it starts at cflStart and
        //  is pushed towards cflMax while the residual falls and the step
        //  changes no more than a few cells by over half of maxUpdate; it
        //  is taken down (not below cflMin) when a step was too long: more
        //  than a few cells wanted a change above maxUpdate, a cell would
        //  not have stayed positive, the residual jumped or rose, or it
        //  falls much more slowly than at a lower Courant number
        bool autoCfl_;

        //- The largest change of a cell's density or pressure in one
        //  implicit step, as a share of its value (PIMPLE { maxUpdate; },
        //  0.2; 0: no limit), with the automatic Courant number
        scalar maxUpdate_;

        //- The Courant number of the next step, where it starts, and its
        //  bounds
        scalar cfl_, cflStart_, cflMin_, cflMax_;

        //- A Courant number found too long (not approached nearer than
        //  half; great: none), the good windows of fifty steps since, and
        //  after how many of them it is raised by a quarter (4, doubled
        //  each time it is found too long again)
        scalar cflBad_;
        label goodWindows_, relaxNeed_;

        //- The window of fifty steps: the sum of the logs of the residual's
        //  ratios (how far it fell), the steps counted, in how many it rose
        scalar winSum_;
        label winN_, winRises_;

        //- A trial of shorter steps after a window in which the residual
        //  did not fall: how many halvings so far (0: no trial), the number
        //  it started from, and the rate of fall per step in that window;
        //  for how many more steps the residual's history is not asked, and
        //  for how many it will not be after the next trial in vain
        label trialHalvings_;
        scalar trialFrom_, trialRate_;
        label patternsOff_, patternsOffNext_;

        //- The largest residual norms seen (each norm is measured against
        //  its own), the last step's combined residual, and for how many
        //  steps in a row it has fallen
        scalar resTopRho_, resTopU_, resTopE_, resPrev_;


private:

    // Private Member Functions

        //- Read fluxScheme, AUSMPlusUpCoeffs and RoeCoeffs from fvSchemes
        void readFluxScheme();

        //- Roe's carbuncle fix: 1 on the faces where HLLE is taken, else 0
        tmp<surfaceScalarField> shockFaces() const;

        //- Read reconstruction and VenkatakrishnanCoeffs from fvSchemes
        void readReconstruction();

        //- The unlimited gradient of the reconstruction
        template<class Type>
        tmp<VolField<typename outerProduct<vector, Type>::type>>
        reconstructionGrad(const VolField<Type>& vf) const;

        //- Set rDeltaT for LTS
        void setRDeltaT(const surfaceScalarField& amaxSf);

        //- Read the bounds of the automatic Courant number
        void readCfl();

        //- The Courant number of the next implicit step from this step's
        //  residual norms (mass, momentum, sensible total energy) and from
        //  how large a change of density or pressure the step wanted: the
        //  number of cells where the whole change would not have left them
        //  positive, where it was above maxUpdate, where it was above half
        //  of that, the largest change wanted, and the number of cells
        void updateCfl
        (
            const scalar resRho,
            const scalar resU,
            const scalar resE,
            const label nDanger,
            const label nBig,
            const label nMid,
            const scalar chgMax,
            const label nCells,
            const label nGuarded = 0
        );

        //- Correct the cached Courant numbers
        void correctCoNum(const surfaceScalarField& amaxSf);

        //- Construct the continuity equation and correct the density
        void correctDensity();

        //- Advance the conserved variables by one implicit step (LU-SGS)
        void implicitStep();

        //- Interpolate field vf according to direction dir
        template<class Type>
        inline tmp<SurfaceField<Type>> interpolate
        (
            const VolField<Type>& vf,
            const surfaceScalarField& dir,
            const word& reconFieldName = word::null
        )
        {
            tmp<SurfaceField<Type>> tsf
            (
                fvc::interpolate
                (
                    vf,
                    dir,
                    "reconstruct("
                  + (reconFieldName != word::null ? reconFieldName : vf.name())
                  + ')'
                )
            );

            SurfaceField<Type>& sf = tsf.ref();
            sf.rename(vf.name() + '_' + dir.name());

            return tsf;
        }

        void clearTemporaryFields();


public:

    // Public Data

        const psiThermo& thermo;
        const volScalarField& p;
        const volScalarField& rho;
        const volVectorField& U;
        const surfaceScalarField& phi;


    //- Runtime type information
    TypeName("densityFluid");


    // Constructors

        densityFluid(fvMesh& mesh);

        densityFluid(const densityFluid&) = delete;


    //- Destructor
    virtual ~densityFluid();


    // Member Functions

        // The spatial discretisation (what a pseudo-time loop calls)

            //- The face fluxes phi, phiUp, phiEp, Uf, amaxSf of the current
            //  state (rho, U, the thermo's e and T, p = rho/psi), with the
            //  selected scheme. Call after every change of the state.
            void fluxPredictor();

            //- The residual of the steady equations per unit volume,
            //  R = -div(F_convective) + div(F_viscous) - frame source,
            //  for rho, rho U and rho E, from the face fluxes of the last
            //  fluxPredictor() and the current transport properties.
            //  d(W)/dt = R is the semi-discrete system. fvModels sources
            //  are not included (as in the implicit step).
            void residual
            (
                volScalarField& Rrho,
                volVectorField& RrhoU,
                volScalarField& RrhoE
            );

            //- The selected flux scheme
            fluxType flux() const
            {
                return fluxType_;
            }


        // The solver interface (foamRun)

            virtual void preSolve();
            virtual void moveMesh();
            virtual void motionCorrector();
            virtual void prePredictor();
            virtual void momentumTransportPredictor();
            virtual void thermophysicalTransportPredictor();
            virtual void momentumPredictor();
            virtual void thermophysicalPredictor();
            virtual void pressureCorrector();
            virtual void momentumTransportCorrector();
            virtual void thermophysicalTransportCorrector();
            virtual void postSolve();


    // Member Operators

        void operator=(const densityFluid&) = delete;
};


// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace solvers
} // End namespace Foam

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

#endif

// ************************************************************************* //
