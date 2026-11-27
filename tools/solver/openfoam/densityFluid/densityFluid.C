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
#include "fvMeshStitcher.H"
#include "localEulerDdtScheme.H"
#include "hydrostaticInitialisation.H"
#include "fvcMeshPhi.H"
#include "fvcVolumeIntegrate.H"
#include "fvcReconstruct.H"
#include "fvcSnGrad.H"
#include "addToRunTimeSelectionTable.H"

// * * * * * * * * * * * * * * Static Data Members * * * * * * * * * * * * * //

namespace Foam
{
namespace solvers
{
    // densityFluid: the density-based solver of OpenFOAM (shockFluid) with a
    // selectable face flux (central Kurganov/Tadmor, upwind AUSM+-up, HLLC)
    // and, where constant/MRFProperties has one zone over the whole mesh,
    // a steady rotating frame as in shockFluidMRF. Added for cfMesh v2
    // (2026-11-25).
    //
    // In the frame the absolute velocity c is solved for:
    //
    //     d(rho)/dt   + div(rho w)           = 0
    //     d(rho c)/dt + div(rho w c) + grad p = -rho Omega x c
    //     d(rho E)/dt + div(rho w E + p c)   = 0
    //
    // with w = c - Omega x r: shockFluid's moving-mesh form with the frame's
    // velocity as the velocity of a mesh that does not move.
    defineTypeNameAndDebug(densityFluid, 0);
    addToRunTimeSelectionTable(solver, densityFluid, fvMesh);
}
}


// * * * * * * * * * * * * Private Member Functions  * * * * * * * * * * * * //

void Foam::solvers::densityFluid::readFluxScheme()
{
#if OF_VERSION >= 14
    const dictionary& schemes = mesh.schemes();
#else
    const dictionary& schemes = mesh.schemes().dict();
#endif

    fluxSchemeName_ = schemes.lookupOrDefault<word>("fluxScheme", "Kurganov");

    if (fluxSchemeName_ == "Kurganov")
    {
        fluxType_ = fluxType::Kurganov;
    }
    else if (fluxSchemeName_ == "Tadmor")
    {
        fluxType_ = fluxType::Tadmor;
    }
    else if (fluxSchemeName_ == "AUSMPlusUp")
    {
        fluxType_ = fluxType::AUSMPlusUp;
    }
    else if (fluxSchemeName_ == "HLLC")
    {
        fluxType_ = fluxType::HLLC;
    }
    else if (fluxSchemeName_ == "Roe")
    {
        fluxType_ = fluxType::Roe;
    }
    else
    {
        FatalIOErrorInFunction(schemes)
            << "fluxScheme " << fluxSchemeName_ << " is not known: use "
            << "Kurganov, Tadmor, AUSMPlusUp, HLLC or Roe"
            << exit(FatalIOError);
    }

    const dictionary coeffs
    (
        schemes.found("AUSMPlusUpCoeffs")
      ? schemes.subDict("AUSMPlusUpCoeffs")
      : dictionary()
    );
    ausmCoeffs_.MachInf = coeffs.lookupOrDefault<scalar>("MachInf", 0.3);
    ausmCoeffs_.Kp = coeffs.lookupOrDefault<scalar>("Kp", 0.25);
    ausmCoeffs_.Ku = coeffs.lookupOrDefault<scalar>("Ku", 0.75);
    ausmCoeffs_.sigma = coeffs.lookupOrDefault<scalar>("sigma", 1.0);
    const word soundSpeed
    (
        coeffs.lookupOrDefault<word>("soundSpeed", "critical")
    );
    if (soundSpeed != "critical" && soundSpeed != "mean")
    {
        FatalIOErrorInFunction(schemes)
            << "AUSMPlusUpCoeffs soundSpeed " << soundSpeed
            << " is not known: use critical or mean" << exit(FatalIOError);
    }
    // the critical sound speed is built from the total enthalpy, which is
    // not the same seen from a moving face: in a frame or on a moving mesh
    // the mean of the two speeds of sound is taken
    ausmCoeffs_.critical =
        soundSpeed == "critical" && !hasFrame_ && !mesh.moving();

    // (a supersonic free stream is allowed: the scaling stops at Mach 1)
    if (ausmCoeffs_.MachInf <= 0)
    {
        FatalIOErrorInFunction(schemes)
            << "AUSMPlusUpCoeffs MachInf must be positive; it is "
            << ausmCoeffs_.MachInf << exit(FatalIOError);
    }

    const dictionary roe
    (
        schemes.found("RoeCoeffs")
      ? schemes.subDict("RoeCoeffs")
      : dictionary()
    );
    roeCoeffs_.entropyFix = roe.lookupOrDefault<scalar>("entropyFix", 0.1);
    roeCoeffs_.entropyFixLinear =
        roe.lookupOrDefault<scalar>("entropyFixLinear", 0.0);
    roeCoeffs_.lowMachFix = roe.lookupOrDefault<Switch>("lowMachFix", false);
    carbuncleFix_ = roe.lookupOrDefault<Switch>("carbuncleFix", true);
    shockSensor_ = roe.lookupOrDefault<scalar>("shockSensor", 0.5);
    if
    (
        roeCoeffs_.entropyFix < 0 || roeCoeffs_.entropyFixLinear < 0
     || shockSensor_ <= 0
    )
    {
        FatalIOErrorInFunction(schemes)
            << "RoeCoeffs: entropyFix and entropyFixLinear must not be "
            << "negative and shockSensor must be positive" << exit(FatalIOError);
    }

    Info<< "densityFluid: face flux " << fluxSchemeName_;
    if (fluxType_ == fluxType::Roe)
    {
        Info<< " (entropy fix " << roeCoeffs_.entropyFix
            << ", on the linear waves " << roeCoeffs_.entropyFixLinear
            << ", low-Mach fix " << (roeCoeffs_.lowMachFix ? "on" : "off")
            << ", carbuncle fix ";
        if (carbuncleFix_)
        {
            Info<< "HLLE where the pressure jumps by more than "
                << shockSensor_;
        }
        else
        {
            Info<< "off";
        }
        Info<< ")";
    }
    if (fluxType_ == fluxType::AUSMPlusUp)
    {
        Info<< " (MachInf " << ausmCoeffs_.MachInf
            << ", Kp " << ausmCoeffs_.Kp << ", Ku " << ausmCoeffs_.Ku
            << ", sigma " << ausmCoeffs_.sigma << ", sound speed "
            << (ausmCoeffs_.critical ? "critical" : "mean") << ")";
    }
    Info<< endl;
}


void Foam::solvers::densityFluid::readReconstruction()
{
#if OF_VERSION >= 14
    const dictionary& schemes = mesh.schemes();
#else
    const dictionary& schemes = mesh.schemes().dict();
#endif

    const word name
    (
        schemes.lookupOrDefault<word>("reconstruction", "faceLimited")
    );

    if (name == "faceLimited")
    {
        reconstruction_ = reconstructionType::faceLimited;
        return;
    }
    else if (name == "Venkatakrishnan")
    {
        reconstruction_ = reconstructionType::Venkatakrishnan;
    }
    else
    {
        FatalIOErrorInFunction(schemes)
            << "reconstruction " << name << " is not known: use "
            << "faceLimited or Venkatakrishnan" << exit(FatalIOError);
    }

    const dictionary coeffs
    (
        schemes.found("VenkatakrishnanCoeffs")
      ? schemes.subDict("VenkatakrishnanCoeffs")
      : dictionary()
    );
    venkatK_ = coeffs.lookupOrDefault<scalar>("K", 5.0);
    venkatRange_ = coeffs.lookupOrDefault<scalar>("rangeFraction", 0.0);
    if (venkatK_ < 0 || venkatRange_ < 0)
    {
        FatalIOErrorInFunction(schemes)
            << "VenkatakrishnanCoeffs K and rangeFraction must not be "
            << "negative; they are " << venkatK_ << ", " << venkatRange_
            << exit(FatalIOError);
    }

    // the gradient: grad(reconstruction) where gradSchemes names it (not
    // its default, which is usually a limited one), else least squares
    reconstructionGradNamed_ =
        schemes.found("gradSchemes")
     && schemes.subDict("gradSchemes").found("grad(reconstruction)");

    Info<< "densityFluid: reconstruction Venkatakrishnan (";
    if (venkatRange_ > 0)
    {
        Info<< "threshold " << venkatRange_ << " of each variable's range";
    }
    else
    {
        Info<< "K " << venkatK_;
    }
    Info<< ", gradient ";
    if (reconstructionGradNamed_)
    {
        Info<< "grad(reconstruction) of gradSchemes)" << endl;
    }
    else
    {
        Info<< "leastSquares)" << endl;
    }
}


void Foam::solvers::densityFluid::correctCoNum
(
    const surfaceScalarField& amaxSf
)
{
    const scalarField sumAmaxSf(fvc::surfaceSum(amaxSf)().primitiveField());

    CoNum_ =
        0.5*gMax(sumAmaxSf/mesh.V().primitiveField())*runTime.deltaTValue();

    const scalar meanCoNum =
        0.5
       *(gSum(sumAmaxSf)/gSum(mesh.V().primitiveField()))
       *runTime.deltaTValue();

    Info<< "Courant Number mean: " << meanCoNum
        << " max: " << CoNum << endl;
}


void Foam::solvers::densityFluid::clearTemporaryFields()
{
    phiUp_.clear();
    phiEp_.clear();
    Uf_.clear();
    amaxSf_.clear();
    devTau.clear();
}


// * * * * * * * * * * * * * * * * Constructors  * * * * * * * * * * * * * * //

Foam::solvers::densityFluid::densityFluid(fvMesh& mesh)
:
    densityFluidBase(mesh),

    thermoPtr_(psiThermo::New(mesh)),
    thermo_(thermoPtr_()),
    p_(thermo_.p()),

    rho_
    (
        IOobject
        (
            "rho",
            runTime.name(),
            mesh,
            IOobject::READ_IF_PRESENT,
            IOobject::AUTO_WRITE
        ),
        thermo_.renameRho()
    ),

    U_
    (
        IOobject
        (
            "U",
            runTime.name(),
            mesh,
            IOobject::MUST_READ,
            IOobject::AUTO_WRITE
        ),
#if OF_VERSION >= 14
        mesh,
        dimensions::velocity
#else
        mesh
#endif
    ),

    phi_
    (
        IOobject
        (
            "phi",
            runTime.name(),
            mesh,
            IOobject::READ_IF_PRESENT,
            IOobject::AUTO_WRITE
        ),
        linearInterpolate(rho_*U_) & mesh.Sf()
    ),

    K("K", 0.5*magSqr(U_)),

    inviscid
    (
        max(thermo_.mu().primitiveField()) > 0
      ? false
      : true
    ),

    momentumTransport
    (
        inviscid
      ? autoPtr<compressibleMomentumTransportModel>(nullptr)
      : compressible::momentumTransportModel::New
        (
            rho_,
            U_,
            phi_,
            thermo_
        )
    ),

    thermophysicalTransport
    (
        inviscid
      ? autoPtr<fluidThermoThermophysicalTransportModel>(nullptr)
      : fluidThermoThermophysicalTransportModel::New
        (
            momentumTransport(),
            thermo_
        )
    ),

    fluxType_(fluxType::Kurganov),
    reconstruction_(reconstructionType::faceLimited),
    venkatK_(5),
    venkatRange_(0),
    reconstructionGradNamed_(false),

#if OF_VERSION >= 14
    MRF(MRFZones::New(mesh)),
#else
    MRF(mesh),
#endif

    hasFrame_(MRF.size() > 0),

    framePhi_
    (
        IOobject
        (
            "framePhi",
            runTime.name(),
            mesh
        ),
        mesh,
        dimensionedScalar(dimVolume/dimTime, 0)
    ),

    frameOmega_("frameOmega", dimless/dimTime, Zero),

    implicit_(false),
    autoCfl_(false),
    maxUpdate_(0.2),
    cfl_(0),
    cflStart_(0),
    cflMin_(0),
    cflMax_(0),
    cflBad_(great),
    goodWindows_(0),
    relaxNeed_(4),
    winSum_(0),
    winN_(0),
    winRises_(0),
    trialHalvings_(0),
    trialFrom_(0),
    trialRate_(0),
    patternsOff_(0),
    patternsOffNext_(200),
    resTopRho_(0),
    resTopU_(0),
    resTopE_(0),
    resPrev_(-1),

    thermo(thermo_),
    p(p_),
    rho(rho_),
    U(U_),
    phi(phi_)
{
    if (MRF.size() > 1)
    {
        FatalErrorInFunction
            << "densityFluid takes at most one rotating frame in "
            << "constant/MRFProperties (over the whole mesh); found "
            << MRF.size() << exit(FatalError);
    }

    if (hasFrame_)
    {
        // the frame's flux: makeRelative takes it off a flux. One frame over
        // the whole mesh: the turning of the velocity components,
        // rho Omega x c, is then the same in every cell.
        MRF.makeRelative(framePhi_);
        framePhi_ = -framePhi_;
#if OF_VERSION >= 14
        frameOmega_.value() = MRF[0].Omega();
#else
        frameOmega_.value() = static_cast<const MRFZoneList&>(MRF)[0].Omega();
#endif
        Info<< "densityFluid: rotating frame, Omega " << frameOmega_.value()
            << " rad/s; largest face flux of the frame velocity "
            << gMax(mag(framePhi_.primitiveField())) << " m3/s" << endl;
    }

    readFluxScheme();
    readReconstruction();

    thermo.validate(type(), "e");

    if (momentumTransport.valid())
    {
        momentumTransport->validate();
        mesh.schemes().setFluxRequired(U.name());
    }

    fluxPredictor();

    if (transient())
    {
        correctCoNum(amaxSf_());
    }
    else if (LTS)
    {
        Info<< "Using LTS" << endl;

        trDeltaT = tmp<volScalarField>
        (
            new volScalarField
            (
                IOobject
                (
                    fv::localEulerDdt::rDeltaTName,
                    runTime.name(),
                    mesh,
                    IOobject::READ_IF_PRESENT,
                    IOobject::AUTO_WRITE
                ),
                mesh,
                dimensionedScalar(dimless/dimTime, 1),
                extrapolatedCalculatedFvPatchScalarField::typeName
            )
        );
    }
}


// * * * * * * * * * * * * * * * * Destructor  * * * * * * * * * * * * * * * //

Foam::solvers::densityFluid::~densityFluid()
{}


// * * * * * * * * * * * * * * * Member Functions  * * * * * * * * * * * * * //

void Foam::solvers::densityFluid::preSolve()
{
    if (transient())
    {
        correctCoNum(amaxSf_());
    }
    else if (LTS)
    {
        setRDeltaT(amaxSf_());
    }

    fvModels().preUpdateMesh();

    if (mesh.topoChanging() || mesh.stitcher().stitches())
    {
        pos.clear();
        neg.clear();

        clearTemporaryFields();
    }

    // Update the mesh for topology change, mesh to mesh mapping
    mesh_.update();
}


void Foam::solvers::densityFluid::prePredictor()
{
    fluxPredictor();

    implicit_ = pimple.dict().lookupOrDefault<Switch>("implicit", false);
    readCfl();

    if (implicit_)
    {
        // all conserved variables at once (see implicitStep.C); the
        // momentum and energy predictors then have nothing left to do
        implicitStep();
    }
    else
    {
        correctDensity();
    }
}


void Foam::solvers::densityFluid::momentumTransportPredictor()
{
    if (!inviscid)
    {
        momentumTransport->predict();
    }
}


void Foam::solvers::densityFluid::thermophysicalTransportPredictor()
{
    if (!inviscid)
    {
        thermophysicalTransport->predict();
    }
}


void Foam::solvers::densityFluid::momentumTransportCorrector()
{
    if (!inviscid)
    {
        momentumTransport->correct();
    }
}


void Foam::solvers::densityFluid::thermophysicalTransportCorrector()
{
    if (!inviscid)
    {
        thermophysicalTransport->correct();
    }
}


void Foam::solvers::densityFluid::postSolve()
{}


// ************************************************************************* //
