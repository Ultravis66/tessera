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

#include "shockFluidMRF.H"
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
    // shockFluidMRF: the density-based solver shockFluid of OpenFOAM 13 with a
    // steady rotating frame, added for cfMesh v2 (2026-11-22).
    //
    // In the frame the absolute velocity c is solved for, as OpenFOAM's MRF
    // does in the pressure-based solvers:
    //
    //     d(rho)/dt   + div(rho w)           = 0
    //     d(rho c)/dt + div(rho w c) + grad p = -rho Omega x c
    //     d(rho E)/dt + div(rho w E + p c)   = 0
    //
    // with w = c - Omega x r. That is shockFluid's own moving-mesh form with
    // the frame's velocity as the mesh velocity of a mesh that does not move,
    // plus the turning of the velocity components with the frame. Three
    // changes to shockFluid:
    //   fluxPredictor            the volumetric fluxes are made relative to
    //                            the frame (as for mesh motion)
    //   momentumPredictor        + rho Omega x c (one frame, the whole mesh)
    //   thermophysicalPredictor  the pressure work uses the absolute flux
    //                            (as for mesh motion): this is where the
    //                            rotor's work enters, no source term
    // The frame is constant/MRFProperties; walls turning with it take
    // MRFnoSlip. A wall standing still must be a surface of revolution.
    defineTypeNameAndDebug(shockFluidMRF, 0);
    addToRunTimeSelectionTable(solver, shockFluidMRF, fvMesh);
}
}


// * * * * * * * * * * * * * Private Member Functions  * * * * * * * * * * * //

void Foam::solvers::shockFluidMRF::correctCoNum(const surfaceScalarField& amaxSf)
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


// * * * * * * * * * * * * * Protected Member Functions  * * * * * * * * * * //

void Foam::solvers::shockFluidMRF::clearTemporaryFields()
{
    rho_pos.clear();
    rho_neg.clear();

    rhoU_pos.clear();
    rhoU_neg.clear();

    U_pos.clear();
    U_neg.clear();

    p_pos.clear();
    p_neg.clear();

    a_pos.clear();
    a_neg.clear();

    aSf.clear();

    aphiv_pos.clear();
    aphiv_neg.clear();

    devTau.clear();
}


// * * * * * * * * * * * * * * * * Constructors  * * * * * * * * * * * * * * //

Foam::solvers::shockFluidMRF::shockFluidMRF(fvMesh& mesh)
:
    shockFluidMRFBase(mesh),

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

    fluxScheme
    (
#if OF_VERSION >= 14
        mesh.schemes().lookupOrDefault<word>("fluxScheme", "Kurganov")
#else
        mesh.schemes().dict().lookupOrDefault<word>("fluxScheme", "Kurganov")
#endif
    ),

    thermo(thermo_),
    p(p_),
    rho(rho_),
    U(U_),
    phi(phi_),

#if OF_VERSION >= 14
    MRF(MRFZones::New(mesh)),
#else
    MRF(mesh),
#endif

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

    implicit_(false)
{
    // the frame's flux: makeRelative takes it off a flux
    MRF.makeRelative(framePhi_);
    framePhi_ = -framePhi_;
    // One frame over the whole mesh (cellZone all): the turning of the
    // velocity components, rho Omega x c, is then the same in every cell.
    // (OpenFOAM's own MRF.DDt does the same per zone but insists on a wall
    // that turns with the frame, which a test without walls does not have.)
    if( MRF.size() != 1 )
    {
        FatalErrorInFunction
            << "shockFluidMRF needs exactly one rotating frame in constant/MRFProperties"
            << " (over the whole mesh); found " << MRF.size() << exit(FatalError);
    }
#if OF_VERSION >= 14
    frameOmega_.value() = MRF[0].Omega();
#else
    frameOmega_.value() = static_cast<const MRFZoneList&>(MRF)[0].Omega();
#endif
    Info<< "shockFluidMRF: " << MRF.size() << " rotating frame(s); largest face flux of the frame velocity "
        << gMax(mag(framePhi_.primitiveField())) << " m3/s" << endl;

    thermo.validate(type(), "e");

    if (momentumTransport.valid())
    {
        momentumTransport->validate();
        mesh.schemes().setFluxRequired(U.name());
    }

    fluxPredictor();

    if (transient())
    {
        const surfaceScalarField amaxSf
        (
            max(mag(aphiv_pos()), mag(aphiv_neg()))
        );

        correctCoNum(amaxSf);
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

Foam::solvers::shockFluidMRF::~shockFluidMRF()
{}


// * * * * * * * * * * * * * * Member Functions  * * * * * * * * * * * * * * //

void Foam::solvers::shockFluidMRF::preSolve()
{
    {
        const surfaceScalarField amaxSf
        (
            max(mag(aphiv_pos()), mag(aphiv_neg()))
        );

        if (transient())
        {
            correctCoNum(amaxSf);
        }
        else if (LTS)
        {
            setRDeltaT(amaxSf);
        }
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


void Foam::solvers::shockFluidMRF::prePredictor()
{
    fluxPredictor();

    implicit_ = pimple.dict().lookupOrDefault<Switch>("implicit", false);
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


void Foam::solvers::shockFluidMRF::momentumTransportPredictor()
{
    if (!inviscid)
    {
        momentumTransport->predict();
    }
}


void Foam::solvers::shockFluidMRF::thermophysicalTransportPredictor()
{
    if (!inviscid)
    {
        thermophysicalTransport->predict();
    }
}


void Foam::solvers::shockFluidMRF::momentumTransportCorrector()
{
    if (!inviscid)
    {
        momentumTransport->correct();
    }
}


void Foam::solvers::shockFluidMRF::thermophysicalTransportCorrector()
{
    if (!inviscid)
    {
        thermophysicalTransport->correct();
    }
}


void Foam::solvers::shockFluidMRF::postSolve()
{}


// ************************************************************************* //
