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

#include "solidMatrix.H"
#include "fvcGrad.H"
#include "fvcDiv.H"
#include "fvcLaplacian.H"
#include "fvcSnGrad.H"
#include "fvmLaplacian.H"
#include "surfaceInterpolate.H"
#include "calculatedFvPatchFields.H"
#include "symmTensor.H"

// * * * * * * * * * * * * * Private Member Functions  * * * * * * * * * * * //

void Foam::solidMatrix::make() const
{
    volSymmTensorField K
    (
        IOobject("solidMatrixKappa", mesh_.time().name(), mesh_, IOobject::NO_READ, IOobject::NO_WRITE, false),
        mesh_,
        dimensionedSymmTensor(dimPower/dimLength/dimTemperature, Zero)
    );

    forAllConstIter(dictionary, dict_, iter)
    {
        if (!iter().isDict())
        {
            continue;
        }

        const dictionary& zoneDict = iter().dict();
        const word zone(zoneDict.lookup("cellZone"));
        const symmTensor kappa(zoneDict.lookup("kappa"));

        bool found = false;
        forAll(mesh_.cellZones(), zonei)
        {
            if (mesh_.cellZones()[zonei].name() == zone)
            {
                const labelList& cells = mesh_.cellZones()[zonei];
                forAll(cells, i)
                {
                    K.primitiveFieldRef()[cells[i]] += kappa;
                }
                found = true;
            }
        }

        if (!returnReduce(found, orOp<bool>()))
        {
            FatalIOErrorInFunction(zoneDict)
                << "There is no cell zone " << zone << exit(FatalIOError);
        }
    }

    K.correctBoundaryConditions();

    kappaN_.reset
    (
        new surfaceScalarField
        (
            IOobject("solidMatrixKappaN", mesh_.time().name(), mesh_, IOobject::NO_READ, IOobject::NO_WRITE, false),
            mesh_,
            dimensionedScalar(K.dimensions(), Zero)
        )
    );
    kappaT_.reset
    (
        new surfaceVectorField
        (
            IOobject("solidMatrixKappaT", mesh_.time().name(), mesh_, IOobject::NO_READ, IOobject::NO_WRITE, false),
            mesh_,
            dimensionedVector(K.dimensions(), Zero)
        )
    );

    along_.clear();         // (its faces are those of the mesh before)

    kappaO_.reset(new surfaceScalarField(kappaN_()));
    kappaN_().rename("solidMatrixKappaNei");

    // On each side: across the face; the mean along it where both sides conduct
    const auto face = []
    (
        const symmTensor& Ko,
        const symmTensor& Kn,
        const vector& n,
        const scalar w,             // weight of the owner: the far part of the way
        scalar& ko,
        scalar& kn,
        vector& along
    )
    {
        ko = n & (Ko & n);
        kn = n & (Kn & n);

        if (ko > small && kn > small)
        {
            along = w*((Ko & n) - ko*n) + (1 - w)*((Kn & n) - kn*n);
        }
    };

    const labelUList& own = mesh_.owner();
    const labelUList& nei = mesh_.neighbour();
    const vectorField n(mesh_.Sf().primitiveField()/mesh_.magSf().primitiveField());
    const scalarField& w = mesh_.weights().primitiveField();

    forAll(nei, facei)
    {
        face
        (
            K[own[facei]],
            K[nei[facei]],
            n[facei],
            w[facei],
            kappaO_().primitiveFieldRef()[facei],
            kappaN_().primitiveFieldRef()[facei],
            kappaT_().primitiveFieldRef()[facei]
        );
    }

    forAll(mesh_.boundary(), patchi)
    {
        const fvPatch& patch = mesh_.boundary()[patchi];

        if (!patch.size())
        {
            continue;
        }

        const vectorField np(patch.nf());
        const symmTensorField Ko(K.boundaryField()[patchi].patchInternalField());
        scalarField& ko = kappaO_().boundaryFieldRef()[patchi];
        scalarField& kn = kappaN_().boundaryFieldRef()[patchi];
        vectorField& along = kappaT_().boundaryFieldRef()[patchi];

        if (patch.coupled())
        {
            const symmTensorField Kn(K.boundaryField()[patchi].patchNeighbourField());
            const scalarField& wp = mesh_.weights().boundaryField()[patchi];

            forAll(np, i)
            {
                face(Ko[i], Kn[i], np[i], wp[i], ko[i], kn[i], along[i]);
            }
        }
        else
        {
            forAll(np, i)
            {
                ko[i] = np[i] & (Ko[i] & np[i]);
            }
        }
    }

    if (gMax(mag(kappaT_().primitiveField())) <= small)
    {
        kappaT_.clear();
    }
}


void Foam::solidMatrix::update() const
{
    if (!kappaN_.valid() || mesh_.changing())
    {
        make();
    }
}


Foam::tmp<Foam::surfaceScalarField> Foam::solidMatrix::across
(
    const volScalarField& kappaFluid
) const
{
    update();

    // Fluid and solid side by side in each cell, the two cells in series, less
    // what the fluid conducts by itself (OpenFOAM's own part of the flux)
    const auto series = []
    (
        const scalar kf,
        const scalar ko,
        const scalar kn,
        const scalar w
    )
    {
        return
            ko + kn <= small
          ? 0
          : 1/((1 - w)/max(kf + ko, vSmall) + w/max(kf + kn, vSmall)) - kf;
    };

    tmp<surfaceScalarField> tk(fvc::interpolate(kappaFluid));
    surfaceScalarField& k = tk.ref();
    const surfaceScalarField& w = mesh_.weights();

    forAll(k, facei)
    {
        k[facei] = series(k[facei], kappaO_()[facei], kappaN_()[facei], w[facei]);
    }

    forAll(k.boundaryField(), patchi)
    {
        fvsPatchScalarField& kp = k.boundaryFieldRef()[patchi];
        const scalarField& ko = kappaO_().boundaryField()[patchi];

        if (kp.coupled())
        {
            const scalarField& kn = kappaN_().boundaryField()[patchi];
            const scalarField& wp = w.boundaryField()[patchi];

            forAll(kp, i)
            {
                kp[i] = series(kp[i], ko[i], kn[i], wp[i]);
            }
        }
        else
        {
            kp = ko;
        }
    }

    return tk;
}


// * * * * * * * * * * * * * * * * Constructors  * * * * * * * * * * * * * * //

Foam::solidMatrix::solidMatrix(const fvMesh& mesh, const dictionary& dict)
:
    mesh_(mesh),
    dict_(dict.subDict("solidMatrix"))
{}


// * * * * * * * * * * * * * * * Member Functions  * * * * * * * * * * * * * //

Foam::tmp<Foam::scalarField> Foam::solidMatrix::kappa(const label patchi) const
{
    update();

    return tmp<scalarField>(new scalarField(kappaO_().boundaryField()[patchi]));
}


Foam::tmp<Foam::surfaceScalarField> Foam::solidMatrix::q
(
    const volScalarField& kappaFluid,
    const volScalarField& T
) const
{
    tmp<surfaceScalarField> tq(-across(kappaFluid)*fvc::snGrad(T));

    if (kappaT_.valid())
    {
        tq.ref() -= kappaT_() & fvc::interpolate(fvc::grad(T));
    }

    return tq;
}


Foam::tmp<Foam::fvScalarMatrix> Foam::solidMatrix::divq
(
    const volScalarField& kappaFluid,
    const volScalarField& T,
    const volScalarField& Cpv,
    const volScalarField& he
) const
{
    const surfaceScalarField kappaN(across(kappaFluid));

    tmp<fvScalarMatrix> tdivq
    (
       -fvc::laplacian(kappaN, T)
       -fvm::laplacianCorrection(kappaN/fvc::interpolate(Cpv), he)
    );

    if (kappaT_.valid())
    {
        surfaceScalarField along
        (
            "solidMatrixAlong",
            mesh_.magSf()*(kappaT_() & fvc::interpolate(fvc::grad(T)))
        );

        // This part is explicit. In a steady run without under-relaxation of
        // the energy nothing holds it in a skewed cell at the edge of the
        // zone: there the temperature swung by hundreds of degrees from one
        // iteration to the next. The mean of two iterations settles, and at
        // convergence it is the same flux.
        if (mesh_.schemes().steady())
        {
            if (along_.valid())
            {
                along = 0.5*(along + along_());
            }
            along_.reset(new surfaceScalarField(along));
        }

        tdivq.ref() -= fvc::div(along);
    }

    return tdivq;
}


// ************************************************************************* //
