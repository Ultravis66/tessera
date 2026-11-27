/*---------------------------------------------------------------------------*\
  Tessera: a cartesian mesher for OpenFOAM, based on cfMesh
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
Application
    meshQualityFields

Description
    Writes OpenFOAM's own mesh-quality measures as cell fields, for viewing
    (the mesher GUI colours slices and patches with them):

      cellSkewness   largest face skewness of the cell (boundary values: the
                     skewness of each boundary face)
      cellNonOrtho   largest non-orthogonality of the cell's internal faces,
                     degrees
      cellFaceTets   number of the cell's faces failing the face-tet test of
                     checkMesh -allGeometry

    Same functions as checkMesh (meshCheck::faceSkewness, faceOrthogonality,
    checkFaceTets), so the values match it exactly.

    Writes into the current time directory of the case; the GUI runs it in a
    cache case that links to the real mesh, so the real case is untouched.

Usage
    meshQualityFields [-case dir]

\*---------------------------------------------------------------------------*/

#include "argList.H"
#include "Time.H"
#include "fvMesh.H"
#include "volFields.H"
#include "primitiveMeshCheck.H"
#include "polyMeshCheck.H"
#include "polyMeshTetDecomposition.H"
#include "mathematicalConstants.H"

namespace
{
    // radians to degrees (same in OpenFOAM 13 and 14; 14 moved radToDeg)
    inline Foam::scalar toDegrees(const Foam::scalar r)
    {
        return r*180.0/Foam::constant::mathematical::pi;
    }
}
#include "faceSet.H"

using namespace Foam;

int main(int argc, char *argv[])
{
    argList::noParallel();
    argList::addBoolOption("writeSet", "also write the face-tet failures as faceSet faceTetFailures");
    #include "setRootCase.H"
    #include "createTime.H"
    #include "createMesh.H"

    const labelList& own = mesh.faceOwner();
    const labelList& nei = mesh.faceNeighbour();
    const label nInternal = mesh.nInternalFaces();

    const scalarField skew
    (
        meshCheck::faceSkewness
        (
            mesh, mesh.points(), mesh.faceCentres(), mesh.faceAreas(), mesh.cellCentres()
        )
    );
    const scalarField ortho
    (
        meshCheck::faceOrthogonality(mesh, mesh.faceAreas(), mesh.cellCentres())
    );
    labelHashSet badTets;
    polyMeshTetDecomposition::checkFaceTets
    (
        mesh, polyMeshTetDecomposition::minTetQuality, false, &badTets
    );

    auto field = [&](const word& name)
    {
        return volScalarField
        (
            IOobject(name, runTime.name(), mesh, IOobject::NO_READ, IOobject::NO_WRITE),
            mesh,
            dimensionedScalar(dimless, 0)
        );
    };
    volScalarField cellSkew(field("cellSkewness"));
    volScalarField cellNonOrtho(field("cellNonOrtho"));
    volScalarField cellTets(field("cellFaceTets"));
    scalarField& s = cellSkew.primitiveFieldRef();
    scalarField& n = cellNonOrtho.primitiveFieldRef();
    scalarField& t = cellTets.primitiveFieldRef();

    forAll(own, facei)
    {
        const scalar deg = facei < nInternal
            ? toDegrees(Foam::acos(min(scalar(1), max(scalar(-1), ortho[facei]))))
            : 0;
        const bool bad = badTets.found(facei);
        for (const label celli : {own[facei], facei < nInternal ? nei[facei] : label(-1)})
        {
            if (celli < 0)
                continue;
            s[celli] = max(s[celli], skew[facei]);
            n[celli] = max(n[celli], deg);
            if (bad)
                t[celli] += 1;
        }
    }
    // boundary values: the boundary face's own measures
    forAll(mesh.boundary(), patchi)
    {
        const label start = mesh.boundary()[patchi].start();
        scalarField& bs = cellSkew.boundaryFieldRef()[patchi];
        scalarField& bt = cellTets.boundaryFieldRef()[patchi];
        forAll(bs, i)
        {
            bs[i] = skew[start + i];
            bt[i] = badTets.found(start + i) ? 1 : 0;
        }
        cellNonOrtho.boundaryFieldRef()[patchi] = cellNonOrtho.boundaryField()[patchi].patchInternalField();
    }

    if (args.optionFound("writeSet"))
    {
        faceSet failures(mesh, "faceTetFailures", badTets);
        failures.write();
    }
    cellSkew.write();
    cellNonOrtho.write();
    cellTets.write();

    Info<< "max skewness " << gMax(s) << ", max non-orthogonality " << gMax(n)
        << ", face-tet failures " << badTets.size() << nl << "End" << endl;
    return 0;
}
