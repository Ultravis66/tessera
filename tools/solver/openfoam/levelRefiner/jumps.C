/*---------------------------------------------------------------------------*\
    This file is part of Tessera. Copyright (C) 2026 Mitchell Stolk
    SPDX-License-Identifier: GPL-3.0-or-later

    Where the mesh is refined, by the change from cell to cell (prepare.sh puts this in front of OpenFOAM's refiner and calls it):

        jumpFields  (rho U);    // which fields; the largest of their changes counts
        jump        0.05;       // refine a cell if a field differs by more than this share of its range from a neighbour
        jumpKept    0.4;        // join cells again only below this part of it (default)
        withinBox   (0 0 0) (1 1 1);    // only cells with their centre in here (default: everywhere)

    The range of a scalar is its largest minus its smallest value in the domain at that moment, that of a vector its largest
    magnitude. A halved cell has half the change. Without the second, lower limit it would be joined at once, split again, and so on.
\*---------------------------------------------------------------------------*/

namespace Foam
{

static scalar rangeOf(const volScalarField& f)
{
    const scalar low = gMin(f.primitiveField()), high = gMax(f.primitiveField());

    // (a field that is the same everywhere has a range of rounding errors)
    return high - low > 1e-4*max(mag(low), mag(high)) ? high - low : 0;
}


static scalar rangeOf(const volVectorField& f)
{
    const scalar high = gMax(mag(f.primitiveField())());

    // (a fluid at rest moves a little by rounding errors)
    return high > 1e-6 ? high : 0;
}


template<class GeoField>
static void addJumps(const fvMesh& mesh, const word& name, scalarField& most)
{
    const GeoField& f = mesh.lookupObject<GeoField>(name);
    const scalar range = rangeOf(f);

    if (range < vSmall)
    {
        return;
    }

    const labelUList& own = mesh.owner();
    const labelUList& nei = mesh.neighbour();

    forAll(nei, facei)
    {
        const scalar j = mag(f[own[facei]] - f[nei[facei]])/range;
        most[own[facei]] = max(most[own[facei]], j);
        most[nei[facei]] = max(most[nei[facei]], j);
    }

    forAll(f.boundaryField(), patchi)
    {
        if (f.boundaryField()[patchi].coupled())
        {
            const scalarField j
            (
                mag
                (
                    f.boundaryField()[patchi].patchInternalField()
                  - f.boundaryField()[patchi].patchNeighbourField()
                )/range
            );
            const labelUList& cells = mesh.boundary()[patchi].faceCells();

            forAll(cells, i)
            {
                most[cells[i]] = max(most[cells[i]], j[i]);
            }
        }
    }
}


// Marks the cells to refine and those that must not be joined. Returns the finest level.
static label markJumps
(
    const fvMesh& mesh,
    const dictionary& dict,
    PackedBoolList& toRefine,
    PackedBoolList& toKeep
)
{
    const wordList names(dict.lookup("jumpFields"));
    const scalar limit = dict.lookup<scalar>("jump");
    const scalar kept = limit*dict.lookupOrDefault<scalar>("jumpKept", 0.4);

    scalarField most(mesh.nCells(), 0);

    forAll(names, i)
    {
        if (mesh.foundObject<volScalarField>(names[i]))
        {
            addJumps<volScalarField>(mesh, names[i], most);
        }
        else
        {
            addJumps<volVectorField>(mesh, names[i], most);
        }
    }

    boolList within(mesh.nCells(), true);
    if (dict.found("cellZone"))
    {
        const word zone(dict.lookup("cellZone"));
        within = false;
        const label zonei = mesh.cellZones().findIndex(zone);
        if (zonei != -1)
        {
            const labelList& cells = mesh.cellZones()[zonei];
            forAll(cells, i)
            {
                within[cells[i]] = true;
            }
        }
    }

    if (dict.found("withinBox"))
    {
        const boundBox box(dict.lookup("withinBox"));
        const vectorField& centres = mesh.cellCentres();
        forAll(within, celli)
        {
            within[celli] = within[celli] && box.contains(centres[celli]);
        }
    }

    forAll(most, celli)
    {
        if (within[celli] && most[celli] > limit)
        {
            toRefine.set(celli, 1);
        }
        if (within[celli] && most[celli] > kept)
        {
            toKeep.set(celli, 1);
        }
    }

    return dict.lookup<label>("maxRefinement");
}

}


