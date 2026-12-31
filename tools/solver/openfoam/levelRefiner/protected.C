/*---------------------------------------------------------------------------*\
    This file is part of Tessera. Copyright (C) 2026 Mitchell Stolk
    SPDX-License-Identifier: GPL-3.0-or-later

    Which cells the refiner must leave whole. It takes the place of the function of the same name in OpenFOAM's refiner
    (prepare.sh puts it there), which lets a cell be split only if it is of level 0 or stands in one lattice of halved cells from
    wall to wall. The cells of Tessera's meshes have levels (constant/polyMesh/cellLevel, pointLevel, written by the flow setup),
    but beside a wall the lattice ends, and OpenFOAM's rule refuses good cells there.

    Here: a cell can be split if it has eight corners and each of its six sides is whole (four of the corners) or divided into the
    four quarters of a neighbour one level finer (one corner each). The same test as splits() in physics/_levels.py.
\*---------------------------------------------------------------------------*/

void Foam::fvMeshTopoChangers::levelRefiner::calcProtectedCells
(
    PackedBoolList& protectedCells
) const
{
    const labelList& cellLevel = meshCutter_.cellLevel();
    const labelList& pointLevel = meshCutter_.pointLevel();

    labelList nAnchors(mesh().nCells(), 0);
    forAll(mesh().pointCells(), pointi)
    {
        const labelList& pCells = mesh().pointCells()[pointi];
        forAll(pCells, pci)
        {
            if (pointLevel[pointi] <= cellLevel[pCells[pci]])
            {
                nAnchors[pCells[pci]] ++;
            }
        }
    }

    // The level on the other side of each face; -1 at a boundary
    labelList otherLevel(mesh().nFaces(), -1);
    {
        labelList neiLevel(mesh().nFaces(), -1);
        forAll(neiLevel, facei)
        {
            neiLevel[facei] = cellLevel
            [
                facei < mesh().nInternalFaces()
              ? mesh().faceNeighbour()[facei]
              : mesh().faceOwner()[facei]
            ];
        }
        syncTools::swapFaceList(mesh(), neiLevel);
        forAll(mesh().boundary(), patchi)
        {
            const polyPatch& pp = mesh().boundary()[patchi].poly();
            if (!pp.coupled())
            {
                forAll(pp, i)
                {
                    neiLevel[pp.start() + i] = -1;
                }
            }
        }
        otherLevel.transfer(neiLevel);
    }

    forAll(mesh().cells(), celli)
    {
        const label level = cellLevel[celli];
        const cell& cFaces = mesh().cells()[celli];

        bool good = nAnchors[celli] == 8;
        label nQuarters = 0;

        for (label cfi = 0; good && cfi < cFaces.size(); cfi ++)
        {
            const label facei = cFaces[cfi];
            const face& f = mesh().faces()[facei];
            const label beyond =
                facei < mesh().nInternalFaces()
             && mesh().faceOwner()[facei] != celli
              ? cellLevel[mesh().faceOwner()[facei]]
              : otherLevel[facei];

            label nCorners = 0, nNext = 0;
            forAll(f, fpi)
            {
                const label pLevel = pointLevel[f[fpi]];
                if (pLevel <= level) nCorners ++;
                if (pLevel <= level + 1) nNext ++;

                // Two new points side by side on an edge: not halved the
                // way the refiner does it
                if
                (
                    pLevel > max(level, beyond)
                 && pLevel == pointLevel[f[f.fcIndex(fpi)]]
                )
                {
                    good = false;
                }
            }

            if (beyond <= level && nCorners == 4)
            {
                nQuarters += 4;
            }
            else if (beyond == level + 1 && nCorners == 1 && nNext == 4)
            {
                nQuarters += 1;
            }
            else
            {
                good = false;
            }
        }

        protectedCells[celli] = !(good && nQuarters == 24);
    }
}
