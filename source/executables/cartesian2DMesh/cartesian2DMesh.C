/*---------------------------------------------------------------------------*\
  =========                 |
  \\      /  F ield         | cfMesh: A library for mesh generation
   \\    /   O peration     |
    \\  /    A nd           | Author: Franjo Juretic (franjo.juretic@c-fields.com)
     \\/     M anipulation  | Copyright (C) Creative Fields, Ltd.
-------------------------------------------------------------------------------
License
    This file is part of cfMesh.

    cfMesh is free software; you can redistribute it and/or modify it
    under the terms of the GNU General Public License as published by the
    Free Software Foundation; either version 3 of the License, or (at your
    option) any later version.

    cfMesh is distributed in the hope that it will be useful, but WITHOUT
    ANY WARRANTY; without even the implied warranty of MERCHANTABILITY or
    FITNESS FOR A PARTICULAR PURPOSE.  See the GNU General Public License
    for more details.

    You should have received a copy of the GNU General Public License
    along with cfMesh.  If not, see <http://www.gnu.org/licenses/>.

    Modified for Tessera: Copyright (C) 2026 Mitchell Stolk; see CHANGELOG.md

Application
    cartesian2DMesh

Description
    The two-dimensional mesher of cfMesh: one layer of cells between two
    empty planes. The surface is a ribbon: the 2D outline in the x-y plane,
    extruded along z, without end faces. Reads the same system/meshDict as
    cartesianMesh (cell sizes, refinement, boundary layers).

    This is the generator of the original cfMesh as it is in the library; the
    quality loop, cut cells and the layer methods added for cartesianMesh are
    not part of it.
\*---------------------------------------------------------------------------*/

#include "threadBudget.H"
#include "argList.H"
#include "Time.H"
#include "cartesian2DMeshGenerator.H"
#include <exception>

using namespace Foam;

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

int main(int argc, char *argv[])
{
    threadBudget::waitAsleep(argv);
#   include "setRootCase.H"
#   include "createTime.H"

    try
    {
        cartesian2DMeshGenerator cmg(runTime);

        Info<< "ExecutionTime = " << runTime.elapsedCpuTime() << " s\n"
            << "ClockTime = " << runTime.elapsedClockTime() << endl;

        cmg.writeMesh();
    }
    catch( const std::exception& error )
    {
        // (as in cartesianMesh: what there is of the mesh is not written)
        Info<< "Mesh generation refused: " << error.what() << endl;
        return 2;
    }

    Info<< "End\n" << endl;
    return 0;
}

// ************************************************************************* //
