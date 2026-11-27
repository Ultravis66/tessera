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
    meshRepair

Description
    Runs the cut-cell final repair (cutCellMesher::finalRepair) on an
    existing mesh in constant/polyMesh and writes it back: faces that would
    fail checkMesh are removed by merging cells, moving interior points or
    absorbing wall cells. Settings come from the cutCell dictionary of
    system/meshDict (if present). For testing the repair without re-meshing.
\*---------------------------------------------------------------------------*/

#include "argList.H"
#include "Time.H"
#include "IOdictionary.H"
#include "polyMeshGen.H"
#include "cutCellMesher.H"

#include <limits>

using namespace Foam;

int main(int argc, char *argv[])
{
    argList::noParallel();
#   include "setRootCase.H"
#   include "createTime.H"

    dictionary settings;
    if( isFile(runTime.path()/"system"/"meshDict") )
    {
        IOdictionary meshDict
        (
            IOobject("meshDict", runTime.system(), runTime, IOobject::MUST_READ, IOobject::NO_WRITE)
        );
        if( meshDict.isDict("cutCell") ) settings = meshDict.subDict("cutCell");
    }
    polyMeshGen pmg(runTime);
    pmg.read();
    Info<< "Read " << pmg.cells().size() << " cells" << endl;
    cutCellMesher::finalRepair(pmg, settings);
    const unsigned int prec = IOstream::defaultPrecision();
    IOstream::defaultPrecision(std::numeric_limits<scalar>::max_digits10);
    pmg.write();
    IOstream::defaultPrecision(prec);
    Info<< "Wrote " << pmg.cells().size() << " cells\nEnd" << endl;
    return 0;
}
