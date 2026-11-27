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
Class
    Foam::cellReplacer

Description
    Replaces selected cells by new cells given as lists of outward-oriented
    point faces. Faces shared with remaining cells are matched by their
    points. Boundary faces keep their patch; a boundary face that belonged to
    a replaced cell may be given as several replacement faces (same patch).

    New cells are appended in the order given, so their labels are
    firstNewCell .. firstNewCell + nNewCells - 1 (returned by replace()).

SourceFiles
    cellReplacer.C

\*---------------------------------------------------------------------------*/

#ifndef cellReplacer_H
#define cellReplacer_H

#include "polyMeshGen.H"
#include "LongList.H"
#include "faceList.H"
#include "boolList.H"

#include <map>

namespace Foam
{

class cellReplacer
{
    polyMeshGen& mesh_;

public:

    explicit cellReplacer(polyMeshGen& mesh)
    :
        mesh_(mesh)
    {}

    //- Remove the marked cells, add newCells, and rebuild the boundary
    //- with boundarySplit (old boundary face label -> replacement faces).
    //- Returns the label of the first new cell.
    label replace
    (
        const boolList& removeCell,
        const LongList<faceList>& newCells,
        const std::map<label, faceList>& boundarySplit
    );
};

} // End namespace Foam

#endif
