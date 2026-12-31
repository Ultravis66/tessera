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

Class
    Foam::crossingParts

Description
    Closed parts of a surface that cross without a common edge: a body that
    sticks out through the boundary of the domain, two bodies that overlap,
    the surfaces left as they are. They are cut along the line where they
    cross, and what does not bound the flow is left out.

    Cut cells need none of it: they are cut by the sides of the surface they
    lie on. A snapped mesh is drawn onto the surface, and its corners onto the
    edges of it. Where two parts cross there is no edge, the nearest point of
    a wall may lie on the part of it past the other one, and the mesh stood
    off the surface there by up to two cells.

SourceFiles
    crossingParts.C

\*---------------------------------------------------------------------------*/

#ifndef crossingParts_H
#define crossingParts_H

#include "triSurf.H"
#include "dictionary.H"
#include <vector>

namespace Foam
{

struct crossingParts
{
    //- Cut the parts of the surface that cross. Returns the number of triangles that were divided; none, and the
    //- surface as it was, where nothing crosses or it cannot be told which side is the flow
    static label trim(triSurf& surf, const dictionary& meshDict);

    //- The closed parts of the last surface that cross no other and were left out whole: in the solid or beyond the
    //- domain, or lost by mistake (shapeCheck tells)
    struct triangle { point a, b, c; label patch; };                    // (patch: its place in names)
    struct whole { std::vector<triangle> triangles; std::vector<word> names; };
    static whole& leftOut();
};

} // End namespace Foam

#endif

// ************************************************************************* //
