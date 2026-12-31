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
    Foam::wallPatches

Description
    Which patches of a cut mesh are walls, to measure them and to mend them. A
    surface without types gives every patch the type "patch", a body as well:
    where the cut follows such a patch it counts as a wall. (A sheet with a
    sixth of its faces a whole cell off had passed, and the dents of a duct
    whose STL has no types were neither seen nor mended.) The flat boundaries
    of the domain, which the cut takes as planes, and symmetry planes are none.

\*---------------------------------------------------------------------------*/

#ifndef wallPatches_H
#define wallPatches_H

#include "boundaryPatch.H"
#include "boolList.H"
#include "PtrList.H"
#include <vector>

namespace Foam
{

struct wallPatches
{
    std::vector<char> kind;     // per patch of the mesh: 0 no wall, 1 cut and without a type of its own, 2 a wall
    boolList typed, all;        // the surface's patches in the walls (2), and in both kinds

    //- regions: the surface's patches in each patch of the mesh; cut: those the cut followed
    wallPatches(const PtrList<boundaryPatch>& bnd, const std::vector<std::vector<label>>& regions, const boolList& cut)
    :
        kind(bnd.size(), 0),
        typed(cut.size(), false),
        all(cut.size(), false)
    {
        forAll(bnd, p)
        {
            if( size_t(p) >= regions.size() || regions[p].empty() ) continue;
            if( bnd[p].patchType() == "wall" ) kind[p] = 2;
            else if( bnd[p].patchType() == "patch" )
                for( const label r : regions[p] ) if( r < cut.size() && cut[r] ) kind[p] = 1;
            if( !kind[p] ) continue;
            for( const label r : regions[p] )
                if( r < cut.size() ) { all[r] = true; if( kind[p] == 2 ) typed[r] = true; }
        }
    }

    //- the surface that a wall patch may lie on: a pocket of a wall beside an inlet lies on the inlet with every
    //- point and is damage all the same, while patches without a type cannot be told apart
    const boolList& surfaceOf(const label p) const { return kind[p] == 1 ? all : typed; }

    //- no patch of the mesh has the type "wall"
    bool untyped() const
    {
        for( const char k : kind ) if( k == 2 ) return false;
        return true;
    }
};

} // End namespace Foam

#endif
