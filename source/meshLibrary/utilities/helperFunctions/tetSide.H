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

#ifndef tetSide_H
#define tetSide_H

#include "tetPointRef.H"
#include <cmath>

namespace Foam
{

//- 1: the quality of the tetrahedron a b c d is above sqr(small) (polyMeshTetDecomposition::minTetQuality), -1: it is at
//- most -sqr(small), 0: neither. The quality is the volume over that of the regular tetrahedron in the same sphere. With
//- edges of at most L from a, and v the triple product of these edges over L^3, the sphere has a radius of at most 2L/v,
//- and the quality is at least v^4/25: above 1e-30 from v = 1e-7 on. The sphere costs ten times the volume, and
//- is worked out only for v under 1e-6. finite: set to false where the quality is not a number
inline int tetSide(const point& a, const point& b, const point& c, const point& d, bool* finite = nullptr)
{
    const vector u = b - a, v = c - a, w = d - a;
    const scalar volume = (u ^ v) & w;
    const scalar l = Foam::max(magSqr(u), Foam::max(magSqr(v), magSqr(w)));
    if( volume*volume > 1e-12*l*l*l ) return volume > 0 ? 1 : -1;
    const scalar q = tetPointRef(a, b, c, d).quality();
    if( !std::isfinite(q) )
    {
        if( finite ) *finite = false;
        return 0;
    }
    return q > sqr(small) ? 1 : q <= -sqr(small) ? -1 : 0;
}

} // End namespace Foam

#endif
