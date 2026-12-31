/*---------------------------------------------------------------------------*\
  Tessera: a cartesian mesher for OpenFOAM, based on cfMesh
  Copyright (C) 2026 Mitchell Stolk
  SPDX-License-Identifier: GPL-3.0-or-later
  This file is part of Tessera, free software under the GNU General Public
  License version 3 or (at your option) any later version: see COPYING.
\*---------------------------------------------------------------------------*/
#ifndef Foam_layerColumnWalk_H
#define Foam_layerColumnWalk_H

#include "face.H"

namespace Foam
{
namespace layerColumnWalk
{

struct column
{
    label count;
    double first, last, total, jump;
};

inline bool disjoint(const face& a, const face& b)
{
    for( label v : a )
        if( b.which(v)>=0 ) return false;
    return true;
}

// Keep the same geometric stopping rules in the written-mesh reporter
// and the pre-write comparison. The two callers supply their own geometry.
template<class Faces, class Cells, class Owner, class Neighbour, class Area, class Volume>
inline column measure
(
    const label wall, const label layers, const label internal,
    const Faces& faces, const Cells& cells, const Owner& own, const Neighbour& nei,
    const Area& area, const Volume& volume
)
{
    label inc=wall, c=own[wall], count=0;
    double first=0, last=0, total=0, jump=0;
    // Include one extra level to measure the jump out of the stack.
    // A negative height within the stack invalidates the whole column.
    const label limit=Foam::min(layers,label(cells.size()));
    for( label k=0; k<=limit; ++k )
    {
        if( area(inc)<=0 ) break;
        label opp=-1;
        for( label f : cells[c] )
            if( f!=inc && disjoint(faces[inc],faces[f]) ) { opp=f; break; }
        if( opp<0 ) break;
        const double h=volume(c)/area(inc);
        if( k==0 )
        {
            if( h>=(layers>1 ? 0.5 : 0.7)*Foam::sqrt(area(inc)) ) break;
            first=h;
        }
        else if( k==layers || h>2.2*last )
        {
            if( h>0 ) jump=h/last;
            break;
        }
        if( h<=0 ) { count=-1; break; }
        last=h; total+=h; ++count;
        if( opp>=internal ) break;
        c=own[opp]==c ? nei[opp] : own[opp];
        inc=opp;
    }
    return {count, first, last, total, jump};
}

} // namespace layerColumnWalk
} // namespace Foam

#endif
