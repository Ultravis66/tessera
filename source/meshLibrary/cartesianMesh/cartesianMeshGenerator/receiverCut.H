/*---------------------------------------------------------------------------*\
  Tessera: a cartesian mesher for OpenFOAM, based on cfMesh
  Copyright (C) 2026 Mitchell Stolk
  SPDX-License-Identifier: GPL-3.0-or-later
  This file is part of Tessera, free software under the GNU General Public
  License version 3 or (at your option) any later version: see COPYING.
\*---------------------------------------------------------------------------*/
// Included beside Trial. Separate an upper group of existing shell
// faces using one closed edge cycle. External faces, patch labels and
// point positions are unchanged. The caller checks the complete trial.
template<class IsUpper>
label divideReceiver(Trial& t,label slot,const pointField& pts,IsUpper upper)
{
    Ids selected;
    label below=0;
    std::map<Edge,label> rim;
    for( label i=0; i<label(t.pieces.size()); ++i )
    {
        const Piece& p=t.pieces[i];
        if( p.a!=slot && p.b!=slot ) continue;
        if( !upper(p) ) { ++below; continue; }
        selected.push_back(i);
        // Outward edges of the upper group bound a lid oriented out
        // of the lower cell. Paired edges lie inside that group.
        const face& g=p.g;
        forAll(g,j)
        {
            const label a=g[j], b=p.a==slot ? g.nextLabel(j) : g.prevLabel(j);
            if( a==b ) return -1;
            if( rim.erase({b,a}) ) continue;
            if( !rim.emplace(Edge{a,b},i).second ) return -1;
        }
    }
    if( selected.size()<3 || below<3 || rim.size()<3 || rim.size()>32 ) return -1;
    std::map<label,label> next;
    for( const auto& p:rim )
        if( !next.emplace(p.first.first,p.first.second).second ) return -1;
    face lid(next.size());
    label v=next.begin()->first;
    forAll(lid,k)
    {
        const auto it=next.find(v);
        if( it==next.end() ) return -1;
        lid[k]=v;
        v=it->second;
        next.erase(it);
    }
    if( v!=lid[0] || !(mag(lid.area(pts))>VSMALL) ) return -1;
    const label high=t.slot(t.parent[slot]);
    for( label i:selected )
    {
        Piece& p=t.pieces[i];
        (p.a==slot ? p.a : p.b)=high;
    }
    t.add(std::move(lid),slot,high,-1,-1);
    return high;
}
