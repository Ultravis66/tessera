/*---------------------------------------------------------------------------*\
  Tessera: a cartesian mesher for OpenFOAM, based on cfMesh
  Copyright (C) 2026 Mitchell Stolk
  SPDX-License-Identifier: GPL-3.0-or-later
  This file is part of Tessera, free software under the GNU General Public
  License version 3 or (at your option) any later version: see COPYING.
\*---------------------------------------------------------------------------*/
// Measure every wall column using the same signed face flux, cell face
// ordering and stopping rules as tools/summary/layer_report.py. The caller
// provides the resolved patch ranges on stdin. No mesh changes are made.
#include "argList.H"
#include "Time.H"
#include "polyMesh.H"
#include "../../meshLibrary/utilities/boundaryLayers/layerColumnWalk.H"

#include <cstdio>
#include <iostream>
#include <memory>
#include <vector>

using namespace Foam;

namespace
{
struct Range
{
    label first, count, layers;
};
}

int main(int argc, char *argv[])
{
    argList::noParallel();
    argList::validArgs.append("new output file");
    #include "setRootCase.H"
    Time runTime(Time::controlDictName,args,false);
    const polyMesh mesh
    (
        IOobject
        (
            polyMesh::defaultRegion, runTime.constant(), runTime,
            IOobject::MUST_READ
        )
    );
    const auto& faces=mesh.faces();
    const auto& own=mesh.faceOwner();
    const auto& nei=mesh.faceNeighbour();
    const label internal=mesh.nInternalFaces();
    #if CFMESH_OF_VERSION >= 14
    const auto& boundary=mesh.boundary();
    #else
    const auto& boundary=mesh.boundaryMesh();
    #endif
    std::vector<Range> tasks;
    Range r;
    while( std::cin >> r.first >> r.count >> r.layers )
    {
        if( r.first<internal || r.first>=mesh.nFaces() || r.count<=0 ||
            r.count>mesh.nFaces()-r.first || r.layers<=0 ) return 2;
        const label patch=boundary.whichPatch(r.first);
        if( patch<0 || boundary[patch].start()!=r.first || boundary[patch].size()!=r.count )
            return 2;
        tasks.push_back(r);
    }
    if( tasks.empty() || !std::cin.eof() ) return 2;
    // The parent creates a private temporary directory. Refuse an existing
    // output path even when the tool is called independently.
    std::unique_ptr<FILE,decltype(&std::fclose)> out
    (
        std::fopen(args[1].c_str(),"wbx"), &std::fclose
    );
    if( !out ) return 3;

    const auto& points=mesh.points();
    const auto& cells=mesh.cells();
    std::vector<double> area(mesh.nFaces()), volume(mesh.nCells()), inward(mesh.nCells());
    forAll(faces,f)
    {
        const face& g=faces[f];
        if( g.size()<3 ) return 4;
        point x=Zero;
        for( label v : g ) x+=points[v];
        x/=g.size();
        vector a=Zero;
        forAll(g,i) a+=(points[g[i]]-x)^(points[g.nextLabel(i)]-x);
        const double flux=(x&a)/6.0;
        area[f]=0.5*mag(a);
        volume[own[f]]+=flux;
        if( f<internal ) inward[nei[f]]+=flux;
    }
    forAll(cells,c) volume[c]-=inward[c];

    for( const auto& task : tasks )
    for( label wall=task.first; wall<task.first+task.count; ++wall )
    {
        const auto col=layerColumnWalk::measure
        (
            wall, task.layers, internal, faces, cells, own, nei,
            [&](label f){ return area[f]; }, [&](label c){ return volume[c]; }
        );
        // Private host-native records, consumed immediately by layer_report.
        const double row[]={area[wall],double(col.count),col.first,col.last,col.total,col.jump};
        if( std::fwrite(row,sizeof(row),1,out.get())!=1 ) return 3;
    }
    return std::fflush(out.get())==0 ? 0 : 3;
}
