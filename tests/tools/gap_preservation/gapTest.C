/*---------------------------------------------------------------------------*\
  Tessera: a cartesian mesher for OpenFOAM, based on cfMesh
  Copyright (C) 2026 Mitchell Stolk
  SPDX-License-Identifier: GPL-3.0-or-later
  This file is part of Tessera, free software under the GNU General Public
  License version 3 or (at your option) any later version: see COPYING.
\*---------------------------------------------------------------------------*/
// Exercise the actual source query and both octree sizing rules without
// creating a mesh. Each lane has a real slot, a flat return and a crease.
#include "argList.H"
#include "Time.H"
#include "polyMeshGen.H"
#include "gapFill.H"
#include "triSurf.H"
#include "threadBudget.H"

#include <cmath>
#include <chrono>
#include <cstdlib>
#include <algorithm>
#include <iomanip>
#include <iostream>

using namespace Foam;

static bool slots()
{
    const scalar h = 1./16;
    const bool benchmark = std::getenv("TESSERA_GAP_BENCH") != nullptr;
    const label lanes = benchmark ? 65536 : 1024;
    pointField points(10*lanes);
    LongList<labelledTri> triangles;
    for (label k = 0; k < lanes; ++k)
    {
        const label p = 10*k;
        const scalar x = 4*k;
        points[p] = point(x,0,0);
        points[p+1] = point(x+1,0,0);
        points[p+2] = point(x,1,0);
        for (label i = 0; i < 3; ++i) points[p+3+i] = points[p+i]+vector(0,0,h);
        points[p+6] = point(x+0.5,-h/2,0);
        points[p+7] = point(x,h/2,h/8);
        points[p+8] = points[p];
        points[p+9] = points[p+1];
        triangles.append(labelledTri(p,p+1,p+2,0));
        // The closest point is inside the opposite triangle for either winding.
        triangles.append(labelledTri(p+3,p+4+k%2,p+5-k%2,1));
        triangles.append(labelledTri(p+1,p,p+6,1));
        // Alternate common labels and duplicated coordinates at the crease.
        const label edge = k%2 ? p : p+8;
        triangles.append(labelledTri(edge+1,edge,p+7,1));
    }
    geometricSurfacePatchList patches(2);
    patches[0] = geometricSurfacePatch("wall", "floor_2", 0);
    patches[1] = geometricSurfacePatch("wall", "lid_7", 1);
    const triSurf surface(triangles, patches, edgeLongList(), points);
    gapFill::entry rule;
    rule.from = "floor";
    rule.to = "lid";
    scalarField gaps;
    const scalar limit = gapFill::resolve(surface, rule, 2*h, gaps);
    if (benchmark)
    {
        using clock = std::chrono::steady_clock;
        double seconds[5];
        for (double& time : seconds)
        {
            const auto start = clock::now();
            const scalar cutoff = gapFill::resolve(surface, rule, 2*h, gaps);
            time = std::chrono::duration<double>(clock::now()-start).count();
            if (limit != cutoff) return false;
        }
        std::sort(seconds,seconds+5);
        std::cerr << "Gap source median " << seconds[2] << " s for "
                  << lanes << " slots with " << threadBudget::requested() << " threads\n";
    }
    if (mag(limit-3*h) > 1e-12 || gaps.size() != 4*lanes) return false;
    forAll(gaps,i)
    {
        if (i%4 < 2 ? mag(gaps[i]-h) > 1e-12 : gaps[i] < GREAT) return false;
        std::cout << "distance " << gaps[i] << '\n';
    }
    dictionary bare;
    if (gapFill::snappedGridCells(bare,rule) != 8) return false;
    if (gapFill::refinementLevels(rule,h,2*h,8) != 4) return false;
    if (gapFill::gridLevels(h,rule.cells,1,2*h) != 4) return false;
    dictionary kept;
    kept.add("keepCellsIntersectingBoundary",true);
    if (gapFill::snappedGridCells(kept,rule) != 6) return false;
    dictionary layered, bl, per, lid;
    bl.add("nLayers",label(4));
    lid.add("nLayers",label(0));
    per.add("lid",lid);
    bl.add("patchBoundaryLayers",per);
    layered.add("boundaryLayers",bl);
    if (gapFill::snappedGridCells(layered,rule) != 7) return false;
    rule.layersInGap = true;
    const label rows = gapFill::snappedGridCells(layered,rule);
    if (rows != 4 || gapFill::refinementLevels(rule,h,2*h,rows) != 3) return false;
    label rimRows = 0;
    const boolList rim = gapFill::splitRim(layered,rule,surface,rows,rimRows);
    if (rimRows != 7 || rim.size() != points.size()) return false;
    forAll(rim,v) if (rim[v]) return false; // two gap sides, no third patch
    rule.maxGap = h/2;
    if (gapFill::resolve(surface, rule, 2*h, gaps) >= 0) return false;
    rule.maxGap = 1.5*h;
    if (gapFill::resolve(surface, rule, h/2, gaps) != rule.maxGap) return false;
    if (mag(gaps[0]-h) > 1e-12) return false;
    rule.to = "missing";
    return gapFill::resolve(surface, rule, 2*h, gaps) < 0;
}

static bool angled()
{
    // Same named patch on both sides of a tapered slot. The first
    // centroid projects inside the tilted triangle, and vice versa.
    const scalar h = 1./16, slope = .375;
    const pointField points(List<point>
    {
        {0,0,0}, {1,0,0}, {0,1,0},
        {0,0,h}, {1,0,h}, {0,1,h+slope}
    });
    LongList<labelledTri> triangles;
    triangles.append(labelledTri(0,1,2,0));
    triangles.append(labelledTri(3,5,4,0));
    geometricSurfacePatchList patches(1);
    patches[0] = geometricSurfacePatch("wall", "both", 0);
    const triSurf surface(triangles, patches, edgeLongList(), points);
    const scalarField gaps = gapFill::triangleGaps(surface,"both","both",.5);
    const scalar height = h + slope/3;
    if (mag(gaps[0]-height/std::sqrt(1+sqr(slope))) > 1e-12 ||
        mag(gaps[1]-height) > 1e-12) return false;
    // The cut-cell thin-part path uses signed opposing normals and
    // variable radii. A disabled triangle cannot supply a hit.
    scalarField radius(2,.5);
    const scalarField thick = gapFill::triangleThickness(surface,radius);
    if (thick[0] != gaps[0] || thick[1] != gaps[1]) return false;
    radius[1] = 0;
    const scalarField disabled = gapFill::triangleThickness(surface,radius);
    return disabled[0] >= GREAT && disabled[1] >= GREAT;
}

static bool termination()
{
    const pointField vertices(List<point>
    {
        {0,0,0}, {1,0,0}, {0,1,0}, {0,0,1}, {1,0,1}, {0,1,1}
    });
    LongList<labelledTri> tris;
    tris.append(labelledTri(0,1,2,0));
    tris.append(labelledTri(3,5,4,1));
    tris.append(labelledTri(0,3,1,2));
    geometricSurfacePatchList names(3);
    names[0] = geometricSurfacePatch("wall", "floor", 0);
    names[1] = geometricSurfacePatch("wall", "lid", 1);
    names[2] = geometricSurfacePatch("patch", "side", 2);
    const triSurf mesh(tris,names,edgeLongList(),vertices);
    dictionary md, bl, per, side;
    bl.add("nLayers",label(4));
    side.add("nLayers",label(0));
    per.add("side",side);
    bl.add("patchBoundaryLayers",per);
    md.add("boundaryLayers",bl);
    gapFill::entry rule;
    rule.from="floor";
    rule.to="lid";
    rule.layersInGap=true;
    const label grid=gapFill::snappedGridCells(md,rule);
    label rows=0;
    const boolList rim=gapFill::splitRim(md,rule,mesh,grid,rows);
    if (grid!=4 || rows!=6 || rim.size()!=6) return false;
    forAll(rim,i) if (rim[i]!=(i==0 || i==1 || i==3)) return false;
    rule.layersInGap=false;
    return gapFill::splitRim(md,rule,mesh,rows,rows).empty();
}

static bool walks(const Time& runTime)
{
    polyMeshGen mesh(runTime);
    mesh.read();
    scalarField lengths;
    const labelList counts = gapFill::cellsAcross(mesh,"floor","lid",3,&lengths);
    if (counts.size() != 4 || counts[0] != 2 || mag(lengths[0]-.5) > 1e-12) return false;
    for (label i = 1; i < counts.size(); ++i)
        if (counts[i] != -1 || lengths[i] != -1) return false;
    const labelList shortWalk = gapFill::cellsAcross(mesh,"floor","lid",.375);
    if (shortWalk.size() != 4 || shortWalk[0] >= 0) return false;
    return gapFill::cellsAcross(mesh,"floor","floor",3,&lengths).empty() && lengths.empty();
}

int main(int argc, char** argv)
{
    argList::noParallel();
    #include "setRootCase.H"
    #include "createTime.H"
    threadBudget::record();
    std::cout << std::setprecision(17);
    if (!slots()) { std::cerr << "Slot/crease test failed\n"; return 1; }
    if (!angled()) { std::cerr << "Same-patch taper test failed\n"; return 2; }
    if (!termination()) { std::cerr << "Split rim test failed\n"; return 4; }
    if (!walks(runTime)) { std::cerr << "Layer walk test failed\n"; return 3; }
    std::cerr << "Gap source measurements and walks passed with " << threadBudget::requested()
              << " requested threads\n";
    return 0;
}
