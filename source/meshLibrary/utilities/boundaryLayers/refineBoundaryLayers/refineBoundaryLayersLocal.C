// Copyright (C) 2026 Mitchell Stolk
// SPDX-License-Identifier: GPL-3.0-or-later
#include "refineBoundaryLayers.H"
#include "meshSurfaceEngine.H"
#include <cmath>

namespace Foam
{

// Reuse the planner's actual hair coordinates. On the perimeter of the
// recovered patch the unsplit neighbour receives exactly the same side panels
// as the split prism. Its other incident faces receive the same edge chain.
bool refineBoundaryLayers::generateLocalPrismFaces()
{
    const meshSurfaceEngine& surface = surfaceEngine();
    const labelList& owners = surface.faceOwners();
    const labelList& bp = surface.bp();
    const label start = mesh_.boundaries()[0].patchStart();
    const faceListPMG& faces = mesh_.faces();
    const cellListPMG& cells = mesh_.cells();
    const pointField& points = mesh_.points();

    const labelList requested(nLayersAtBndFace_);
    nLayersAtBndFace_ = 1;
    boolList activeHair(splitEdges_.size(), false);
    labelList sideStart(faces.size(), -1);
    label selected = 0, requestedFaces = 0;
    forAll(requested, bf)
    {
        const label count = requested[bf];
        if( count < 2 ) continue;
        ++requestedFaces;
        const label baseI = start + bf;
        const face& base = faces[baseI];
        const cell& cellFaces = cells[owners[bf]];
        if( cellFaces.size() != base.size()+2 ) continue;

        const vector normal = -base.area(points);
        const scalar area = mag(normal);
        if( area <= VSMALL ) continue;
        DynList<label> hairs, sides, starts;
        bool eligible = true;
        forAll(base, i)
        {
            const label p = base[i];
            if( splitEdgesAtPoint_.sizeOfRow(p) != 1 ) { eligible = false; break; }
            const label hair = splitEdgesAtPoint_(p, 0);
            const edge& e = splitEdges_[hair];
            // Multi-wall directions need a junction template. Restrict this
            // single-direction construction to columns with an interior roof.
            if( e.start() != p || bp[e.end()] >= 0 ||
                newVerticesForSplitEdge_.sizeOfRow(hair) != count+1 )
            { eligible = false; break; }
            const vector step = points[e.end()] - points[p];
            const scalar depth = step & normal;
            if( !(depth > 0.85 * mag(step)*area) ) { eligible = false; break; }
            scalar previous = 0;
            for(label k=1; k<=count; ++k)
            {
                const label q = newVerticesForSplitEdge_(hair, k);
                const scalar h = (points[q]-points[p]) & normal;
                if( !(h-previous > SMALL*depth) ) { eligible = false; break; }
                previous = h;
            }
            if( !eligible ) break;
            hairs.append(hair);
        }
        if( !eligible ) continue;

        // Identify each lateral quad by its lower edge and the endpoints of
        // its two hairs, independent of the source face's starting vertex.
        forAll(base, i)
        {
            const label j = base.fcIndex(i);
            const label a = base[i], b = base[j];
            const label A = splitEdges_[hairs[i]].end(), B = splitEdges_[hairs[j]].end();
            label matched = -1, lower = -1;
            forAll(cellFaces, ci)
            {
                const label fI = cellFaces[ci];
                const face& f = faces[fI];
                if( fI == baseI || f.size() != 4 ) continue;
                const label index = f.which(a);
                if( index < 0 ) continue;
                if( f.nextLabel(index) == b && f.prevLabel(index) == A && f[(index+2)%4] == B )
                { matched = fI; lower = index; break; }
                if( f.prevLabel(index) == b && f.nextLabel(index) == A && f[(index+2)%4] == B )
                { matched = fI; lower = f.rcIndex(index); break; }
            }
            if( matched < 0 || (sideStart[matched] >= 0 && sideStart[matched] != lower) )
            { eligible = false; break; }
            sides.append(matched); starts.append(lower);
        }
        if( !eligible ) continue;
        forAll(sides, i) { sideStart[sides[i]] = starts[i]; activeHair[hairs[i]] = true; }
        nLayersAtBndFace_[bf] = count;
        ++selected;
    }
    Info<< "Local layer repair: selected " << selected << " of " << requestedFaces
        << " requested wall faces for conforming prism splits" << endl;
    if( !selected ) return false;

    const auto store = [&](const label fI, const auto& f)
    {
        facesFromFace_.append(fI, newFaces_.size());
        newFaces_.appendList(f);
    };
    facesFromFace_.setSize(faces.size());
    newFaces_.clear();
    forAll(faces, fI)
    {
        const face& f = faces[fI];
        const label lower = sideStart[fI];
        if( lower >= 0 )
        {
            const label a = splitEdgesAtPoint_(f[lower], 0);
            const label b = splitEdgesAtPoint_(f.nextLabel(lower), 0);
            const label n = newVerticesForSplitEdge_.sizeOfRow(a)-1;
            for(label k=0; k<n; ++k)
            {
                FixedList<label, 4> panel;
                panel[0] = newVerticesForSplitEdge_(a,k);
                panel[1] = newVerticesForSplitEdge_(b,k);
                panel[2] = newVerticesForSplitEdge_(b,k+1);
                panel[3] = newVerticesForSplitEdge_(a,k+1);
                store(fI, panel);
            }
            continue;
        }
        DynList<label, 16> conformed;
        forAll(f, i)
        {
            const label p = f[i], q = f.nextLabel(i);
            conformed.append(p);
            if( p >= splitEdgesAtPoint_.size() ) continue;
            forAllRow(splitEdgesAtPoint_, p, ei)
            {
                const label h = splitEdgesAtPoint_(p,ei);
                if( !activeHair[h] || splitEdges_[h] != edge(p,q) ) continue;
                const label n = newVerticesForSplitEdge_.sizeOfRow(h)-1;
                for(label k=1; k<n; ++k)
                    conformed.append(newVerticesForSplitEdge_(h, splitEdges_[h].start()==p ? k : n-k));
                break;
            }
        }
        store(fI, conformed);
    }
    return true;
}

}
