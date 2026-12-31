// Copyright (C) 2026 Mitchell Stolk
// SPDX-License-Identifier: GPL-3.0-or-later
// Faces squashed to a line: narrower than a millionth of their length. Their direction is made of rounding, and checkMesh
// says nothing of them. The final check (meshFaceTets.C) counts them by the measure in here.
#ifndef flatFaces_H
#define flatFaces_H

#include "point.H"
#include "label.H"
#include "threadBudget.H"
#include <algorithm>
#include <cstdio>
#include <cstdlib>
#include <limits>
#include <vector>

namespace Foam
{
class polyMeshGen;
namespace flatFaces
{
//- the squashed faces of a mesh folded onto the faces beside them, until none is left (foldFlatFaces.C); how many went.
//- No point moves but for two in one place that are made one. after: the step before it, for the log. aim: the skewness the
//- mesh is made again for. atLast: it is not made again any more: where nothing else helps, any change goes that leaves it valid
label fold(polyMeshGen& mesh, const char* after, const scalar aim = 3.5, const bool atLast = true);

//- the share of its length squared that the area of a face must have
inline scalar limit() { return 1e-6; }

//- the length of the box round a face, squared, and its area (a list of point labels)
template<class Points, class Loop>
void measure(const Points& pts, const Loop& f, scalar& lengthSqr, vector& area)
{
    const label n = f.size();
    point lo = pts[f[0]], hi = lo;
    area = vector::zero;
    const point first = lo;
    vector a = vector::zero;
    for( label i = 1; i < n; ++i )
    {
        const point& x = pts[f[i]];
        lo = min(lo, x);
        hi = max(hi, x);
        const vector b = x - first;
        area += a ^ b;
        a = b;
    }
    area *= 0.5;
    lengthSqr = magSqr(hi - lo);
}

//- The side of a cell in a very thin layer is no squashed face, were it ten million times as long as it is high: a strip with an
//- edge across at both ends, of a width far above the last digits of its coordinates. (Of a face squashed to a line at least
//- one end is a point)
template<class Points, class Loop>
bool strip(const Points& pts, const Loop& f, const scalar lengthSqr, const vector& area)
{
    const label n = f.size();
    if( n < 4 ) return false;
    label p = f[0], q = p;
    scalar far = 0;
    for( const label v : f )
    {
        if( magSqr(pts[v] - pts[f[0]]) > magSqr(pts[p] - pts[f[0]]) ) p = v;
        far = max(far, mag(pts[v]));
    }
    for( const label v : f ) if( magSqr(pts[v] - pts[p]) > magSqr(pts[q] - pts[p]) ) q = v;
    const scalar length = Foam::sqrt(lengthSqr), width = mag(area)/(length + VSMALL);
    if( !(width > max(1e-10*length, 1e5*std::numeric_limits<scalar>::epsilon()*far)) ) return false;
    const scalar whole = mag(pts[q] - pts[p]);
    const vector along = (pts[q] - pts[p])/whole;
    scalar across[2] = {0, 0};
    for( label i = 0; i < n; ++i )
    {
        const vector from = pts[f[i]] - pts[p], to = pts[f[(i + 1) % n]] - pts[p], d = to - from;
        const scalar s = d & along, wide = mag(d - s*along), at = 0.5*((from + to) & along)/whole;
        if( mag(s) > 3*wide ) continue;
        if( at > 0.01 && at < 0.99 ) return false;
        across[at > 0.5] += wide;
    }
    return min(across[0], across[1]) > 0.1*width && max(across[0], across[1]) < 3*width;
}

template<class Points, class Loop>
bool squashed(const Points& pts, const Loop& f, const scalar most = limit())
{
    if( label(f.size()) < 3 ) return true;
    scalar l2;
    vector a;
    measure(pts, f, l2, a);
    return mag(a) <= most*l2 && !strip(pts, f, l2, a);
}

//- the squashed ones among n faces, in their order
template<class Points, class FaceAt>
std::vector<label> find(const Points& pts, const label n, const FaceAt& faceAt)
{
    std::vector<label> found;
    # ifdef USE_OMP
    # pragma omp parallel num_threads(threadBudget::requested())
    # endif
    {
        std::vector<label> mine;
        # ifdef USE_OMP
        # pragma omp for schedule(static) nowait
        # endif
        for( label f = 0; f < n; ++f )
        {
            const auto& loop = faceAt(f);
            if( loop.size() && squashed(pts, loop) ) mine.push_back(f);
        }
        # ifdef USE_OMP
        # pragma omp critical(flatFacesFind)
        # endif
        found.insert(found.end(), mine.begin(), mine.end());
    }
    std::sort(found.begin(), found.end());
    return found;
}

//- CFMESH_TRACE_FLAT: the squashed faces after a step of the mesher, those it made and those it took away
//- (CFMESH_TRACE_FLAT=2: with the points of each new one)
inline const char* traced()
{
    static const char* const on = std::getenv("CFMESH_TRACE_FLAT");
    return on;
}

template<class Points, class FaceAt, class PlaceOf>
void trace(const char* stage, const Points& pts, const label n, const FaceAt& faceAt, const PlaceOf& placeOf)
{
    if( !traced() ) return;
    struct spot { point at; scalar length; };
    static std::vector<spot> before;
    std::vector<spot> now;
    const std::vector<label> found = find(pts, n, faceAt);
    std::vector<label> made;
    for( const label f : found )
    {
        const auto& loop = faceAt(f);
        point lo = pts[loop[0]], hi = lo;
        for( const label v : loop ) { lo = min(lo, pts[v]); hi = max(hi, pts[v]); }
        const spot s = {0.5*(lo + hi), mag(hi - lo)};
        bool known = false;
        for( const spot& b : before )
            if( mag(b.at - s.at) <= 1e-3*s.length + VSMALL && mag(b.length - s.length) <= 2e-3*s.length + VSMALL ) { known = true; break; }
        now.push_back(s);
        if( !known ) made.push_back(f);
    }
    Info<< "Flat faces after " << stage << ": " << label(found.size()) << " of " << n << ", " << label(made.size()) << " new" << endl;
    label shown = 0;
    for( const label f : made )
    {
        if( ++shown > 400 ) break;
        const auto& loop = faceAt(f);
        scalar l2; vector a;
        measure(pts, loop, l2, a);
        // (its width: the farthest of its points from the line through its two farthest)
        label p = loop[0], q = loop[0];
        for( const label u : loop ) for( const label v : loop ) if( magSqr(pts[u] - pts[v]) > magSqr(pts[p] - pts[q]) ) { p = u; q = v; }
        const scalar l = mag(pts[q] - pts[p]);
        scalar width = 0;
        if( l > 0 ) for( const label v : loop ) width = max(width, mag((pts[v] - pts[p]) ^ (pts[q] - pts[p]))/l);
        point lo = pts[loop[0]], hi = lo;
        for( const label v : loop ) { lo = min(lo, pts[v]); hi = max(hi, pts[v]); }
        const point at = 0.5*(lo + hi);
        Info<< "  flat [" << stage << "] face " << f << ' ' << placeOf(f) << " points " << label(loop.size())
            << " length " << l << " width " << width << " area " << mag(a) << " at " << at.x() << ' ' << at.y() << ' ' << at.z() << endl;
        if( traced()[0] == '2' )
            for( const label v : loop )
            {
                char text[128];
                std::snprintf(text, sizeof(text), "    %ld %.17g %.17g %.17g", long(v), double(pts[v].x()), double(pts[v].y()), double(pts[v].z()));
                Info<< text << endl;
            }
    }
    before.swap(now);
}
}
}
#endif
