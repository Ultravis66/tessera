/*---------------------------------------------------------------------------*\
  Tessera: a cartesian mesher for OpenFOAM, based on cfMesh
  Copyright (C) 2026 Mitchell Stolk
  SPDX-License-Identifier: GPL-3.0-or-later
  This file is part of Tessera, free software under the GNU General Public
  License version 3 or (at your option) any later version: see COPYING.
\*---------------------------------------------------------------------------*/

/*---------------------------------------------------------------------------*\
    Small geometry helpers of the cut-cell mesher: a face as a list of point labels,
    an edge key, the closest point on a triangle, and the area vector and centre of a
    polygon exactly as OpenFOAM computes them.

    Included by cutCellMesher.C at namespace scope.
\*---------------------------------------------------------------------------*/

typedef std::vector<label> poly;

inline unsigned long long edgeKey(label a, label b)
{
    if( a > b ) std::swap(a, b);
    return (static_cast<unsigned long long>(a) << 32) | static_cast<unsigned long long>(b);
}

//- closest point on triangle abc to p and the feature it lies on:
//- 0 face, 1/2/3 edge ab/bc/ca, 4/5/6 vertex a/b/c (Ericson)
point closestOnTriangle
(
    const point& p, const point& a, const point& b, const point& c, label& feature
)
{
    const vector ab = b - a, ac = c - a, ap = p - a;
    const scalar d1 = ab & ap, d2 = ac & ap;
    if( d1 <= 0 && d2 <= 0 ) { feature = 4; return a; }
    const vector bp = p - b;
    const scalar d3 = ab & bp, d4 = ac & bp;
    if( d3 >= 0 && d4 <= d3 ) { feature = 5; return b; }
    const scalar vc = d1*d4 - d3*d2;
    if( vc <= 0 && d1 >= 0 && d3 <= 0 ) { feature = 1; return a + ab*(d1 - d3 > VSMALL ? d1/(d1 - d3) : 0); }
    const vector cp = p - c;
    const scalar d5 = ab & cp, d6 = ac & cp;
    if( d6 >= 0 && d5 <= d6 ) { feature = 6; return c; }
    const scalar vb = d5*d2 - d1*d6;
    if( vb <= 0 && d2 >= 0 && d6 <= 0 ) { feature = 3; return a + ac*(d2 - d6 > VSMALL ? d2/(d2 - d6) : 0); }
    const scalar va = d3*d6 - d5*d4;
    if( va <= 0 && (d4 - d3) >= 0 && (d5 - d6) >= 0 )
    {
        feature = 2;
        return b + (c - b)*((d4 - d3) + (d5 - d6) > VSMALL ? (d4 - d3)/((d4 - d3) + (d5 - d6)) : 0);
    }
    feature = 0;
    if( mag(va + vb + vc) < VSMALL ) {feature = 4; return a; }
    const scalar denom = 1/(va + vb + vc);
    return a + ab*(vb*denom) + ac*(vc*denom);
}

//- area vector and centre of a polygon, exactly as OpenFOAM 13 computes
//- them (face::areaAndCentre: fan around the vertex average, triangle
//- centres weighted by their area projected on the face normal)
void polyGeometry(const poly& f, const std::vector<point>& P, vector& area, point& centre)
{
    if( f.size() == 3 )
    {
        area = 0.5*((P[f[1]] - P[f[0]]) ^ (P[f[2]] - P[f[0]]));
        centre = (P[f[0]] + P[f[1]] + P[f[2]])/3.0;
        return;
    }
    point avg = Zero;
    for( const label v : f ) avg += P[v];
    avg /= scalar(f.size());
    vector sumA = Zero;
    for( size_t i = 0; i < f.size(); ++i )
    {
        const point& p = P[f[i]];
        const point& q = P[f[(i + 1) % f.size()]];
        sumA += (q - p) ^ (avg - p);
    }
    const vector nHat = sumA/max(mag(sumA), VSMALL);
    scalar sumAn = 0;
    vector sumAnc = Zero;
    for( size_t i = 0; i < f.size(); ++i )
    {
        const point& p = P[f[i]];
        const point& q = P[f[(i + 1) % f.size()]];
        const scalar an = ((q - p) ^ (avg - p)) & nHat;
        sumAn += an;
        sumAnc += an*(p + q + avg);
    }
    area = 0.5*sumA;
    centre = sumAn > VSMALL ? sumAnc/(3.0*sumAn) : avg;
}
