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
    Foam::cutTriangle

Description
    One triangle divided along the lines that cross it: a constrained Delaunay
    triangulation of its corners, of points on its sides and inside it, with
    the given lines as edges (crossingParts).

\*---------------------------------------------------------------------------*/

#ifndef cutTriangle_H
#define cutTriangle_H

#include "label.H"
#include <array>
#include <cmath>
#include <deque>
#include <vector>

namespace Foam
{

class cutTriangle
{
    public:

        typedef std::array<label, 3> three;
        struct flat { double x, y; };

        std::vector<flat> p;                        // the points: 0, 1, 2 the corners, counter-clockwise
        std::vector<three> v;                       // the triangles, counter-clockwise
        std::vector<three> n;                       // across the side opposite each corner, or -1
        std::vector<std::array<char, 3> > fixed;    // that side lies on a line
        bool good = true;

    private:

        std::vector<label> at_;                     // a triangle at each point
        label last_ = 0;

        double turn(const label a, const label b, const label c) const { return turn(p[a], p[b], p[c]); }
        static double turn(const flat& a, const flat& b, const flat& c)
        {
            return (b.x - a.x)*(c.y - a.y) - (b.y - a.y)*(c.x - a.x);
        }
        void set(const label t, const label a, const label b, const label c, const label na, const label nb, const label nc,
                 const char fa, const char fb, const char fc)
        {
            v[t] = three{{a, b, c}};
            n[t] = three{{na, nb, nc}};
            fixed[t] = std::array<char, 3>{{fa, fb, fc}};
            at_[a] = at_[b] = at_[c] = t;
        }
        label add()
        {
            v.push_back(three());
            n.push_back(three());
            fixed.push_back(std::array<char, 3>());
            return label(v.size()) - 1;
        }
        void relink(const label t, const label from, const label to)
        {
            if( t < 0 ) return;
            for( label k = 0; k < 3; ++k ) if( n[t][k] == from ) { n[t][k] = to; return; }
            good = false;
        }
        label sideTo(const label t, const label o) const
        {
            for( label k = 0; k < 3; ++k ) if( n[t][k] == o ) return k;
            return -1;
        }
        void flip(const label t, const label i)
        {
            const label o = n[t][i], j = sideTo(o, t);
            const label c = v[t][i], a = v[t][(i + 1) % 3], b = v[t][(i + 2) % 3], d = v[o][j];
            const label ad = n[o][(j + 1) % 3], db = n[o][(j + 2) % 3], bc = n[t][(i + 1) % 3], ca = n[t][(i + 2) % 3];
            const char fad = fixed[o][(j + 1) % 3], fdb = fixed[o][(j + 2) % 3], fbc = fixed[t][(i + 1) % 3], fca = fixed[t][(i + 2) % 3];
            set(t, c, a, d, ad, o, ca, fad, 0, fca);
            set(o, c, d, b, db, bc, t, fdb, fbc, 0);
            relink(ad, o, t);
            relink(bc, t, o);
        }
        bool inCircle(const label a, const label b, const label c, const label d) const
        {
            const double ax = p[a].x - p[d].x, ay = p[a].y - p[d].y, bx = p[b].x - p[d].x, by = p[b].y - p[d].y;
            const double cx = p[c].x - p[d].x, cy = p[c].y - p[d].y;
            const double a2 = ax*ax + ay*ay, b2 = bx*bx + by*by, c2 = cx*cx + cy*cy;
            const double det = ax*(by*c2 - b2*cy) - ay*(bx*c2 - b2*cx) + a2*(bx*cy - by*cx);
            return det > 1e-12*(a2 + b2 + c2)*(std::fabs(ax*by - ay*bx) + std::fabs(bx*cy - by*cx) + std::fabs(cx*ay - cy*ax));
        }
        bool convex(const label t, const label i) const
        {
            const label o = n[t][i], j = sideTo(o, t);
            const label c = v[t][i], a = v[t][(i + 1) % 3], b = v[t][(i + 2) % 3], d = v[o][j];
            return turn(c, a, d) > 0 && turn(c, d, b) > 0;
        }
        void legalise(std::vector<std::pair<label, label> >& todo)
        {
            size_t steps = 0;
            const size_t most = 1000 + 200*v.size();
            while( !todo.empty() && good )
            {
                const std::pair<label, label> s = todo.back();
                todo.pop_back();
                const label t = s.first, i = s.second, o = n[t][i];
                if( o < 0 || fixed[t][i] || ++steps > most ) continue;
                const label j = sideTo(o, t);
                if( j < 0 ) { good = false; return; }
                if( !inCircle(v[t][0], v[t][1], v[t][2], v[o][j]) || !convex(t, i) ) continue;
                flip(t, i);
                todo.push_back(std::make_pair(t, 0));
                todo.push_back(std::make_pair(o, 0));
            }
        }
        void splitSide(const label t, const label i, const label q)
        {
            const label c = v[t][i], a = v[t][(i + 1) % 3], b = v[t][(i + 2) % 3], o = n[t][i];
            const label bc = n[t][(i + 1) % 3], ca = n[t][(i + 2) % 3];
            const char f = fixed[t][i], fbc = fixed[t][(i + 1) % 3], fca = fixed[t][(i + 2) % 3];
            const label t1 = add();
            std::vector<std::pair<label, label> > todo;
            if( o < 0 )
            {
                set(t, c, a, q, -1, t1, ca, f, 0, fca);
                set(t1, c, q, b, -1, bc, t, f, fbc, 0);
            }
            else
            {
                const label j = sideTo(o, t), d = v[o][j];
                const label ad = n[o][(j + 1) % 3], db = n[o][(j + 2) % 3];
                const char fad = fixed[o][(j + 1) % 3], fdb = fixed[o][(j + 2) % 3];
                const label o1 = add();
                set(t, c, a, q, o1, t1, ca, f, 0, fca);
                set(t1, c, q, b, o, bc, t, f, fbc, 0);
                set(o, d, b, q, t1, o1, db, f, 0, fdb);
                set(o1, d, q, a, t, ad, o, f, fad, 0);
                relink(ad, o, o1);
                todo.push_back(std::make_pair(o, 2));
                todo.push_back(std::make_pair(o1, 1));
            }
            relink(bc, t, t1);
            todo.push_back(std::make_pair(t, 2));
            todo.push_back(std::make_pair(t1, 1));
            legalise(todo);
        }
        void splitInside(const label t, const label q)
        {
            const label a = v[t][0], b = v[t][1], c = v[t][2], bc = n[t][0], ca = n[t][1], ab = n[t][2];
            const char fbc = fixed[t][0], fca = fixed[t][1], fab = fixed[t][2];
            const label t1 = add(), t2 = add();
            set(t, a, b, q, t1, t2, ab, 0, 0, fab);
            set(t1, b, c, q, t2, t, bc, 0, 0, fbc);
            set(t2, c, a, q, t, t1, ca, 0, 0, fca);
            relink(bc, t, t1);
            relink(ca, t, t2);
            std::vector<std::pair<label, label> > todo;
            todo.push_back(std::make_pair(t, 2));
            todo.push_back(std::make_pair(t1, 2));
            todo.push_back(std::make_pair(t2, 2));
            legalise(todo);
        }
        //- the triangles at point a
        void around(const label a, std::vector<label>& of) const
        {
            of.assign(1, at_[a]);
            for( size_t k = 0; k < of.size() && of.size() < 100000; ++k )
                for( label i = 0; i < 3; ++i )
                {
                    const label o = n[of[k]][i];
                    if( v[of[k]][i] == a || o < 0 ) continue;
                    bool known = false;
                    for( const label x : of ) if( x == o ) { known = true; break; }
                    if( !known ) of.push_back(o);
                }
        }
        //- the triangle and side between points a and b
        bool find(const label a, const label b, label& t, label& i) const
        {
            std::vector<label> of;
            around(a, of);
            for( const label x : of )
                for( label k = 0; k < 3; ++k )
                    if( v[x][k] != a && v[x][k] != b
                     && (v[x][(k + 1) % 3] == b || v[x][(k + 2) % 3] == b)
                     && (v[x][(k + 1) % 3] == a || v[x][(k + 2) % 3] == a) ) { t = x; i = k; return true; }
            return false;
        }
        bool mark(const label a, const label b)
        {
            label t, i;
            if( !find(a, b, t, i) ) return false;
            fixed[t][i] = 1;
            const label o = n[t][i];
            if( o >= 0 ) fixed[o][sideTo(o, t)] = 1;
            return true;
        }

    public:

        cutTriangle(const flat& a, const flat& b, const flat& c)
        {
            p.push_back(a); p.push_back(b); p.push_back(c);
            at_.assign(3, 0);
            add();
            set(0, 0, 1, 2, -1, -1, -1, 0, 0, 0);
            if( !(turn(0, 1, 2) > 0) ) good = false;
        }

        //- a point on the side between the points a and b, which are next to each other on the rim
        label onRim(const label a, const label b, const flat& x)
        {
            label t, i;
            if( !good || !find(a, b, t, i) || n[t][i] >= 0 ) { good = false; return -1; }
            const label q = label(p.size());
            p.push_back(x);
            at_.push_back(t);
            splitSide(t, i, q);
            return q;
        }

        label inside(const flat& x)
        {
            const label q = label(p.size());
            if( !good ) return -1;
            label t = last_ < label(v.size()) ? last_ : 0;
            bool found = false;
            for( size_t step = 0; step < 4*v.size() + 16 && !found; ++step )
            {
                found = true;
                for( label k = 0; k < 3; ++k )
                {
                    const label i = label((k + step) % 3);
                    if( turn(p[v[t][(i + 1) % 3]], p[v[t][(i + 2) % 3]], x) < 0 )
                    {
                        if( n[t][i] < 0 ) continue;
                        t = n[t][i];
                        found = false;
                        break;
                    }
                }
            }
            double least = 1e300;
            label side = -1;
            for( label i = 0; i < 3; ++i )
            {
                const flat& a = p[v[t][(i + 1) % 3]];
                const flat& b = p[v[t][(i + 2) % 3]];
                const double l = std::hypot(b.x - a.x, b.y - a.y), off = l > 0 ? turn(a, b, x)/l : 0;
                if( off < least ) { least = off; side = i; }
            }
            if( !found || least < -1e-9 ) { good = false; return -1; }
            p.push_back(x);
            at_.push_back(t);
            if( least > 1e-15 ) splitInside(t, q);
            else if( n[t][side] >= 0 ) splitSide(t, side, q);
            else { good = false; return -1; }
            last_ = at_[q];
            return q;
        }

        //- the line from a to b becomes an edge
        void line(const label a, const label b)
        {
            if( !good || a == b || mark(a, b) ) return;
            std::vector<label> of;
            around(a, of);
            label t = -1, i = -1;
            for( const label x : of )
            {
                const label k = v[x][0] == a ? 0 : v[x][1] == a ? 1 : 2;
                const label r = v[x][(k + 1) % 3], l = v[x][(k + 2) % 3];
                const double tr = turn(a, b, r), tl = turn(a, b, l);
                const auto ahead = [&](const label q)
                {
                    return (p[q].x - p[a].x)*(p[b].x - p[a].x) + (p[q].y - p[a].y)*(p[b].y - p[a].y) > 0;
                };
                // (straight through a point)
                if( tr == 0 && ahead(r) ) { mark(a, r); line(r, b); return; }
                if( tl == 0 && ahead(l) ) { mark(a, l); line(l, b); return; }
                if( tr < 0 && tl > 0 ) { t = x; i = k; break; }
            }
            if( t < 0 ) { good = false; return; }
            std::deque<std::pair<label, label> > crossed;
            for( size_t step = 0; ; ++step )
            {
                const label r = v[t][(i + 1) % 3], l = v[t][(i + 2) % 3], o = n[t][i];
                if( o < 0 || fixed[t][i] || step > v.size() ) { good = false; return; }
                crossed.push_back(std::make_pair(r, l));
                const label j = sideTo(o, t), d = v[o][j];
                if( d == b ) break;
                const double s = turn(a, b, d);
                if( s == 0 ) { line(a, d); line(d, b); return; }
                // (o has its corners d, l, r)
                i = s > 0 ? (j + 1) % 3 : (j + 2) % 3;
                t = o;
            }
            size_t steps = 0;
            const size_t most = 100 + 50*crossed.size()*crossed.size();
            while( !crossed.empty() )
            {
                if( ++steps > most ) { good = false; return; }
                const std::pair<label, label> e = crossed.front();
                crossed.pop_front();
                label x, k;
                if( !find(e.first, e.second, x, k) || n[x][k] < 0 ) { good = false; return; }
                if( !convex(x, k) ) { crossed.push_back(e); continue; }
                const label o = n[x][k], c = v[x][k], d = v[o][sideTo(o, x)];
                flip(x, k);
                if( c != a && c != b && d != a && d != b && (turn(a, b, c) > 0) != (turn(a, b, d) > 0) )
                    crossed.push_back(std::make_pair(c, d));
            }
            if( !mark(a, b) ) good = false;
        }

        //- after the last line: better triangles between them
        void finish()
        {
            std::vector<std::pair<label, label> > todo;
            for( label t = 0; t < label(v.size()); ++t ) for( label i = 0; i < 3; ++i ) todo.push_back(std::make_pair(t, i));
            legalise(todo);
        }
};

} // End namespace Foam

#endif

// ************************************************************************* //
