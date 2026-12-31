/*---------------------------------------------------------------------------*\
  Tessera: a cartesian mesher for OpenFOAM, based on cfMesh
  Copyright (C) 2026 Mitchell Stolk
  SPDX-License-Identifier: GPL-3.0-or-later
  This file is part of Tessera, free software distributed under the terms of the
  GNU General Public License version 3 or (at your option) any later version: see COPYING.
\*---------------------------------------------------------------------------*/
// Test of flatFaces::fold: blocks of cells with faces squashed to a line and edges without length put into them, and
// blocks that must stay as they are. (check_flat_faces.sh)
#include "argList.H"
#include "OFstream.H"
#include "OSspecific.H"
#include "flatFaces.H"
#include "localFaceQuality.H"
#include "polyMeshGen.H"
#include "polyMeshGenAddressing.H"

#include <array>
#include <functional>
#include <limits>
#include <map>
#include <memory>
#include <string>
#include <vector>

using namespace Foam;

using Loop = std::vector<label>;

struct Face { Loop v; label own, nei, patch; };         // (nei -1: on a patch)

struct Block
{
    static constexpr label n = 4;
    std::vector<point> P;
    std::vector<Face> F;

    static label at(const label i, const label j, const label k) { return i + (n + 1)*(j + (n + 1)*k); }
    static label cell(const label i, const label j, const label k) { return i + n*(j + n*k); }

    //- n cells each way, the rows across the bottom patch at the heights given
    explicit Block(const std::function<scalar(label)>& height = [](const label k) { return scalar(k); })
    {
        for( label k = 0; k <= n; ++k ) for( label j = 0; j <= n; ++j ) for( label i = 0; i <= n; ++i )
            P.push_back(point(i + 0.13*j, j - 0.07*i, height(k)));
        const label d[3][3] = {{1, 0, 0}, {0, 1, 0}, {0, 0, 1}};
        for( label a = 0; a < 3; ++a )
        {
            const label b = (a + 1) % 3, c = (a + 2) % 3;
            for( label k = 0; k <= n; ++k ) for( label j = 0; j <= n; ++j ) for( label i = 0; i <= n; ++i )
            {
                const label x[3] = {i, j, k};
                if( x[b] == n || x[c] == n ) continue;
                const auto corner = [&](const label u, const label v)
                { return at(i + u*d[b][0] + v*d[c][0], j + u*d[b][1] + v*d[c][1], k + u*d[b][2] + v*d[c][2]); };
                Loop v = {corner(0, 0), corner(1, 0), corner(1, 1), corner(0, 1)};
                const label below = x[a] ? cell(i - d[a][0], j - d[a][1], k - d[a][2]) : -1, above = x[a] < n ? cell(i, j, k) : -1;
                if( below < 0 ) std::reverse(v.begin(), v.end());
                F.push_back(Face{v, below < 0 ? above : below, below < 0 || above < 0 ? label(-1) : above,
                    below < 0 || above < 0 ? (a == 2 && !x[a] ? 0 : 1) : label(-1)});
            }
        }
    }
    Block(const std::vector<point>& points, const std::vector<Face>& faces) : P(points), F(faces) {}
    label find(const Loop& corners) const
    {
        for( size_t f = 0; f < F.size(); ++f )
        {
            bool all = F[f].v.size() == corners.size();
            for( const label v : corners ) all = all && std::find(F[f].v.begin(), F[f].v.end(), v) != F[f].v.end();
            if( all ) return f;
        }
        FatalErrorInFunction << "no such face" << exit(FatalError);
        return -1;
    }
    //- Points on the edge from a to b of face f, and beside it, between the same cells, the face squashed onto that edge
    //- that makes them closed again. (off: the last of the points off the edge by this, the others by three times as much)
    void squash(const label f, const label a, const label b, const std::vector<scalar>& where, const vector& off = vector::zero)
    {
        Loop between;
        for( const scalar s : where )
        {
            between.push_back(P.size());
            P.push_back(P[a] + s*(P[b] - P[a]) + (between.size() < where.size() ? 3 : 1)*off);
        }
        Loop& v = F[f].v;
        size_t i = std::find(v.begin(), v.end(), a) - v.begin();
        const bool forth = v[(i + 1) % v.size()] == b;
        if( !forth ) i = std::find(v.begin(), v.end(), b) - v.begin();
        Loop in(between);
        if( !forth ) std::reverse(in.begin(), in.end());
        const label from = v[i], to = v[(i + 1) % v.size()];
        v.insert(v.begin() + i + 1, in.begin(), in.end());
        Loop flat = {from, to};
        flat.insert(flat.end(), in.rbegin(), in.rend());
        F.push_back(Face{flat, F[f].own, F[f].nei, F[f].patch});
    }
    //- A strip without width at the wall, along a path of edges of face far and back over points of its own in the same places:
    //- face far has those now. ends: the faces at both ends of the strip, the place in the path, the next point of far there
    void strip(const Loop& path, const label far, const std::vector<std::array<label, 3>>& ends)
    {
        const label n = P.size();
        for( const label v : path ) P.push_back(P[v]);
        for( label& v : F[far].v )
        {
            const auto it = std::find(path.begin(), path.end(), v);
            if( it != path.end() ) v = n + (it - path.begin());
        }
        for( const auto& e : ends )
        {
            Loop& v = F[e[0]].v;
            const size_t i = std::find(v.begin(), v.end(), path[e[1]]) - v.begin();
            v.insert(v.begin() + (v[(i + v.size() - 1) % v.size()] == e[2] ? i : i + 1), n + e[1]);
        }
        const Loop& v = F[far].v;
        const size_t i = std::find(v.begin(), v.end(), n) - v.begin();
        Loop round(path);
        for( label k = path.size(); k--; ) round.push_back(n + k);
        if( v[(i + 1) % v.size()] != n + 1 ) std::reverse(round.begin(), round.end());
        F.push_back(Face{round, F[far].own, -1, 1});
    }
    //- Two cells away that touch in the edge up from the middle of layer k, and a squashed face between the two that are left
    //- there: a slit between two walls that touch along a line. (The faces at one of the holes run through a point on it)
    void slit(const label k, const scalar where = 0.6)
    {
        const label a = at(2, 2, k), b = at(2, 2, k + 1), m = P.size(), one = cell(2, 1, k), other = cell(1, 2, k);
        P.push_back((1 - where)*P[a] + where*P[b]);
        const Face& plain = F[find({at(2, 1, k), a, b, at(2, 1, k + 1)})];
        const size_t i = std::find(plain.v.begin(), plain.v.end(), a) - plain.v.begin();
        const bool up = (plain.v[(i + 1) % plain.v.size()] == b) == (plain.own == one);
        for( const label f : {find({a, at(2, 3, k), at(2, 3, k + 1), b}), find({a, at(3, 2, k), at(3, 2, k + 1), b})} )
        {
            Loop& v = F[f].v;
            const size_t j = std::find(v.begin(), v.end(), a) - v.begin();
            v.insert(v.begin() + (v[(j + 1) % v.size()] == b ? j + 1 : j), m);
        }
        F.push_back(Face{up ? Loop{a, m, b} : Loop{b, m, a}, one, other, -1});
        remove(cell(2, 2, k));
        remove(cell(1, 1, k));
    }
    void remove(const label c)
    {
        std::vector<Face> kept;
        for( Face f : F )
        {
            if( f.own == c && f.nei < 0 ) continue;
            if( f.own == c )
            {
                std::reverse(f.v.begin(), f.v.end());
                f = Face{f.v, f.nei, -1, 1};
            }
            else if( f.nei == c ) f.nei = -1, f.patch = 1;
            if( f.own > c ) --f.own;
            if( f.nei > c ) --f.nei;
            kept.push_back(f);
        }
        F.swap(kept);
    }
};

template<class ListType>
void writeList(const fileName& directory, const word& name, const word& type, const ListType& contents)
{
    OFstream stream(directory/name);
    stream.precision(std::numeric_limits<scalar>::max_digits10);
    stream << "FoamFile { version 2.0; format ascii; class " << type << "; object " << name << "; }\n" << contents << nl;
}

void write(const Block& b, const fileName& directory)
{
    std::vector<const Face*> order;
    for( const Face& f : b.F ) if( f.nei >= 0 ) order.push_back(&f);
    std::stable_sort(order.begin(), order.end(), [](const Face* x, const Face* y) { return x->own != y->own ? x->own < y->own : x->nei < y->nei; });
    const label nInternal = order.size();
    label start[3] = {nInternal, 0, 0};
    for( label p = 0; p < 2; ++p )
    {
        for( const Face& f : b.F ) if( f.nei < 0 && f.patch == p ) order.push_back(&f);
        start[p + 1] = order.size();
    }
    pointField points(label(b.P.size()));
    forAll(points, i) points[i] = b.P[i];
    faceList faces(label(order.size()));
    labelList own(faces.size()), nei(nInternal);
    forAll(faces, f)
    {
        faces[f].setSize(order[f]->v.size());
        forAll(faces[f], i) faces[f][i] = order[f]->v[i];
        own[f] = order[f]->own;
        if( f < nInternal ) nei[f] = order[f]->nei;
    }
    mkDir(directory);
    writeList(directory, "points", "vectorField", points);
    writeList(directory, "faces", "faceList", faces);
    writeList(directory, "owner", "labelList", own);
    writeList(directory, "neighbour", "labelList", nei);
    OFstream boundary(directory/"boundary");
    boundary << "FoamFile { version 2.0; format ascii; class polyBoundaryMesh; object boundary; }\n2\n(\n";
    const char* name[2] = {"bottom", "rest"};
    for( label p = 0; p < 2; ++p )
        boundary << name[p] << " { type wall; nFaces " << start[p + 1] - start[p] << "; startFace " << start[p] << "; }\n";
    boundary << ")\n";
}

//- squashed faces, edges without length, cells that are not closed, faces past the limits of checkMesh, faces that point the wrong
//- way (squashed ones among them: where these point is rounding error); faults of the boundary (edges that are not between two
//- faces, rings of faces at a point but one); the volume
struct Look { label flat = 0, shortEdges = 0, open = 0, bad = 0, inverted = 0, faults = 0, faces = 0; scalar volume = 0; };

Look look(const polyMeshGen& mesh)
{
    Look l;
    const pointField& pts = mesh.points();
    const labelList& own = mesh.owner();
    const vectorField& centres = mesh.addressingData().cellCentres();
    l.faces = mesh.faces().size();
    forAll(mesh.faces(), f)
    {
        const face& g = mesh.faces()[f];
        if( flatFaces::squashed(pts, g) ) ++l.flat;
        const bool inner = f < mesh.nInternalFaces();
        localRepair::Quality q;
        localRepair::checkPiece(g, pts, centres[own[f]], inner ? centres[mesh.neighbour()[f]] : point(vector::zero), inner, q);
        if( q.skew > 3.8 || q.angle > 89 ) ++l.bad;
        if( q.invalid ) ++l.inverted;
        forAll(g, i) if( mag(pts[g[i]] - pts[g[(i + 1) % g.size()]]) < 1e-12 ) ++l.shortEdges;
    }
    forAll(mesh.cells(), c)
    {
        std::map<std::pair<label, label>, std::pair<label, label>> used;       // (how often, each way)
        for( const label f : mesh.cells()[c] )
        {
            const face& g = mesh.faces()[f];
            const bool out = own[f] == c;
            forAll(g, i)
            {
                const label a = g[i], b = g[(i + 1) % g.size()];
                auto& u = used[std::make_pair(min(a, b), max(a, b))];
                ++u.first;
                u.second += (a < b) == out ? 1 : -1;
            }
            // (planar faces: the triangles from the first point)
            for( label i = 1; i + 1 < g.size(); ++i )
                l.volume += (out ? 1 : -1)*(pts[g[0]] & (pts[g[i]] ^ pts[g[i + 1]]))/6;
        }
        for( const auto& u : used ) if( u.second.first != 2 || u.second.second ) { ++l.open; break; }
    }
    std::map<std::pair<label, label>, Loop> edges;
    std::map<label, std::map<label, label>> up;                                 // (the ring of each face at a point)
    const auto root = [](std::map<label, label>& of, label f) { while( of[f] != f ) f = of[f]; return f; };
    for( label f = mesh.nInternalFaces(); f < mesh.faces().size(); ++f )
    {
        const face& g = mesh.faces()[f];
        forAll(g, i)
        {
            const label a = g[i], b = g[(i + 1) % g.size()];
            edges[std::make_pair(min(a, b), max(a, b))].push_back(f);
            up[a][f] = f;
        }
    }
    for( const auto& e : edges )
    {
        if( e.second.size() != 2 ) ++l.faults;
        for( const label v : {e.first.first, e.first.second} )
            for( const label f : e.second ) up[v][root(up[v], f)] = root(up[v], e.second.front());
    }
    for( auto& v : up )
    {
        label rings = 0;
        for( const auto& f : v.second ) if( f.first == f.second ) ++rings;
        l.faults += rings - 1;
    }
    return l;
}

int main(int argc, char *argv[])
{
    argList::noParallel();
#   include "setRootCase.H"
#   include "createTime.H"
    const fileName directory = runTime.path()/runTime.constant()/"polyMesh";
    label nWrong = 0;
    // expected: how many of the faces are left out in the end
    const auto check = [&](const std::string& name, const Block& b, const label facesOut, const label mostChanged = labelMax, const label shortLeft = 0)
    {
        write(b, directory);
        polyMeshGen mesh(runTime);
        mesh.read();
        const Look was = look(mesh);
        std::vector<point> points;
        std::vector<face> faces;
        forAll(mesh.points(), i) points.push_back(mesh.points()[i]);
        forAll(mesh.faces(), f) faces.push_back(mesh.faces()[f]);
        const label n = flatFaces::fold(mesh, name.c_str());
        const Look is = look(mesh);
        // (nothing to do: the same mesh, to the last bit)
        bool same = n || (label(points.size()) == mesh.points().size() && label(faces.size()) == mesh.faces().size());
        if( !n && same )
        {
            forAll(mesh.points(), i) same = same && points[i] == mesh.points()[i];
            forAll(mesh.faces(), f) same = same && faces[f] == mesh.faces()[f];
        }
        const bool good = !was.open && !is.open && !is.flat && (!n || !is.bad) && is.inverted <= was.inverted && !is.faults && (n || !facesOut) && n <= mostChanged && was.faces - is.faces == facesOut && same
            && mag(is.volume - was.volume) <= 1e-9*mag(was.volume) && (mostChanged == 0 || is.shortEdges <= shortLeft);
        Info<< (good ? "ok     " : "WRONG  ") << name.c_str() << ": squashed " << was.flat << " to " << is.flat << ", edges without length " << was.shortEdges
            << " to " << is.shortEdges << ", faces " << was.faces << " to " << is.faces << ", open cells " << was.open << " to " << is.open << ", bad faces " << was.bad << " to " << is.bad << ", inverted ones " << was.inverted << " to " << is.inverted
            << ", faults of the boundary " << was.faults
            << " to " << is.faults << ", volume "
            << was.volume << " to " << is.volume << ", changes " << n << endl;
        if( !good ) ++nWrong;
    };
    const auto p = [](const label i, const label j, const label k) { return Block::at(i, j, k); };
    const Loop inner = {p(2, 1, 1), p(2, 2, 1), p(2, 2, 2), p(2, 1, 2)}, wall = {p(1, 1, 0), p(2, 1, 0), p(2, 2, 0), p(1, 2, 0)};
    const Loop corner = {p(0, 0, 0), p(1, 0, 0), p(1, 1, 0), p(0, 1, 0)};

    check("a block without any", Block(), 0, 0);
    check("a thin layer", Block([](const label k) { return k ? 1e-5 + k - 1 : scalar(0); }), 0, 0);
    check("a layer of a hundred thousandth", Block([](const label k) { return k < 3 ? 1e-5*k : k - 2; }), 0, 0);
    // (the sides of its cells have less than a millionth of their length squared, but both their ends are edges)
    check("a layer of a ten millionth", Block([](const label k) { return k < 3 ? 1e-7*k : k - 2; }), 0, 0);
    {
        Block b;
        b.squash(b.find(inner), p(2, 1, 1), p(2, 2, 1), {0.4});
        check("three points on a line between two cells", b, 1);
        b.squash(b.find(wall), p(1, 1, 0), p(2, 1, 0), {0.4});
        check("and one on the wall", b, 2);
    }
    {
        Block b;
        b.squash(b.find(inner), p(2, 1, 1), p(2, 2, 1), {0.1, 0.35, 0.36, 0.9});
        check("six points on a line", b, 1);
    }
    {
        Block b;
        b.squash(b.find(corner), p(0, 0, 0), p(1, 0, 0), {0.3, 0.6});
        check("along the edge of two patches", b, 1);
    }
    {
        Block b;
        b.squash(b.find(inner), p(2, 1, 1), p(2, 2, 1), {1 - 1e-8});
        check("a needle", b, 1);
    }
    {
        // (between two flat cells. Closed from the far end first, what is left in the corner has an area again, and is a
        // sliver far more skewed than allowed: it has to be closed another way)
        Block b([](const label k) { return 0.1*k; });
        b.squash(b.find({p(1, 1, 1), p(2, 1, 1), p(2, 2, 1), p(1, 2, 1)}), p(1, 1, 1), p(2, 1, 1), {0.002, 0.004}, vector(0, 1e-7, 0));
        check("a sliver in the corner", b, 1);
    }
    {
        // (the two halves of its outline hold each other's area back: with the first point out of it, it is above the limit, and far
        // more skewed than allowed. It has to go on to the end)
        Block b;
        b.squash(b.find(inner), p(2, 1, 1), p(2, 2, 1), {0.35, 0.95});
        b.P[b.P.size() - 2].x() -= 3e-6;
        b.P[b.P.size() - 1].x() += 4.4e-6;
        check("two halves on both sides of the line", b, 1);
    }
    {
        // (a face inside ends at the wall with points on its edge that the faces of the wall have not: beside it a squashed face on
        // each side. Neither can go without the other)
        Block b;
        const label f = b.find({p(2, 1, 0), p(2, 2, 0), p(2, 2, 1), p(2, 1, 1)});
        b.squash(f, p(2, 1, 0), p(2, 2, 0), {0.4, 0.6});
        const Face flat = b.F.back();
        b.F.back() = Face{flat.v, flat.own, -1, 0};
        b.F.push_back(Face{Loop(flat.v.rbegin(), flat.v.rend()), flat.nei, -1, 0});
        check("two on one line at the wall", b, 2);
    }
    {
        // (a cell of two tetrahedra with nothing but a line between them, twice in the outline of its top. The points at that waist
        // cannot be made one: the squashed face there becomes part of the one beside it)
        const std::vector<point> x = {point(-0.1, 0, 0), point(-0.1, 0, 0), point(0.1, 0, 0), point(0.1, 0, 0), point(1, -1, 0), point(1, 1, 0),
            point(0.6, 0, -1), point(-1, 1, 0), point(-1, -1, 0), point(-0.6, 0, -1)};
        std::vector<Face> f;
        for( const Loop& v : {Loop{0, 2, 4, 5, 3, 1, 7, 8}, Loop{2, 0, 1, 3}, Loop{4, 2, 3, 6}, Loop{3, 5, 6}, Loop{5, 4, 6}, Loop{7, 1, 0, 9}, Loop{0, 8, 9},
            Loop{8, 7, 9}} ) f.push_back(Face{v, 0, -1, 0});
        check("a waist without width", Block(x, f), 1, labelMax, 2);
    }
    {
        // (the first cell lies at the wall on both sides of a line, and another comes down to the wall on that line: the squashed
        // face between them on the wall cannot go. It gets a width. Then the same with less and less room beside the line: the
        // point that moves must not come down on the other side of a narrow wall face)
        std::vector<point> x = {point(0, 1, -0.02), point(0, -1, -0.02), point(-0.03, -1.31, 0), point(0, -0.5, 0), point(0, 0.5, 0), point(-0.28, 1.19, 0.22),
            point(0.5, -1, 0), point(1, -1, 0), point(1.05, -1, 1.08), point(0.66, -0.98, 0.92), point(1.1, -0.01, 1.14), point(0.35, 0.25, 0.92),
            point(0.93, 0.5, 0.86), point(0, 0, 0), point(1.05, 0.66, 1.08), point(1.32, 1, 0), point(0.5, 1, 0), point(1, 0, 0), point(-2, 1, 0),
            point(-2, -1, 0), point(-1.8, -1.02, 1.08), point(-1.6, 0.97, 0.82), point(-0.6, -0.1, 2.3)};
        std::vector<Face> f = {Face{{0, 1, 2, 3, 4, 5}, 0, 1, -1}, Face{{2, 9, 11, 12, 5, 4, 13, 3}, 0, 2, -1}, Face{{20, 2, 3, 4, 5, 21}, 1, 2, -1}};
        for( const Loop& v : {Loop{1, 0, 16, 4, 3, 6}, Loop{6, 3, 13, 4, 16, 15, 17, 7}} ) f.push_back(Face{v, 0, -1, 0});
        for( const Loop& v : {Loop{2, 1, 6, 7, 8, 9}, Loop{9, 8, 10, 11}, Loop{11, 10, 14, 12}, Loop{5, 12, 14, 15, 16, 0}, Loop{15, 14, 10, 17}, Loop{10, 8, 7, 17}} )
            f.push_back(Face{v, 0, -1, 1});
        f.push_back(Face{{19, 18, 0, 1}, 1, -1, 0});
        for( const Loop& v : {Loop{18, 19, 20, 21}, Loop{20, 19, 1, 2}, Loop{18, 21, 5, 0}} ) f.push_back(Face{v, 1, -1, 1});
        f.push_back(Face{{4, 13, 3}, 2, -1, 0});
        for( const Loop& v : {Loop{20, 2}, Loop{21, 20}, Loop{5, 21}, Loop{12, 5}, Loop{11, 12}, Loop{9, 11}, Loop{2, 9}} ) f.push_back(Face{{v[0], v[1], 22}, 2, -1, 1});
        check("a cell at the wall on both sides of a line", Block(x, f), 0);
        for( const scalar width : {0.005, 0.002} )
        {
            std::vector<point> y(x);
            for( const label v : {6, 7, 15, 16, 17} ) y[v].x() *= width;
            check("a cell at the wall on both sides of a line, room " + std::to_string(width), Block(y, f), 0);
        }
    }
    {
        // (the first cell is the end of a wedge under the lid, a tetrahedron with two of its sides in one face. Its face on the side wall
        // has two points in one place, and without that it would have three faces only: one of the others is divided round its centre)
        const std::vector<point> x = {point(0, 0, 0), point(0, 0, 0), point(0, 1, 0), point(0.9, 0.15, 0), point(0.35, 0.3, -0.1), point(0, -2, 0),
            point(3, -2, 0), point(3, 0, 0), point(3, 2.5, 0), point(0, 2.5, 0), point(0, -2, -3), point(3, -2, -3), point(3, 0, -3), point(3, 2.5, -3),
            point(0, 2.5, -3), point(0, 0, -3)};
        std::vector<Face> f = {Face{{1, 2, 3, 4}, 0, 2, -1}, Face{{1, 4, 3, 0}, 0, 2, -1}, Face{{7, 12, 15, 1, 0}, 1, 2, -1}};
        f.push_back(Face{{1, 0, 2}, 0, -1, 0});
        f.push_back(Face{{0, 3, 2}, 0, -1, 1});
        f.push_back(Face{{5, 0, 1, 15, 10}, 1, -1, 0});
        for( const Loop& v : {Loop{5, 6, 7, 0}, Loop{10, 15, 12, 11}, Loop{6, 11, 12, 7}, Loop{5, 10, 11, 6}} ) f.push_back(Face{v, 1, -1, 1});
        f.push_back(Face{{1, 2, 9, 14, 15}, 2, -1, 0});
        for( const Loop& v : {Loop{0, 7, 8, 9, 2, 3}, Loop{15, 14, 13, 12}, Loop{7, 12, 13, 8}, Loop{9, 8, 13, 14}} ) f.push_back(Face{v, 2, -1, 1});
        check("a cell of four faces", Block(x, f), -2, labelMax, 4);
    }
    {
        // (its three pairs of points become one each)
        Block b;
        const label x = p(4, 3, 0), y = p(3, 3, 0), z = p(3, 4, 0), beside = p(4, 4, 0);
        b.strip({x, y, z}, b.find({y, x, beside, z}), {{b.find({x, beside, p(4, 4, 1), p(4, 3, 1)}), 0, beside}, {b.find({z, beside, p(4, 4, 1), p(3, 4, 1)}), 2, beside}});
        check("a strip without width round a corner", b, 1);
    }
    {
        // (the ends of an edge up from the bottom in one place: the cells round it turn into wedges)
        Block b;
        b.P[p(0, 0, 1)] = b.P[p(0, 0, 0)];
        check("a corner without height", b, 0);
    }
    {
        // (a layer that ends without height at the side: its faces there have no area)
        Block b;
        for( label j = 0; j <= Block::n; ++j ) b.P[p(0, j, 1)] = b.P[p(0, j, 0)];
        check("a row without height", b, Block::n);
    }
    {
        Block b;
        for( label j = 0; j <= Block::n; ++j )
            for( label k = 1; k < 3; ++k ) b.P[p(0, j, k)] = b.P[p(0, j, 0)];
        check("two rows without height", b, 2*Block::n);
    }
    {
        // (one column of it is left, of a height that is next to nothing. It goes in one: with two of its points alone made one,
        // the cells stacked there would lean against each other by up to a right angle)
        Block b([](const label k) { return k < 4 ? 3e-6*k : k - 3; });
        for( label j = 0; j <= Block::n; ++j ) for( label k = 1; k < 4; ++k ) b.P[p(2, j, k)].z() *= j == 2 ? 0.03 : 0;
        check("a layer that runs out along a line but for one column", b, 12);
    }
    {
        Block b;
        b.slit(1);
        check("two holes that touch along an edge", b, 1);
    }
    {
        // (the points at both ends have cells all round: no point there can be made two, but one side can get one in the middle)
        Block b;
        b.slit(1, 0);
        check("two holes that touch along an edge without a point on it", b, 1);
    }
    {
        Block b;
        for( label k = Block::n; k--; ) b.slit(k);
        check("two channels that touch along a line", b, Block::n);
    }
    rmDir(directory);
    Info<< (nWrong ? "FAILED" : "passed") << endl;
    return nWrong ? 1 : 0;
}
