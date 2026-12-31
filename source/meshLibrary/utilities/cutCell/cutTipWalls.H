/*---------------------------------------------------------------------------*\
  Tessera: a cartesian mesher for OpenFOAM, based on cfMesh
  Copyright (C) 2026 Mitchell Stolk
  SPDX-License-Identifier: GPL-3.0-or-later
  This file is part of Tessera, free software under the GNU General Public
  License version 3 or (at your option) any later version: see COPYING.
\*---------------------------------------------------------------------------*/

// A foot of an offset column can stand on the side of a wing while
// the rest of its face lies on the end. All the vertices pass a wall
// check, but the interior of the polygon cuts across the solid.
// Included by cutCellMesher.C, after cutCellWriteMesh.H.
label cutCellMesher::splitTipWalls
(
    polyMeshGen& mesh, const std::vector<taperTip>& tips, const wallDistanceTest& onWall
)
{
    if( tips.empty() || !onWall || Pstream::parRun() ) return 0;
    DynList<label> subsets;
    mesh.cellSubsetIndices(subsets);
    if( subsets.size() || mesh.hasExtraBoundaryEntries() ) return 0;
    const auto& patches = mesh.boundaries();
    const auto& faces = mesh.faces();
    const auto& cells = mesh.cells();
    const auto& own = mesh.owner();
    const auto& nei = mesh.neighbour();
    const label nInt = mesh.nInternalFaces();
    const std::vector<point> P(mesh.points().begin(), mesh.points().end());

    // Only materialise the affected cells and their neighbours until
    // there is a change to write. Original face and cell labels stay
    // valid through all the trials. No point is moved or added.
    struct piece { poly q; label owner, neighbour, patch; };
    std::map<label, piece> local;
    std::map<label, std::vector<label>> incident;
    auto get = [&](label f) -> piece&
    {
        auto it = local.find(f);
        if( it != local.end() ) return it->second;
        const face& q = faces[f];
        return local.emplace(f, piece{poly(q.begin(), q.end()), own[f], f < nInt ? nei[f] : -1,
                                       f < nInt ? -1 : mesh.faceIsInPatch(f)}).first->second;
    };
    auto ring = [&](label c) -> std::vector<label>&
    {
        auto it = incident.find(c);
        if( it != incident.end() ) return it->second;
        return incident.emplace(c, std::vector<label>(cells[c].begin(), cells[c].end())).first->second;
    };
    auto centre = [&](label c, scalar& volume)
    {
        const auto& fs = ring(c);
        point est = Zero;
        std::vector<point> fc(fs.size());
        std::vector<vector> area(fs.size());
        for( size_t i = 0; i < fs.size(); ++i )
        {
            const auto& p = get(fs[i]);
            polyGeometry(p.q, P, area[i], fc[i]);
            if( p.owner != c ) area[i] = -area[i];
            est += fc[i];
        }
        est /= scalar(fs.size());
        point sum = Zero;
        volume = 0;
        for( size_t i = 0; i < fs.size(); ++i )
        {
            const scalar v = (area[i] & (fc[i] - est))/3;
            volume += v;
            sum += v*(0.75*fc[i] + 0.25*est);
        }
        return volume > VSMALL ? point(sum/volume) : est;
    };
    // Re-evaluate every face incident to a changed cell, including the
    // other side of a divided internal face, using the new cell centres.
    const scalar cos70 = std::cos(70*M_PI/180);
    auto sound = [&](const std::set<label>& changed, const label child, const scalar original)
    {
        std::set<label> fs;
        std::map<label, point> cc;
        for( const label c : changed )
        {
            scalar vol;
            cc[c] = centre(c, vol);
            if( !(vol > VSMALL) || (c == child && vol < 0.01*original) ) return false;
            for( const label f : ring(c) ) fs.insert(f);
        }
        for( const label f : fs )
        {
            const piece& p = get(f);
            for( const label c : {p.owner, p.neighbour} )
                if( c >= 0 && !cc.count(c) ) { scalar v; cc[c] = centre(c, v); }
            point fc; vector a;
            polyGeometry(p.q, P, a, fc);
            const vector dx = fc - cc[p.owner];
            if( !(mag(a) > VSMALL && (a & dx) > 0) ) return false;
            vector d = a*((a & dx)/magSqr(a));
            if( p.neighbour >= 0 )
            {
                if( (a & (cc[p.neighbour] - fc)) <= 0 ) return false;
                d = cc[p.neighbour] - cc[p.owner];
                if( (a & d) < cos70*mag(a)*mag(d) ) return false;
            }
            const vector s = dx - d*((a & dx)/(a & d));
            scalar width = (p.neighbour < 0 ? 0.4 : 0.2)*mag(d);
            for( const label v : p.q ) width = max(width, mag((P[v] - fc) & s)/(mag(s) + VSMALL));
            if( !(mag(s) <= 3.5*width) ) return false;
        }
        return true;
    };

    label next = faces.size(), count = cells.size(), split = 0, skipped = 0;
    auto divide = [&](const label f, const label k, const label side)
    {
        piece& wall = get(f);
        const poly before = wall.q;
        const label cellI = wall.owner;
        const label a = before[(k + before.size() - 1) % before.size()];
        const label b = before[k], c = before[(k + 1) % before.size()];
        const poly tri{a, b, c};
        const label first = next;
        auto append = [&](poly q, label owner, label neighbour, label patch)
        {
            if( neighbour >= 0 && owner > neighbour )
            {
                std::swap(owner, neighbour); std::reverse(q.begin(), q.end());
            }
            ring(owner).push_back(next);
            if( neighbour >= 0 ) ring(neighbour).push_back(next);
            local.emplace(next++, piece{std::move(q), owner, neighbour, patch});
        };
        auto undo = [&]()
        {
            while( next > first )
            {
                const auto& p = get(--next);
                ring(p.owner).pop_back();
                if( p.neighbour >= 0 ) ring(p.neighbour).pop_back();
                local.erase(next);
            }
        };
        scalar volume;
        centre(cellI, volume);
        wall.q.erase(wall.q.begin() + k);
        append(tri, cellI, -1, side);
        if( sound({cellI}, -1, volume) ) return true;
        undo();
        wall.q = before;

        // The centre of the cell wrapping round AC can lie behind ABC.
        // At a simple vertex the two internal faces beside AB and BC
        // meet on BD. Cut off ABCD, splitting both internal faces in
        // place for their neighbours. ACD closes the old cell.
        label ab = -1, bc = -1, d = -1, n = 0;
        for( const label g : ring(cellI) )
        {
            if( g == f ) continue;
            const piece& p = get(g);
            const auto& q = p.q;
            const auto it = std::find(q.begin(), q.end(), b);
            if( it == q.end() ) continue;
            if( p.neighbour < 0 || q.size() < 4 ) return false;
            const size_t i = it - q.begin();
            label u = q[(i + q.size() - 1) % q.size()], v = q[(i + 1) % q.size()];
            if( p.owner != cellI ) std::swap(u, v);
            if( v == a ) ab = g;
            else if( u == c ) { bc = g; u = v; }
            else return false;
            if( d >= 0 && d != u ) return false;
            d = u; ++n;
        }
        if( n != 2 || ab < 0 || bc < 0 || d == a || d == c ) return false;
        piece& left = get(ab); piece& right = get(bc);
        const label l = left.owner == cellI ? left.neighbour : left.owner;
        const label r = right.owner == cellI ? right.neighbour : right.owner;
        const poly L = left.q, R = right.q;
        left.q.erase(std::find(left.q.begin(), left.q.end(), b));
        right.q.erase(std::find(right.q.begin(), right.q.end(), b));
        wall.q.erase(wall.q.begin() + k);
        incident[count].clear();
        append(tri, count, -1, side);
        append({a, d, b}, count, l, -1);
        append({b, d, c}, count, r, -1);
        append({c, d, a}, count, cellI, -1);
        if( sound({cellI, l, r, count}, count, volume) ) { ++count; return true; }
        undo();
        left.q = L; right.q = R; wall.q = before;
        return false;
    };

    std::set<label> done;
    for( const auto& tip : tips )
    {
        if( tip.end < 0 || tip.end >= patches.size() ) continue;
        const auto& patch = patches[tip.end];
        for( label f = patch.patchStart(); f < patch.patchStart() + patch.patchSize(); ++f )
        {
            const face& q = faces[f];
            if( q.size() < 4 || mag(P[q[0]] - tip.x) > tip.reach || done.count(f) ) continue;
            label k = -1;
            forAll(q, i)
            {
                if( mag((P[q[i]] - tip.x) & tip.normal) <= tip.tol ) continue;
                if( k >= 0 ) { k = -1; break; }
                k = i;
            }
            if( k < 0 || ((P[q[k]] - tip.x) & tip.normal) >= 0 ) continue;
            const label a = q[(k + q.size() - 1) % q.size()], b = q[k], c = q.nextLabel(k);
            if( !onWall(P[a], tip.end, tip.tol) || !onWall(P[c], tip.end, tip.tol) ) continue;
            for( const label side : {tip.side1, tip.side2} )
            {
                if( !onWall(P[b], side, tip.tol) || !onWall(P[a], side, tip.tol)
                 || !onWall(P[c], side, tip.tol) ) continue;
                done.insert(f);
                if( divide(f, k, side) ) ++split;
                else ++skipped;
                break;
            }
        }
    }
    if( !split ) return 0;

    std::vector<poly> nf(next);
    std::vector<label> owner(next), neighbour(next, -1), patch(next, -1);
    std::vector<char> boundary(next, 0);
    wordList names(patches.size());
    forAll(patches, p)
    {
        names[p] = patches[p].patchName();
        std::fill_n(patch.begin() + patches[p].patchStart(), patches[p].patchSize(), p);
    }
    for( label f = 0; f < next; ++f )
    {
        const auto it = local.find(f);
        if( it == local.end() )
        {
            nf[f].assign(faces[f].begin(), faces[f].end());
            owner[f] = own[f];
            if( f < nInt ) neighbour[f] = nei[f];
        }
        else
        {
            nf[f].swap(it->second.q);
            owner[f] = it->second.owner;
            neighbour[f] = it->second.neighbour;
            patch[f] = it->second.patch;
        }
        boundary[f] = neighbour[f] < 0;
    }
    const label children = count - cells.size();
    label np, ni, nb;
    if( !writeMesh(mesh, P, nf, owner, neighbour, boundary, patch, count, names, np, ni, nb, true) ) return 0;
    Info<< "Offset layers: divided " << split << " wall faces on physical tip rims, "
        << children << " corner tetrahedra, " << skipped << " faces kept for cell quality" << endl;
    return split;
}
