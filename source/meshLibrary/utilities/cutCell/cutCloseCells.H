/*---------------------------------------------------------------------------*\
  Tessera: a cartesian mesher for OpenFOAM, based on cfMesh
  Copyright (C) 2026 Mitchell Stolk
  SPDX-License-Identifier: GPL-3.0-or-later
  This file is part of Tessera, free software under the GNU General Public
  License version 3 or (at your option) any later version: see COPYING.
\*---------------------------------------------------------------------------*/

/*---------------------------------------------------------------------------*\
    Stage 3d of cutCellMesher::cut(): every cell closed by its cut faces and split
    into its connected pieces, empty pieces dropped, and the mesh rebuilt as faces
    with owner and neighbour.

    Included by cutCellMesher.C (at namespace level). Reads the grid and the
    clipped faces; the cut faces are split by cutLineData::splitJunction (which
    adds points); fills the new mesh's faces and cells in cutMeshData.
\*---------------------------------------------------------------------------*/

void cutCellMesher::cutCloseCells(const gridData& grid, cutMeshData& cutMesh, cutLineData& cutLines)
{
    // reads
    const faceListPMG& faces = grid.faces;
    const cellListPMG& cells = grid.cells;
    const labelList& own = grid.own;
    const label nFaces = grid.nFaces;
    const label nCells = grid.nCells;
    const std::vector<point>& P = cutMesh.P;
    const std::vector<poly>& clipped = cutMesh.clipped;
    const std::map<label, poly>& clipped2 = cutMesh.clipped2;
    // fills: the new mesh
    label& nNewCells = cutMesh.nNewCells;
    std::vector<scalar>& refVol = cutMesh.refVol;
    std::vector<poly>& nf = cutMesh.nf;
    std::vector<label>& nfOwn = cutMesh.nfOwn;
    std::vector<label>& nfNei = cutMesh.nfNei;
    std::vector<char>& nfBoundary = cutMesh.nfBoundary;
    label& nDropped = cutMesh.nDropped;
    label& nPinched = cutMesh.nPinched;
    label& nSplit = cutMesh.nSplit;
    label& nCut = cutMesh.nCut;


    // ---- close every cell; split it into connected pieces
    // piece = (cell, list of (face, reversed?) and cut loops)
    struct piece
    {
        label cell;
        std::vector<std::pair<label, bool>> faces;  // original face, reversed for this cell
        std::vector<std::pair<label, bool>> faces2; // the same for the second parts of faces cut in two
        std::vector<poly> cuts;                      // cut faces, outward
        scalar volume;
    };
    std::vector<piece> pieces;
    std::vector<std::vector<label>> pieceOfCellFace(nCells);   // per cell: piece id per cell-face slot
    // the piece of the second part of a face cut in two, on its owner's
    // and its neighbour's side
    std::map<label, label> sideOwn2, sideNei2;
    const scalarField& cellVol = mesh_.addressingData().cellVolumes();

    for( label c = 0; c < nCells; ++c )
    {
        const cell& cf = cells[c];
        pieceOfCellFace[c].assign(cf.size(), -1);
        std::vector<poly> polys;
        std::vector<label> slotOf;          // polys index -> cell face slot (-1 cut)
        bool anyClip = false;
        forAll(cf, s)
        {
            const label fI = cf[s];
            if( clipped[fI].empty() ) { anyClip = true; continue; }
            if( label(clipped[fI].size()) != faces[fI].size() ) anyClip = true;
            else
            {
                const face& f = faces[fI];
                forAll(f, i) if( clipped[fI][i] != f[i] ) { anyClip = true; break; }
            }
            poly pf = clipped[fI];
            if( own[fI] != c ) std::reverse(pf.begin(), pf.end());
            polys.push_back(pf);
            slotOf.push_back(s);
            if( !clipped2.empty() )
            {
                const auto it2 = clipped2.find(fI);
                if( it2 != clipped2.end() )
                {
                    poly pf2 = it2->second;
                    if( own[fI] != c ) std::reverse(pf2.begin(), pf2.end());
                    polys.push_back(pf2);
                    slotOf.push_back(-2 - s);       // second part of slot s
                    anyClip = true;
                }
            }
        }
        if( polys.empty() ) continue;                 // fully outside
        if( !anyClip )
        {
            pieces.push_back({c, {}, {}, {}, cellVol[c]});
            forAll(cf, s) { pieces.back().faces.push_back({cf[s], own[cf[s]] != c}); pieceOfCellFace[c][s] = pieces.size() - 1; }
            continue;
        }
        ++nCut;
        // open edges: directed edges whose reverse is missing
        std::map<std::pair<label, label>, label> dir;
        for( const poly& pf : polys )
            for( size_t i = 0; i < pf.size(); ++i )
                ++dir[{pf[i], pf[(i + 1) % pf.size()]}];
        std::map<label, std::vector<label>> next;     // cut loop: reversed open edges
        bool pinched = false;
        for( const auto& kv : dir )
        {
            const label u = kv.first.first, v = kv.first.second;
            if( kv.second > 1 ) { pinched = true; break; }
            if( !dir.count({v, u}) ) next[v].push_back(u);
        }
        std::vector<poly> loops;
        if( !pinched )
        {
            for( const auto& kv : next ) if( kv.second.size() != 1 ) { pinched = true; break; }
        }
        if( !pinched )
        {
            std::map<label, char> used;
            for( const auto& kv : next )
            {
                if( used[kv.first] ) continue;
                poly loop;
                label v = kv.first;
                while( !used[v] )
                {
                    used[v] = 1;
                    loop.push_back(v);
                    const auto it = next.find(v);
                    if( it == next.end() ) { pinched = true; break; }
                    v = it->second[0];
                }
                if( pinched ) break;
                if( v != kv.first || loop.size() < 3 ) { pinched = true; break; }
                loops.push_back(loop);
            }
        }
        if( pinched ) { ++nPinched; continue; }
        // connected pieces (polys and loops linked by shared edges)
        const label nP = polys.size(), nL = loops.size();
        std::vector<label> comp(nP + nL);
        std::iota(comp.begin(), comp.end(), 0);
        std::function<label(label)> findC = [&](label x) { while( comp[x] != x ) x = comp[x] = comp[comp[x]]; return x; };
        std::unordered_map<unsigned long long, label> firstUse;
        auto link = [&](const poly& pf, const label id)
        {
            for( size_t i = 0; i < pf.size(); ++i )
            {
                const unsigned long long k = edgeKey(pf[i], pf[(i + 1) % pf.size()]);
                const auto it = firstUse.find(k);
                if( it == firstUse.end() ) firstUse[k] = id;
                else comp[findC(id)] = findC(it->second);
            }
        };
        for( label i = 0; i < nP; ++i ) link(polys[i], i);
        for( label i = 0; i < nL; ++i ) link(loops[i], nP + i);
        std::map<label, label> pieceOfRoot;
        for( label i = 0; i < nP + nL; ++i )
        {
            const label r = findC(i);
            if( !pieceOfRoot.count(r) )
            {
                pieceOfRoot[r] = pieces.size();
                pieces.push_back({c, {}, {}, {}, 0});
            }
            piece& pc = pieces[pieceOfRoot[r]];
            if( i < nP )
            {
                const label s = slotOf[i];
                if( s < 0 )
                {
                    const label fI = cf[-2 - s];
                    pc.faces2.push_back({fI, own[fI] != c});
                    (own[fI] == c ? sideOwn2 : sideNei2)[fI] = pieceOfRoot[r];
                    continue;
                }
                pc.faces.push_back({cf[s], own[cf[s]] != c});
                pieceOfCellFace[c][s] = pieceOfRoot[r];
            }
            else for( const poly& q : cutLines.splitJunction(loops[i - nP], c) ) pc.cuts.push_back(q);
        }
        if( pieceOfRoot.size() > 1 ) ++nSplit;
        // volumes
        for( const auto& kv : pieceOfRoot )
        {
            piece& pc = pieces[kv.second];
            scalar V = 0;
            auto addPoly = [&](const poly& pf)
            {
                vector a; point ctr;
                polyGeometry(pf, P, a, ctr);
                V += (a & ctr)/3.0;
            };
            for( const auto& fr : pc.faces )
            {
                poly pf = clipped[fr.first];
                if( fr.second ) std::reverse(pf.begin(), pf.end());
                addPoly(pf);
            }
            for( const auto& fr : pc.faces2 )
            {
                poly pf = clipped2.at(fr.first);
                if( fr.second ) std::reverse(pf.begin(), pf.end());
                addPoly(pf);
            }
            for( const poly& l : pc.cuts ) addPoly(l);
            pc.volume = V;
        }
    }

    // ---- drop empty pieces (small ones are handled by the repair below)
    const label nPieces = pieces.size();
    std::vector<char> alive(nPieces, 1);
    for( label i = 0; i < nPieces; ++i )
        if( pieces[i].volume <= 1e-12*max(cellVol[pieces[i].cell], VSMALL) ) { alive[i] = 0; ++nDropped; }
    // the two pieces on either side of every clipped face
    std::vector<label> sideOwn(nFaces, -1), sideNei(nFaces, -1);
    for( label c = 0; c < nCells; ++c )
        forAll(cells[c], s)
        {
            const label pi = pieceOfCellFace[c][s];
            if( pi < 0 || !alive[pi] ) continue;
            const label fI = cells[c][s];
            (own[fI] == c ? sideOwn[fI] : sideNei[fI]) = pi;
        }

    // ---- rebuild the mesh
    std::vector<label> newCell(nPieces, -1);
    for( label i = 0; i < nPieces; ++i )
        if( alive[i] ) newCell[i] = nNewCells++;
    auto cellOfPiece = [&](const label pi) { return (pi < 0 || !alive[pi]) ? label(-1) : newCell[pi]; };
    // the volume of the grid cell each new cell was cut from
    refVol.assign(nNewCells, 0);
    for( label i = 0; i < nPieces; ++i )
        if( alive[i] ) refVol[newCell[i]] = cellVol[pieces[i].cell];

    // (the new faces: nf, nfOwn, nfNei, nfBoundary)
    // what is left of a grid face (pf, stored pointing out of the owner's
    // side) between the new cells a (the owner's side) and b
    auto addGridFace = [&](poly pf, const label a, const label b)
    {
        if( a < 0 && b < 0 ) return;
        if( a == b ) return;                           // inside a merged cell
        if( a >= 0 && b >= 0 )
        {
            if( a < b ) { nf.push_back(pf); nfOwn.push_back(a); nfNei.push_back(b); }
            else { std::reverse(pf.begin(), pf.end()); nf.push_back(pf); nfOwn.push_back(b); nfNei.push_back(a); }
            nfBoundary.push_back(0);
        }
        else
        {
            if( a < 0 ) std::reverse(pf.begin(), pf.end());
            nf.push_back(pf); nfOwn.push_back(a >= 0 ? a : b); nfNei.push_back(-1);
            nfBoundary.push_back(1);
        }
    };
    for( label fI = 0; fI < nFaces; ++fI )
    {
        if( clipped[fI].empty() ) continue;
        addGridFace(clipped[fI], cellOfPiece(sideOwn[fI]), cellOfPiece(sideNei[fI]));
    }
    for( const auto& kv : clipped2 )
    {
        const auto io = sideOwn2.find(kv.first), in = sideNei2.find(kv.first);
        addGridFace
        (
            kv.second,
            cellOfPiece(io == sideOwn2.end() ? label(-1) : io->second),
            cellOfPiece(in == sideNei2.end() ? label(-1) : in->second)
        );
    }
    for( label i = 0; i < nPieces; ++i )
    {
        const label c = cellOfPiece(i);
        if( c < 0 ) continue;
        for( const poly& l : pieces[i].cuts )
        {
            nf.push_back(l); nfOwn.push_back(c); nfNei.push_back(-1); nfBoundary.push_back(1);
        }
    }
}
