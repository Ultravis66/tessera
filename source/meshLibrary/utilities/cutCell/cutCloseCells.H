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
    // (a cell that is not cut is one piece; those of a cut cell, with what bounds them:)
    struct piece
    {
        std::vector<std::pair<label, bool>> faces;  // original face, reversed for this cell
        std::vector<std::pair<label, bool>> faces2; // the same for the second parts of faces cut in two
        std::vector<poly> cuts;                      // cut faces, outward
    };
    // the piece of the second part of a face cut in two, on its owner's
    // and its neighbour's side
    std::map<label, label> sideOwn2, sideNei2;
    sectionTimer sub_;
    sub_.next("  close: grid cell volumes");
    const scalarField& cellVol = mesh_.addressingData().cellVolumes();
    sub_.next("  close: cells");

    // Each cell is looked at on its own first, in parallel (only reads): is
    // it cut, its faces as clipped, its open loops and which of them hang
    // together. The pieces are numbered in the order of the cells and take
    // their faces, in parallel again; the cut faces that are split (which
    // adds points and numbers them) are split in the order of the cells, one
    // after the other; and last the volumes of the pieces of cut cells, each
    // summed in its own fixed order, in parallel.
    // (pieceEnd: per cell the number of its pieces, then the piece after its last)
    rawList<char> whole(nCells);            // not cut, in the fluid
    rawList<label> pieceEnd(nCells);
    std::vector<label> cutCells;
    gatherInOrder<label>(nCells, cutCells, [&](const label c, std::vector<label>& mine)
    {
        const cell& cf = cells[c];
        bool anyClip = false, anyFace = false;
        forAll(cf, s)
        {
            const label fI = cf[s];
            if( clipped[fI].empty() ) { anyClip = true; continue; }
            anyFace = true;
            if( anyClip ) continue;
            if( label(clipped[fI].size()) != faces[fI].size() ) anyClip = true;
            else
            {
                const face& f = faces[fI];
                forAll(f, i) if( clipped[fI][i] != f[i] ) { anyClip = true; break; }
            }
            if( !clipped2.empty() && clipped2.count(fI) ) anyClip = true;
        }
        whole[c] = anyFace && !anyClip;
        pieceEnd[c] = whole[c];
        if( anyFace && anyClip ) mine.push_back(c);
    });
    struct cellWork
    {
        std::vector<poly> polys;
        std::vector<label> slotOf;          // polys index -> cell face slot (-1 cut)
        std::vector<poly> loops;
        std::vector<label> part;            // per poly, then per loop: which piece of the cell it belongs to
        label nParts = 0;                   // (0: pinched)
    };
    const label nCutCells = cutCells.size();
    std::vector<cellWork> work(nCutCells);
    # ifdef USE_OMP
    # pragma omp parallel for num_threads(threadBudget::requested()) schedule(dynamic, 64)
    # endif
    for( label k = 0; k < nCutCells; ++k )
    {
        const label c = cutCells[k];
        const cell& cf = cells[c];
        cellWork& w = work[k];
        std::vector<poly>& polys = w.polys;
        std::vector<label>& slotOf = w.slotOf;
        forAll(cf, s)
        {
            const label fI = cf[s];
            if( clipped[fI].empty() ) continue;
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
                }
            }
        }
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
        std::vector<poly>& loops = w.loops;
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
        if( pinched )
        {
            std::vector<poly>().swap(w.polys);
            std::vector<label>().swap(w.slotOf);
            std::vector<poly>().swap(w.loops);
            continue;
        }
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
        // (numbered in the order in which their first poly or loop comes)
        w.part.assign(nP + nL, -1);
        std::vector<label> partOfRoot(nP + nL, -1);
        for( label i = 0; i < nP + nL; ++i )
        {
            label& part = partOfRoot[findC(i)];
            if( part < 0 ) part = w.nParts++;
            w.part[i] = part;
        }
        pieceEnd[c] = w.nParts;
        // (the faces themselves are not needed again)
        std::vector<poly>().swap(w.polys);
    }

    sub_.next("  close: pieces in order");
    const label nPieces = runningSums(pieceEnd, 0, nCells);
    std::vector<label> firstCut(nCutCells + 1, 0);              // per cut cell: the first of its pieces in cutPieces
    for( label k = 0; k < nCutCells; ++k )
    {
        firstCut[k + 1] = firstCut[k] + work[k].nParts;
        if( !work[k].nParts ) ++nPinched;
        if( work[k].nParts > 1 ) ++nSplit;
    }
    nCut += nCutCells;
    std::vector<piece> cutPieces(firstCut[nCutCells]);
    rawList<label> pieceCell(nPieces);
    rawList<scalar> pieceVolume(nPieces);
    // the two pieces on either side of every clipped face
    rawList<label> sideOwn, sideNei;
    fillList(sideOwn, nFaces, label(-1));
    fillList(sideNei, nFaces, label(-1));
    # ifdef USE_OMP
    # pragma omp parallel for num_threads(listThreads(nCells)) schedule(static, 4096)
    # endif
    for( label c = 0; c < nCells; ++c )
    {
        if( !whole[c] ) continue;
        const label pi = pieceEnd[c] - 1;
        pieceCell[pi] = c;
        pieceVolume[pi] = cellVol[c];
        const cell& cf = cells[c];
        forAll(cf, s) (own[cf[s]] == c ? sideOwn : sideNei)[cf[s]] = pi;
    }
    std::vector<char> inOrder(nCutCells, 0);                    // cut cells with something for the loop below
    # ifdef USE_OMP
    # pragma omp parallel for num_threads(threadBudget::requested()) schedule(dynamic, 256)
    # endif
    for( label k = 0; k < nCutCells; ++k )
    {
        cellWork& w = work[k];
        if( !w.nParts ) continue;
        const label c = cutCells[k], first = pieceEnd[c] - w.nParts;
        const cell& cf = cells[c];
        for( label i = 0; i < w.nParts; ++i ) pieceCell[first + i] = c;
        const label nP = w.slotOf.size(), nL = w.loops.size();
        for( label i = 0; i < nP; ++i )
        {
            piece& pc = cutPieces[firstCut[k] + w.part[i]];
            const label s = w.slotOf[i];
            if( s < 0 )
            {
                const label fI = cf[-2 - s];
                pc.faces2.push_back({fI, own[fI] != c});
                inOrder[k] = 1;
                continue;
            }
            pc.faces.push_back({cf[s], own[cf[s]] != c});
            (own[cf[s]] == c ? sideOwn : sideNei)[cf[s]] = first + w.part[i];
        }
        bool splits = false;
        for( const poly& loop : w.loops ) if( cutLines.splitsAt(loop) ) { splits = true; break; }
        if( splits ) inOrder[k] = 1;
        else
        {
            for( label i = 0; i < nL; ++i ) cutPieces[firstCut[k] + w.part[nP + i]].cuts.push_back(std::move(w.loops[i]));
            w.loops.clear();
        }
        if( !inOrder[k] ) w = cellWork();                       // (freed)
    }
    for( label k = 0; k < nCutCells; ++k )
    {
        if( !inOrder[k] ) continue;
        const cellWork& w = work[k];
        const label c = cutCells[k], first = pieceEnd[c] - w.nParts, nP = w.slotOf.size();
        for( label i = 0; i < nP; ++i )
            if( w.slotOf[i] < 0 )
            {
                const label fI = cells[c][-2 - w.slotOf[i]];
                (own[fI] == c ? sideOwn2 : sideNei2)[fI] = first + w.part[i];
            }
        for( size_t i = 0; i < w.loops.size(); ++i )
            for( const poly& q : cutLines.splitJunction(w.loops[i], c) ) cutPieces[firstCut[k] + w.part[nP + i]].cuts.push_back(q);
    }
    std::vector<cellWork>().swap(work);

    sub_.next("  close: volumes");
    // volumes (the points of the cut faces are all there now and do not move)
    {
        # ifdef USE_OMP
        # pragma omp parallel for num_threads(threadBudget::requested()) schedule(dynamic, 64)
        # endif
        for( label k = 0; k < nCutCells; ++k )
        for( label i = firstCut[k]; i < firstCut[k + 1]; ++i )
        {
            const piece& pc = cutPieces[i];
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
            pieceVolume[pieceEnd[cutCells[k]] - (firstCut[k + 1] - i)] = V;
        }
    }
    sub_.next("  close: rebuild");
    // ---- drop empty pieces (small ones are handled by the repair below)
    rawList<label> newCell;
    nNewCells = numberInOrder(newCell, nPieces, [&](const label i)
    {
        return !(pieceVolume[i] <= 1e-12*max(cellVol[pieceCell[i]], VSMALL));
    });
    nDropped += nPieces - nNewCells;

    // ---- rebuild the mesh
    auto cellOfPiece = [&](const label pi) { return pi < 0 ? label(-1) : newCell[pi]; };
    // the volume of the grid cell each new cell was cut from
    makeRoom(refVol, nNewCells);
    refVol.assign(nNewCells, 0);
    # ifdef USE_OMP
    # pragma omp parallel for num_threads(listThreads(nPieces)) schedule(static)
    # endif
    for( label i = 0; i < nPieces; ++i )
        if( newCell[i] >= 0 ) refVol[newCell[i]] = cellVol[pieceCell[i]];

    // (the new faces: nf, nfOwn, nfNei, nfBoundary)
    // what is left of a grid face (pf, stored pointing out of the owner's
    // side) between the new cells a (the owner's side) and b, as face k
    // (none outside, nor inside a merged cell)
    auto isFace = [](const label a, const label b) { return a != b; };
    auto setFace = [&](const label k, const poly& pf, const label a, const label b)
    {
        nf[k] = pf;
        if( a < 0 || (b >= 0 && b < a) ) std::reverse(nf[k].begin(), nf[k].end());
        const bool inside = a >= 0 && b >= 0;
        nfOwn[k] = inside ? min(a, b) : max(a, b);
        nfNei[k] = inside ? max(a, b) : label(-1);
        nfBoundary[k] = !inside;
    };
    rawList<label> at;
    label n = numberInOrder(at, nFaces, [&](const label fI)
    {
        return !clipped[fI].empty() && isFace(cellOfPiece(sideOwn[fI]), cellOfPiece(sideNei[fI]));
    });
    size_t nAll = n + clipped2.size();
    for( const piece& pc : cutPieces ) nAll += pc.cuts.size();
    auto resizeFaces = [&](const label m) { nf.resize(m); nfOwn.resize(m); nfNei.resize(m); nfBoundary.resize(m); };
    makeRoom(nf, nAll); makeRoom(nfOwn, nAll); makeRoom(nfNei, nAll); makeRoom(nfBoundary, nAll);
    resizeFaces(nAll);
    # ifdef USE_OMP
    # pragma omp parallel for num_threads(listThreads(nFaces)) schedule(static, 4096)
    # endif
    for( label fI = 0; fI < nFaces; ++fI )
        if( at[fI] >= 0 ) setFace(at[fI], clipped[fI], cellOfPiece(sideOwn[fI]), cellOfPiece(sideNei[fI]));
    for( const auto& kv : clipped2 )
    {
        const auto io = sideOwn2.find(kv.first), in = sideNei2.find(kv.first);
        const label a = cellOfPiece(io == sideOwn2.end() ? label(-1) : io->second);
        const label b = cellOfPiece(in == sideNei2.end() ? label(-1) : in->second);
        if( isFace(a, b) ) setFace(n++, kv.second, a, b);
    }
    for( label k = 0; k < nCutCells; ++k )
        for( label i = firstCut[k]; i < firstCut[k + 1]; ++i )
        {
            const label c = newCell[pieceEnd[cutCells[k]] - (firstCut[k + 1] - i)];
            if( c < 0 ) continue;
            for( poly& l : cutPieces[i].cuts )     // (moved: the pieces are not needed again)
            {
                nf[n] = std::move(l); nfOwn[n] = c; nfNei[n] = -1; nfBoundary[n] = 1;
                ++n;
            }
        }
    resizeFaces(n);
}
