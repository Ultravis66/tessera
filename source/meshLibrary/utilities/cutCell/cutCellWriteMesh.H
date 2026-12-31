/*---------------------------------------------------------------------------*\
  Tessera: a cartesian mesher for OpenFOAM, based on cfMesh
  Copyright (C) 2026 Mitchell Stolk
  SPDX-License-Identifier: GPL-3.0-or-later
  This file is part of Tessera, free software under the GNU General Public
  License version 3 or (at your option) any later version: see COPYING.
\*---------------------------------------------------------------------------*/

/*---------------------------------------------------------------------------*\
    Writes the faces and cells the cut made into the polyMeshGen (writeMesh).

    Included by cutCellMesher.C at namespace scope.
\*---------------------------------------------------------------------------*/

//- replace the mesh by the given faces/cells (internal faces ordered by
//- owner then neighbour, boundary faces by patch); unused points are removed.
//- With the same number of patches the patch types are kept.
// Resolve face-set members while labels still refer to the original points.
// A face set carries no winding. OpenFOAM's face comparison accepts either
// cyclic orientation but checks the actual edge loop. An absent or ambiguous
// match rejects the trial before any mesh data or selection is changed.
using savedFaceSets = std::vector<std::pair<word, labelList>>;

bool remapFaceSelections
(
    const polyMeshGen& mesh, const std::vector<poly>& faces,
    const std::vector<char>& boundary, const std::vector<label>& writeOrder,
    savedFaceSets& sets
)
{
    DynList<label> ids;
    mesh.faceSubsetIndices(ids);
    if( !ids.size() ) return true;

    const faceListPMG& originals = mesh.faces();
    const label nInternal = mesh.nInternalFaces();
    std::unordered_map<label, label> mapped;
    std::unordered_map<label, std::vector<label>> byVertex;
    forAll(ids, i)
    {
        sets.emplace_back(mesh.faceSubsetName(ids[i]), labelList());
        labelList& members = sets.back().second;
        mesh.facesInSubset(ids[i], members);
        for( const label f : members )
        {
            if( f < 0 || f >= originals.size() || originals[f].size() < 3 ) return false;
            if( mapped.emplace(f, -1).second )
                byVertex[*std::min_element(originals[f].begin(), originals[f].end())].push_back(f);
        }
    }
    if( mapped.empty() ) return true;
    for( label row = 0; row < label(writeOrder.size()); ++row )
    {
        const label i = writeOrder[row];
        const poly& vertices = faces[i];
        if( vertices.size() < 3 ) return false;
        const auto bucket = byVertex.find(*std::min_element(vertices.begin(), vertices.end()));
        if( bucket == byVertex.end() ) continue;
        face candidate(vertices.size());
        std::copy(vertices.begin(), vertices.end(), candidate.begin());
        bool claimed = false;
        for( const label f : bucket->second )
        {
            const int same = face::compare(originals[f], candidate);
            // (two wall faces back to back have the same points: the direction tells them apart)
            if( (f >= nInternal) != bool(boundary[i]) || !same || (same < 0 && boundary[i]) ) continue;
            if( claimed || mapped[f] != -1 ) return false;
            mapped[f] = row;
            claimed = true;
        }
    }
    for( auto& selection : sets )
        for( label& f : selection.second )
        {
            f = mapped.at(f);
            if( f < 0 ) return false;
        }
    return true;
}

bool writeMesh
(
    polyMeshGen& mesh,
    const std::vector<point>& P,
    const std::vector<poly>& nf, const std::vector<label>& nfOwn,
    const std::vector<label>& nfNei, const std::vector<char>& nfBoundary,
    const std::vector<label>& nfPatch, const label nNewCells,
    const wordList& patchNames,
    label& nNewPoints, label& nInternal, label& nBnd, const bool keepSelections = false
)
{
    sectionTimer sub_;
    sub_.next("  write: order");
    std::vector<label> orderF;
    makeRoom(orderF, nf.size());
    orderF.resize(nf.size());
    auto lessF = [&](label x, label y)
    {
        if( nfBoundary[x] != nfBoundary[y] ) return nfBoundary[x] < nfBoundary[y];
        if( nfBoundary[x] ) return nfPatch[x] < nfPatch[y];
        if( nfOwn[x] != nfOwn[y] ) return nfOwn[x] < nfOwn[y];
        return nfNei[x] < nfNei[y];
    };
    // The stable sort by lessF, done as counting sorts (stable, so the
    // order is the same): the internal faces by owner, each owner's by
    // neighbour; the boundary faces by patch. (Anything out of the usual
    // ranges: the sort itself.)
    {
        const label nF = nf.size();
        label nOdd = 0, pMin = labelMax, pMax = labelMin;
        # ifdef USE_OMP
        # pragma omp parallel for num_threads(listThreads(nF)) schedule(static) reduction(+ : nOdd) reduction(min : pMin) reduction(max : pMax)
        # endif
        for( label f = 0; f < nF; ++f )
        {
            if( nfBoundary[f] == 0 )
            {
                if( nfOwn[f] < 0 || nfOwn[f] >= nNewCells || nfNei[f] < 0 || nfNei[f] >= nNewCells ) ++nOdd;
            }
            else if( nfBoundary[f] == 1 ) { pMin = min(pMin, nfPatch[f]); pMax = max(pMax, nfPatch[f]); }
            else ++nOdd;
        }
        bool plain = !nOdd;
        if( pMax < pMin ) { pMin = 0; pMax = -1; }      // (no boundary faces)
        if( plain && (long long)(pMax) - (long long)(pMin) > 100000 ) plain = false;
        if( !plain )
        {
            std::iota(orderF.begin(), orderF.end(), 0);
            std::stable_sort(orderF.begin(), orderF.end(), lessF);
        }
        else
        {
            // (start of each owner's internal faces, then of each patch's. On several threads:
            // the internal faces counted and put in their owner's part in any order, each part
            // then sorted by neighbour and face, which is the stable order by neighbour; the
            // boundary faces counted by piece of the faces, each piece's then put after those
            // of the pieces before it, in their order)
            const label nPk = pMax >= pMin ? pMax - pMin + 1 : 0;
            rawList<label> start;
            fillList(start, size_t(nNewCells) + nPk + 1, label(0));
            label nT = 1;
            # ifdef USE_OMP
            nT = max(label(1), label(threadBudget::requested()));
            # endif
            std::vector<label> pieceAt(nT*nPk, 0);          // by piece and patch: its first place
            # ifdef USE_OMP
            # pragma omp parallel num_threads(nT)
            # endif
            {
                label t = 0, nTeam = 1;
                # ifdef USE_OMP
                t = omp_get_thread_num(); nTeam = omp_get_num_threads();
                # endif
                // (the pieces: one per thread, the same in both passes; a smaller team takes them all)
                for( label p = t; p < nT; p += nTeam )
                {
                    const label f0 = label((long long)(nF)*p/nT), f1 = label((long long)(nF)*(p + 1)/nT);
                    label* const mine = pieceAt.data() + p*nPk;
                    for( label f = f0; f < f1; ++f )
                    {
                        if( nfBoundary[f] ) ++mine[nfPatch[f] - pMin];
                        else __atomic_add_fetch(&start[1 + nfOwn[f]], 1, __ATOMIC_RELAXED);
                    }
                }
            }
            for( label q = 0; q < nPk; ++q )
                for( label p = 0; p < nT; ++p ) start[1 + nNewCells + q] += pieceAt[p*nPk + q];
            runningSums(start, 0, start.size());
            for( label q = 0; q < nPk; ++q )
            {
                label at = start[nNewCells + q];
                for( label p = 0; p < nT; ++p ) { const label n = pieceAt[p*nPk + q]; pieceAt[p*nPk + q] = at; at += n; }
            }
            rawList<label>& pos = start;
            # ifdef USE_OMP
            # pragma omp parallel num_threads(nT)
            # endif
            {
                label t = 0, nTeam = 1;
                # ifdef USE_OMP
                t = omp_get_thread_num(); nTeam = omp_get_num_threads();
                # endif
                for( label p = t; p < nT; p += nTeam )
                {
                    const label f0 = label((long long)(nF)*p/nT), f1 = label((long long)(nF)*(p + 1)/nT);
                    label* const mine = pieceAt.data() + p*nPk;
                    for( label f = f0; f < f1; ++f )
                    {
                        if( nfBoundary[f] ) orderF[mine[nfPatch[f] - pMin]++] = f;
                        else orderF[__atomic_fetch_add(&pos[nfOwn[f]], 1, __ATOMIC_RELAXED)] = f;
                    }
                }
                # ifdef USE_OMP
                # pragma omp barrier
                # pragma omp for schedule(dynamic, 1024)
                # endif
                for( label c = 0; c < nNewCells; ++c )
                {
                    // (pos[c] now ends owner c's part, and pos[c - 1] starts it)
                    const label s = c ? pos[c - 1] : label(0), e = pos[c];
                    if( e - s > 1 )
                        std::sort(orderF.begin() + s, orderF.begin() + e,
                                  [&](label x, label y) { return nfNei[x] < nfNei[y] || (nfNei[x] == nfNei[y] && x < y); });
                }
            }
        }
    }

    savedFaceSets faceSets;
    if( keepSelections && !remapFaceSelections(mesh, nf, nfBoundary, orderF, faceSets) )
    {
        Info<< "Skewness rescue: a selected face would lose its identity" << endl;
        return false;
    }

    sub_.next("  write: compact points");
    // compact points: numbered in the order the faces, in their new order, first use them.
    // In parallel: where each point is first used (the least place, the same in any order),
    // how many points each face uses first, and from those counts each face's first number.
    rawList<label> newPoint;
    fillList(newPoint, P.size(), label(-1));
    nNewPoints = 0;
    {
        const label nOrd = orderF.size();
        rawList<unsigned long long> firstUse;
        fillList(firstUse, P.size(), ~0ULL);
        rawList<label> nFirst(nOrd + 1);
        nFirst[0] = 0;
        # ifdef USE_OMP
        # pragma omp parallel num_threads(threadBudget::requested())
        # endif
        {
            # ifdef USE_OMP
            # pragma omp for schedule(static, 4096)
            # endif
            for( label k = 0; k < nOrd; ++k )
            {
                const poly& pf = nf[orderF[k]];
                for( size_t i = 0; i < pf.size(); ++i )
                {
                    const unsigned long long at = (static_cast<unsigned long long>(k) << 24) | i;
                    unsigned long long cur = __atomic_load_n(&firstUse[pf[i]], __ATOMIC_RELAXED);
                    while( at < cur && !__atomic_compare_exchange_n(&firstUse[pf[i]], &cur, at, true, __ATOMIC_RELAXED, __ATOMIC_RELAXED) ) {}
                }
            }
            # ifdef USE_OMP
            # pragma omp for schedule(static, 4096)
            # endif
            for( label k = 0; k < nOrd; ++k )
            {
                const poly& pf = nf[orderF[k]];
                label n = 0;
                for( size_t i = 0; i < pf.size(); ++i )
                    if( firstUse[pf[i]] == ((static_cast<unsigned long long>(k) << 24) | i) ) ++n;
                nFirst[k + 1] = n;
            }
        }
        runningSums(nFirst, 1, nOrd);
        # ifdef USE_OMP
        # pragma omp parallel num_threads(threadBudget::requested())
        # endif
        {
            # ifdef USE_OMP
            # pragma omp for schedule(static, 4096)
            # endif
            for( label k = 0; k < nOrd; ++k )
            {
                const poly& pf = nf[orderF[k]];
                label n = nFirst[k];
                for( size_t i = 0; i < pf.size(); ++i )
                    if( firstUse[pf[i]] == ((static_cast<unsigned long long>(k) << 24) | i) ) newPoint[pf[i]] = n++;
            }
        }
        nNewPoints = nFirst[nOrd];
    }

    // subsets refer to the old points, faces and cells: they do not survive
    // the rebuild (replaceBoundary would remap them with stale labels)
    {
        DynList<label> ids;
        mesh.faceSubsetIndices(ids);
        forAll(ids, i) mesh.removeFaceSubset(ids[i]);
        ids.clear();
        mesh.cellSubsetIndices(ids);
        forAll(ids, i) mesh.removeCellSubset(ids[i]);
        if( keepSelections )
            mesh.updatePointSubsets(newPoint);
        else
        {
            ids.clear();
            mesh.pointSubsetIndices(ids);
            forAll(ids, i) mesh.removePointSubset(ids[i]);
        }
    }

    polyMeshGenModifier meshModifier(mesh);
    pointFieldPMG& outPoints = meshModifier.pointsAccess();
    outPoints.setSize(nNewPoints);
    {
        const label nP = P.size();
        # ifdef USE_OMP
        # pragma omp parallel for num_threads(threadBudget::requested()) schedule(static, 4096)
        # endif
        for( label v = 0; v < nP; ++v ) if( newPoint[v] >= 0 ) outPoints[newPoint[v]] = P[v];
    }

    label nInside = 0;
    # ifdef USE_OMP
    # pragma omp parallel for num_threads(listThreads(nf.size())) schedule(static) reduction(+ : nInside)
    # endif
    for( label f = 0; f < label(nf.size()); ++f ) if( !nfBoundary[f] ) ++nInside;
    nInternal = nInside;
    nBnd = orderF.size() - nInternal;

    sub_.next("  write: faces and cells");
    faceListPMG& outFaces = meshModifier.facesAccess();
    outFaces.setSize(nInternal);
    // (each face on its own, in parallel)
    # ifdef USE_OMP
    # pragma omp parallel for num_threads(threadBudget::requested()) schedule(dynamic, 4096)
    # endif
    for( label k = 0; k < nInternal; ++k )
    {
        // (written in place: no face made first and copied)
        const label fI = orderF[k];
        face& f = outFaces[k];
        f.setSize(nf[fI].size());
        forAll(f, i) f[i] = newPoint[nf[fI][i]];
    }
    // the faces of each cell in the order of the faces, as appended one by one
    cellListPMG& outCells = meshModifier.cellsAccess();
    outCells.setSize(nNewCells);
    {
        // (into one flat list first, cell after cell, then each cell's part
        // of it copied in parallel)
        // (counted and filled on several threads, then each cell's part sorted: the faces in
        // their order, as appending them one by one gives)
        rawList<label> startC, flat;
        fillList(startC, size_t(nNewCells) + 1, label(0));
        # ifdef USE_OMP
        # pragma omp parallel num_threads(threadBudget::requested())
        # endif
        {
            # ifdef USE_OMP
            # pragma omp for schedule(static, 4096)
            # endif
            for( label k = 0; k < nInternal; ++k )
            {
                __atomic_add_fetch(&startC[nfOwn[orderF[k]] + 1], 1, __ATOMIC_RELAXED);
                __atomic_add_fetch(&startC[nfNei[orderF[k]] + 1], 1, __ATOMIC_RELAXED);
            }
        }
        runningSums(startC, 1, nNewCells);
        flat.resize(startC[nNewCells]);
        rawList<label>& pos = startC;
        # ifdef USE_OMP
        # pragma omp parallel num_threads(threadBudget::requested())
        # endif
        {
            # ifdef USE_OMP
            # pragma omp for schedule(static, 4096)
            # endif
            for( label k = 0; k < nInternal; ++k )
            {
                const label fI = orderF[k];
                flat[__atomic_fetch_add(&pos[nfOwn[fI]], 1, __ATOMIC_RELAXED)] = k;
                flat[__atomic_fetch_add(&pos[nfNei[fI]], 1, __ATOMIC_RELAXED)] = k;
            }
            // (pos[c] now ends cell c's part: start c + 1 is the end of c, so the start of c
            // is the end of c - 1)
            # ifdef USE_OMP
            # pragma omp for schedule(dynamic, 4096)
            # endif
            for( label c = 0; c < nNewCells; ++c )
            {
                const label s = c ? pos[c - 1] : label(0), e = pos[c];
                std::sort(flat.begin() + s, flat.begin() + e);
                outCells[c].setSize(e - s);
                forAll(outCells[c], i) outCells[c][i] = flat[s + i];
            }
        }
    }

    // the cached addressing (owner/neighbour, number of internal faces)
    // belongs to the old mesh: recompute it from the new faces and cells
    sub_.next("  write: clear and check");
    meshModifier.clearAll();

    // consistency of the rebuilt topology (cheap; refuse rather than crash)
    {
        // (counts: the same on any number of threads)
        rawList<label> uses;
        fillList(uses, nInternal, label(0));
        label nEmpty = 0, nBadFace = 0, nBadUse = 0;
        # ifdef USE_OMP
        # pragma omp parallel num_threads(threadBudget::requested())
        # endif
        {
            # ifdef USE_OMP
            # pragma omp for schedule(static, 4096) reduction(+:nEmpty)
            # endif
            for( label c = 0; c < nNewCells; ++c )
            {
                if( outCells[c].empty() ) ++nEmpty;
                forAll(outCells[c], i)
                {
                    const label f = outCells[c][i];
                    if( f >= 0 && f < nInternal ) __atomic_add_fetch(&uses[f], 1, __ATOMIC_RELAXED);
                }
            }
            # ifdef USE_OMP
            # pragma omp for schedule(static, 4096) reduction(+:nBadUse, nBadFace)
            # endif
            for( label f = 0; f < nInternal; ++f )
            {
                if( uses[f] != 2 ) ++nBadUse;
                const face& ff = outFaces[f];
                if( ff.size() < 3 ) ++nBadFace;
                forAll(ff, i) if( ff[i] < 0 || ff[i] >= nNewPoints ) { ++nBadFace; break; }
            }
        }
        if( nEmpty || nBadUse || nBadFace || mesh.nInternalFaces() != nInternal )
            Info<< "Cut cells: topology check: " << nEmpty << " cells without internal faces, "
                << nBadUse << " internal faces not used twice, " << nBadFace << " bad faces; "
                << "mesh reports " << mesh.nInternalFaces() << " internal faces (built "
                << nInternal << ")" << endl;
    }

    sub_.next("  write: boundary");
    // (the same rows as appended one after another, filled on several threads)
    VRWGraph bFaces;
    labelLongList bOwner(nBnd), bPatch(nBnd);
    {
        labelList rowSize(nBnd);
        for( label k = 0; k < nBnd; ++k ) rowSize[k] = nf[orderF[nInternal + k]].size();
        bFaces.setSizeAndRowSize(rowSize);
    }
    # ifdef USE_OMP
    # pragma omp parallel for num_threads(threadBudget::requested()) schedule(static, 4096)
    # endif
    for( label k = 0; k < nBnd; ++k )
    {
        const label fI = orderF[nInternal + k];
        const poly& pf = nf[fI];
        for( size_t i = 0; i < pf.size(); ++i ) bFaces(k, label(i)) = newPoint[pf[i]];
        bOwner[k] = nfOwn[fI];
        bPatch[k] = max(nfPatch[fI], label(0));
    }
    sub_.next("  write: replace boundary");
    meshModifier.replaceBoundary(patchNames, bFaces, bOwner, bPatch);
    sub_.next("  write: clear, subsets");
    meshModifier.clearAll();
    for( const auto& selection : faceSets )
    {
        const label id = mesh.addFaceSubset(selection.first);
        for( const label f : selection.second ) mesh.addFaceToSubset(id, f);
    }
    return true;
}
