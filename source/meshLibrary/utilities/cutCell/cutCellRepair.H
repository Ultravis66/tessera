/*---------------------------------------------------------------------------*\
  Tessera: a cartesian mesher for OpenFOAM, based on cfMesh
  Copyright (C) 2026 Mitchell Stolk
  SPDX-License-Identifier: GPL-3.0-or-later
  This file is part of Tessera, free software under the GNU General Public
  License version 3 or (at your option) any later version: see COPYING.
\*---------------------------------------------------------------------------*/

/*---------------------------------------------------------------------------*\
    The local repair of a cut mesh (repairCutMesh): every face checkMesh would reject is
    removed by merging cells, moving free points, combining faces, splitting off a
    pyramid or, last, absorbing a small wall cell. Used after the cut, after the layer
    columns and by the final repair.

    Included by cutCellMesher.C at namespace scope.
\*---------------------------------------------------------------------------*/

//- The threads of a team that have no item left and wait at its end, where they take tasks. A look at a
//  face shares its trials out while there are any: at the end of a loop over the places the threads used to
//  wait for the one that had the longest.
inline std::atomic<label>& threadsWaiting()
{
    static std::atomic<label> n(0);
    return n;
}

//- A number for each look at a face or cell, and for each state of the mesh the looks see: what a thread
//  keeps from one trial to the next carries it, and is used only where the number is the same.
inline label nextLook()
{
    static std::atomic<label> n(0);
    return ++n;
}

//- each(i) for i from 0 to n on the threads, share at a time; a thread that finds none left takes part in the
//  looks of the others (firstPassing) until all are done
template<class Each>
void eachThenHelp(const label n, const label share, const label threads, const Each& each)
{
    # ifdef USE_OMP
    if( n > 0 && threads > 1 && !omp_in_parallel() )
    {
        # pragma omp parallel num_threads(threads)
        {
            # pragma omp for schedule(dynamic, share) nowait
            for( label i = 0; i < n; ++i ) each(i);
            ++threadsWaiting();
        }
        threadsWaiting() = 0;
        return;
    }
    # endif
    for( label i = 0; i < n; ++i ) each(i);
}

//- The first of n trials that passes (n: none does): trial(i) scores one into a place of its own and says
//  whether it passes. Those before it are all scored; those after it may be or not. Shared out where threads
//  wait, or, outside a team, where the trials are many; work: what one trial takes, in trial merges.
template<class Trial>
size_t firstPassing(const size_t n, const size_t work, const label threads, const Trial& trial)
{
    # ifdef USE_OMP
    const bool inTeam = omp_in_parallel();
    if( n > 1 && (inTeam ? n*work >= 16 && threadsWaiting() > 0 : threads > 1 && n*work >= 128) )
    {
        std::atomic<size_t> first(n);
        const size_t grain = max(size_t(1), 8/work);
        const auto tasks = [&]()
        {
            std::atomic<size_t>* const passes = &first;
            const Trial* const one = &trial;
            const size_t end = n;
            # pragma omp taskloop grainsize(grain) firstprivate(passes, one)
            for( size_t i = 0; i < end; ++i )
            {
                size_t was = passes->load();
                if( i >= was || !(*one)(i) ) continue;
                while( i < was && !passes->compare_exchange_weak(was, i) ) {}
            }
        };
        if( inTeam ) tasks();
        else
        {
            # pragma omp parallel num_threads(threads)
            {
                # pragma omp single
                tasks();
            }
        }
        return first;
    }
    # endif
    for( size_t i = 0; i < n; ++i ) if( trial(i) ) return i;
    return n;
}

//- What a search or a look has met, by label, with a value for each; forgotten at once by clear(). As
//  large as what is met, not as the mesh. (The marks were lists as long as the mesh, one set for each
//  thread, and the face scores of a look 12 bytes a face a thread, written anew every round: 11 GB of
//  zeros a round on 32 threads for a wing of 30 million faces.)
template<class T>
class metLabels
{
    struct slot { label key; unsigned when; T value; };
    std::vector<slot> slots_;
    unsigned now_ = 1;
    size_t n_ = 0;

    slot& placeOf(const label x)
    {
        const size_t mask = slots_.size() - 1;
        size_t i = (size_t(x)*0x9E3779B97F4A7C15ull >> 20) & mask;
        while( slots_[i].when == now_ && slots_[i].key != x ) i = (i + 1) & mask;
        return slots_[i];
    }

public:

    void clear()
    {
        n_ = 0;
        if( ++now_ ) return;
        for( slot& s : slots_ ) s.when = 0;
        now_ = 1;
    }

    //- the value kept with x (T() when x is met here for the first time: isNew)
    T& at(const label x, bool& isNew)
    {
        if( 2*(n_ + 1) > slots_.size() )
        {
            std::vector<slot> old(max(size_t(256), 2*slots_.size()), slot{0, 0, T()});
            old.swap(slots_);
            for( const slot& s : old ) if( s.when == now_ ) placeOf(s.key) = s;
        }
        slot& s = placeOf(x);
        isNew = s.when != now_;
        if( isNew ) { s.key = x; s.when = now_; s.value = T(); ++n_; }
        return s.value;
    }

    //- whether x is met for the first time (it is met from here on)
    bool add(const label x) { bool isNew; at(x, isNew); return isNew; }
};

struct repairStats
{
    label merges = 0, groupMerges = 0, chainMerges = 0, mergedCells = 0, moves = 0, dropped = 0, absorbed = 0, isolated = 0, combined = 0, slices = 0, joins = 0, splits = 0;
    label rounds = 0;
    label badInternal = 0, badSkew = 0, badOrtho = 0, badPyr = 0, badWall = 0, failCheckMesh = 0;
    scalar maxSkew = 0, maxOrtho = 0;
    scalar maxAbsorbedSize = 0;                         // cube root of the volume
    label smallTinyLeft = 0;                            // smallCellsOnly: of those, under a fifth of that fraction
    label smallLeft = 0;                                // cells left under the asked fraction of their grid cell
    scalar maxAspect = 0;
    label badAspect = 0;
    std::vector<point> failAt;                          // the cells behind failCheckMesh
    std::vector<std::pair<point, scalar>> absorbedAt;
    std::vector<std::pair<point, scalar>> columnsAbsorbed;      // whole layer columns absorbed: where they stood on the wall, and their height
    std::vector<scalar> columnsAbsorbedFull;                    // with each: the layers' thickness asked for on that wall
};

//- the faces with keep[f] moved down in order, in place (each list as the loop
//- `if( keep[f] ) move f to k++` leaves it); returns how many stay. On a large mesh in
//- parallel: the faces are taken in pieces, each piece's faces go to where the faces
//- kept before it end. A piece writes only below its own faces and above where the
//- piece before it writes, so the faces a later piece writes over (those from where
//- the next piece starts writing on) are put aside first.
template<class Keep>
label compactFaces
(
    const Keep& keep, std::vector<poly>& nf, std::vector<label>& nfOwn,
    std::vector<label>& nfNei, std::vector<char>& nfBoundary,
    std::vector<label>* nfPatch, std::vector<label>* faceTag
)
{
    const label nF = nf.size();
    auto moveFace = [&](const label from, const label to)
    {
        nf[to] = std::move(nf[from]);
        nfOwn[to] = nfOwn[from]; nfNei[to] = nfNei[from]; nfBoundary[to] = nfBoundary[from];
        if( nfPatch ) (*nfPatch)[to] = (*nfPatch)[from];
        if( faceTag ) (*faceTag)[to] = (*faceTag)[from];
    };
    label nThreads = 1;
    # ifdef USE_OMP
    if( !omp_in_parallel() ) nThreads = threadBudget::requested();
    # endif
    label k = 0;
    if( nThreads < 2 || nF < 200000 )
    {
        for( label f = 0; f < nF; ++f )
        {
            if( !keep[f] ) continue;
            if( k != f ) moveFace(f, k);
            ++k;
        }
    }
    else
    {
        const label nPieces = 8*nThreads;
        std::vector<label> start(nPieces + 1), to(nPieces + 1, 0);
        for( label p = 0; p <= nPieces; ++p ) start[p] = label((long long)(nF)*p/nPieces);
        struct aside { poly face; label own, nei, patch, tag; char bnd; };
        std::vector<std::vector<aside>> put(nPieces);
        # ifdef USE_OMP
        # pragma omp parallel num_threads(nThreads)
        # endif
        {
            # ifdef USE_OMP
            # pragma omp for schedule(static)
            # endif
            for( label p = 0; p < nPieces; ++p )
            {
                label n = 0;
                for( label f = start[p]; f < start[p + 1]; ++f ) if( keep[f] ) ++n;
                to[p + 1] = n;
            }
            # ifdef USE_OMP
            # pragma omp single
            # endif
            for( label p = 0; p < nPieces; ++p ) to[p + 1] += to[p];
            // (the faces of each piece from where the next piece writes, put aside)
            # ifdef USE_OMP
            # pragma omp for schedule(static)
            # endif
            for( label p = 0; p < nPieces; ++p )
                for( label f = max(start[p], to[p + 1]); f < start[p + 1]; ++f )
                    if( keep[f] )
                        put[p].push_back(aside{std::move(nf[f]), nfOwn[f], nfNei[f], nfPatch ? (*nfPatch)[f] : label(-1),
                                               faceTag ? (*faceTag)[f] : label(-1), nfBoundary[f]});
            # ifdef USE_OMP
            # pragma omp for schedule(static)
            # endif
            for( label p = 0; p < nPieces; ++p )
            {
                const label from = max(start[p], to[p + 1]);
                label at = to[p];
                size_t i = 0;
                for( label f = start[p]; f < start[p + 1]; ++f )
                {
                    if( !keep[f] ) continue;
                    if( f < from ) { if( at != f ) moveFace(f, at); }
                    else
                    {
                        aside& a = put[p][i++];
                        nf[at] = std::move(a.face);
                        nfOwn[at] = a.own; nfNei[at] = a.nei; nfBoundary[at] = a.bnd;
                        if( nfPatch ) (*nfPatch)[at] = a.patch;
                        if( faceTag ) (*faceTag)[at] = a.tag;
                    }
                    ++at;
                }
            }
        }
        k = to[nPieces];
    }
    nf.resize(k); nfOwn.resize(k); nfNei.resize(k); nfBoundary.resize(k);
    if( nfPatch ) nfPatch->resize(k);
    if( faceTag ) faceTag->resize(k);
    return k;
}

//- a value per cell carried to the cells' new labels (newId, n of them; -1: gone): where cells are
//  merged the largest of theirs. none: what a cell without a value has (it counts only where no other
//  of the merged cells has one)
template<class List, class NewId, class T>
void carryLargest(List& value, const NewId& newId, const label n, const T& none)
{
    List to;
    fillList(to, n, none);
    const label nOld = min(value.size(), newId.size());
    # ifdef USE_OMP
    # pragma omp parallel for num_threads(listThreads(nOld)) schedule(static)
    # endif
    for( label c = 0; c < nOld; ++c )
    {
        if( newId[c] < 0 || value[c] == none ) continue;
        T v = value[c], old;
        __atomic_load(&to[newId[c]], &old, __ATOMIC_RELAXED);
        while
        (
            (old == none || old < v)
         && !__atomic_compare_exchange(&to[newId[c]], &old, &v, true, __ATOMIC_RELAXED, __ATOMIC_RELAXED)
        );
    }
    value.swap(to);
}

//- the faces with their cells' new labels (newId, -1: the cell is gone; gone(f): the face is): a
//- face between two cells points out of the lower one, a face of one that stays becomes boundary
//- and points out of it, one between two cells made one, or of none, goes
template<class NewId, class Gone>
void facesToCells
(
    std::vector<poly>& nf, std::vector<label>& nfOwn, std::vector<label>& nfNei,
    std::vector<char>& nfBoundary, const NewId& newId, const Gone& gone,
    std::vector<label>* nfPatch = nullptr,              // patch of boundary faces
    const rawList<label>* cellPatch = nullptr,          // patch for faces of removed cells
    std::vector<label>* faceTag = nullptr               // a tag per face, kept with the face
)
{
    // which faces stay, and their new cells, patch and orientation: each face by
    // itself, in its own place (in parallel); a face that goes gets owner -1. Then
    // the faces that stay are moved down in order (in place: no new lists, which
    // cost more than the move itself on a large mesh)
    const label nF = nf.size();
    # ifdef USE_OMP
    # pragma omp parallel for num_threads(listThreads(nF)) schedule(static)
    # endif
    for( label f = 0; f < nF; ++f )
    {
        if( gone(f) ) { nfOwn[f] = -1; continue; }
        const label a = newId[nfOwn[f]];
        const label b = nfBoundary[f] ? label(-1) : newId[nfNei[f]];
        if( (a < 0 && b < 0) || (a >= 0 && b >= 0 && a == b) ) { nfOwn[f] = -1; continue; }
        poly& pf = nf[f];
        label patch = nfPatch ? (*nfPatch)[f] : label(-1);
        if( a >= 0 && b >= 0 )
        {
            if( a < b ) { nfOwn[f] = a; nfNei[f] = b; }
            else { std::reverse(pf.begin(), pf.end()); nfOwn[f] = b; nfNei[f] = a; }
            nfBoundary[f] = 0;
        }
        else
        {
            if( !nfBoundary[f] && cellPatch )        // the removed side's patch
                patch = (*cellPatch)[a < 0 ? nfOwn[f] : nfNei[f]];
            if( a >= 0 ) { nfOwn[f] = a; nfNei[f] = -1; nfBoundary[f] = 1; }
            else { std::reverse(pf.begin(), pf.end()); nfOwn[f] = b; nfNei[f] = -1; nfBoundary[f] = 1; }
        }
        if( nfPatch ) (*nfPatch)[f] = patch;
    }
    rawList<char> keep(nF);
    # ifdef USE_OMP
    # pragma omp parallel for num_threads(listThreads(nF)) schedule(static)
    # endif
    for( label f = 0; f < nF; ++f ) keep[f] = nfOwn[f] >= 0;
    compactFaces(keep, nf, nfOwn, nfNei, nfBoundary, nfPatch, faceTag);
}

//- renumber cells (newId -1: removed, equal ids: merged); faces inside a
//- merged cell disappear, faces of removed cells become boundary of the
//- other side. Cells left without internal faces are removed as well.
template<class NewId>
label remapCells
(
    std::vector<poly>& nf, std::vector<label>& nfOwn, std::vector<label>& nfNei,
    std::vector<char>& nfBoundary, label& nCells, NewId newId, label n,
    std::vector<label>* nfPatch = nullptr,              // patch of boundary faces
    const rawList<label>* cellPatch = nullptr,          // patch for faces of removed cells
    std::vector<scalar>* cellRef = nullptr,             // a value per cell, renumbered with the cells (largest of merged cells;
                                                        // 0 is no value: a cell with one keeps it, also a negative one)
    std::vector<label>* faceTag = nullptr,              // a tag per face, kept with the face
    std::vector<label>* cellTag = nullptr,              // a tag per cell (-1 on cells merged away: the cell that stays keeps its own)
    rawList<label>* cellUid = nullptr                   // another such label per cell
)
{
    label nIsolated = 0;
    for( label pass = 0; pass < 10; ++pass )
    {
        if( cellUid ) carryLargest(*cellUid, newId, n, label(-1));
        if( cellTag ) carryLargest(*cellTag, newId, n, label(-1));
        if( cellRef ) carryLargest(*cellRef, newId, n, scalar(0));
        facesToCells(nf, nfOwn, nfNei, nfBoundary, newId, [](const label) { return false; }, nfPatch, cellPatch, faceTag);
        cellPatch = nullptr;
        nCells = n;
        // cells without an internal face (marks of one value: any order)
        rawList<char> hasInternal;
        fillList(hasInternal, nCells, char(0));
        {
            const label nF = nf.size();
            # ifdef USE_OMP
            # pragma omp parallel for num_threads(threadBudget::requested()) schedule(static)
            # endif
            for( label f = 0; f < nF; ++f )
                if( !nfBoundary[f] )
                {
                    __atomic_store_n(&hasInternal[nfOwn[f]], char(1), __ATOMIC_RELAXED);
                    __atomic_store_n(&hasInternal[nfNei[f]], char(1), __ATOMIC_RELAXED);
                }
        }
        n = numberInOrder(newId, nCells, [&](const label c) { return hasInternal[c] || nCells == 1; });
        const label nLone = nCells - n;
        if( !nLone ) break;
        nIsolated += nLone;
    }
    return nIsolated;
}

//- Folds of no thickness in a cell: two of its faces on the same points, one looking out and the other back, so that they
//  cancel. At an edge of the surface far thinner than its cells the cut leaves a few, some micrometres across. The repair
//  takes them away with the cells there, but not where it may take no cell out at the wall. A layer grown on such a wall
//  face stands on its double as well: that face had three cells and the mesher stopped (a propeller's blade tip). Both
//  faces go. Where one of them led to another cell, that cell has the wall there; one with nothing but walls left goes
//  too. Returns the number of folds taken out.
label cancelFolds
(
    const std::vector<point>& P,
    std::vector<poly>& nf, std::vector<label>& nfOwn, std::vector<label>& nfNei,
    std::vector<char>& nfBoundary, label& nCells, std::vector<scalar>* cellRef
)
{
    const label nF = nf.size();
    // (a number for each face that does not depend on the order of its points)
    typedef unsigned long long number;
    rawList<number> key(nF);
    # ifdef USE_OMP
    # pragma omp parallel for num_threads(listThreads(nF)) schedule(static, 4096)
    # endif
    for( label f = 0; f < nF; ++f )
    {
        number h = 0;
        for( const label v : nf[f] )
        {
            number x = (number(v) + 1)*0x9E3779B97F4A7C15ULL;
            x = (x ^ (x >> 31))*0xBF58476D1CE4E5B9ULL;
            h += x ^ (x >> 29);
        }
        key[f] = h;
    }
    typedef std::pair<number, label> keyed;
    std::vector<keyed> wall;
    gatherInOrder<keyed>(nF, wall, [&](const label f, std::vector<keyed>& mine) { if( nfBoundary[f] ) mine.push_back(keyed(key[f], f)); });
    std::sort(wall.begin(), wall.end());
    const auto firstAt = [&](const number k) { return std::lower_bound(wall.begin(), wall.end(), keyed(k, -1)); };
    std::vector<label> found;
    gatherInOrder<label>(nF, found, [&](const label f, std::vector<label>& mine)
    {
        auto it = firstAt(key[f]);
        if( it == wall.end() || it->first != key[f] ) return;
        if( nfBoundary[f] && (++it == wall.end() || it->first != key[f]) ) return;      // (itself only)
        mine.push_back(f);
    });
    if( found.empty() ) return 0;
    std::map<std::vector<label>, std::vector<label>> onSame;
    for( const label f : found )
    {
        const auto add = [&](const label g)
        {
            std::vector<label> k(nf[g].begin(), nf[g].end());
            std::sort(k.begin(), k.end());
            std::vector<label>& at = onSame[k];
            if( std::find(at.begin(), at.end(), g) == at.end() ) at.push_back(g);
        };
        add(f);
        for( auto it = firstAt(key[f]); it != wall.end() && it->first == key[f]; ++it ) add(it->second);
    }
    rawList<label> nFaces;
    fillList(nFaces, nCells, label(0));
    for( label f = 0; f < nF; ++f ) { ++nFaces[nfOwn[f]]; if( !nfBoundary[f] ) ++nFaces[nfNei[f]]; }
    rawList<char> keep;
    fillList(keep, nF, char(1));
    // (whether two faces of cell c look opposite ways)
    const auto cancel = [&](const label c, const label f, const label g)
    {
        vector a, b; point x;
        polyGeometry(nf[f], P, a, x); polyGeometry(nf[g], P, b, x);
        if( nfOwn[f] != c ) a = -a;
        if( nfOwn[g] != c ) b = -b;
        return (a & b) < 0;
    };
    label nFolds = 0;
    for( const auto& same : onSame )
    {
        std::vector<label> walls;
        label inner = -1, nInner = 0;
        for( const label f : same.second ) { if( nfBoundary[f] ) walls.push_back(f); else { inner = f; ++nInner; } }
        if( walls.empty() || nInner > 1 ) continue;
        if( nInner == 0 )
        {
            const label c = nfOwn[walls[0]];
            if( walls.size() != 2 || nfOwn[walls[1]] != c || nFaces[c] < 6 || !cancel(c, walls[0], walls[1]) ) continue;
            keep[walls[0]] = keep[walls[1]] = 0;
            nFaces[c] -= 2; ++nFolds;
            continue;
        }
        const label c = nfOwn[walls[0]], d = nfOwn[inner] == c ? nfNei[inner] : nfOwn[inner];
        if( (nfOwn[inner] != c && nfNei[inner] != c) || nFaces[c] < 6 || !cancel(c, inner, walls[0]) ) continue;
        if( walls.size() == 1 )
        {
            // the other cell has the wall there
            if( nfOwn[inner] != d ) std::reverse(nf[inner].begin(), nf[inner].end());
            nfOwn[inner] = d; nfNei[inner] = -1; nfBoundary[inner] = 1;
            keep[walls[0]] = 0;
            nFaces[c] -= 2; ++nFolds;
        }
        else if( walls.size() == 2 && nfOwn[walls[1]] == d && nFaces[d] >= 6 && cancel(d, inner, walls[1]) )
        {
            keep[inner] = keep[walls[0]] = keep[walls[1]] = 0;
            nFaces[c] -= 2; nFaces[d] -= 2; ++nFolds;
        }
    }
    if( !nFolds ) return 0;
    compactFaces(keep, nf, nfOwn, nfNei, nfBoundary, nullptr, nullptr);
    rawList<label> newId;
    const label n = numberInOrder(newId, nCells, [](const label) { return true; });
    remapCells(nf, nfOwn, nfNei, nfBoundary, nCells, newId, n, nullptr, nullptr, cellRef);
    return nFolds;
}

//- Cells whose faces hang together over edges in more than one body; returns how many were changed.
//  A cell is one body where its cut faces are made. Divided along the edges of the surface afterwards, its wall can run
//  through one point twice, where edges meet, and the cell is two bodies that touch there, or not even that. One of them
//  looks at some of its walls from behind, and no merge, move or absorption mends it: a turbine with a fastener's hole
//  behind a slit of half a cell, its one cell with a face that checkMesh rejects after three meshes. Each body becomes a
//  cell of its own (the repair merges a small one with its neighbour).
//  And a body of wall faces alone that is a hollow in the other one: a bit of solid the merges have closed a cell round,
//  the tip of a lip at the mouth of a pocket. The cell sees one of its sides from behind, wherever its centre is. Its
//  faces go, the cell fills it.
label separateBodies
(
    const char* who, const std::vector<point>& P,
    std::vector<poly>& nf, std::vector<label>& nfOwn, std::vector<label>& nfNei,
    std::vector<char>& nfBoundary, label& nCells,
    std::vector<label>* nfPatch, std::vector<scalar>* cellRef
)
{
    const label nF = nf.size();
    // (each body has a wall, and three faces or more)
    rawList<label> nAll, nWall, number;
    fillList(nAll, nCells, label(0));
    fillList(nWall, nCells, label(0));
    # ifdef USE_OMP
    # pragma omp parallel for num_threads(listThreads(nF)) schedule(static, 4096)
    # endif
    for( label f = 0; f < nF; ++f )
    {
        __atomic_fetch_add(&nAll[nfOwn[f]], 1, __ATOMIC_RELAXED);
        if( nfBoundary[f] ) __atomic_fetch_add(&nWall[nfOwn[f]], 1, __ATOMIC_RELAXED);
        else __atomic_fetch_add(&nAll[nfNei[f]], 1, __ATOMIC_RELAXED);
    }
    const label nW = numberInOrder(number, nCells, [&](const label c) { return nWall[c] > 1 && nAll[c] > 6; });
    if( !nW ) return 0;
    std::vector<label> cellAt(nW), begin(nW + 1, 0);
    for( label c = 0; c < nCells; ++c ) if( number[c] >= 0 ) { cellAt[number[c]] = c; begin[number[c] + 1] = nAll[c]; }
    for( label i = 0; i < nW; ++i ) begin[i + 1] += begin[i];
    rawList<label> faceAt(begin[nW]);
    {
        std::vector<label> at(begin.begin(), begin.end() - 1);
        # ifdef USE_OMP
        # pragma omp parallel for num_threads(listThreads(nF)) schedule(static, 4096)
        # endif
        for( label f = 0; f < nF; ++f )
            for( const label c : {nfOwn[f], nfBoundary[f] ? label(-1) : nfNei[f]} )
                if( c >= 0 && number[c] >= 0 ) faceAt[__atomic_fetch_add(&at[number[c]], 1, __ATOMIC_RELAXED)] = f;
    }
    // (per cell of more than one body: the body of each of its faces, the largest 0, a hollow -1)
    std::vector<std::vector<label>> bodies(nW);
    # ifdef USE_OMP
    # pragma omp parallel num_threads(threadBudget::requested())
    # endif
    {
        std::vector<std::pair<unsigned long long, label>> edges;
        std::vector<label> set;
        # ifdef USE_OMP
        # pragma omp for schedule(dynamic, 256)
        # endif
        for( label i = 0; i < nW; ++i )
        {
            const label c = cellAt[i], n = begin[i + 1] - begin[i];
            label* fs = &faceAt[begin[i]];
            std::sort(fs, fs + n);
            edges.clear();
            set.resize(n);
            std::iota(set.begin(), set.end(), 0);
            auto root = [&](label x) { while( set[x] != x ) x = set[x] = set[set[x]]; return x; };
            for( label k = 0; k < n; ++k )
            {
                const poly& q = nf[fs[k]];
                for( size_t j = 0; j < q.size(); ++j ) edges.push_back({edgeKey(q[j], q[(j + 1) % q.size()]), k});
            }
            std::sort(edges.begin(), edges.end());
            label left = n;
            for( size_t j = 1; j < edges.size(); ++j )
                if( edges[j].first == edges[j - 1].first )
                {
                    const label x = root(edges[j].second), y = root(edges[j - 1].second);
                    if( x != y ) { set[max(x, y)] = min(x, y); --left; }
                }
            if( left < 2 ) continue;
            struct part { scalar V = 0; label size = 0; bool wall = true; };
            std::vector<part> parts(left);
            std::vector<label> body(n, -1);
            label nB = 0;
            const point o = P[nf[fs[0]][0]];
            for( label k = 0; k < n; ++k )
            {
                const label r = root(k), f = fs[k];
                body[k] = r == k ? nB++ : body[r];
                vector a; point ctr;
                polyGeometry(nf[f], P, a, ctr);
                part& b = parts[body[k]];
                b.V += (nfOwn[f] == c ? 1.0 : -1.0)*((ctr - o) & a)/3.0;
                ++b.size;
                b.wall = b.wall && nfBoundary[f];
            }
            label top = 0;
            for( label b = 1; b < nB; ++b ) if( parts[b].V > parts[top].V ) top = b;
            // (what is neither a body nor a hollow stays with the largest)
            bool any = false;
            std::vector<label> as(nB, 0);
            label next = 1;
            for( label b = 0; b < nB; ++b )
            {
                if( b == top || parts[b].size < 3 ) continue;
                if( parts[b].V < 0 && parts[b].wall ) as[b] = -1;
                else if( parts[b].size > 3 && !parts[b].wall && parts[b].V > 1e-9*parts[top].V ) as[b] = next++;
                any = any || as[b];
            }
            if( !any || !(parts[top].V > 0) ) continue;
            for( label& b : body ) b = as[b];
            bodies[i].swap(body);
        }
    }
    label nSplit = 0, nHollow = 0;
    std::vector<label> gone;
    for( label i = 0; i < nW; ++i )
    {
        if( bodies[i].empty() ) continue;
        const label c = cellAt[i], first = nCells - 1;
        bool hollow = false;
        for( label k = begin[i]; k < begin[i + 1]; ++k )
        {
            const label f = faceAt[k], b = bodies[i][k - begin[i]];
            if( !b ) continue;
            if( b < 0 ) { gone.push_back(f); hollow = true; continue; }
            const label cNew = first + b;
            while( nCells <= cNew ) { ++nCells; if( cellRef ) cellRef->push_back((*cellRef)[c]); }
            if( nfOwn[f] != c ) nfNei[f] = cNew;
            else if( nfBoundary[f] ) nfOwn[f] = cNew;
            else
            {
                // (the new cell has the higher label: it is the neighbour)
                nfOwn[f] = nfNei[f]; nfNei[f] = cNew;
                std::reverse(nf[f].begin(), nf[f].end());
            }
        }
        nSplit += nCells > first + 1;
        nHollow += hollow;
    }
    if( !gone.empty() )
    {
        rawList<char> keep;
        fillList(keep, nF, char(1));
        for( const label f : gone ) keep[f] = 0;
        compactFaces(keep, nf, nfOwn, nfNei, nfBoundary, nfPatch, nullptr);
    }
    if( nSplit ) Info<< who << ": " << nSplit << " cells were bodies that hang together at no edge; each is a cell now" << endl;
    if( nHollow ) Info<< who << ": " << nHollow << " cells had closed round a small bit of wall; it is filled" << endl;
    return nSplit + nHollow;
}

//- a face of a cell, and whether the cell owns it
struct cellFace { label first; bool second; };
typedef flatLists<cellFace> cellFaceLists;

//- the faces of each cell, (face, owner) in the order of the faces: the lists going through
//- the faces one after the other and appending each to its cells gives (a face is in a cell's
//- list once, or as owner before neighbour should it have one cell on both sides).
inline void cutCellFacesOfCells
(
    const std::vector<label>& nfOwn, const std::vector<label>& nfNei, const std::vector<char>& nfBoundary,
    const label nCells, cellFaceLists& cf
)
{
    cf.make
    (
        nCells, nfOwn.size(),
        [&](const label f, const auto& put)
        {
            put(nfOwn[f], cellFace{f, true});
            if( !nfBoundary[f] ) put(nfNei[f], cellFace{f, false});
        },
        [](const cellFace& x, const cellFace& y)
            { return x.first < y.first || (x.first == y.first && x.second && !y.second); }
    );
}

//- the faces round each point, in the order of the faces (a face that has the point twice
//- twice), as going through the faces one after the other gives them
inline void cutCellFacesOfPoints(const std::vector<poly>& nf, const label nP, flatLists<label>& pFaces)
{
    pFaces.make
    (
        nP, nf.size(),
        [&](const label f, const auto& put) { for( const label v : nf[f] ) put(v, f); },
        [](const label x, const label y) { return x < y; }
    );
}

//- local repair of faces that would fail checkMesh. Every bad face (and
//- every cell whose centre lies outside one of its faces) is handled by the
//- first change that brings its neighbourhood within the targets, tried in
//- this order:
//-   1. merge the two cells across the face, or one of them with another
//-      neighbour, or both with a third cell (agglomeration);
//-   2. move a free grid point of the cells (never a point on the surface);
//-   3. absorb a small wall cell into the wall (remove it: its other faces
//-      become wall), only while the wall stays a closed 2-manifold.
//- Failing that, the change that improves the neighbourhood most is taken.
//- Every candidate is scored with checkMesh's own skewness, non-orthogonality
//- and face-pyramid formulas, so nothing is accepted that makes things worse.
// Boundary points that may slide in their plane: by point, the plane's normal (zero: the point does not
// slide) and the border of the flat part among the point's own boundary faces, each edge of it as a point
// of the edge and the direction in the plane from the edge towards the point.
struct slidePlanes
{
    std::vector<vector> normal;
    std::vector<std::vector<std::pair<point, vector>>> border;
};

//- A stretch of the rounds of repairCutMesh. The first rounds do nearly all there is to do; after them
//  a round finds one or two changes and costs as much as the first, since it rebuilds the lists of the
//  whole mesh. (A high-lift wing, 12.8 million cells, small cells outside the layers: 73 860 cells above the
//  target after round 4, 73 196 after round 30, 3.4 s a round. Its final repair: a strip of 773 000 cells
//  along the thin edges, 40 rounds on one thread while the others waited, twice.) So the rounds can stop,
//  and go on from there on the places alone where something may still change (repairCutMeshParts). What
//  the rounds remember goes with them: how many were made, where the points started, how often a cell was
//  looked at, and the items that are settled: nothing to do at the last look, and nothing it read has
//  changed since. An item is named by its points in order (a face) or by -1 and its label (a cell).
struct repairPhase
{
    // in
    label start = 0;                                    // the rounds made before
    bool mayStop = false;
    label stopAt = -1;                                  // stop before this round (-1: as soon as few places are left)
    std::vector<point> base;                            // by point: where it started (empty: where it is)
    std::vector<label> looks;                           // by cell: the looks so far (empty: none)
    std::function<bool(const std::vector<label>&)> isSettled;
    std::function<bool()> reachedEdge;                  // whether a change has come to the edge of the part (empty: not asked)
    // out
    bool stopped = false;
    bool atEdge = false;                                // it has: the rounds stopped, the part is to be taken larger
    std::vector<label> active;                          // the cells of the items that are not settled
    std::vector<label> looksOut;
    std::vector<std::vector<label>> settledIn, settledOut;  // (of those given: the ones met; and those at the end)
};

//- the same for the whole mesh, between the stretches
struct repairProgress
{
    struct hash
    {
        size_t operator()(const std::vector<label>& v) const
        {
            size_t h = v.size();
            for( const label x : v ) h = h*1000003u + size_t(x);
            return h;
        }
    };
    typedef std::unordered_set<std::vector<label>, hash> items;
    label start = 0;
    std::vector<point> base;
    std::vector<label> looks;
    items settled;
    std::vector<label> active;
};

void repairCutMesh
(
    std::vector<point>& P,
    std::vector<poly>& nf, std::vector<label>& nfOwn, std::vector<label>& nfNei,
    std::vector<char>& nfBoundary, label& nCells,
    const std::vector<scalar>& maxMove,
    const cutCellMesher::repairSettings& rs,
    repairStats& st,
    std::vector<label>* nfPatch = nullptr,
    const slidePlanes* slideNormal = nullptr,          // boundary points: move in this plane
    const std::vector<char>* wallPatch = nullptr,      // by patch: cells may be absorbed into it
    std::vector<scalar>* cellRef = nullptr,            // by cell: the volume of the grid cell it was cut from
    // for repairCutMeshLocal, which runs this on a part of the mesh:
    std::vector<label>* faceTag = nullptr,             // by face: its label in the whole mesh (-1 on faces made here)
    std::vector<label>* cellTag = nullptr,             // by cell: its label at the start (-1 on cells made here)
    const std::vector<char>* frozenByTag = nullptr,    // by starting label: a cell that is only there as a neighbour
                                                       // (2: and that no change may touch)
    std::vector<label>* probeBad = nullptr,            // if given: only find the cells of what is above the targets
    const int mode = 0,                                // 1: without the closing statistics, 2: only those
    const label probeWholeAbove = -1,                  // with probeBad: more cells than this, and the repair of the
                                                       // whole mesh goes on from there (probeBad then holds -1 alone)
    const label probeRings = -1,                       // the same when the cells within probeRings + 1 rings (by
    const label probePartAbove = -1,                   // faces) of those found are more than probePartAbove
    repairPhase* phase = nullptr                       // a stretch of the rounds (see there)
)
{
    const scalar INVALID = 1e6;
    auto frozenCell = [&](const label c) -> bool
    {
        return frozenByTag && cellTag && (*cellTag)[c] >= 0 && (*frozenByTag)[(*cellTag)[c]];
    };
    // (a face between a part of a larger mesh and the rest of it: see repairSettings::rimPatch)
    const auto onRim = [&](const label f) -> bool
    {
        return rs.rimPatch >= 0 && nfPatch && nfBoundary[f] && (*nfPatch)[f] == rs.rimPatch;
    };
    // a point never ends up farther than maxMove from where it started,
    // however many rounds move it
    rawList<point> P0;
    if( mode != 2 ) copyList(P0, phase && phase->base.size() == P.size() ? phase->base : P);
    // a boundary face a cell may be absorbed into. With patch types known
    // (wallPatch: 2 wall, 1 plain patch, 0 constrained): never a symmetry,
    // cyclic, wedge or empty patch, which must keep its shape; a wall is
    // preferred over a plain patch (inlet, outlet) for the faces left behind
    auto absorbRank = [&](const label f) -> int
    {
        if( !wallPatch || !nfPatch || (*nfPatch)[f] < 0 ) return 2;
        return (*wallPatch)[(*nfPatch)[f]];
    };
    auto absorbable = [&](const label f) -> bool { return absorbRank(f) > 0; };
    std::vector<vector> fA;
    std::vector<point> fC;
    std::vector<point> CC;
    std::vector<scalar> VV;
    cellFaceLists cf;

    // checkMesh's skewness and non-orthogonality (primitiveMeshTools) as a
    // score: 1 at the target, INVALID for a wrong pyramid or orientation
    // (movedPoint at movedTo: one point taken at another place than P has it)
    auto internalScoreG = [&](const point& c, const poly& pts, const vector& S, const point& Ca,
                              const point& Cb, scalar* skewOut = nullptr, scalar* angleOut = nullptr,
                              const label movedPoint = -1, const point* movedTo = nullptr) -> scalar
    {
        if( mag(S) < VSMALL || (S & (c - Ca)) <= 0 || (S & (c - Cb)) >= 0 ) return INVALID;
        const vector d = Cb - Ca;
        const scalar dS = d & S;
        if( dS <= 0 ) return INVALID;
        const scalar cosA = dS/max(mag(d)*mag(S), VSMALL);
        const scalar angle = std::acos(min(scalar(1), cosA))*180/M_PI;
        const vector Cpf = c - Ca;
        const vector sv = Cpf - ((S & Cpf)/dS)*d;
        const vector svHat = sv/(mag(sv) + VSMALL);
        scalar fd = 0.2*mag(d) + VSMALL;
        for( const label v : pts ) fd = max(fd, mag(svHat & ((v == movedPoint ? *movedTo : P[v]) - c)));
        const scalar skew = mag(sv)/fd;
        if( skewOut ) *skewOut = skew;
        if( angleOut ) *angleOut = angle;
        return max(skew/rs.maxSkew, angle/rs.maxNonOrtho);
    };
    auto internalScore = [&](const label f, const vector& S, const point& Ca, const point& Cb,
                             scalar* skewOut = nullptr, scalar* angleOut = nullptr) -> scalar
    {
        return internalScoreG(fC[f], nf[f], S, Ca, Cb, skewOut, angleOut);
    };
    auto boundaryScoreG = [&](const point& c, const poly& pts, const vector& S, const point& Ca,
                              scalar* skewOut = nullptr,
                              const label movedPoint = -1, const point* movedTo = nullptr) -> scalar
    {
        const vector Cpf = c - Ca;
        if( mag(S) < VSMALL || (S & Cpf) <= 0 ) return INVALID;
        const vector n = S/mag(S);
        const vector d = n*(n & Cpf);
        const vector sv = Cpf - d;
        const vector svHat = sv/(mag(sv) + VSMALL);
        scalar fd = 0.4*mag(d) + VSMALL;
        for( const label v : pts ) fd = max(fd, mag(svHat & ((v == movedPoint ? *movedTo : P[v]) - c)));
        if( skewOut ) *skewOut = mag(sv)/fd;
        return mag(sv)/fd/rs.maxSkew;
    };
    auto boundaryScore = [&](const label f, const vector& S, const point& Ca, scalar* skewOut = nullptr) -> scalar
    {
        if( onRim(f) ) { if( skewOut ) *skewOut = 0; return 0; }
        return boundaryScoreG(fC[f], nf[f], S, Ca, skewOut);
    };
    // cell centre and volume (OpenFOAM's pyramid decomposition)
    auto cellGeom = [&](const cellFaceLists::range& faces, point& C, scalar& V)
    {
        point est = Zero;
        for( const auto& x : faces ) est += fC[x.first];
        est /= scalar(max(size_t(1), faces.size()));
        V = 0; vector sumVC = Zero;
        for( const auto& x : faces )
        {
            const vector a = x.second ? fA[x.first] : -fA[x.first];
            const scalar v = (a & (fC[x.first] - est))/3.0;
            V += v; sumVC += v*(0.75*fC[x.first] + 0.25*est);
        }
        C = mag(V) > VSMALL ? sumVC/V : est;
    };
    // checkMesh's aspect ratio (meshCheck::cellClosedness, 3D): the larger
    // of the area components' ratio and the hydraulic ratio; it fails above 1000
    auto cellAspect = [&](const cellFaceLists::range& faces, const scalar V) -> scalar
    {
        vector sm = Zero;
        for( const auto& x : faces ) sm += cmptMag(fA[x.first]);
        const scalar mn = min(sm.x(), min(sm.y(), sm.z())), mxc = max(sm.x(), max(sm.y(), sm.z()));
        const scalar v = max(scalar(1e-300), V);
        return max(mxc/(mn + 1e-150), (sm.x() + sm.y() + sm.z())/6.0/std::pow(v, 2.0/3.0));
    };
    auto aspectScore = [&](const cellFaceLists::range& faces, const scalar V)
    {
        return cellAspect(faces, V)/rs.maxAspect;
    };
    auto faceScore = [&](const label f) -> scalar
    {
        return nfBoundary[f]
            ? boundaryScore(f, fA[f], CC[nfOwn[f]])
            : internalScore(f, fA[f], CC[nfOwn[f]], CC[nfNei[f]]);
    };
    auto other = [&](const label f, const label c) { return nfOwn[f] == c ? nfNei[f] : nfOwn[f]; };
    // how much too small a cell is: above 1 when its volume is under
    // minVolumeFraction of the grid cell it was cut from (0 when that is
    // off or not known). Against its own grid cell, not its neighbours: a
    // regular cell next to a refinement-level change is an eighth of its
    // neighbour, and a boundary-layer cell is thin on purpose.
    auto smallScore = [&](const label c) -> scalar
    {
        // (the pass over the small cells alone judges them by smallRef below, and
        // their merges by the faces and shape of the merged cell alone)
        if( rs.smallCellsOnly ) return 0;
        if( rs.minVolumeFraction <= 0 || !cellRef || VV[c] <= 0 || c >= label(cellRef->size()) ) return 0;
        return rs.minVolumeFraction*(*cellRef)[c]/VV[c];
    };
    // smallCellsOnly: the volume a cell is judged against is that of its largest
    // face neighbour that takes part (a cell with a reference volume: the cells
    // of the cut and the columns made as one cell; layer cells, thin on purpose,
    // have none), each for no more than its own reference volume, so "small" is
    // what a mesh check calls a low volume ratio and a solver sees as a jump in
    // cell size. 0: the cell takes no part. A cell
    // with a negative reference volume is judged against that volume alone (a
    // column made as one cell: see the pass in cutCellMesher.C). The sign goes
    // with the cell through every renumbering, and a merge with a cell of the
    // cut ends it (remapCells keeps the largest value).
    // (Against the grid cell it was cut from, as minVolumeFraction does before
    // the columns, a corner between cells that are all small counted too: a
    // diffuser and a pipe along the grid, without one cell under a hundredth of
    // a neighbour, had such corners merged at the price of their faces' angles.)
    auto smallRef = [&](const label c, const label notThis = -1) -> scalar
    {
        if( !cellRef || c >= label(cellRef->size()) || (*cellRef)[c] == 0 ) return 0;
        if( (*cellRef)[c] < 0 ) return -(*cellRef)[c];
        scalar ref = 0;
        for( const auto& x : cf[c] )
        {
            if( nfBoundary[x.first] ) continue;
            const label o = nfOwn[x.first] == c ? nfNei[x.first] : nfOwn[x.first];
            if( o == notThis || o >= label(cellRef->size()) || (*cellRef)[o] == 0 ) continue;
            // (a neighbour counts for no more than its own reference volume, its grid cell:
            // a cell that has grown by merges made the cells beside it small in turn, and
            // took them in one a round, forty rounds of two seconds on 1.8 million cells)
            ref = max(ref, min(VV[o], mag((*cellRef)[o])));
        }
        return ref;
    };
    auto tooSmall = [&](const label c) -> scalar
    {
        if( rs.minVolumeFraction <= 0 || VV[c] <= 0 ) return 0;
        return rs.minVolumeFraction*smallRef(c)/VV[c];
    };
    // checkMesh's open cell: the faces' area vectors do not sum to nothing.
    // Every edge of such a cell can still be shared by two of its faces: a
    // small face folded over between two cells does it (propeller with
    // layers of the legacy family, 2026-11-28). The repair did not count
    // it, so it never merged the two cells, which removes the folded face.
    auto cellOpen = [&](const label c) -> bool
    {
        vector sum = Zero; scalar sumMag = 0;
        for( const auto& x : cf[c] )
        {
            sum += x.second ? fA[x.first] : vector(-fA[x.first]);
            sumMag += mag(fA[x.first]);
        }
        return sumMag > VSMALL && mag(sum) > 1e-6*sumMag;
    };
    auto cellScore = [&](const label c) -> scalar
    {
        // (checkMesh rejects a cell with fewer than four faces)
        if( VV[c] <= 0 || cf[c].size() < 4 || cellOpen(c) ) return INVALID;
        scalar s = max(aspectScore(cf[c], VV[c]), min(smallScore(c), 0.5*INVALID));
        for( const auto& x : cf[c] ) s = max(s, faceScore(x.first));
        return s;
    };

    std::vector<std::string> unresolved;
    // (how many of them the log lists; CFMESH_REPAIR_REPORTS in the environment asks for more)
    const label nUnresolvedShown = std::getenv("CFMESH_REPAIR_REPORTS") ? label(std::atoi(std::getenv("CFMESH_REPAIR_REPORTS"))) : label(12);
    // after rs.rounds rounds, carry on only while faces that fail checkMesh
    // remain (small skewness gains must not use up the rounds)
    const label hardRounds = 4*rs.rounds;
    // addressing and geometry are rebuilt only after a round that changed
    // the topology (a round of point moves keeps them up to date itself)
    bool rebuild = true;
    flatLists<label> pFaces;

    // What a look at a bad face or cell found nothing to do for is not
    // looked at again while nothing near it has changed. A round used to
    // go through every face and cell above the targets and try every merge,
    // move and absorption for it, also for those it could do nothing for
    // the round before: on a mesh with layer cells it cannot mend, 100
    // rounds of the same 300 to 2700 fruitless looks (propeller: 85 to 95 %
    // of the repair's time; a rotated cube with too thick layers: 108 s on
    // 30 000 cells). The outcome of a look depends on the cells it read:
    // those within three rings (by points) of the item's cells and of the
    // cells of its chain merges. Every change stamps the cells it wrote
    // (its own and those sharing a point with them); an item is passed over
    // while no cell it read carries a later stamp than its last look. The
    // changes made, and their order, are the same as without this.
    //   uid: a number per cell that survives the renumbering after merges
    struct quietItem { label stamp; std::vector<label> read; std::string report; };
    std::unordered_map<std::vector<label>, quietItem, repairProgress::hash> quiet;
    rawList<label> uid;
    if( mode != 2 ) countList(uid, nCells);
    label nextUid = nCells;
    rawList<label> changedStamp;                         // by uid
    if( mode != 2 ) fillList(changedStamp, nCells, label(0));
    label stamp = 0, allChangedStamp = 0;
    label nLooks = 0, nPassedOver = 0, nAhead = 0, nAgain = 0, nAgainFirst = 0, nAgainUsed = 0;
    // (of the last stretch of first looks: what part was still good in its turn, and how much the round then changed)
    scalar stretchUsed = 1; label changesThen = 0, changesLast = 0;
    label nCones = 0;       // wall faces handed to the neighbour on their side
    // time of a look by kind of change tried: combine faces, merges, moves, absorb, chain merges, pyramid split
    # ifdef USE_OMP
    // (one of many parts repaired at once, see repairCutMeshParts: on this one thread, and without a word)
    const bool oneOfMany = omp_in_parallel();
    const label nThreads = oneOfMany ? label(1) : max(label(1), label(threadBudget::requested()));
    auto threadNo = [oneOfMany]() -> label { return oneOfMany ? 0 : omp_get_thread_num(); };
    # else
    const bool oneOfMany = false;
    const label nThreads = 1;
    auto threadNo = []() -> label { return 0; };
    # endif
    std::vector<std::array<scalar, 6>> tKindT(nThreads, std::array<scalar, 6>{{0, 0, 0, 0, 0, 0}});
    std::vector<std::array<label, 6>> nKindT(nThreads, std::array<label, 6>{{0, 0, 0, 0, 0, 0}});
    const bool checkQuiet = getenv("CFMESH_REPAIR_CHECK_QUIET");
    const bool roundTrace = getenv("CFMESH_REPAIR_ROUNDS");
    // (CFMESH_REPAIR_AT="x y z r;x y z r": every change made within r of one of those places goes to the log)
    static const std::vector<std::pair<point, scalar>> traceAt = []()
    {
        std::vector<std::pair<point, scalar>> at;
        if( const char* text = std::getenv("CFMESH_REPAIR_AT") )
        {
            double x, y, z, r; int n = 0;
            while( std::sscanf(text, " %lf %lf %lf %lf%n", &x, &y, &z, &r, &n) == 4 )
            {
                at.push_back({point(x, y, z), scalar(r)});
                text += n;
                if( *text == ';' ) ++text;
            }
        }
        return at;
    }();
    label nQuietWrong = 0;
    const bool checkAhead = getenv("CFMESH_REPAIR_CHECK_AHEAD");
    label nAheadWrong = 0;
    // scratch of the searches for the cells within some rings of others, one per thread
    struct alignas(64) ringScratch { metLabels<char> cell, point; };
    std::vector<ringScratch> ringS(nThreads);
    label nEarly = 0;                                    // looks made at a round's start and taken in their turn
    label nRemade = 0, nRemadeUsed = 0;                  // of those made again in a batch (but the first of each), and taken
    double tEarly = 0;                                   // (wall time of making them)
    double tPre = 0, tDecide = 0, tQuietIn = 0, tMark = 0;   // (CFMESH_REPAIR_ROUNDS: where the choosing goes)
    // where the rounds' time goes (printed when the repair took a while)
    scalar tLists = 0, tGeometry = 0, tScores = 0, tChanges = 0, tApply = 0;
    // (and their CPU seconds, for CFMESH_TIMINGS; the same order)
    // (the looks of the choosing: one by one or made again at once, and those made ahead at once)
    scalar cpuSection[5] = {0, 0, 0, 0, 0}, cpuDecide = 0, tAhead = 0, cpuAhead = 0;
    scalar* const tSection[5] = {&tLists, &tGeometry, &tScores, &tChanges, &tApply};
    label fewestFailing = labelMax, sinceFewer = 0;
    // (how many rounds a place gets does not depend on what is elsewhere in the mesh: see localRepairRounds)
    const bool localRounds = cutCellMesher::localRepairRounds();
    // (limitDents: how often a place is looked at. One that cannot be mended is a place for the next mesh; with
    // something near it changing to and fro it was looked at in every round, 45 000 looks at 950 places, six
    // minutes. Counted by cell, so that it is the same in a window and in the whole mesh.)
    const label mostLooks = 10;
    std::vector<label> looksAt(rs.nextMesh && localRounds ? nCells : 0, 0);
    if( phase && !looksAt.empty() && phase->looks.size() == looksAt.size() ) looksAt = phase->looks;
    // (the small cells outside the layers: the merges of the first round, and whether the rounds have run out, see below)
    label firstRoundChanges = 0; bool smallDone = false;
    // (lists of a round, by face and by cell: their memory is kept from round to round)
    rawList<char> faceDead, touched, dropCell;
    rawList<label> into, cellPatch;
    auto wall = []() { return std::chrono::duration<double>(std::chrono::steady_clock::now().time_since_epoch()).count(); };
    for( label round = phase ? phase->start : label(0); round < hardRounds && mode != 2; ++round )
    {
        scalar tick = wall(), cpuTick = scopeTimer::cpuNow();
        auto lap = [&](scalar& sum)
        {
            const scalar now = wall(), cpu = scopeTimer::cpuNow();
            sum += now - tick; tick = now;
            for( int k = 0; k < 5; ++k ) if( tSection[k] == &sum ) cpuSection[k] += cpu - cpuTick;
            cpuTick = cpu;
        };
        const label nF = nf.size();
        if( rebuild )
        {
            // (inner lists are cleared, not reallocated; lists and geometry in parallel)
            cutCellFacesOfCells(nfOwn, nfNei, nfBoundary, nCells, cf);
            lap(tLists);
            fA.resize(nF); fC.resize(nF);
            # ifdef USE_OMP
            # pragma omp parallel for num_threads(threadBudget::requested()) schedule(static)
            # endif
            for( label f = 0; f < nF; ++f ) polyGeometry(nf[f], P, fA[f], fC[f]);
            CC.resize(nCells); VV.resize(nCells);
            # ifdef USE_OMP
            # pragma omp parallel for num_threads(threadBudget::requested()) schedule(static)
            # endif
            for( label c = 0; c < nCells; ++c ) cellGeom(cf[c], CC[c], VV[c]);
            lap(tGeometry);
            cutCellFacesOfPoints(nf, P.size(), pFaces);
            lap(tLists);
        }

        std::vector<std::pair<scalar, label>> bad;
        # ifdef USE_OMP
        # pragma omp parallel num_threads(threadBudget::requested())
        # endif
        {
            std::vector<std::pair<scalar, label>> mine;
            # ifdef USE_OMP
            # pragma omp for schedule(static) nowait
            # endif
            for( label f = 0; f < nF; ++f )
            {
                if( rs.smallCellsOnly ) continue;
                if( frozenByTag && frozenCell(nfOwn[f]) && (nfBoundary[f] || frozenCell(nfNei[f])) ) continue;
                const scalar s = faceScore(f);
                if( s > 1 ) mine.push_back({s, f});
            }
            # ifdef USE_OMP
            # pragma omp for schedule(static) nowait
            # endif
            for( label c = 0; c < nCells; ++c )
            {
                if( frozenByTag && frozenCell(c) ) continue;
                if( rs.smallCellsOnly )
                {
                    // (only the cells that are small and nothing else)
                    if( VV[c] > 0 && cf[c].size() >= 4 )
                    {
                        const scalar a = min(tooSmall(c), 0.5*INVALID);
                        if( a > 1 ) mine.push_back({a, -1 - c});
                    }
                    continue;
                }
                // (a cell of fewer than four faces is no cell, whatever its volume: checkMesh calls it illegal)
                if( VV[c] <= 0 || cf[c].size() < 4 || cellOpen(c) ) mine.push_back({2*INVALID, -1 - c});
                else
                {
                    const scalar a = max(aspectScore(cf[c], VV[c]), min(smallScore(c), 0.5*INVALID));
                    if( a > 1 ) mine.push_back({a, -1 - c});
                }
            }
            # ifdef USE_OMP
            # pragma omp critical(cutCellRepairBad)
            # endif
            bad.insert(bad.end(), mine.begin(), mine.end());
        }
        lap(tScores);
        // (sorted below by score, then label: the same order at any thread count)
        if( probeBad && !bad.empty() )
        {
            for( const auto& b : bad )
            {
                if( b.second < 0 ) { probeBad->push_back(-1 - b.second); continue; }
                probeBad->push_back(nfOwn[b.second]);
                if( !nfBoundary[b.second] ) probeBad->push_back(nfNei[b.second]);
            }
            std::sort(probeBad->begin(), probeBad->end());
            probeBad->erase(std::unique(probeBad->begin(), probeBad->end()), probeBad->end());
            // (too many for a part of the mesh: the repair of the whole mesh, which the caller
            // would start next on the same mesh with the same settings, goes on from here; the
            // lists, geometry and scores so far are those it would make first)
            if( probeWholeAbove < 0 ) return;
            bool goOn = label(probeBad->size()) > probeWholeAbove;
            if( !goOn && probeRings >= 0 && probePartAbove >= 0 )
            {
                // the part the caller would take out: these cells and those within probeRings + 1
                // rings of them, across internal faces (its rings, level by level); too large, and
                // it repairs the whole mesh instead
                std::vector<char> inPart(nCells, 0);
                std::vector<label> front(*probeBad), next;
                for( const label c : front ) inPart[c] = 1;
                label nPart = front.size();
                for( label k = 1; k <= probeRings + 1 && nPart <= probePartAbove; ++k )
                {
                    next.clear();
                    for( const label c : front )
                        for( const auto& x : cf[c] )
                        {
                            if( nfBoundary[x.first] ) continue;
                            const label o = other(x.first, c);
                            if( inPart[o] ) continue;
                            inPart[o] = 1;
                            next.push_back(o);
                        }
                    nPart += next.size();
                    front.swap(next);
                }
                goOn = nPart > probePartAbove;
            }
            if( !goOn ) return;
            probeBad->assign(1, label(-1));
            probeBad = nullptr;
        }
        // (the cells round a point, as the pass over the small cells outside the layers sees them:
        // CFMESH_SMALL_PROBE="x y z radius")
        if( rs.smallCellsOnly && std::getenv("CFMESH_SMALL_PROBE") )
        {
            double px = 0, py = 0, pz = 0, pr = 0;
            if( std::sscanf(std::getenv("CFMESH_SMALL_PROBE"), "%lf %lf %lf %lf", &px, &py, &pz, &pr) == 4 )
                for( label c = 0; c < nCells; ++c )
                {
                    if( mag(CC[c] - point(px, py, pz)) > pr ) continue;
                    Info<< "SMALLPROBE round " << round + 1 << " cell at " << CC[c] << " vol " << VV[c] << " reference "
                        << ((cellRef && c < label(cellRef->size())) ? (*cellRef)[c] : scalar(0)) << " judged against " << smallRef(c)
                        << " score " << tooSmall(c) << "; neighbours";
                    for( const auto& x : cf[c] )
                    {
                        if( nfBoundary[x.first] ) { Info<< " [wall]"; continue; }
                        const label o = nfOwn[x.first] == c ? nfNei[x.first] : nfOwn[x.first];
                        Info<< " [vol " << VV[o] << " reference " << ((cellRef && o < label(cellRef->size())) ? (*cellRef)[o] : scalar(0)) << "]";
                    }
                    Info<< endl;
                }
        }
        if( bad.empty() && !(round == 0 && nfPatch && !rs.uniteSmallOn.empty()) ) break;     // (the small boundary faces are united in the first round whatever the scores)
        // (the small cells outside the layers are no failures to go on for)
        if( rs.smallCellsOnly && (round >= rs.rounds || (smallDone && !localRounds)) ) break;
        if( round >= rs.rounds )
        {
            label nFail = 0;
            auto fails = [&](const std::pair<scalar, label>& b) -> bool
            {
                if( b.first >= INVALID ) return true;
                if( b.second < 0 ) return b.first*rs.maxAspect > 1000;
                const label f = b.second;
                scalar skew = 0, angle = 0;
                if( nfBoundary[f] ) boundaryScore(f, fA[f], CC[nfOwn[f]], &skew);
                else internalScore(f, fA[f], CC[nfOwn[f]], CC[nfNei[f]], &skew, &angle);
                return skew > 4 || angle >= 90;
            };
            if( localRounds )
            {
                // only what fails, and as many rounds again for it
                // (a third as many where what is left is a place for the next mesh: limitDents)
                if( round >= rs.rounds + (rs.nextMesh ? rs.rounds/3 : rs.rounds) ) break;
                bad.erase(std::remove_if(bad.begin(), bad.end(), [&](const std::pair<scalar, label>& b) { return !fails(b); }), bad.end());
                if( bad.empty() ) break;
            }
            for( const auto& b : bad ) if( fails(b) ) ++nFail;
            if( !nFail ) break;
            // Beyond the rounds asked for, the repair goes on only for
            // faces checkMesh would reject. Where their number has not come
            // down for ten rounds it will not: what is left is not the
            // repair's to mend (cells turned inside out by a layer split on
            // a poor surface, propeller 2026-11-28: 103 rounds of 3.5 s, on
            // a part of the mesh and again on the whole, changed nothing).
            if( nFail < fewestFailing ) { fewestFailing = nFail; sinceFewer = 0; }
            else if( ++sinceFewer >= 10 && !localRounds )
            {
                if( !oneOfMany ) Info<< "Repair: " << nFail << " faces or cells that checkMesh rejects have not become fewer in ten rounds"
                    << " (round " << round + 1 << "); the repair stops there" << endl;
                break;
            }
        }
        // A change at the edge of a part: all of it is made again, larger. A place with thousands of faces that
        // no change mends goes no further with it. (A car, 2588 faces round one cell of 104 faces: 60 s of all
        // threads up to the last round, then the same 60 s again.)
        if( phase && phase->reachedEdge && round > phase->start && bad.size() >= 500 && phase->reachedEdge() )
        {
            phase->atEdge = true;
            break;
        }
        // the rounds stop here, and go on where something may still change (see repairPhase)
        if( phase && phase->mayStop && round > phase->start + 1 && (phase->stopAt < 0 || round >= phase->stopAt) )
        {
            std::vector<label> act, key;
            for( const auto& b : bad )
            {
                label I[2] = {-1, -1};
                if( b.second < 0 ) I[0] = -1 - b.second;
                else { I[0] = nfOwn[b.second]; if( !nfBoundary[b.second] ) I[1] = nfNei[b.second]; }
                if( !looksAt.empty() )
                {
                    // (looked at as often as it may be: see lookedOut below)
                    bool out = true;
                    for( const label c : I )
                        if( c >= 0 && (uid[c] >= label(looksAt.size()) || looksAt[uid[c]] < mostLooks) ) out = false;
                    if( out ) continue;
                }
                if( b.second < 0 ) key = {label(-1), uid[I[0]]};
                else { key = nf[b.second]; std::sort(key.begin(), key.end()); }
                const auto it = quiet.find(key);
                bool same = it != quiet.end() && it->second.stamp >= allChangedStamp;
                if( same ) for( const label u : it->second.read ) if( changedStamp[u] > it->second.stamp ) { same = false; break; }
                if( same ) continue;
                for( const label c : I ) if( c >= 0 ) act.push_back(c);
            }
            std::sort(act.begin(), act.end());
            act.erase(std::unique(act.begin(), act.end()), act.end());
            if( phase->stopAt >= 0 || 2000.0*act.size() < nCells )
            {
                phase->active.swap(act);
                phase->stopped = true;
                phase->start = round;
                break;
            }
        }
        st.rounds = round + 1;
        std::sort(bad.rbegin(), bad.rend());
        // (a round over millions of cells can take a while: never go silent)
        if( !oneOfMany && (round % 10 == 9 || nCells > 2000000) )
            Info<< "Repair: round " << round + 1 << ", " << label(bad.size())
                << " faces or cells above the targets" << endl;
        if( roundTrace )
        {
            label nInvalid = 0, nCellItems = 0, nWallItems = 0;
            for( const auto& b : bad )
            {
                if( b.first >= INVALID ) ++nInvalid;
                if( b.second < 0 ) ++nCellItems; else if( nfBoundary[b.second] ) ++nWallItems;
            }
            Info<< "REPAIRROUND " << round + 1 << " cells " << nCells << " items " << label(bad.size()) << " (invalid " << nInvalid
                << ", cells " << nCellItems << ", wall faces " << nWallItems << "); so far merges " << st.merges << " group " << st.groupMerges
                << " chain " << st.chainMerges << " splits " << st.splits << " moves " << st.moves << " combined " << st.combined
                << " absorbed " << st.absorbed << "; times lists " << tLists << " geometry " << tGeometry << " scores " << tScores
                << " changes " << tChanges << " apply " << tApply << "; looks " << nLooks << " passed over " << nPassedOver << " ahead " << nAhead << " again " << nAgain
                << " early " << nEarly << " (made at once in " << tEarly << " s; made again in batches " << nRemade << ", taken " << nRemadeUsed
                << "); choosing: before the loop " << tPre
                << " one-by-one looks " << tDecide << " remembering quiet items " << tQuietIn << " marking changes " << tMark;
            {
                scalar tk[6] = {0, 0, 0, 0, 0, 0};
                for( label t = 0; t < nThreads; ++t ) for( int k = 0; k < 6; ++k ) tk[k] += tKindT[t][k];
                Info<< "; thread-seconds by kind: combine " << tk[0] << " merges " << tk[1] << " moves " << tk[2] << " absorb " << tk[3] << " chain " << tk[4] << " split " << tk[5] << endl;
            }
            if( round % 10 == 0 )
                for( size_t i = 0; i < bad.size(); i += max(size_t(1), bad.size()/12) )
                {
                    const auto& b = bad[i];
                    if( b.second < 0 ) Info<< "REPAIRITEM cell at " << CC[-1 - b.second] << " vol " << VV[-1 - b.second] << " faces " << label(cf[-1 - b.second].size()) << " score " << b.first << endl;
                    else
                    {
                        const label f = b.second;
                        scalar skew = 0, angle = 0;
                        if( nfBoundary[f] ) boundaryScore(f, fA[f], CC[nfOwn[f]], &skew);
                        else internalScore(f, fA[f], CC[nfOwn[f]], CC[nfNei[f]], &skew, &angle);
                        Info<< "REPAIRITEM " << (nfBoundary[f] ? "wall" : "internal") << " face at " << fC[f] << " area " << mag(fA[f]) << " points " << label(nf[f].size())
                            << " score " << b.first << " skew " << skew << " angle " << angle << " owner vol " << VV[nfOwn[f]] << " tag " << (cellTag ? (*cellTag)[nfOwn[f]] : -9);
                        if( !nfBoundary[f] ) Info<< " neighbour vol " << VV[nfNei[f]] << " tag " << (cellTag ? (*cellTag)[nfNei[f]] : -9) << " centres " << CC[nfOwn[f]] << CC[nfNei[f]];
                        Info<< endl;
                    }
                }
            if( round == 0 )
            {
                label nSkew = 0, nAngle = 0, nBoth = 0, nTagged = 0, nOneTagged = 0;
                for( const auto& b : bad )
                {
                    if( b.second < 0 || nfBoundary[b.second] ) continue;
                    const label f = b.second;
                    scalar skew = 0, angle = 0;
                    internalScore(f, fA[f], CC[nfOwn[f]], CC[nfNei[f]], &skew, &angle);
                    const bool sk = skew > rs.maxSkew, an = angle > rs.maxNonOrtho;
                    if( sk && an ) ++nBoth; else if( sk ) ++nSkew; else if( an ) ++nAngle;
                    if( cellTag )
                    {
                        const bool a = (*cellTag)[nfOwn[f]] >= 0, c2 = (*cellTag)[nfNei[f]] >= 0;
                        if( a && c2 ) ++nTagged; else if( a || c2 ) ++nOneTagged;
                    }
                }
                Info<< "REPAIRTARGETS skew " << rs.maxSkew << " angle " << rs.maxNonOrtho << " aspect " << rs.maxAspect << ": internal items over skew only " << nSkew
                    << ", angle only " << nAngle << ", both " << nBoth << "; between two tagged cells " << nTagged << ", one tagged " << nOneTagged << endl;
            }
        }

        // boundary edge use (only where the wall must stay a closed 2-manifold). Read only
        // where a cell is absorbed into the wall or dropped. The pass over the small cells
        // outside the layers never absorbs, and with no drop fraction never drops (its items
        // have a volume, and a drop then needs a share of the largest neighbour's): there it
        // goes without. The wall faces at an edge are counted when it is asked for, as they were
        // at the round's start, with what the cells removed since have changed. (A map of every
        // wall edge, built on one thread every round, was a seventh of a second a round on Rotor 37.)
        const bool countWallEdges = rs.keepManifold && !(rs.smallCellsOnly && rs.dropFraction <= 0);
        std::unordered_map<unsigned long long, label> bEdgeChange;
        std::unordered_map<label, poly> wallLoopBefore;     // the wall faces given another outline in this round, as they were
        auto setLoop = [&](const label f, const poly& loop)
        {
            if( countWallEdges && nfBoundary[f] ) wallLoopBefore.emplace(f, nf[f]);
            nf[f] = loop;
        };
        auto wallFacesAt = [&](const unsigned long long e) -> label
        {
            label n = 0, last = -1;
            if( countWallEdges )
                for( const label f : pFaces[label(e >> 32)] )
                {
                    if( !nfBoundary[f] || f == last ) continue;
                    last = f;
                    const auto it = wallLoopBefore.empty() ? wallLoopBefore.end() : wallLoopBefore.find(f);
                    const poly& L = it == wallLoopBefore.end() ? nf[f] : it->second;
                    for( size_t i = 0; i < L.size(); ++i ) if( edgeKey(L[i], L[(i + 1) % L.size()]) == e ) ++n;
                }
            const auto it = bEdgeChange.find(e);
            return it == bEdgeChange.end() ? n : n + it->second;
        };
        fillList(faceDead, nF, char(0));
        countList(into, nCells);
        fillList(touched, nCells, char(0));
        // (cells at the edge of a block, see repairCutMeshParts: as if a change of this round had touched them)
        // (and those on the rim of a part of a larger mesh)
        const auto held = [&](const label c) -> bool
        {
            if( frozenByTag && cellTag && (*cellTag)[c] >= 0 && (*frozenByTag)[(*cellTag)[c]] == 2 ) return true;
            if( rs.rimPatch >= 0 ) for( const auto& x : cf[c] ) if( onRim(x.first) ) return true;
            return false;
        };
        if( frozenByTag || rs.rimPatch >= 0 )
        {
            # ifdef USE_OMP
            # pragma omp parallel for num_threads(listThreads(nCells)) schedule(static, 4096)
            # endif
            for( label c = 0; c < nCells; ++c ) if( held(c) ) touched[c] = 1;
        }
        fillList(dropCell, nCells, char(0));
        // patch for the faces a removed cell leaves behind: that of its
        // largest wall face
        fillList(cellPatch, nfPatch ? nCells : 0, label(-1));
        auto replacementPatch = [&](const label c) -> label
        {
            label patch = -1;
            if( !nfPatch ) return patch;
            scalar best = -1; int bestRank = 0;
            for( const auto& y : cf[c] )
            {
                if( !nfBoundary[y.first] ) continue;
                const int rank = absorbRank(y.first);
                const scalar a = mag(fA[y.first]);
                if( rank > bestRank || (rank == bestRank && rank > 0 && a > best) )
                { best = a; bestRank = rank; patch = (*nfPatch)[y.first]; }
            }
            return patch;
        };
        auto removeCell = [&](const label c)
        {
            dropCell[c] = 1;
            if( nfPatch ) cellPatch[c] = replacementPatch(c);
        };
        auto replacementWithinDistance = [&](const label c)
        {
            if( rs.limitDents )
            {
                for( const auto& incident : cf[c] )
                    if( !nfBoundary[incident.first] )
                        for( const label v : nf[incident.first] )
                            if( !rs.withinWallDistance(P[v], -1, 0) )
                            {
                                if( !cutCellMesher::dentRefused() ) cutCellMesher::dentRefused() = true;
                                return false;
                            }
                return true;
            }
            if( rs.maxWallRepairDistance == 0 ) return true;
            const label patch = replacementPatch(c);
            if( patch < 0 || !rs.withinWallDistance ) return false;
            const auto nearWall = [&](const point& x)
            {
                return rs.withinWallDistance(x, patch, rs.maxWallRepairDistance);
            };
            for( const auto& incident : cf[c] )
            {
                const label f = incident.first;
                if( nfBoundary[f] )
                {
                    // A removal assigns just one patch to all exposed faces.
                    if( !absorbable(f) || (*nfPatch)[f] != patch ) return false;
                    continue;
                }
                const poly& face = nf[f];
                const point& centre = fC[f];
                if( !nearWall(centre) ) return false;
                for( size_t i = 0; i < face.size(); ++i )
                {
                    const point& a = P[face[i]];
                    const point& b = P[face[(i + 1) % face.size()]];
                    if( !nearWall(a) || !nearWall((a + b)/2)
                     || !nearWall((a + b + centre)/3) ) return false;
                }
            }
            return true;
        };
        // removing cell x keeps every wall edge at two wall faces
        auto wallStaysClosed = [&](const label x) -> bool
        {
            if( !rs.keepManifold ) return true;
            std::unordered_map<unsigned long long, label> delta;
            for( const auto& y : cf[x] )
            {
                const poly& pf = nf[y.first];
                const label dv = nfBoundary[y.first] ? -1 : 1;
                for( size_t i = 0; i < pf.size(); ++i ) delta[edgeKey(pf[i], pf[(i + 1) % pf.size()])] += dv;
            }
            for( const auto& kv : delta )
            {
                const label n = wallFacesAt(kv.first) + kv.second;
                if( n != 0 && n != 2 ) return false;
            }
            return true;
        };
        auto noteRemoved = [&](const label x)
        {
            if( !rs.keepManifold ) return;
            for( const auto& y : cf[x] )
            {
                const poly& pf = nf[y.first];
                const label dv = nfBoundary[y.first] ? -1 : 1;
                for( size_t i = 0; i < pf.size(); ++i ) bEdgeChange[edgeKey(pf[i], pf[(i + 1) % pf.size()])] += dv;
            }
        };
        label changes = 0, tinyChanges = 0;
        auto touch = [&](const label c)
        {
            touched[c] = 1;
            for( const auto& x : cf[c] ) if( !nfBoundary[x.first] ) touched[other(x.first, c)] = 1;
        };

        // a region's score: number of inverted faces, then the worst other
        // face (1 at the targets). Candidates are compared on the same faces
        // before and after, so a change that removes one of two inverted
        // faces counts as progress.
        struct rscore
        {
            label nInv = 0; scalar mx = 0;
            // (nOver: how many of the other faces and cells are over the targets)
            label nOver = 0;
            void add(const scalar sc, const scalar inv) { if( sc >= inv ) ++nInv; else { mx = max(mx, sc); if( sc > 1 ) ++nOver; } }
            bool pass() const { return nInv == 0 && mx <= 1; }
            scalar value(const scalar inv) const { return nInv*inv + mx; }
        };
        auto better = [](const rscore& a, const rscore& b)
        {
            return a.nInv < b.nInv || (a.nInv == b.nInv && a.mx < 0.995*b.mx);
        };
        rscore NOTALLOWED; NOTALLOWED.nInv = labelMax/2;
        // (a face's score, kept to the end of a look: the merges tried at one place share most of
        // their faces, and nothing changes while a look is made. One set per thread, each on
        // cache lines of its own: they are written to all the time.)
        struct scoreMemo { metLabels<scalar> val; std::vector<label> fs; bool on = false; label look = -1; };
        // (the lists a thread works with are its own for good: made for every place and round, one for each
        // thread that might take part, they would cost more than a small place does)
        auto memoHere = []() -> scoreMemo& { static thread_local scoreMemo M; return M; };
        // (a trial of this look, on whichever thread)
        struct inLook
        {
            scoreMemo& M; const bool on; const label look;
            inLook(scoreMemo& m, const label x) : M(m), on(m.on), look(m.look)
            {
                if( M.look != x ) { M.val.clear(); M.look = x; }
                M.on = true;
            }
            ~inLook()
            {
                if( on && M.look != look ) { M.val.clear(); M.look = look; }
                M.on = on;
            }
        };
        auto lookFaceScore = [&](const label f) -> scalar
        {
            scoreMemo& M = memoHere();
            if( !M.on ) return faceScore(f);
            bool isNew;
            scalar& s = M.val.at(f, isNew);
            if( isNew ) s = faceScore(f);
            return s;
        };
        auto scoreFaces = [&](const std::vector<label>& cells)
        {
            rscore r;
            std::vector<label>& fs = memoHere().fs;
            fs.clear();
            for( const label c : cells ) for( const auto& x : cf[c] ) fs.push_back(x.first);
            std::sort(fs.begin(), fs.end());
            fs.erase(std::unique(fs.begin(), fs.end()), fs.end());
            for( const label f : fs ) r.add(lookFaceScore(f), INVALID);
            for( const label c : cells )
            {
                if( VV[c] <= 0 || cf[c].size() < 4 || cellOpen(c) ) ++r.nInv;
                else r.add(max(aspectScore(cf[c], VV[c]), min(smallScore(c), 0.5*INVALID)), INVALID);
            }
            return r;
        };

        // merged cell set S. The merged cell's faces towards one neighbour
        // (or on one patch) that share an edge and lie in nearly one plane
        // are combined into one face: several thin strips become one face
        // with a lower skewness. ops (when given) receives the combinations
        // to apply with the merge.
        struct comboOp { label keep; std::vector<label> dead; poly loop; };
        const scalar combineCos = std::cos(8.0*M_PI/180.0);
        // partsOut (two values): the result's score without the non-orthogonality of its
        // internal faces, and the largest such angle in degrees
        // (its lists are kept by the thread: it is made thousands of times a round, and the maps and
        // small lists it built each time cost more than its arithmetic. Flat lists in the same
        // orders: the groups by key, the faces of a group and of an edge as they came, the
        // outline's edges sorted.)
        // (an outer face, oriented out of the merged cell. nb: neighbour cell, -1 boundary; its
        // points: loops[loop], or those of face f)
        struct vface { vector A; point c; label f, loop, nb; };
        struct mergeScratch
        {
            std::vector<cellFace> F;
            std::vector<label> comp, region, stack;
            std::vector<std::pair<long, label>> byKey;
            std::vector<std::pair<unsigned long long, label>> edgeFaces;
            std::vector<std::pair<label, label>> E, next, lost;
            std::vector<poly> loops;
            std::vector<vface> V;
        };
        auto evalMerge = [&](const std::vector<label>& S, rscore& before,
                             std::vector<comboOp>* ops = nullptr, scalar* volOut = nullptr,
                             scalar* partsOut = nullptr, bool* foldedWall = nullptr,
                             bool keepPanels = false) -> rscore
        {
            static thread_local mergeScratch W;
            before = scoreFaces(S);
            auto inS = [&](const label c) { return std::find(S.begin(), S.end(), c) != S.end(); };
            std::vector<cellFace>& F = W.F;
            F.clear();
            for( const label c : S )
                for( const auto& x : cf[c] )
                    if( nfBoundary[x.first] || !inS(other(x.first, c)) ) F.push_back(x);
            const label nFo = F.size();
            // groups of faces with the same neighbour / patch
            std::vector<label>& comp = W.comp;
            comp.assign(nFo, -1);
            std::vector<vface>& V = W.V;
            V.clear();
            W.loops.clear();
            std::vector<std::pair<long, label>>& byKey = W.byKey;
            byKey.clear();
            for( label i = 0; i < nFo; ++i )
            {
                const label f = F[i].first;
                const long key = nfBoundary[f] ? -2 - long(nfPatch ? (*nfPatch)[f] : 0)
                                               : long(F[i].second ? nfNei[f] : nfOwn[f]);
                byKey.push_back({key, i});
            }
            // (by key, and in each group by face as they came)
            std::sort(byKey.begin(), byKey.end());
            auto outward = [&](const label i) -> vector { return F[i].second ? fA[F[i].first] : vector(-fA[F[i].first]); };
            std::vector<std::pair<label, label>>& facesLostBy = W.lost;     // neighbour cell: faces it loses to combinations in this merge
            facesLostBy.clear();
            for( size_t gs = 0; gs < byKey.size(); )
            {
                size_t ge = gs + 1;
                while( ge < byKey.size() && byKey[ge].first == byKey[gs].first ) ++ge;
                const long key = byKey[gs].first;
                const size_t g0 = gs, gn = ge - gs;
                gs = ge;
                auto gAt = [&](const size_t k) { return byKey[g0 + k].second; };
                if( gn < 2 || ((rs.keepBoundaryFaces || keepPanels) && nfBoundary[F[gAt(0)].first]) ) continue;
                // grow regions of edge-connected faces within combineCos of the seed's normal
                std::vector<std::pair<unsigned long long, label>>& edgeFaces = W.edgeFaces;
                edgeFaces.clear();
                for( size_t k = 0; k < gn; ++k )
                {
                    const label i = gAt(k);
                    const poly& pf = nf[F[i].first];
                    for( size_t m = 0; m < pf.size(); ++m ) edgeFaces.push_back({edgeKey(pf[m], pf[(m + 1) % pf.size()]), i});
                }
                // (sorted: the faces of an edge stay in the order they came, by face)
                std::sort(edgeFaces.begin(), edgeFaces.end());
                for( size_t gk = 0; gk < gn; ++gk )
                {
                    const label seed = gAt(gk);
                    if( comp[seed] >= 0 ) continue;
                    const vector n0 = outward(seed)/max(mag(outward(seed)), VSMALL);
                    std::vector<label>& region = W.region;
                    std::vector<label>& stack = W.stack;
                    region.assign(1, seed); stack.assign(1, seed);
                    comp[seed] = seed;
                    while( !stack.empty() )
                    {
                        const label i = stack.back(); stack.pop_back();
                        const poly& pf = nf[F[i].first];
                        for( size_t k = 0; k < pf.size(); ++k )
                        {
                            const unsigned long long ek = edgeKey(pf[k], pf[(k + 1) % pf.size()]);
                            for
                            (
                                auto it = std::lower_bound(edgeFaces.begin(), edgeFaces.end(), std::pair<unsigned long long, label>(ek, labelMin));
                                it != edgeFaces.end() && it->first == ek;
                                ++it
                            )
                            {
                                const label j = it->second;
                                if( comp[j] >= 0 ) continue;
                                const vector aj = outward(j);
                                if( (aj & n0) < combineCos*mag(aj) ) continue;
                                comp[j] = seed; region.push_back(j); stack.push_back(j);
                            }
                        }
                    }
                    if( region.size() < 2 ) { comp[seed] = -1; continue; }
                    // outline of the region (directed edges out of S; shared edges cancel)
                    std::vector<std::pair<label, label>>& E = W.E;
                    E.clear();
                    for( const label i : region )
                    {
                        const poly& pf = nf[F[i].first];
                        const size_t n = pf.size();
                        for( size_t k = 0; k < n; ++k )
                        {
                            if( F[i].second ) E.push_back({pf[k], pf[(k + 1) % n]});
                            else E.push_back({pf[n - 1 - k], pf[(2*n - 2 - k) % n]});
                        }
                    }
                    std::sort(E.begin(), E.end());
                    E.erase(std::unique(E.begin(), E.end()), E.end());
                    std::vector<std::pair<label, label>>& next = W.next;      // sorted by its first point
                    next.clear();
                    bool ok = true;
                    for( const auto& e : E )
                    {
                        if( std::binary_search(E.begin(), E.end(), std::pair<label, label>(e.second, e.first)) ) continue;
                        if( !next.empty() && next.back().first == e.first ) { ok = false; break; }
                        next.push_back(e);
                    }
                    auto nextOf = [&](const label v) -> label
                    {
                        const auto it = std::lower_bound(next.begin(), next.end(), std::pair<label, label>(v, labelMin));
                        return (it != next.end() && it->first == v) ? it->second : label(-1);
                    };
                    poly loop;
                    if( ok && next.size() >= 3 )
                    {
                        label v = next.front().first;
                        for( size_t k = 0; k <= next.size(); ++k )
                        {
                            loop.push_back(v);
                            const label w = nextOf(v);
                            if( w < 0 ) { ok = false; break; }
                            v = w;
                            if( v == loop[0] ) break;
                        }
                        if( ok && (loop.size() != next.size() || v != loop[0]) ) ok = false;
                    }
                    else ok = false;
                    // points that leave the outline may only be used by the
                    // region's faces and by faces inside the merged cell
                    if( ok )
                        for( const label i : region )
                        {
                            for( const label w : nf[F[i].first] )
                            {
                                if( nextOf(w) >= 0 ) continue;
                                for( const label q : pFaces[w] )
                                {
                                    bool mine = !nfBoundary[q] && inS(nfOwn[q]) && inS(nfNei[q]);
                                    for( const label r : region ) if( F[r].first == q ) mine = true;
                                    if( !mine || faceDead[q] ) { ok = false; break; }
                                }
                                if( !ok ) break;
                            }
                            if( !ok ) break;
                        }
                    // the cell on the other side keeps at least four faces
                    // (the side triangles of a flat pyramid split, combined
                    // pair by pair, left it with three: illegal for checkMesh)
                    if( ok && !nfBoundary[F[seed].first] )
                    {
                        const label other = label(key);
                        label live = 0;
                        for( const auto& y : cf[other] ) if( !faceDead[y.first] ) ++live;
                        size_t at = 0;
                        while( at < facesLostBy.size() && facesLostBy[at].first != other ) ++at;
                        if( at == facesLostBy.size() ) facesLostBy.push_back({other, 0});
                        label& lost = facesLostBy[at].second;
                        if( live - lost - label(region.size() - 1) < 4 ) ok = false;
                        else lost += label(region.size() - 1);
                    }
                    // before layer columns are built, boundary faces are
                    // not combined into a face with a corner that turns
                    // back by more than 30 degrees. (Two cells of different
                    // size merged at the layers' outer edge gave an
                    // L-shaped face there; no column of layer cells stands
                    // on such a face, and the wall was left at the layers'
                    // outer edge: 1.7 % of a ramp's layered wall.) Left
                    // apart, they are two faces of the merged cell on the
                    // same patch. (Refusing every face that is not convex
                    // put pits back on a sphere: 0.2 -> 3 % of its wall.)
                    if( ok && rs.convexBoundaryCombines && nfBoundary[F[seed].first] )
                    {
                        vector a; point c;
                        polyGeometry(loop, P, a, c);
                        const vector nHat = a/max(mag(a), VSMALL);
                        for( size_t k = 0; k < loop.size() && ok; ++k )
                        {
                            const vector e0 = P[loop[(k + 1) % loop.size()]] - P[loop[k]];
                            const vector e1 = P[loop[(k + 2) % loop.size()]] - P[loop[(k + 1) % loop.size()]];
                            if( ((e0 ^ e1) & nHat) < -0.5*mag(e0)*mag(e1) ) ok = false;
                        }
                    }
                    if( !ok ) { for( const label i : region ) comp[i] = -1; continue; }
                    vface vf;
                    polyGeometry(loop, P, vf.A, vf.c);
                    vf.f = -1; vf.loop = W.loops.size();
                    vf.nb = nfBoundary[F[seed].first] ? label(-1) : label(key);
                    V.push_back(vf);
                    if( ops )
                    {
                        comboOp op;
                        op.keep = F[seed].first;
                        for( const label i : region ) if( i != seed ) op.dead.push_back(F[i].first);
                        op.loop = loop;
                        if( !F[seed].second ) std::reverse(op.loop.begin(), op.loop.end());
                        ops->push_back(op);
                    }
                    W.loops.push_back(std::move(loop));
                }
            }
            for( label i = 0; i < nFo; ++i )
            {
                if( comp[i] >= 0 ) continue;
                const label f = F[i].first;
                V.push_back({outward(i), fC[f], f, label(-1), nfBoundary[f] ? label(-1) : (F[i].second ? nfNei[f] : nfOwn[f])});
            }
            auto ptsOf = [&](const vface& x) -> const poly& { return x.loop >= 0 ? W.loops[x.loop] : nf[x.f]; };
            // centre and volume of the merged cell from its (combined) faces
            point est = Zero;
            for( const vface& x : V ) est += x.c;
            est /= scalar(max(size_t(1), V.size()));
            scalar vol = 0; vector sumVC = Zero; vector sm = Zero;
            for( const vface& x : V )
            {
                const scalar v = (x.A & (x.c - est))/3.0;
                vol += v; sumVC += v*(0.75*x.c + 0.25*est);
                sm += cmptMag(x.A);
            }
            const point C = mag(vol) > VSMALL ? point(sumVC/vol) : est;
            if( volOut ) *volOut = vol;
            rscore r;
            scalar noAngle = 0, angleMax = 0;
            // (an open cell stays one unless the merge takes the folded face away)
            vector sumOut = Zero; scalar sumOutMag = 0;
            for( const vface& x : V ) { sumOut += x.A; sumOutMag += mag(x.A); }
            const bool openAfter = sumOutMag > VSMALL && mag(sumOut) > 1e-6*sumOutMag;
            // a cell needs four faces (combining can leave fewer)
            if( vol <= 0 || V.size() < 4 || openAfter ) ++r.nInv;
            else
            {
                const scalar mn = min(sm.x(), min(sm.y(), sm.z())), mxc = max(sm.x(), max(sm.y(), sm.z()));
                r.add(max(mxc/(mn + 1e-150), (sm.x() + sm.y() + sm.z())/6.0/std::pow(vol, 2.0/3.0))/rs.maxAspect, INVALID);
                noAngle = r.mx;
                // the merged cell against the largest grid cell in it
                if( rs.minVolumeFraction > 0 && cellRef && !rs.smallCellsOnly )
                {
                    scalar vRef = 0;
                    for( const label c : S ) if( c < label(cellRef->size()) ) vRef = max(vRef, (*cellRef)[c]);
                    r.add(min(rs.minVolumeFraction*vRef/vol, 0.5*INVALID), INVALID);
                }
            }
            for( const vface& x : V )
            {
                if( x.nb < 0 )
                {
                    if( foldedWall && (keepPanels || x.loop>=0)
                     && !localRepair::decomposes(ptsOf(x),P,x.c,C,C,false) )
                        *foldedWall=true;
                    const scalar sc = boundaryScoreG(x.c, ptsOf(x), x.A, C);
                    r.add(sc, INVALID);
                    if( sc < INVALID ) noAngle = max(noAngle, sc);
                }
                else
                {
                    scalar skew = 0, angle = 0;
                    const scalar sc = internalScoreG(x.c, ptsOf(x), x.A, C, CC[x.nb], &skew, &angle);
                    r.add(sc, INVALID);
                    if( sc < INVALID ) { noAngle = max(noAngle, skew/rs.maxSkew); angleMax = max(angleMax, angle); }
                }
            }
            if( partsOut ) { partsOut[0] = noAngle; partsOut[1] = angleMax; }
            return r;
        };
        auto largestNeighbourVol = [&](const label c) -> scalar
        {
            scalar v = 0;
            for( const auto& x : cf[c] ) if( !nfBoundary[x.first] ) v = max(v, VV[other(x.first, c)]);
            return v;
        };
        // At a refinement transition an uncut fine cell can be one eighth
        // of its coarse neighbour. Use the parent cube when judging whether
        // removing this cell would displace the wall by a whole local cell.
        // (the places where no cell is taken out at the wall: see keepWallCells)
        auto keptAt = [&](const label c) -> bool { return !rs.limitDents && cutCellMesher::keepWallCellsAt(CC[c]); };
        auto substantialWallCell = [&](const label c) -> bool
        {
            scalar reference = largestNeighbourVol(c);
            if( cellRef && c < label(cellRef->size()) && (*cellRef)[c] > 0 )
                reference = min(reference, (*cellRef)[c]);
            return VV[c] >= (keptAt(c) ? scalar(0) : rs.absorbFraction)*reference;
        };
        // depth of the pit that absorbing cell x would leave on a layered
        // wall, measured along the wall normal and added to that of a pit
        // x already stands in; limit: the depth from which it counts as a
        // layer column (0: x is on no layered wall)
        std::vector<scalar> pitDepth;                // per point: depth of the pit it lies in
        // (A cell with wall faces on a layered wall and on another, a column at a junction with a wall
        // without layers whose side lies in that wall: its pit is measured from the faces on the layered
        // wall, their normal, width and reach. With every wall face such a column was measured across its
        // side: 85 mm high, it counted as a pit 10 to 20 mm deep, and the final repair took it into the wall
        // at 1.01 times a target, the sides of the columns round it left standing in the flow as a lump.)
        auto onLayeredWall = [&](const label f) -> bool
        {
            const label pI = (*nfPatch)[f];
            return pI >= 0 && pI < label(rs.columnDepth.size()) && rs.columnDepth[pI] > 0;
        };
        auto pitDepthOf = [&](const label x, scalar& limit) -> scalar
        {
            vector nw(vector::zero);
            scalar base = 0;
            limit = 0;
            for( const auto& y : cf[x] )
            {
                if( !nfBoundary[y.first] ) continue;
                if( onLayeredWall(y.first) ) nw += fA[y.first];
                const label pI = (*nfPatch)[y.first];
                if( pI >= 0 && pI < label(rs.columnDepth.size()) ) limit = max(limit, rs.columnDepth[pI]);
                for( const label v : nf[y.first] )
                    if( v < label(pitDepth.size()) ) base = max(base, pitDepth[v]);
            }
            const scalar m = mag(nw);
            if( limit <= 0 || m <= VSMALL ) { limit = 0; return 0; }
            const scalar full = limit;
            // no deeper than twice the width of the wall it stands on
            limit = min(limit, 2*std::sqrt(m));
            nw /= m;
            scalar lo = GREAT, hi = -GREAT;
            for( const auto& y : cf[x] )
                for( const label v : nf[y.first] )
                {
                    const scalar d = nw & P[v];
                    lo = min(lo, d); hi = max(hi, d);
                }
            // and how far the cell reaches from its wall faces, whatever the
            // direction: the cell of a fan wrapped round a knife edge stands
            // on a small wall face at one end and is flat along that face's
            // normal, yet absorbed it leaves the layers' outer edge as wall
            // all round the edge. (Rotor 37, a blade's leading edge: such a
            // cell 0.19 mm across, its wall face skewed 7; absorbed, a lump
            // 0.45 mm high across the edge, where a split behind the wall
            // face left everything within the targets.) Only a cell that
            // reaches as far as the layers are thick: measured against the
            // width of the wall face instead, slivers at a propeller's tip
            // counted as columns and were kept, 0.2 mm off the surface.
            scalar reach = 0;
            for( const auto& y : cf[x] )
            {
                if( nfBoundary[y.first] ) continue;
                for( const label v : nf[y.first] )
                {
                    scalar d2 = GREAT;
                    for( const auto& z : cf[x] )
                        if( nfBoundary[z.first] && onLayeredWall(z.first) )
                            for( const label w : nf[z.first] ) d2 = min(d2, magSqr(P[v] - P[w]));
                    if( d2 < GREAT ) reach = max(reach, d2);
                }
            }
            reach = std::sqrt(reach);
            return base + (reach >= full ? max(hi - lo, reach) : hi - lo);
        };
        // absorbing cell x into the wall
        auto evalAbsorb = [&](const label x, const scalar fraction, rscore& before) -> rscore
        {
            before = scoreFaces({x});
            bool onWall = false;
            for( const auto& y : cf[x] ) if( nfBoundary[y.first] && absorbable(y.first) ) onWall = true;
            if( !onWall ) return NOTALLOWED;
            // size compared with the cells up to two layers away (a small
            // wall cell may touch only thinner layer cells)
            scalar ref = largestNeighbourVol(x);
            for( const auto& y : cf[x] )
                if( !nfBoundary[y.first] ) ref = max(ref, largestNeighbourVol(other(y.first, x)));
            if( VV[x] > 0 && VV[x] >= fraction*ref ) return NOTALLOWED;
            if( !wallStaysClosed(x) ) return NOTALLOWED;
            // A whole boundary-layer column is not absorbed: a cell that
            // stands on a layered wall and is about as tall as that wall's
            // layers. Its pit would be as deep as the layers, with sides
            // standing on end as wall. (Sphere with 10 offset layers: the
            // final repair absorbed 80 column cells and left 26 % of the
            // sphere's faces as pit walls, its area 37 % too large, on a
            // mesh that passed.) Shape alone does not tell a column from a
            // sliver: a limit on height against volume, with or without an
            // exemption for cells small beside their neighbours, left skew
            // faces in Rotor37's tip gap and the layered mesh failed.
            // A column that is badly broken (more than 1.5 times a target,
            // or invalid) may still go: in Rotor37's tip gap some are, and
            // nothing else removes them. The sphere's were absorbed at 1.0
            // to 1.2 times the target, where other repairs do as well.
            // The depth counted is that of the whole pit: a column taken
            // piece by piece (first the lowest layer cells, merged up the
            // stack by an earlier repair, then the cell above them) is a
            // column all the same, and a pit much deeper than it is wide
            // has its sides standing on end as wall whatever the layers'
            // thickness. (Sphere, 10 layers 8 cells thick: 39 such absorbs
            // left 2.9 % of the sphere's area as pit walls.)
            if( !rs.columnDepth.empty() && nfPatch && before.value(INVALID) <= 1.5 )
            {
                scalar limit = 0;
                const scalar depth = pitDepthOf(x, limit);
                if( limit > 0 && depth >= limit ) return NOTALLOWED;
            }
            // A cell with a sharp edge of the surface between its wall faces
            // is kept as well: absorbed, it takes the edge with it and
            // leaves a pit with grid faces for walls.
            // (unless it fails checkMesh as it is: skewness above 4,
            // non-orthogonality of 90 or more, inverted)
            bool sharpKept = rs.keepSharpEdges && before.value(INVALID) <= 1.5;
            if( sharpKept )
            {
                if( VV[x] <= 0 ) sharpKept = false;
                for( const auto& y : cf[x] )
                {
                    if( !sharpKept ) break;
                    const label f = y.first;
                    scalar skew = 0, angle = 0;
                    const scalar sc = nfBoundary[f]
                        ? boundaryScore(f, fA[f], CC[nfOwn[f]], &skew)
                        : internalScore(f, fA[f], CC[nfOwn[f]], CC[nfNei[f]], &skew, &angle);
                    if( sc >= INVALID || skew > 4 || angle >= 90 ) sharpKept = false;
                }
            }
            if( sharpKept )
            {
                std::vector<vector> wn;
                for( const auto& y : cf[x] )
                {
                    if( !nfBoundary[y.first] || !(mag(fA[y.first]) > VSMALL) ) continue;
                    if( !rs.sharpOn.empty() )
                    {
                        const label pI = nfPatch ? (*nfPatch)[y.first] : -1;
                        if( pI < 0 || pI >= label(rs.sharpOn.size()) || !rs.sharpOn[pI] ) continue;
                    }
                    wn.push_back(fA[y.first]/mag(fA[y.first]));
                }
                for( size_t i = 0; i < wn.size(); ++i )
                    for( size_t j = i + 1; j < wn.size(); ++j )
                        if( (wn[i] & wn[j]) < 0.866 ) return NOTALLOWED;
            }
            rscore r;
            for( const auto& y : cf[x] )
            {
                const label f = y.first;
                if( nfBoundary[f] ) continue;
                const label o = other(f, x);
                // the face becomes wall of o, pointing out of o
                r.add(boundaryScore(f, nfOwn[f] == o ? fA[f] : vector(-fA[f]), CC[o]), INVALID);
            }
            return replacementWithinDistance(x) ? r : NOTALLOWED;
        };
        // point p moved to x (scored beside the mesh: nothing is changed)
        // What is the same for every position tried for one point: its cells
        // and their score now, the faces of those cells, and for each of them
        // its place among the faces at the point (-1: not one of them). One
        // set per thread: several looks can run at once.
        label movesSeen = nextLook();                       // (the state of the mesh they were made for)
        struct moveCache
        {
            label pt = -1, seen = -1;                       // the point, and movesSeen
            std::vector<label> cells;                       // sorted
            rscore before;
            std::vector<label> faces;                       // the cells' faces, sorted
            std::vector<label> faceAt;                      // per such face: index among pFaces[point], or -1
            std::vector<std::vector<label>> cellFaceAt;     // per cell, per face of it: the same
            std::vector<std::pair<scalar, label>> order;    // the faces (their place in faces) and the cells (-1 - place
                                                            // in cells), those that score worst as they are first
            std::vector<label> ownAt, neiAt;                // per such face: place of its cells in cells, or -1
            // (scratch; lAt, cAt: the try the face at the point, or the cell, was last worked out for)
            std::vector<vector> lA; std::vector<point> lC, lCC, Q; std::vector<scalar> lVV; poly idx;
            std::vector<label> lAt, cAt; label now = 0;
        };
        // The score round point p with the point at x. least: the best of the places tried for p so far. A move is only
        // ever chosen when it brings all within the targets or betters the worst, more than the others do: one that can
        // no longer do either is left as it is found (its score is then that of a part of the faces). What scores worst
        // now comes first, and most moves end there.
        auto evalMove = [&](const label p, const point& x, rscore& before, const rscore* least = nullptr) -> rscore
        {
            static thread_local moveCache mc;
            const auto F = pFaces[p];
            if( p != mc.pt || movesSeen != mc.seen )
            {
                mc.cells.clear();
                for( const label f : F )
                {
                    mc.cells.push_back(nfOwn[f]);
                    if( !nfBoundary[f] ) mc.cells.push_back(nfNei[f]);
                }
                std::sort(mc.cells.begin(), mc.cells.end());
                mc.cells.erase(std::unique(mc.cells.begin(), mc.cells.end()), mc.cells.end());
                mc.before = scoreFaces(mc.cells);
                auto at = [&](const label f) -> label
                {
                    for( size_t k = 0; k < F.size(); ++k ) if( F[k] == f ) return k;
                    return -1;
                };
                mc.faces.clear();
                mc.cellFaceAt.resize(mc.cells.size());
                for( size_t m = 0; m < mc.cells.size(); ++m )
                {
                    const auto& faces = cf[mc.cells[m]];
                    mc.cellFaceAt[m].resize(faces.size());
                    for( size_t i = 0; i < faces.size(); ++i )
                    {
                        mc.faces.push_back(faces[i].first);
                        mc.cellFaceAt[m][i] = at(faces[i].first);
                    }
                }
                std::sort(mc.faces.begin(), mc.faces.end());
                mc.faces.erase(std::unique(mc.faces.begin(), mc.faces.end()), mc.faces.end());
                mc.faceAt.resize(mc.faces.size()); mc.ownAt.resize(mc.faces.size()); mc.neiAt.resize(mc.faces.size());
                const auto cellAt = [&](const label c) -> label
                {
                    const auto it = std::lower_bound(mc.cells.begin(), mc.cells.end(), c);
                    return it != mc.cells.end() && *it == c ? label(it - mc.cells.begin()) : label(-1);
                };
                mc.order.clear();
                for( size_t k = 0; k < mc.faces.size(); ++k )
                {
                    const label f = mc.faces[k];
                    mc.faceAt[k] = at(f);
                    mc.ownAt[k] = cellAt(nfOwn[f]);
                    mc.neiAt[k] = nfBoundary[f] ? label(-1) : cellAt(nfNei[f]);
                    mc.order.push_back(std::make_pair(-lookFaceScore(f), label(k)));
                }
                for( size_t m = 0; m < mc.cells.size(); ++m )
                {
                    const label c = mc.cells[m];
                    const bool wrong = VV[c] <= 0 || cf[c].size() < 4 || cellOpen(c);
                    mc.order.push_back(std::make_pair(wrong ? -INVALID : -max(aspectScore(cf[c], VV[c]), min(smallScore(c), 0.5*INVALID)), -1 - label(m)));
                }
                std::sort(mc.order.begin(), mc.order.end());
                mc.lA.resize(F.size()); mc.lC.resize(F.size()); mc.lCC.resize(mc.cells.size()); mc.lVV.resize(mc.cells.size());
                mc.lAt.assign(F.size(), 0); mc.cAt.assign(mc.cells.size(), 0); mc.now = 0;
                mc.pt = p; mc.seen = movesSeen;
            }
            const std::vector<label>& cs = mc.cells;
            before = mc.before;
            // The faces at p and the cells at p with the point at x, worked
            // out beside the mesh's own values, which stay as they are (the
            // point used to be moved, scored and put back: no two looks could
            // run at once). The arithmetic is that of polyGeometry, cellGeom
            // and scoreFaces, operation for operation.
            std::vector<vector>& lA = mc.lA; std::vector<point>& lC = mc.lC;
            std::vector<point>& lCC = mc.lCC; std::vector<scalar>& lVV = mc.lVV;
            const label now = ++mc.now;
            const auto needFace = [&](const label k)
            {
                if( mc.lAt[k] == now ) return;
                mc.lAt[k] = now;
                const poly& pf = nf[F[k]];
                mc.Q.resize(pf.size()); mc.idx.resize(pf.size());
                for( size_t i = 0; i < pf.size(); ++i ) { mc.Q[i] = pf[i] == p ? x : P[pf[i]]; mc.idx[i] = i; }
                polyGeometry(mc.idx, mc.Q, lA[k], lC[k]);
            };
            const auto needCell = [&](const label m)
            {
                if( mc.cAt[m] == now ) return;
                mc.cAt[m] = now;
                const auto& faces = cf[cs[m]];
                const std::vector<label>& where = mc.cellFaceAt[m];
                for( const label k : where ) if( k >= 0 ) needFace(k);
                point est = Zero;
                for( size_t i = 0; i < faces.size(); ++i ) est += where[i] >= 0 ? lC[where[i]] : fC[faces[i].first];
                est /= scalar(max(size_t(1), faces.size()));
                scalar V = 0; vector sumVC = Zero;
                for( size_t i = 0; i < faces.size(); ++i )
                {
                    const vector& fa = where[i] >= 0 ? lA[where[i]] : fA[faces[i].first];
                    const point& fc = where[i] >= 0 ? lC[where[i]] : fC[faces[i].first];
                    const vector a = faces[i].second ? fa : -fa;
                    const scalar v = (a & (fc - est))/3.0;
                    V += v; sumVC += v*(0.75*fc + 0.25*est);
                }
                lCC[m] = mag(V) > VSMALL ? sumVC/V : est;
                lVV[m] = V;
            };
            const auto centreOf = [&](const label m, const label c) -> const point&
            {
                if( m < 0 ) return CC[c];
                needCell(m);
                return lCC[m];
            };
            rscore r;
            for( const auto& worst : mc.order )
            {
                if( worst.second >= 0 )
                {
                    const label k = worst.second, f = mc.faces[k];
                    if( mc.faceAt[k] >= 0 ) needFace(mc.faceAt[k]);
                    const vector& fa = mc.faceAt[k] >= 0 ? lA[mc.faceAt[k]] : fA[f];
                    const point& fc = mc.faceAt[k] >= 0 ? lC[mc.faceAt[k]] : fC[f];
                    r.add
                    (
                        nfBoundary[f]
                      ? boundaryScoreG(fc, nf[f], fa, centreOf(mc.ownAt[k], nfOwn[f]), nullptr, p, &x)
                      : internalScoreG(fc, nf[f], fa, centreOf(mc.ownAt[k], nfOwn[f]), centreOf(mc.neiAt[k], nfNei[f]),
                                       nullptr, nullptr, p, &x),
                        INVALID
                    );
                }
                else
                {
                    const label m = -1 - worst.second, c = cs[m];
                    needCell(m);
                    const auto& faces = cf[c];
                    const std::vector<label>& where = mc.cellFaceAt[m];
                    const scalar V = lVV[m];
                    // (cellOpen with the moved faces)
                    vector sum = Zero; scalar sumMag = 0;
                    for( size_t i = 0; i < faces.size(); ++i )
                    {
                        const vector& fa = where[i] >= 0 ? lA[where[i]] : fA[faces[i].first];
                        sum += faces[i].second ? fa : vector(-fa);
                        sumMag += mag(fa);
                    }
                    const bool open = sumMag > VSMALL && mag(sum) > 1e-6*sumMag;
                    if( V <= 0 || faces.size() < 4 || open ) ++r.nInv;
                    else
                    {
                        // (cellAspect and smallScore with the moved faces and volume)
                        vector sm = Zero;
                        for( size_t i = 0; i < faces.size(); ++i ) sm += cmptMag(where[i] >= 0 ? lA[where[i]] : fA[faces[i].first]);
                        const scalar mn = min(sm.x(), min(sm.y(), sm.z())), mxc = max(sm.x(), max(sm.y(), sm.z()));
                        const scalar v = max(scalar(1e-300), V);
                        const scalar aspect = max(mxc/(mn + 1e-150), (sm.x() + sm.y() + sm.z())/6.0/std::pow(v, 2.0/3.0))/rs.maxAspect;
                        const scalar small =
                            (rs.minVolumeFraction <= 0 || !cellRef || V <= 0 || c >= label(cellRef->size()))
                          ? scalar(0) : rs.minVolumeFraction*(*cellRef)[c]/V;
                        r.add(max(aspect, min(small, 0.5*INVALID)), INVALID);
                    }
                }
                if( r.nInv == 0 && r.mx <= 1 ) continue;                // (it may still pass)
                if( !better(r, before) ) return r;
                if( least && (r.nInv > least->nInv || (r.nInv == least->nInv && r.mx >= least->mx)) ) return r;
            }
            return r;
        };
        auto applyMove = [&](const label p, const point& x)
        {
            movesSeen = nextLook();
            P[p] = x;
            std::vector<label> cs;
            for( const label f : pFaces[p] )
            {
                polyGeometry(nf[f], P, fA[f], fC[f]);
                cs.push_back(nfOwn[f]);
                if( !nfBoundary[f] ) cs.push_back(nfNei[f]);
            }
            for( const label c : cs ) cellGeom(cf[c], CC[c], VV[c]);
            for( const label c : cs ) touch(c);
        };

        auto pieceAspect = [&](const vector& a, const scalar V)
        {
            const scalar mn = min(a.x(), min(a.y(), a.z())), mxc = max(a.x(), max(a.y(), a.z()));
            return max(mxc/(mn + 1e-150), (a.x() + a.y() + a.z())/6.0/std::pow(max(V, scalar(1e-300)), 2.0/3.0))/rs.maxAspect;
        };
        // Two points that nearly coincide as one: a goes into b along the edge between them. Where the
        // surface has a corner or a kink a hair's breadth from a grid edge, the cut leaves an edge of a few
        // hundredths of a cell and beside it a triangle of next to no area that can face any way: a skewed
        // face that no merge, move or finer grid mends, as the surface has it at every cell size. (A
        // propeller's blade tip: skewness 5.5 at an edge of 0.03 of the cell, the same after two passes with
        // cells of half the size there.) loops: the faces at a with their new outline, empty for a triangle
        // on that edge, which goes. Not where the two have another neighbour in common (faces that would lie
        // on one another), nor off a patch that a lies on.
        auto joinLoops = [&](const label a, const label b, std::vector<std::pair<label, poly>>& loops) -> bool
        {
            loops.clear();
            std::set<label> apex, nextToA, nextToB, patchesA, patchesB;
            bool wallA = false, wallB = false;
            for( const label f : pFaces[b] )
            {
                const poly& q = nf[f];
                const size_t n = q.size();
                for( size_t i = 0; i < n; ++i )
                    if( q[i] == b && !faceDead[f] )
                    {
                        nextToB.insert(q[(i + 1) % n]); nextToB.insert(q[(i + n - 1) % n]);
                        if( nfBoundary[f] ) { wallB = true; if( nfPatch ) patchesB.insert((*nfPatch)[f]); }
                    }
            }
            std::vector<label> at(pFaces[a].begin(), pFaces[a].end());
            std::sort(at.begin(), at.end());
            at.erase(std::unique(at.begin(), at.end()), at.end());
            for( const label f : at )
            {
                if( faceDead[f] ) continue;
                const poly& q = nf[f];
                const size_t n = q.size();
                label ia = -1, ib = -1;
                for( size_t i = 0; i < n; ++i ) { if( q[i] == a ) ia = i; if( q[i] == b ) ib = i; }
                if( ia < 0 ) continue;
                nextToA.insert(q[(ia + 1) % n]); nextToA.insert(q[(ia + n - 1) % n]);
                if( nfBoundary[f] ) { wallA = true; if( nfPatch ) patchesA.insert((*nfPatch)[f]); }
                poly r = q;
                if( ib < 0 ) r[ia] = b;
                else
                {
                    if( (ia + 1) % label(n) != ib && (ib + 1) % label(n) != ia ) return false;
                    if( n == 3 ) { apex.insert(q[3 - ia - ib]); r.clear(); }
                    else r.erase(r.begin() + ia);
                }
                loops.push_back({f, r});
            }
            if( loops.empty() || (wallA && !wallB) ) return false;
            for( const label x : patchesA ) if( !patchesB.count(x) ) return false;
            for( const label x : nextToA ) if( nextToB.count(x) && !apex.count(x) ) return false;
            return true;
        };
        // the cells at a and b, or none if one of them was changed in this round
        auto joinCells = [&](const label a, const label b) -> std::vector<label>
        {
            std::vector<label> cs;
            for( const label p : {a, b} )
                for( const label f : pFaces[p] )
                {
                    if( faceDead[f] ) return std::vector<label>();
                    cs.push_back(nfOwn[f]);
                    if( !nfBoundary[f] ) cs.push_back(nfNei[f]);
                }
            std::sort(cs.begin(), cs.end());
            cs.erase(std::unique(cs.begin(), cs.end()), cs.end());
            for( const label c : cs ) if( touched[c] ) return std::vector<label>();
            return cs;
        };
        auto evalJoin = [&](const label a, const label b, rscore& before) -> rscore
        {
            rscore bad; bad.nInv = 1000000;
            std::vector<std::pair<label, poly>> loops;
            const std::vector<label> cs = joinCells(a, b);
            if( cs.empty() || !joinLoops(a, b, loops) ) return bad;
            before = scoreFaces(cs);
            struct piece { vector A; point C; };
            std::map<label, piece> now;                     // the faces with a new outline
            std::set<label> gone;
            for( const auto& x : loops )
            {
                if( x.second.empty() ) { gone.insert(x.first); continue; }
                piece q; polyGeometry(x.second, P, q.A, q.C);
                now[x.first] = q;
            }
            const auto areaOf = [&](const label f) -> const vector& { const auto it = now.find(f); return it == now.end() ? fA[f] : it->second.A; };
            const auto centreOf = [&](const label f) -> const point& { const auto it = now.find(f); return it == now.end() ? fC[f] : it->second.C; };
            rscore r;
            std::map<label, point> centre;
            std::set<label> faces;
            for( const label c : cs )
            {
                point est = Zero; label n = 0;
                for( const auto& y : cf[c] ) if( !gone.count(y.first) ) { est += centreOf(y.first); ++n; }
                if( n < 4 ) return bad;
                est /= scalar(n);
                scalar V = 0; vector sumVC = Zero, sm = Zero, sum = Zero;
                for( const auto& y : cf[c] )
                {
                    if( gone.count(y.first) ) continue;
                    faces.insert(y.first);
                    const vector area = y.second ? areaOf(y.first) : vector(-areaOf(y.first));
                    const point& C = centreOf(y.first);
                    const scalar v = (area & (C - est))/3.0;
                    V += v; sumVC += v*(0.75*C + 0.25*est); sm += cmptMag(area); sum += area;
                }
                if( V <= VSMALL || mag(sum) > 1e-6*cmptSum(sm) ) return bad;
                centre[c] = sumVC/V;
                r.add(pieceAspect(sm, V), INVALID);
            }
            const auto cellCentre = [&](const label c) -> const point& { const auto it = centre.find(c); return it == centre.end() ? CC[c] : it->second; };
            std::map<label, const poly*> outline;
            for( const auto& x : loops ) outline[x.first] = &x.second;
            for( const label f : faces )
            {
                const auto it = outline.find(f);
                const poly& L = it == outline.end() ? nf[f] : *it->second;
                r.add(nfBoundary[f] ? boundaryScoreG(centreOf(f), L, areaOf(f), cellCentre(nfOwn[f]))
                                    : internalScoreG(centreOf(f), L, areaOf(f), cellCentre(nfOwn[f]), cellCentre(nfNei[f])), INVALID);
            }
            return r;
        };

        // two faces of the same cell(s) and patch sharing edges, nearly in
        // one plane, as one face (as OpenFOAM's combinePatchFaces): the
        // points stay where they are, but a larger face has a lower skewness
        auto mergedLoop = [&](const label f, const label g, poly& out) -> bool
        {
            std::map<std::pair<label, label>, char> E;
            for( const label h : {f, g} )
                for( size_t i = 0; i < nf[h].size(); ++i ) E[{nf[h][i], nf[h][(i + 1) % nf[h].size()]}] = 1;
            label nShared = 0;
            std::map<label, label> next;
            for( const auto& kv : E )
            {
                if( E.count({kv.first.second, kv.first.first}) ) { ++nShared; continue; }
                if( next.count(kv.first.first) ) return false;
                next[kv.first.first] = kv.first.second;
            }
            if( !nShared || next.size() < 3 ) return false;
            out.clear();
            label v = next.begin()->first;
            for( size_t k = 0; k <= next.size(); ++k )
            {
                out.push_back(v);
                const auto it = next.find(v);
                if( it == next.end() ) return false;
                v = it->second;
                if( v == out[0] ) break;
            }
            if( out.size() != next.size() || v != out[0] ) return false;
            // points dropped from the face must not be used by other faces
            for( const label h : {f, g} )
                for( const label w : nf[h] )
                    if( !next.count(w) )
                        for( const label q : pFaces[w] ) if( q != f && q != g ) return false;
            return true;
        };
        // a cell all of whose inner faces go to one neighbour: its boundary
        // faces are kept apart (see cutCellFinalRepair.H: with one boundary
        // face it has two directions to its neighbours, and a least-squares
        // gradient is singular there; its wall face is divided for that)
        auto oneNeighbourCell = [&](const label c) -> bool
        {
            label nb = -1;
            for( const auto& y : cf[c] )
            {
                if( faceDead[y.first] || nfBoundary[y.first] ) continue;
                const label o = other(y.first, c);
                if( nb < 0 ) nb = o; else if( o != nb ) return false;
            }
            return nb >= 0;
        };
        auto combinable = [&](const label f, const label g) -> bool
        {
            if( g == f || faceDead[g] || faceDead[f] ) return false;
            if( rs.keepBoundaryFaces && nfBoundary[f] ) return false;
            if( nfBoundary[f] != nfBoundary[g] || nfOwn[f] != nfOwn[g] ) return false;
            if( nfBoundary[f] && oneNeighbourCell(nfOwn[f]) ) return false;
            // a cell keeps at least four faces. Counted over the faces still
            // alive: the list of a cell's faces is not rebuilt after every
            // change, and two combinations on one cell in a row (the side
            // triangles of a flat pyramid split, pair by pair) left a cell
            // of three faces, which checkMesh calls illegal.
            auto liveFaces = [&](const label c) -> label
            {
                label n = 0;
                for( const auto& y : cf[c] ) if( !faceDead[y.first] ) ++n;
                return n;
            };
            if( liveFaces(nfOwn[f]) <= 4 || (!nfBoundary[f] && liveFaces(nfNei[f]) <= 4) ) return false;
            if( nfBoundary[f] ) { if( nfPatch && (*nfPatch)[f] != (*nfPatch)[g] ) return false; }
            else if( nfNei[f] != nfNei[g] ) return false;
            const scalar af = mag(fA[f]), ag = mag(fA[g]);
            if( af < VSMALL || ag < VSMALL ) return false;
            // nearly one plane (the same 8 degrees as the faces of merged
            // cells; the two share an edge, checked by mergedLoop)
            return (fA[f] & fA[g]) >= combineCos*af*ag;
        };
        auto evalCombine = [&](const label f, const label g, const poly& loop, rscore& before) -> rscore
        {
            std::vector<label> cells{nfOwn[f]};
            if( !nfBoundary[f] ) cells.push_back(nfNei[f]);
            before = scoreFaces(cells);
            rscore r;
            std::vector<label> fs;
            for( const label c : cells ) for( const auto& x : cf[c] ) if( x.first != f && x.first != g ) fs.push_back(x.first);
            std::sort(fs.begin(), fs.end());
            fs.erase(std::unique(fs.begin(), fs.end()), fs.end());
            for( const label h : fs ) r.add(faceScore(h), INVALID);
            // (the combined face is scored from its own geometry: nothing is
            // changed in place, so that several looks can run at once)
            vector cA; point cC;
            polyGeometry(loop, P, cA, cC);
            r.add
            (
                nfBoundary[f]
              ? boundaryScoreG(cC, loop, cA, CC[nfOwn[f]])
              : internalScoreG(cC, loop, cA, CC[nfOwn[f]], CC[nfNei[f]]),
                INVALID
            );
            return r;
        };

        // The same with the centres of the face's cells as they are once the two faces are one (a cell's
        // centre is worked out from its faces, and with one face for two it moves; in a sliver, by
        // enough to bring another of its faces over the targets), and the faces alone on both sides:
        // before, the faces of those cells as they are; after, the same faces and the combined one.
        auto evalCombineExact = [&](const label f, const label g, const poly& loop, rscore& before) -> rscore
        {
            std::vector<label> cells{nfOwn[f]};
            if( !nfBoundary[f] ) cells.push_back(nfNei[f]);
            std::vector<label> fs;
            for( const label c : cells ) for( const auto& x : cf[c] ) fs.push_back(x.first);
            std::sort(fs.begin(), fs.end());
            fs.erase(std::unique(fs.begin(), fs.end()), fs.end());
            before = rscore();
            for( const label h : fs ) before.add(faceScore(h), INVALID);
            rscore r;
            vector cA; point cC;
            polyGeometry(loop, P, cA, cC);
            // (the arithmetic of cellGeom)
            std::vector<point> nC(cells.size());
            for( size_t m = 0; m < cells.size(); ++m )
            {
                const auto& faces = cf[cells[m]];
                point est = Zero;
                label n = 0;
                for( const auto& y : faces ) { if( y.first == g ) continue; est += y.first == f ? cC : fC[y.first]; ++n; }
                est /= scalar(max(label(1), n));
                scalar V = 0; vector sumVC = Zero;
                for( const auto& y : faces )
                {
                    if( y.first == g ) continue;
                    const vector& fa = y.first == f ? cA : fA[y.first];
                    const point& fc = y.first == f ? cC : fC[y.first];
                    const vector a = y.second ? fa : -fa;
                    const scalar v = (a & (fc - est))/3.0;
                    V += v; sumVC += v*(0.75*fc + 0.25*est);
                }
                if( V <= 0 ) ++r.nInv;
                nC[m] = mag(V) > VSMALL ? sumVC/V : est;
            }
            auto centreOf = [&](const label c) -> const point&
            {
                for( size_t m = 0; m < cells.size(); ++m ) if( cells[m] == c ) return nC[m];
                return CC[c];
            };
            for( const label h : fs )
            {
                if( h == f || h == g ) continue;
                r.add
                (
                    nfBoundary[h]
                  ? boundaryScoreG(fC[h], nf[h], fA[h], centreOf(nfOwn[h]))
                  : internalScoreG(fC[h], nf[h], fA[h], centreOf(nfOwn[h]), centreOf(nfNei[h])),
                    INVALID
                );
            }
            r.add
            (
                nfBoundary[f]
              ? boundaryScoreG(cC, loop, cA, centreOf(nfOwn[f]))
              : internalScoreG(cC, loop, cA, centreOf(nfOwn[f]), centreOf(nfNei[f])),
                INVALID
            );
            return r;
        };

        // pyramid split: a wall face f whose cell centre lies far to its
        // side (a small face on a large cell, e.g. the chamfer a cut leaves
        // where two patches meet) gets a cell of its own: the pyramid from f
        // to an apex on the line towards the old cell centre. The new cell's
        // centre sits right behind f; the apex lies towards the old centre,
        // so both cells see every new face from the right side.
        auto evalSplit = [&](const label f, const point& X, rscore& before) -> rscore
        {
            const label c = nfOwn[f];
            before = scoreFaces({c});
            const poly& L = nf[f];
            const label k = L.size();
            // side triangles, area vectors out of the pyramid. The wall
            // face runs a -> b seen from outside, so the triangle over that
            // edge seen from outside the pyramid runs b -> a -> apex. The
            // direction comes from that order alone: a geometric test per
            // triangle turned one triangle of a twisted wall face the wrong
            // way and left two open cells (propeller, 2026-11-21). A
            // triangle that does not face away from the middle of the
            // pyramid means the pyramid folds over this apex: refused.
            // (Scoring such a pyramid on its true directions accepted
            // splits that the next pass merged back, 60 of them on the
            // propeller with automatic refinement, and left bad faces.)
            std::vector<vector> tA(k); std::vector<point> tC(k); std::vector<poly> tP(k);
            const point inside = 0.5*(fC[f] + X);
            for( label i = 0; i < k; ++i )
            {
                tP[i] = poly{L[i], L[(i + 1) % k], label(-1)};
                const point& a = P[L[i]]; const point& b = P[L[(i + 1) % k]];
                tA[i] = -0.5*((b - a) ^ (X - a));
                tC[i] = (a + b + X)/3.0;
                if( (tA[i] & (tC[i] - inside)) < 0 )
                {
                    // never the better of two bad states: a single count
                    // here looked better than the bad face being repaired
                    rscore r; r.nInv = 1000000; return r;
                }
            }
            // pyramid: base f and the triangles
            point est = fC[f];
            for( label i = 0; i < k; ++i ) est += tC[i];
            est /= scalar(k + 1);
            scalar v3 = fA[f] & (fC[f] - est); vector sVC = v3*(0.75*fC[f] + 0.25*est);
            vector sm = cmptMag(fA[f]);
            for( label i = 0; i < k; ++i )
            {
                const scalar v = tA[i] & (tC[i] - est);
                v3 += v; sVC += v*(0.75*tC[i] + 0.25*est); sm += cmptMag(tA[i]);
            }
            rscore r;
            // (not a count of one: the faces of a cell without volume are not looked at here, and the split looked better
            // than the bad cell it was made for. The next round merged the two again: thirty times on a propeller with
            // layers, which kept a bad face and was made again for it.)
            if( v3 <= VSMALL ) { r.nInv = 1000000; return r; }
            const point Cp = sVC/v3;
            const scalar Vp = v3/3.0;
            // A pyramid on a tiny wall face is a tiny cell: on Rotor37 such
            // cells came out at 1e-7 of their neighbour's volume (3.8e-18 m3),
            // which passes checkMesh and wrecks a time-marched solve. Under a
            // hundredth of the cell it is taken from, the split is refused.
            // (Down to a thousandth where the face fails checkMesh's skewness
            // as it stands, above 4: a cell the size of a first layer cell is
            // the lesser evil then. Propeller with layers of the legacy
            // family, 2026-11-28: one wall face at 4.1 to 5.3 was all that
            // stood between the mesh and a pass.)
            scalar skewNow = 0;
            boundaryScore(f, fA[f], CC[c], &skewNow);
            if( Vp < (skewNow > 4 ? 0.001 : 0.01)*VV[c] ) { r.nInv = 1000000; return r; }
            auto aspect = [&](const vector& a, const scalar V)
            {
                const scalar mn = min(a.x(), min(a.y(), a.z())), mxc = max(a.x(), max(a.y(), a.z()));
                return max(mxc/(mn + 1e-150), (a.x() + a.y() + a.z())/6.0/std::pow(max(V, scalar(1e-300)), 2.0/3.0))/rs.maxAspect;
            };
            r.add(aspect(sm, Vp), INVALID);
            // the old cell without f, with the triangles (seen from its side)
            point est2 = Zero; label n2 = 0;
            for( const auto& x : cf[c] ) if( x.first != f ) { est2 += fC[x.first]; ++n2; }
            for( label i = 0; i < k; ++i ) { est2 += tC[i]; ++n2; }
            est2 /= scalar(max(n2, label(1)));
            scalar w3 = 0; vector sWC = Zero; vector sm2 = Zero;
            for( const auto& x : cf[c] )
            {
                if( x.first == f ) continue;
                const vector a = x.second ? fA[x.first] : vector(-fA[x.first]);
                const scalar v = a & (fC[x.first] - est2);
                w3 += v; sWC += v*(0.75*fC[x.first] + 0.25*est2); sm2 += cmptMag(a);
            }
            for( label i = 0; i < k; ++i )
            {
                const scalar v = (-tA[i]) & (tC[i] - est2);
                w3 += v; sWC += v*(0.75*tC[i] + 0.25*est2); sm2 += cmptMag(tA[i]);
            }
            if( w3 <= VSMALL ) { r.nInv = 1000000; return r; }
            const point Cc = sWC/w3;
            r.add(aspect(sm2, w3/3.0), INVALID);
            // faces: f seen from the pyramid, the triangles between the two
            // cells, the old cell's other faces seen from its new centre
            r.add(boundaryScoreG(fC[f], L, fA[f], Cp), INVALID);
            for( label i = 0; i < k; ++i )
            {
                // the apex is not in P yet: its extent along the skewness
                // direction is added by hand
                const vector S = -tA[i];                 // from the old cell into the pyramid
                const point& cT = tC[i];
                if( (S & (cT - Cc)) <= 0 || (S & (cT - Cp)) >= 0 ) { ++r.nInv; continue; }
                const vector d = Cp - Cc;
                const scalar dS = d & S;
                if( dS <= 0 ) { ++r.nInv; continue; }
                const scalar angle = std::acos(min(scalar(1), dS/max(mag(d)*mag(S), VSMALL)))*180/M_PI;
                const vector Cpf = cT - Cc;
                const vector sv = Cpf - ((S & Cpf)/dS)*d;
                const vector svHat = sv/(mag(sv) + VSMALL);
                scalar fd = 0.2*mag(d) + VSMALL;
                fd = max(fd, mag(svHat & (P[L[i]] - cT)));
                fd = max(fd, mag(svHat & (P[L[(i + 1) % k]] - cT)));
                fd = max(fd, mag(svHat & (X - cT)));
                r.add(max(mag(sv)/fd/rs.maxSkew, angle/rs.maxNonOrtho), INVALID);
            }
            for( const auto& x : cf[c] )
            {
                const label g = x.first;
                if( g == f ) continue;
                if( nfBoundary[g] ) r.add(boundaryScoreG(fC[g], nf[g], fA[g], Cc), INVALID);
                else if( x.second ) r.add(internalScoreG(fC[g], nf[g], fA[g], Cc, CC[nfNei[g]]), INVALID);
                else r.add(internalScoreG(fC[g], nf[g], fA[g], CC[nfOwn[g]], Cc), INVALID);
            }
            return r;
        };
        struct splitOp { label face; point apex; };
        std::vector<splitOp> splits;

        // Handing a wall face to the neighbour on its side. A cell that wraps round a
        // sharp convex edge of the surface has a wall face on each side of the edge; where
        // most of the cell lies on one side (a wing's tip: the cell is the slab beyond the
        // tip, with a sliver of the wing's side wall at one corner), its centre is behind
        // the plane of the small face and that face's pyramid is turned: the cell fails the
        // mesh check, and so does the cell merged with a neighbour as soon as a point
        // moves. The piece of the cell in front of the small face is the cone from the
        // face to one corner B of the cell; it belongs to the cells on that side of the
        // edge. The cone is cut off (along faces the cell has already: a triangle (a, b, B)
        // over each edge a-b of the wall face, taken off the face next to that edge where B
        // is on it, else a new face) and joined to the neighbour behind one of its
        // triangles. No point is added or moved, the wall stays where it is.
        struct coneEdit
        {
            std::vector<label> whole;                       // faces of the cell that go to the cone as they are
            std::vector<std::pair<label, poly>> rest;       // face of the cell, what is left of it (outward from the cell)
            std::vector<std::pair<label, poly>> tri;        // the triangle taken off that face (outward from the cell)
            std::vector<poly> cut;                          // new faces between the cell and the cone (from the cell into the cone)
        };
        auto coneFaces = [&](const label f, const label c, const label B, coneEdit& E) -> bool
        {
            E = coneEdit();
            const poly& L = nf[f];
            const label k = L.size();
            for( const label v : L ) if( v == B ) return false;
            std::map<label, poly> loopOf;                   // faces of c next to f, outward from c, as they stand in this edit
            auto outward = [&](const label g) -> poly
            {
                const auto it = loopOf.find(g);
                if( it != loopOf.end() ) return it->second;
                poly q = nf[g];
                if( nfOwn[g] != c ) std::reverse(q.begin(), q.end());
                return q;
            };
            for( label i = 0; i < k; ++i )
            {
                const label a = L[i], b = L[(i + 1) % k];
                // the other face of c with the edge (it runs b -> a there)
                label g = -1; label at = -1;
                for( const auto& y : cf[c] )
                {
                    if( y.first == f || faceDead[y.first] ) continue;
                    const poly q = outward(y.first);
                    for( size_t j = 0; j < q.size(); ++j )
                        if( q[j] == b && q[(j + 1) % q.size()] == a ) { g = y.first; at = j; break; }
                    if( g >= 0 ) break;
                }
                if( g < 0 ) return false;
                poly q = outward(g);
                const label n = q.size();
                bool has = false;
                for( const label v : q ) if( v == B ) has = true;
                if( !has ) { E.cut.push_back(poly{a, b, B}); continue; }
                if( n == 3 )
                {
                    if( loopOf.count(g) ) return false;     // (a face already cut down to this triangle)
                    E.whole.push_back(g);
                    continue;
                }
                const label before = q[(at + n - 1) % n], after = q[(at + 2) % n];
                poly t, r;
                if( before == B )
                {
                    t = poly{B, b, a};
                    for( label j = 0; j < n; ++j ) if( j != at ) r.push_back(q[j]);                 // without b
                }
                else if( after == B )
                {
                    t = poly{b, a, B};
                    for( label j = 0; j < n; ++j ) if( j != (at + 1) % n ) r.push_back(q[j]);       // without a
                }
                else return false;                           // B is on the face, but not next to the edge
                if( r.size() < 3 ) return false;
                loopOf[g] = r;
                E.tri.push_back({g, t});
            }
            for( const auto& kv : loopOf ) E.rest.push_back({kv.first, kv.second});
            return !(E.cut.empty() && E.whole.empty() && E.tri.empty());
        };
        // the two cells after the cone of f to B has gone from c to X: a face of one of them, outward from it
        struct hface { poly loop; label other; vector A; point C; };       // other: -1 wall, -2 the partner cell
        auto pieceGeom = [&](const std::vector<hface>& F, point& C, scalar& V, vector& sm)
        {
            point est = Zero;
            for( const hface& h : F ) est += h.C;
            est /= scalar(max(size_t(1), F.size()));
            V = 0; vector sVC = Zero; sm = Zero;
            for( const hface& h : F )
            {
                const scalar v = (h.A & (h.C - est))/3.0;
                V += v; sVC += v*(0.75*h.C + 0.25*est); sm += cmptMag(h.A);
            }
            C = mag(V) > VSMALL ? sVC/V : est;
        };
        auto pieceScore = [&](rscore& r, const std::vector<hface>& F, const point& Cme, const point& Cpartner, const bool withPartner)
        {
            for( const hface& h : F )
            {
                if( h.other == -1 ) r.add(boundaryScoreG(h.C, h.loop, h.A, Cme), INVALID);
                else if( h.other == -2 ) { if( withPartner ) r.add(internalScoreG(h.C, h.loop, h.A, Cme, Cpartner), INVALID); }
                else r.add(internalScoreG(h.C, h.loop, h.A, Cme, CC[h.other]), INVALID);
            }
        };
        auto evalCone = [&](const label f, const label B, const label X, rscore& before) -> rscore
        {
            const label c = nfOwn[f];
            rscore bad; bad.nInv = 1000000;
            coneEdit E;
            if( X == c || !coneFaces(f, c, B, E) ) return bad;
            before = scoreFaces({c, X});
            auto otherOf = [&](const label g, const label me) -> label { return nfBoundary[g] ? label(-1) : (nfOwn[g] == me ? nfNei[g] : nfOwn[g]); };
            auto outFrom = [&](const label g, const label me) { poly q = nf[g]; if( nfOwn[g] != me ) std::reverse(q.begin(), q.end()); return q; };
            auto isIn = [](const std::vector<label>& v, const label g) { return std::find(v.begin(), v.end(), g) != v.end(); };
            auto restOf = [&](const label g) -> const poly* { for( const auto& x : E.rest ) if( x.first == g ) return &x.second; return nullptr; };
            // X must lie behind one of the cone's faces
            bool joins = false;
            for( const label g : E.whole ) if( otherOf(g, c) == X ) joins = true;
            for( const auto& x : E.tri ) if( otherOf(x.first, c) == X ) joins = true;
            if( !joins ) return bad;
            std::vector<hface> A1, A2;                      // c without the cone; X with it
            auto add = [&](std::vector<hface>& to, const poly& loop, const label other)
            {
                hface h; h.loop = loop; h.other = other;
                polyGeometry(h.loop, P, h.A, h.C);
                to.push_back(h);
            };
            for( const auto& y : cf[c] )
            {
                const label g = y.first;
                if( g == f || faceDead[g] || isIn(E.whole, g) ) continue;
                const poly* r = restOf(g);
                const label o = otherOf(g, c);
                add(A1, r ? *r : outFrom(g, c), o == X ? label(-2) : o);
            }
            for( const poly& t : E.cut ) add(A1, t, -2);
            // X: its own faces (those it shares with c cut down like c's; those that are whole faces of the
            // cone, or triangles taken off a face it shares with c, lie inside it now)
            for( const auto& y : cf[X] )
            {
                const label g = y.first;
                if( faceDead[g] ) continue;
                if( !nfBoundary[g] && otherOf(g, X) == c )
                {
                    if( isIn(E.whole, g) ) continue;
                    const poly* r = restOf(g);
                    if( r ) { poly q = *r; std::reverse(q.begin(), q.end()); add(A2, q, -2); }
                    else add(A2, outFrom(g, X), -2);
                    continue;
                }
                add(A2, outFrom(g, X), otherOf(g, X));
            }
            add(A2, nf[f], -1);
            for( const label g : E.whole ) { const label o = otherOf(g, c); if( o != X ) add(A2, outFrom(g, c), o); }
            for( const auto& x : E.tri ) { const label o = otherOf(x.first, c); if( o != X ) add(A2, x.second, o); }
            for( const poly& t : E.cut ) { poly q = t; std::reverse(q.begin(), q.end()); add(A2, q, -2); }
            point C1, C2; scalar V1, V2; vector s1, s2;
            pieceGeom(A1, C1, V1, s1); pieceGeom(A2, C2, V2, s2);
            rscore r;
            if( V1 <= VSMALL || V2 <= VSMALL || A1.size() < 4 || A2.size() < 4 ) { r.nInv = 1000000; return r; }
            // (the cone must be a small part of the cell: what is handed over is a sliver)
            if( V2 - VV[X] > 0.25*VV[c] || V2 - VV[X] <= 0 ) return bad;
            r.add(pieceAspect(s1, V1), INVALID); r.add(pieceAspect(s2, V2), INVALID);
            pieceScore(r, A1, C1, C2, true);
            pieceScore(r, A2, C2, C1, false);
            return r;
        };
        // Cutting such a cell in two along the edge. Where the edge runs through the middle of the cell (a
        // blade's edge thinner than the cell), what lies in front of either wall is no sliver to hand to a
        // neighbour, and every merge leaves the centre behind one of the walls. The cell is divided by a
        // plane through the edge, midway between its two walls or along one of them, moved to points the cell
        // has: no point is added or moved and the wall stays where it is. (A propeller at a quarter of its
        // cell size: two such cells, one of 72 faces, failed the mesh check to the end; more of them were
        // absorbed into the wall, which cut the blade's edge back by a cell.)
        // The parts as in coneEdit: whole, tri: the new cell's; rest: what stays; cut: the one face between.
        auto sliceFaces = [&](const label c, const point& x0, const vector& n, coneEdit& E) -> bool
        {
            E = coneEdit();
            std::vector<std::pair<label, poly>> loops;      // the cell's faces, outward from it
            std::map<label, scalar> off;                    // its points: how far from the plane (0: on the cut)
            const scalar tiny = 1e-4*std::cbrt(max(VV[c], scalar(0)));
            for( const auto& y : cf[c] )
            {
                if( faceDead[y.first] ) continue;
                poly q = nf[y.first];
                if( nfOwn[y.first] != c ) std::reverse(q.begin(), q.end());
                for( const label v : q )
                {
                    const scalar d = (P[v] - x0) & n;
                    off[v] = mag(d) < tiny ? scalar(0) : d;
                }
                loops.push_back({y.first, q});
            }
            // an edge from one side to the other: its nearer end lies on the cut (the nearest of all first)
            struct crossing { scalar d; label at, from; };
            std::vector<crossing> cross;
            for( const auto& x : loops )
                for( size_t i = 0; i < x.second.size(); ++i )
                {
                    const label u = x.second[i], v = x.second[(i + 1) % x.second.size()];
                    if( u > v || off[u]*off[v] >= 0 ) continue;
                    const bool first = mag(off[u]) <= mag(off[v]);
                    cross.push_back({mag(off[first ? u : v]), first ? u : v, first ? v : u});
                }
            std::sort(cross.begin(), cross.end(), [](const crossing& a, const crossing& b)
            {
                return a.d < b.d || (a.d == b.d && (a.at < b.at || (a.at == b.at && a.from < b.from)));
            });
            for( const crossing& x : cross ) if( off[x.at]*off[x.from] < 0 ) off[x.at] = 0;
            std::vector<poly> beyond;                       // the new cell's part of each face
            bool stays = false;
            for( const auto& x : loops )
            {
                const poly& q = x.second;
                const label nq = q.size();
                label nPlus = 0, nMinus = 0, start = -1;
                for( label i = 0; i < nq; ++i )
                {
                    if( off[q[i]] > 0 ) { ++nPlus; if( off[q[(i + nq - 1) % nq]] <= 0 ) { if( start >= 0 ) return false; start = i; } }
                    if( off[q[i]] < 0 ) ++nMinus;
                }
                if( !nPlus ) { stays = true; continue; }
                if( !nMinus ) { E.whole.push_back(x.first); beyond.push_back(q); continue; }
                // the points beyond, in one row, with the point of the cut before and after them
                poly far, near;
                far.push_back(q[(start + nq - 1) % nq]);
                label i = start;
                while( off[q[i % nq]] > 0 ) far.push_back(q[i++ % nq]);
                far.push_back(q[i % nq]);
                if( far.front() == far.back() ) return false;
                for( label k = i; ; ++k ) { near.push_back(q[k % nq]); if( k % nq == (start + nq - 1) % nq ) break; }
                if( near.size() < 3 ) return false;
                stays = true;
                E.tri.push_back({x.first, far});
                E.rest.push_back({x.first, near});
                beyond.push_back(far);
            }
            if( !stays || beyond.empty() ) return false;
            // the rim of the new cell's part: one ring
            std::set<std::pair<label, label>> edges;
            for( const poly& q : beyond )
                for( size_t i = 0; i < q.size(); ++i )
                    if( !edges.insert({q[i], q[(i + 1) % q.size()]}).second ) return false;
            std::map<label, label> next;
            for( const auto& e : edges )
                if( !edges.count({e.second, e.first}) && !next.emplace(e.first, e.second).second ) return false;
            if( next.size() < 3 ) return false;
            poly ring;
            label v = next.begin()->first;
            do
            {
                ring.push_back(v);
                const auto it = next.find(v);
                if( it == next.end() || ring.size() > next.size() ) return false;
                v = it->second;
            } while( v != ring[0] );
            if( ring.size() != next.size() ) return false;
            E.cut.push_back(ring);
            return true;
        };
        auto evalSlice = [&](const label c, const point& x0, const vector& n, rscore& before, const bool tell = false) -> rscore
        {
            rscore bad; bad.nInv = 1000000;
            coneEdit E;
            if( !sliceFaces(c, x0, n, E) ) return bad;
            before = scoreFaces({c});
            std::vector<hface> A1, A2;                      // what stays of c; the new cell
            auto add = [&](std::vector<hface>& to, const poly& loop, const label other)
            {
                hface h; h.loop = loop; h.other = other;
                polyGeometry(h.loop, P, h.A, h.C);
                to.push_back(h);
            };
            for( const auto& y : cf[c] )
            {
                const label g = y.first;
                if( faceDead[g] ) continue;
                const label o = nfBoundary[g] ? label(-1) : (nfOwn[g] == c ? nfNei[g] : nfOwn[g]);
                bool cutFace = false;
                for( size_t i = 0; i < E.rest.size(); ++i )
                    if( E.rest[i].first == g ) { add(A1, E.rest[i].second, o); add(A2, E.tri[i].second, o); cutFace = true; }
                if( cutFace ) continue;
                poly q = nf[g];
                if( nfOwn[g] != c ) std::reverse(q.begin(), q.end());
                add(std::find(E.whole.begin(), E.whole.end(), g) != E.whole.end() ? A2 : A1, q, o);
            }
            poly back = E.cut[0];
            add(A1, back, -2);
            std::reverse(back.begin(), back.end());
            add(A2, back, -2);
            rscore r;
            point C1, C2; scalar V1, V2; vector s1, s2;
            pieceGeom(A1, C1, V1, s1); pieceGeom(A2, C2, V2, s2);
            // (either part a cell in its own right)
            if( A1.size() < 4 || A2.size() < 4 || V1 < 0.02*VV[c] || V2 < 0.02*VV[c] ) return bad;
            r.add(pieceAspect(s1, V1), INVALID); r.add(pieceAspect(s2, V2), INVALID);
            pieceScore(r, A1, C1, C2, true);
            pieceScore(r, A2, C2, C1, false);
            if( tell )
                for( const int half : {0, 1} )
                {
                    const std::vector<hface>& F = half ? A2 : A1;
                    const point& Cme = half ? C2 : C1;
                    const point& Cother = half ? C1 : C2;
                    const scalar size = std::cbrt(half ? V2 : V1);
                    Info<< "    half " << half << " of " << label(F.size()) << " faces, centre " << Cme << " size " << size << ", aspect "
                        << pieceAspect(half ? s2 : s1, half ? V2 : V1) << nl;
                    for( const hface& h : F )
                    {
                        const scalar s = h.other == -1 ? boundaryScoreG(h.C, h.loop, h.A, Cme)
                            : internalScoreG(h.C, h.loop, h.A, Cme, h.other == -2 ? Cother : CC[h.other]);
                        Info<< "      " << (h.other == -1 ? "wall" : h.other == -2 ? "CUT " : "in  ") << (s >= INVALID ? " INVALID" : "") << " score " << min(s, scalar(99))
                            << " area/size2 " << mag(h.A)/sqr(size) << " height/size " << ((h.C - Cme) & h.A)/max(mag(h.A), VSMALL)/size;
                        if( h.other >= 0 ) Info<< " far " << ((CC[h.other] - h.C) & h.A)/max(mag(h.A), VSMALL)/size;
                        Info<< " normal " << h.A/max(mag(h.A), VSMALL) << " points " << label(h.loop.size()) << nl;
                    }
                }
            return r;
        };
        // the planes to try for cell c: through the edges where the flow turns round the solid
        // (returns how many of them are tried first; the others only where none of those will do)
        auto slicePlanes = [&](const label c, std::vector<std::pair<point, vector>>& planes) -> size_t
        {
            planes.clear();
            std::map<std::pair<label, label>, label> wallOfEdge;
            for( const auto& y : cf[c] )
            {
                if( faceDead[y.first] || !nfBoundary[y.first] ) continue;
                const poly& q = nf[y.first];
                for( size_t i = 0; i < q.size(); ++i ) wallOfEdge[{q[i], q[(i + 1) % q.size()]}] = y.first;
            }
            auto unit = [](const vector& a) { const scalar m = mag(a); return m > VSMALL ? vector(a/m) : vector(vector::zero); };
            struct turn { scalar length; label u, v; point x; vector e, b, a1, a2; };
            std::vector<turn> turns;
            for( const auto& kv : wallOfEdge )
            {
                const label u = kv.first.first, v = kv.first.second;
                if( u > v ) continue;
                const auto o = wallOfEdge.find({v, u});
                if( o == wallOfEdge.end() || o->second == kv.second ) continue;
                turn t;
                t.u = u; t.v = v;
                t.a1 = unit(fA[kv.second]); t.a2 = unit(fA[o->second]);
                if( (t.a1 & t.a2) > 0.94 ) continue;
                t.length = mag(P[v] - P[u]);
                t.e = unit(P[v] - P[u]);
                t.x = 0.5*(P[u] + P[v]);
                vector d1 = fC[kv.second] - P[u], d2 = fC[o->second] - P[u];
                d1 = unit(d1 - (d1 & t.e)*t.e); d2 = unit(d2 - (d2 & t.e)*t.e);
                // the second wall lies behind the first, or back to back with it
                if( (d2 & t.a1) < 0.02 && !((t.a1 & t.a2) < -0.9 && (d1 & d2) > 0) ) continue;
                const vector away = -(d1 + d2);
                t.b = mag(away) >= 0.5 ? unit(away) : unit(-(t.a1 + t.a2));
                if( mag(t.b) < 0.5 ) continue;
                turns.push_back(t);
            }
            const auto plane = [&](const point& at, const vector& n) { if( mag(n) > 0.1 ) planes.push_back({at, unit(n)}); };
            // The plane of a wall face that the cell's centre lies behind: the part in front of it has its centre in
            // front of it. (A cell between layer stacks with one wall triangle has no edge between two walls. Two
            // such cells of 21 and 67 faces were left on a coarse Rotor 37, and the whole mesh was made again.)
            const auto wallPlanes = [&]()
            {
                std::vector<std::pair<scalar, label>> turned;
                for( const auto& y : cf[c] )
                    if( !faceDead[y.first] && nfBoundary[y.first] && boundaryScore(y.first, fA[y.first], CC[c]) >= INVALID )
                        turned.push_back({-mag(fA[y.first]), y.first});
                std::sort(turned.begin(), turned.end());
                for( size_t i = 0; i < turned.size() && i < 6; ++i ) plane(fC[turned[i].second], unit(fA[turned[i].second]));
            };
            // Such a face lies in its own plane, so that one seldom cuts the cell into two clean parts. The cell is a slab
            // folded at an edge of the face, most often: the planes through its edges, straight back from the face or
            // leaning to either side. (A propeller: two cells along the edge of a blade, 10 and 19 faces inside and one
            // on the wall, for which the mesh was made four times again.)
            const auto wallEdgePlanes = [&]()
            {
                std::vector<std::pair<scalar, label>> turned;
                for( const auto& y : cf[c] )
                    if( !faceDead[y.first] && nfBoundary[y.first] && boundaryScore(y.first, fA[y.first], CC[c]) >= INVALID )
                        turned.push_back({-mag(fA[y.first]), y.first});
                std::sort(turned.begin(), turned.end());
                for( size_t i = 0; i < turned.size() && i < 3; ++i )
                {
                    const label f = turned[i].second;
                    const poly& q = nf[f];
                    const vector back = -unit(fA[f]);
                    std::vector<std::pair<scalar, label>> edges;
                    for( size_t k = 0; k < q.size(); ++k ) edges.push_back({-mag(P[q[(k + 1) % q.size()]] - P[q[k]]), label(k)});
                    std::sort(edges.begin(), edges.end());
                    for( size_t k = 0; k < edges.size() && k < 8; ++k )
                    {
                        const point& a = P[q[edges[k].second]]; const point& b = P[q[(edges[k].second + 1) % q.size()]];
                        const vector e = unit(b - a);
                        const point x = 0.5*(a + b);
                        const vector off = unit((x - fC[f]) - ((x - fC[f]) & e)*e);
                        for( const scalar t : {0.0, 0.35, -0.35, 0.7, -0.7, 1.05, -1.05} )
                            plane(x, unit(e ^ (std::cos(t)*back + std::sin(t)*off)));
                    }
                }
            };
            if( turns.empty() )
            {
                wallPlanes();
                const size_t nFirst = planes.size();
                wallEdgePlanes();
                return nFirst;
            }
            std::sort(turns.begin(), turns.end(), [](const turn& a, const turn& b)
                { return a.length > b.length || (a.length == b.length && (a.u < b.u || (a.u == b.u && a.v < b.v))); });
            // all of them together (the edge in short pieces), then the longest one by one
            vector e = Zero, b = Zero; point x = Zero; scalar w = 0;
            for( const turn& t : turns )
            {
                e += (t.e & e) < 0 ? -t.length*t.e : t.length*t.e;
                b += t.length*t.b; x += t.length*t.x; w += t.length;
            }
            if( turns.size() > 1 && w > VSMALL ) plane(x/w, unit(e) ^ unit(b));
            for( size_t i = 0; i < turns.size() && i < 6; ++i )
            {
                plane(turns[i].x, turns[i].e ^ turns[i].b);
                plane(turns[i].x, turns[i].a1);
                plane(turns[i].x, turns[i].a2);
            }
            wallPlanes();
            // turned about the edge by less: between the middle and either wall, and a quarter of the way on
            // from each. (A blade tip in a coarse cell: with each of the planes above one side face lay seven
            // hundredths of a cell behind the centre of its half.)
            const size_t nFirst = planes.size();
            for( size_t i = 0; i < turns.size() && i < 6; ++i )
            {
                const vector m = unit(turns[i].e ^ turns[i].b);
                if( mag(m) < 0.5 ) continue;
                for( const vector& a : {turns[i].a1, turns[i].a2} )
                {
                    const vector to = (a & m) < 0 ? vector(-a) : a;
                    for( const scalar w : {0.5, 0.25, 0.75} ) plane(turns[i].x, (1 - w)*m + w*to);
                }
            }
            wallEdgePlanes();
            return nFirst;
        };
        struct coneOp { label face, apex, into; label cell = -1; point at = Zero; vector axis = Zero; };     // (cell: cut in two along that plane)
        std::vector<coneOp> cones;
        // the cells of this round's cuts: no wall face is handed over into or out of them, nor past a face of
        // theirs (a cut is made after the round, from the lists of faces as they are now)
        std::vector<char> inCut;

        if( round == 0 && nfPatch && !rs.uniteSmallOn.empty() )
        {
            // The small boundary faces of a cell on the chosen patches first:
            // each is united with the largest face of the same cell and patch
            // that shares an edge with it and lies in nearly its plane, as
            // long as the cell scores no worse for it.
            label nUnitedAll = 0, nSmallAll = 0;
            const scalar uniteCos = std::cos(rs.uniteSmallAngleDeg*M_PI/180.0);
            // (again while something is united: a face that shared no edge with a larger one may do so then)
            for( label sweep = 0; sweep < 4; ++sweep )
            {
            std::vector<std::pair<scalar, label>> smallFaces;
            for( label f = 0; f < label(nf.size()); ++f )
            {
                if( faceDead[f] || !nfBoundary[f] || held(nfOwn[f]) ) continue;
                const label pI = (*nfPatch)[f];
                if( pI < 0 || pI >= label(rs.uniteSmallOn.size()) || !rs.uniteSmallOn[pI] ) continue;
                if( oneNeighbourCell(nfOwn[f]) ) continue;      // (kept apart, see there)
                scalar total = 0;
                for( const auto& y : cf[nfOwn[f]] )
                    if( !faceDead[y.first] && nfBoundary[y.first] && (*nfPatch)[y.first] == pI ) total += mag(fA[y.first]);
                if( mag(fA[f]) < rs.uniteSmallFraction*total ) smallFaces.push_back(std::make_pair(mag(fA[f]), f));
            }
            std::sort(smallFaces.begin(), smallFaces.end());
            label nUnited = 0, whyAlone = 0, whyAngle = 0, whyFew = 0, whyLoop = 0, whyWorse = 0;
            for( const auto& sf : smallFaces )
            {
                const label f = sf.second;
                if( faceDead[f] ) continue;
                std::vector<std::pair<scalar, label>> cands;
                // (as combinable(), with this step's own angle: where the points at a rim were put onto
                // the true edge the pieces of a cell's boundary are tilted against each other by up to
                // 20 degrees, and it is the outline of the united face that lies on the surface)
                label nLive = 0;
                for( const auto& y : cf[nfOwn[f]] ) if( !faceDead[y.first] ) ++nLive;
                for( const auto& y : cf[nfOwn[f]] )
                {
                    const label g = y.first;
                    if( g == f || faceDead[g] || !nfBoundary[g] || (*nfPatch)[g] != (*nfPatch)[f] || nLive <= 4 ) continue;
                    const scalar af = mag(fA[f]), ag = mag(fA[g]);
                    if( af < VSMALL || ag < VSMALL || (fA[f] & fA[g]) < uniteCos*af*ag ) continue;
                    cands.push_back(std::make_pair(ag, g));
                }
                std::sort(cands.rbegin(), cands.rend());
                if( cands.empty() )
                {
                    // why: no other face of the cell on the patch, or none in nearly its plane
                    label nOther = 0; scalar bestCos = -1;
                    for( const auto& y : cf[nfOwn[f]] )
                        if( y.first != f && !faceDead[y.first] && nfBoundary[y.first] && (*nfPatch)[y.first] == (*nfPatch)[f] )
                        {
                            ++nOther;
                            bestCos = max(bestCos, (fA[f] & fA[y.first])/max(mag(fA[f])*mag(fA[y.first]), VSMALL));
                        }
                    if( !nOther ) ++whyAlone; else if( bestCos < uniteCos ) ++whyAngle; else ++whyFew;
                }
                bool sawWorse = false, done = false;
                for( const auto& cg : cands )
                {
                    const label g = cg.second;
                    poly loop;
                    if( !mergedLoop(g, f, loop) ) continue;
                    rscore before;
                    const rscore after = evalCombine(g, f, loop, before);
                    if( better(before, after) ) { sawWorse = true; continue; }
                    done = true;
                    setLoop(g, loop);
                    polyGeometry(nf[g], P, fA[g], fC[g]);
                    faceDead[f] = 1;
                    touch(nfOwn[g]);
                    ++st.combined;
                    ++changes;              // or the round ends before the absorbed faces are dropped
                    ++nUnited;
                    break;
                }
                if( !done && !cands.empty() ) ++(sawWorse ? whyWorse : whyLoop);
            }
            if( sweep == 0 ) nSmallAll = smallFaces.size();
            nUnitedAll += nUnited;
            if( nUnited && sweep < 3 ) continue;
            if( !oneOfMany ) Info<< "Repair: " << nUnitedAll << " of " << nSmallAll
                << " small boundary faces on the patches named in uniteSmallFacesOn united with a larger face of their cell"
                << " (not united: " << whyAngle << " with no face of the cell in nearly their plane, " << whyLoop
                << " that share no edge with one, " << whyWorse << " where the cell would score worse, " << whyFew
                << " on a cell of four faces, " << whyAlone << " alone)" << endl;
            break;
            }
        }

        if( rs.uniteFacePieces )
        {
            // The pieces of one face first. For every internal face above
            // target: unite it with the pieces beside it (same two cells,
            // nearly one plane, a shared edge), one after the other, as long
            // as the two cells' faces score no worse for it. The cells keep
            // their shape; they are left alone for the rest of this round
            // and judged afresh in the next.
            label dbgPlane = 0, dbgLoop = 0, dbgWorse = 0, dbgDone = 0, dbgNone = 0;
            for( const auto& b : bad )
            {
                if( b.second < 0 ) continue;
                const label f = b.second;
                if( faceDead[f] || nfBoundary[f] || held(nfOwn[f]) || held(nfNei[f]) ) continue;
                bool anyDone = false, sawPlane = false, sawLoop = false, sawWorse = false;
                bool again = true;
                while( again )
                {
                    again = false;
                    std::vector<label> gs;
                    for( const label v : nf[f] ) for( const label g : pFaces[v] ) gs.push_back(g);
                    std::sort(gs.begin(), gs.end());
                    gs.erase(std::unique(gs.begin(), gs.end()), gs.end());
                    for( const label g : gs )
                    {
                        if( !combinable(f, g) )
                        {
                            if( g != f && !faceDead[g] && !nfBoundary[g] && nfOwn[g] == nfOwn[f] && nfNei[g] == nfNei[f] ) sawPlane = true;
                            continue;
                        }
                        poly loop;
                        if( !mergedLoop(f, g, loop) ) { sawLoop = true; continue; }
                        rscore before;
                        const rscore after = evalCombine(f, g, loop, before);
                        if( better(before, after) ) { sawWorse = true; continue; }
                        anyDone = true;
                        setLoop(f, loop);
                        polyGeometry(nf[f], P, fA[f], fC[f]);
                        faceDead[g] = 1;
                        touch(nfOwn[f]);
                        touch(nfNei[f]);
                        ++st.combined;
                        ++changes;              // or the round ends before the absorbed pieces are dropped
                        again = true;
                        break;
                    }
                }
                if( anyDone ) ++dbgDone;
                else if( sawWorse ) ++dbgWorse;
                else if( sawLoop ) ++dbgLoop;
                else if( sawPlane ) ++dbgPlane;
                else ++dbgNone;
            }
            if( std::getenv("CFMESH_UNITE_DEBUG") )
                Info<< "Unite pieces, round " << round << ": faces above target united with a piece " << dbgDone
                    << "; not united: scores worse " << dbgWorse << ", loops do not join or a dropped point is used elsewhere " << dbgLoop
                    << ", pieces not in one plane " << dbgPlane << ", no other piece " << dbgNone << endl;
        }

        // (kept from the last round that looked for changes, for the report)
        unresolved.clear();
        // the cells within k rings of some cells, by shared points, into out. The faces round a
        // point are gone through when the point is first met only: met again it adds no cell
        // (every cell round it was taken then), so the cells and their order are those of going
        // through them each time. With stopAfter >= 0 the search stops at the first cell changed
        // after that stamp, and says so (false). Scratch per thread: looks made at once search
        // at once.
        auto ringCellsInto = [&](const std::vector<label>& seed, const label k, std::vector<label>& out,
                                 ringScratch& S, const label stopAfter = -1) -> bool
        {
            out.clear();
            S.cell.clear();
            S.point.clear();
            bool whole = true;
            // (false: a cell not met before, changed after that stamp)
            auto take = [&](const label c) -> bool
            {
                if( !S.cell.add(c) ) return true;
                out.push_back(c);
                return stopAfter < 0 || changedStamp[uid[c]] <= stopAfter;
            };
            for( const label c : seed )
                if( !take(c) ) { whole = false; break; }
            size_t from = 0;
            for( label ring = 0; ring < k && whole; ++ring )
            {
                const size_t to = out.size();
                for( size_t i = from; i < to && whole; ++i )
                    for( const auto& x : cf[out[i]] )
                    {
                        for( const label v : nf[x.first] )
                        {
                            if( !S.point.add(v) ) continue;
                            for( const label g : pFaces[v] )
                            {
                                const label a = nfOwn[g];
                                if( !take(a) ) { whole = false; break; }
                                if( nfBoundary[g] ) continue;
                                const label o = nfNei[g];
                                if( !take(o) ) { whole = false; break; }
                            }
                            if( !whole ) break;
                        }
                        if( !whole ) break;
                    }
                from = to;
            }
            return whole;
        };
        // a change at these cells: they and the cells sharing a point with
        // them carry its stamp
        std::vector<label>* nearChangePtr = nullptr;     // (set below, when looks are made ahead)
        std::vector<label> ringOut;                      // (for the searches of the loop below, on one thread)
        auto markChanged = [&](const std::vector<label>& cells)
        {
            const scalar tM0 = wall();
            ++stamp;
            ringCellsInto(cells, 1, ringOut, ringS[0]);
            for( const label c : ringOut ) changedStamp[uid[c]] = stamp;
            if( nearChangePtr && !nearChangePtr->empty() )
            {
                ringCellsInto(cells, 4, ringOut, ringS[0]);
                for( const label c : ringOut ) (*nearChangePtr)[c] = stamp;
            }
            tMark += wall() - tM0;
        };
        // (the steps before this loop keep no account of where they changed
        // the mesh: after them every item is looked at again)
        const bool changedBefore = changes > 0;
        if( changedBefore ) allChangedStamp = ++stamp;
        // (what a look reads of this round alone: which cells an earlier
        // change of the round has touched, the pits left by its absorbed
        // cells. A look that read cells changed in this round is not
        // remembered: next round it would read something else there.)
        const label roundStamp = stamp;
        // What is to be done for a face or cell above the targets: every change
        // that could help is tried and scored, and the one to make is chosen
        // (none: with the report of what was tried). Reads the mesh as it
        // stands; what it changes while trying (a point moved and put back)
        // lies at the item's own cells.
        struct cand { rscore before, after; int kind; std::vector<label> cells; label pt; point to; label g = -1; poly loop; std::vector<comboOp> ops; bool big = false; bool cone = false; bool slice = false; bool join = false; vector axis = Zero; scalar vol = 0; scalar parts[2] = {0, 0}; };
        struct decision
        {
            bool found = false;                 // a change was chosen: best
            bool again = false;                 // made again in a batch (not in the first pass over all items)
            cand best;
            std::vector<label> reach;           // the item's cells and those of its chain merges
            label made = -1;                    // the stamp of the last change made before this look
            std::string report;                 // what was tried, when nothing was chosen
            scalar tried[6];                    // the best outcome per kind of change
        };
        auto decide = [&](const std::pair<scalar, label>& b, const std::vector<label>& I, const scalar before, decision& D)
        {
            const label me = threadNo(), thisLook = nextLook();
            const inLook looking(memoHere(), thisLook);
            std::vector<label>& reach = D.reach;
            reach = I;
            std::vector<cand> cands;
                // candidates: kind 0 merge, 1 move, 2 absorb
                // kind 5 (to = apex): see evalSplit
                // kind 3: combine the bad face with a coplanar neighbour face
                if( b.second >= 0 && !faceDead[b.second] )
                {
                    const label f = b.second;
                    std::vector<label> gs;
                    for( const label v : nf[f] ) for( const label g : pFaces[v] ) gs.push_back(g);
                    std::sort(gs.begin(), gs.end());
                    gs.erase(std::unique(gs.begin(), gs.end()), gs.end());
                    for( const label g : gs )
                    {
                        if( !combinable(f, g) ) continue;
                        cand c; c.kind = 3; c.pt = -1; c.to = Zero; c.g = g;
                        if( !mergedLoop(f, g, c.loop) ) continue;
                        c.after = evalCombine(f, g, c.loop, c.before);
                        cands.push_back(c);
                        ++nKindT[me][0];
                    }
                }
                scalar tk = wall();
                auto lapKind = [&](const int k) { const scalar now = wall(); tKindT[me][k] += now - tk; tk = now; };
                lapKind(0);
                // The change made is the first that passes, by kind in the order combine, merge, move
                // (see below): once one passes, the candidates after it in that order could not be
                // chosen, and are not scored. (Most of a long island's time went to scoring the moves
                // of every free point after a merge had passed.) Not for the small cells outside the
                // layers, which choose among their merges otherwise.
                bool settled = false;
                if( !rs.smallCellsOnly ) for( const cand& x : cands ) if( x.after.pass() ) settled = true;
                // (a merge that the rule for a thinning stack below refuses does not pass)
                auto mergePasses = [&](const cand& c)
                {
                    return c.after.pass() && !(rs.bareTaper && b.second < 0 && !c.before.nInv && c.parts[1] > rs.maxNonOrtho);
                };
                const size_t firstMerge = cands.size();
                // (put down first, then scored)
                auto addMerge = [&](const std::vector<label>& S, const int kind = 0)
                {
                    if( settled ) return;
                    cand c; c.kind = kind; c.cells = S; c.pt = -1; c.to = Zero;
                    cands.push_back(std::move(c));
                };
                if( I.size() == 2 ) addMerge(I);
                std::vector<label> nbrs;
                for( const label c : I )
                    for( const auto& x : cf[c] )
                    {
                        if( nfBoundary[x.first] ) continue;
                        const label o = other(x.first, c);
                        if( std::find(I.begin(), I.end(), o) != I.end() || touched[o] ) continue;
                        // (a small cell outside the layers joins a cell of the grid, never a layer cell)
                        if( rs.smallCellsOnly && !(cellRef && o < label(cellRef->size()) && (*cellRef)[o] != 0) ) continue;
                        addMerge({c, o});
                        if( rs.groupMerges ) nbrs.push_back(o);
                    }
                if( rs.groupMerges )
                {
                    std::sort(nbrs.begin(), nbrs.end());
                    nbrs.erase(std::unique(nbrs.begin(), nbrs.end()), nbrs.end());
                    // (of a cell with very many neighbours, two at a time only of the 24 it has most area in common with: a
                    // cell of 212 faces along a trailing edge had 10 000 pairs tried at each look, 25 s for each repair)
                    if( I.size() == 1 && nbrs.size() > 24 )
                    {
                        std::map<label, scalar> shared;
                        for( const auto& x : cf[I[0]] ) if( !nfBoundary[x.first] ) shared[other(x.first, I[0])] += mag(fA[x.first]);
                        std::stable_sort(nbrs.begin(), nbrs.end(), [&](const label a, const label b) { return shared[a] > shared[b]; });
                        nbrs.resize(24);
                        std::sort(nbrs.begin(), nbrs.end());
                    }
                    if( I.size() == 2 )
                        for( const label o : nbrs ) addMerge({I[0], I[1], o});
                    else
                        for( size_t i = 0; i < nbrs.size(); ++i )
                            for( size_t j = i + 1; j < nbrs.size(); ++j )
                                addMerge({I[0], nbrs[i], nbrs[j]});
                    // agglomeration: with all neighbours across bad faces, and
                    // with every face neighbour
                    std::vector<label> star(I);
                    for( const label c : I )
                        for( const auto& x : cf[c] )
                            if( !nfBoundary[x.first] && faceScore(x.first) > 1 )
                            {
                                const label o = other(x.first, c);
                                if( !touched[o] && std::find(star.begin(), star.end(), o) == star.end() ) star.push_back(o);
                            }
                    if( star.size() > 3 && star.size() <= 8 ) addMerge(star);
                    std::vector<label> all(I);
                    bool ok = true;
                    for( const label c : I )
                        for( const auto& x : cf[c] )
                            if( !nfBoundary[x.first] )
                            {
                                const label o = other(x.first, c);
                                if( touched[o] ) ok = false;
                                if( std::find(all.begin(), all.end(), o) == all.end() ) all.push_back(o);
                            }
                    if( ok && all.size() > star.size() && all.size() <= 12 ) addMerge(all);
                }
                // (the merges after the first that passes are taken off again: they could not be chosen)
                {
                    const size_t nMerges = cands.size() - firstMerge;
                    const size_t passed = firstPassing(nMerges, 1, nThreads, [&](const size_t i) -> bool
                    {
                        const inLook trying(memoHere(), thisLook);
                        cand& c = cands[firstMerge + i];
                        c.after = evalMerge(c.cells, c.before, nullptr, &c.vol, c.parts);
                        return !rs.smallCellsOnly && mergePasses(c);
                    });
                    if( passed < nMerges ) { cands.resize(firstMerge + passed + 1); settled = true; }
                }
                // At a thinning stack a sideways merge can improve aspect
                // ratio by moving a centroid almost parallel to the layer
                // above. Do not trade a cell's aspect for faces over the
                // angle limit, even as an alternative to absorption. An
                // in-column neighbour may be available again next round.
                if( rs.bareTaper && b.second < 0 )
                    for( size_t i = firstMerge; i < cands.size(); ++i )
                        if( !cands[i].before.nInv && cands[i].parts[1] > rs.maxNonOrtho )
                            cands[i].after = NOTALLOWED;
                lapKind(1);
                if( rs.moves && !settled )
                {
                    std::vector<label> pts;
                    for( const label c : I ) for( const auto& x : cf[c] ) for( const label v : nf[x.first] ) if( v < label(maxMove.size()) && maxMove[v] > 0 ) pts.push_back(v);
                    std::sort(pts.begin(), pts.end());
                    pts.erase(std::unique(pts.begin(), pts.end()), pts.end());
                    // (point by point: the positions tried for one, up to the first that passes)
                    std::vector<std::vector<cand>> tried(pts.size());
                    const size_t passed = firstPassing(pts.size(), 40, nThreads, [&](const size_t atPoint) -> bool
                    {
                        const inLook trying(memoHere(), thisLook);
                        const label p = pts[atPoint];
                        std::vector<cand>& here = tried[atPoint];
                        // the point's cells must not have been changed this round
                        bool free = true;
                        for( const label f : pFaces[p] )
                            if( touched[nfOwn[f]] || (!nfBoundary[f] && touched[nfNei[f]]) ) free = false;
                        if( !free ) return false;
                        point lap = Zero; label nn = 0;
                        for( const label f : pFaces[p] )
                        {
                            const poly& pf = nf[f];
                            for( size_t i = 0; i < pf.size(); ++i )
                                if( pf[i] == p ) { lap += P[pf[(i + 1) % pf.size()]] + P[pf[(i + pf.size() - 1) % pf.size()]]; nn += 2; }
                        }
                        lap /= scalar(max(nn, label(1)));
                        const scalar mm = maxMove[p];
                        std::vector<vector> moves;
                        for( const scalar sc : {0.25, 0.5, 1.0} ) moves.push_back(sc*(lap - P[p]));
                        for( label k = 0; k < 3; ++k )
                            for( const scalar sc : {-0.05, 0.05, -0.1, 0.1, -0.25, 0.25, -0.5, 0.5, -1.0, 1.0} ) { vector m = Zero; m[k] = sc*mm; moves.push_back(m); }
                        const bool slide = slideNormal && p < label(slideNormal->normal.size()) && mag(slideNormal->normal[p]) > 0.5;
                        if( slide )
                        {
                            // boundary point on a flat patch: also along the
                            // plane's own axes
                            const vector& n = slideNormal->normal[p];
                            vector t1 = n ^ vector(1, 0, 0);
                            if( mag(t1) < 0.5 ) t1 = n ^ vector(0, 1, 0);
                            t1 /= mag(t1);
                            const vector t2 = n ^ t1;
                            for( const scalar sc : {-0.5, 0.5, -1.0, 1.0} ) { moves.push_back(sc*mm*t1); moves.push_back(sc*mm*t2); }
                        }
                        rscore least; bool anyMove = false;
                        for( vector m : moves )
                        {
                            if( slide ) m -= (slideNormal->normal[p] & m)*slideNormal->normal[p];
                            // within maxMove of the starting position
                            const vector off = P[p] + m - P0[p];
                            if( mag(off) > mm ) m = P0[p] + off*(mm/mag(off)) - P[p];
                            if( mag(m) < 1e-6*mm ) continue;
                            // A point that slides does not cross the border of its flat part: of its
                            // distance from the line of each border edge among its own faces, a tenth
                            // stays. The plane goes on beyond the border, the surface does not: a point
                            // of a flat wall that slides across a sharp edge of the body stands off the
                            // surface. (An octahedron with offset layers: a wall point 6.1 mm from an
                            // edge, free to move 8.5 mm, 0.3 of its longest edge, slid 8.0 mm across
                            // the edge and stood 1.3 mm off the next wall, 2 faces off.) Along the
                            // border it slides as far as before: with the distance to the border as
                            // the limit whatever the direction, a cell beside a hexagonal prism's rim
                            // that such a slide had repaired failed the mesh check and was absorbed.
                            if( slide && p < label(slideNormal->border.size()) )
                            {
                                bool crosses = false;
                                for( const auto& b : slideNormal->border[p] )
                                    if( ((P[p] + m - b.first) & b.second) < 0.1*((P0[p] - b.first) & b.second) ) { crosses = true; break; }
                                if( crosses ) continue;
                            }
                            rscore was;
                            const point to = P[p] + m;
                            const rscore is = evalMove(p, to, was, anyMove ? &least : nullptr);
                            // (one that betters nothing, or less than another place for this point, is not kept; the
                            // first is, for the report)
                            const bool first = !anyMove;
                            const bool leads = first || is.nInv < least.nInv || (is.nInv == least.nInv && is.mx < least.mx);
                            if( !leads && !is.pass() ) continue;
                            if( leads ) least = is;
                            anyMove = true;
                            if( !first && !better(is, was) && !is.pass() ) continue;
                            cand c; c.kind = 1; c.pt = p; c.to = to; c.before = was; c.after = is;
                            here.push_back(std::move(c));
                            if( !rs.smallCellsOnly && here.back().after.pass() ) return true;
                        }
                        return false;
                    });
                    settled = passed < pts.size();
                    for( size_t k = 0; k < pts.size() && k <= passed; ++k )
                        std::move(tried[k].begin(), tried[k].end(), std::back_inserter(cands));
                }
                lapKind(2);
                // a cell that fails checkMesh (inverted, skewness above 4,
                // non-orthogonality 90 or more) may be absorbed even when it is
                // as large as its neighbours
                auto failsCheckMesh = [&](const label c)
                {
                    if( VV[c] <= 0 || cellAspect(cf[c], VV[c]) > 1000 ) return true;
                    for( const auto& y : cf[c] )
                    {
                        const label f = y.first;
                        scalar skew = 0, angle = 0;
                        const scalar sc = nfBoundary[f]
                            ? boundaryScore(f, fA[f], CC[nfOwn[f]], &skew)
                            : internalScore(f, fA[f], CC[nfOwn[f]], CC[nfNei[f]], &skew, &angle);
                        if( sc >= INVALID || skew > 4 || angle >= 90 ) return true;
                    }
                    return false;
                };
                for( const label c : I )
                {
                    if( rs.smallCellsOnly || settled ) continue;
                    // a cell that is only small (its faces and shape pass) is
                    // merged or left alone, never absorbed: absorbing moves the
                    // wall in by the size of the cell (pipe test, 2026-11-21:
                    // worst wall point 0.001 -> 0.057 off the cylinder)
                    if( rs.minVolumeFraction > 0 && cellRef && VV[c] > 0 && cf[c].size() >= 4 )
                    {
                        scalar sNoSmall = aspectScore(cf[c], VV[c]);
                        for( const auto& y : cf[c] ) sNoSmall = max(sNoSmall, faceScore(y.first));
                        if( sNoSmall <= 1 ) continue;
                    }
                    cand x; x.kind = 2; x.cells = {c}; x.pt = -1; x.to = Zero;
                    const bool fails = failsCheckMesh(c);
                    x.after = evalAbsorb(c, keptAt(c) ? scalar(0) : fails ? rs.absorbInvalidFraction : rs.absorbFraction, x.before);
                    // Absorption eligibility above looks two neighbours away. Rank
                    // wall-preserving alternatives against the local cell size
                    // before selecting a removal that would expose grid faces.
                    x.big = substantialWallCell(c);
                    // A whole layer column counts as such a cell whatever its volume: its pit is as
                    // deep as the layers (a column pinched to a small wall face is a tenth of its
                    // neighbours and still leaves a lump of wall the height of the stack. Propeller,
                    // 8 layers 4.8 mm thick on 3.1 mm cells: 7 such columns absorbed, each a lump
                    // 4.8 mm high and 6 mm across; a split behind the wall face or a merge left 4 of
                    // them within 1.1 of the targets.)
                    if( !x.big && !rs.columnDepth.empty() && nfPatch )
                    {
                        scalar limit = 0;
                        const scalar depth = pitDepthOf(c, limit);
                        if( limit > 0 && depth >= limit ) x.big = true;
                        // And on a layered wall any cell that passes the mesh check, where its pit would
                        // show in the wall check: deeper than a twentieth of the width of the wall it
                        // stands on. A layer cell of a column on a narrow strip of wall beside a fan is
                        // a tenth of its neighbours and 2 to 4 mm high: no column by the depth above,
                        // and taken into the wall for a face at 82 to 85 degrees where 80 is the target,
                        // the cells above it after it. (A turned cube, 15 layers 0.15 m thick, fans in
                        // blocks: 5 such cells absorbed in a mesh with no invalid cell, three of them one
                        // on another, a pit 7.6 mm deep and 27 faces off the surface; the layers retreated
                        // from it and the next pass absorbed another, 6 faces 3.7 mm off at the end.)
                        else if( limit > 0 && !fails )
                        {
                            vector nw(vector::zero);
                            for( const auto& y : cf[c] ) if( nfBoundary[y.first] && onLayeredWall(y.first) ) nw += fA[y.first];
                            if( depth > 0.05*std::sqrt(mag(nw)) ) x.big = true;
                        }
                    }
                    // such a cell that passes the mesh check as it is (its faces are only above the
                    // targets) stays: absorbed, it leaves a pit of its own size in the wall, which
                    // is worse than a face a tenth over the target
                    if( x.big && !fails ) continue;
                    cands.push_back(x);
                }
                lapKind(3);
                // kind 4, chain merge: when nothing local passes, merge along the
                // largest faces (up a boundary-layer stack) until the merged
                // cell passes. Thin wall strips on flat layer cells are skewed by
                // their angle alone; only a thicker cell with the strips combined
                // into one face cures them.
                {
                    bool anyPass = false;
                    for( const cand& x : cands ) if( x.kind != 2 && x.after.pass() ) anyPass = true;
                    if( !anyPass && rs.groupMerges )
                    {
                        std::vector<label> S(I);
                        for( label step = 0; step < 24; ++step )
                        {
                            std::map<label, scalar> shared;
                            bool blocked = false;
                            for( const label c : S )
                                for( const auto& x : cf[c] )
                                {
                                    if( nfBoundary[x.first] ) continue;
                                    const label o = other(x.first, c);
                                    if( std::find(S.begin(), S.end(), o) != S.end() ) continue;
                                    if( touched[o] ) { blocked = true; continue; }
                                    shared[o] += mag(fA[x.first]);
                                }
                            label bestO = -1; scalar bestA = 0;
                            for( const auto& kv : shared ) if( kv.second > bestA ) { bestA = kv.second; bestO = kv.first; }
                            if( bestO < 0 ) break;
                            S.push_back(bestO);
                            if( S.size() < 3 ) continue;            // pairs were tried above
                            cand c; c.kind = 4; c.cells = S; c.pt = -1; c.to = Zero;
                            c.after = evalMerge(S, c.before);
                            if( c.after.pass() ) { cands.push_back(std::move(c)); anyPass = true; break; }
                            (void)blocked;
                        }
                        reach.insert(reach.end(), S.begin(), S.end());
                    }
                    // the same along the wall: a small wall face on a large cell
                    // (its centre far to the side) grows by merging the cells
                    // whose wall faces continue it on the same patch, in nearly
                    // the same plane, until the combined face is large enough
                    if( !anyPass && rs.groupMerges && b.second >= 0 && nfBoundary[b.second] )
                    {
                        const label f0 = b.second;
                        const vector n0 = fA[f0]/max(mag(fA[f0]), VSMALL);
                        std::vector<label> S(I), R{f0};
                        for( label step = 0; step < 24; ++step )
                        {
                            label bestG = -1; scalar bestA = 0;
                            for( const label r : R )
                                for( const label v : nf[r] )
                                    for( const label g : pFaces[v] )
                                    {
                                        if( !nfBoundary[g] || faceDead[g] ) continue;
                                        if( nfPatch && (*nfPatch)[g] != (*nfPatch)[f0] ) continue;
                                        const label o = nfOwn[g];
                                        if( touched[o] || std::find(S.begin(), S.end(), o) != S.end() ) continue;
                                        const scalar ag = mag(fA[g]);
                                        if( ag <= bestA || (fA[g] & n0) < combineCos*ag ) continue;
                                        // shares an edge with r, and its cell a face with the merged cell
                                        label nCommon = 0;
                                        for( const label w : nf[g] ) if( std::find(nf[r].begin(), nf[r].end(), w) != nf[r].end() ) ++nCommon;
                                        if( nCommon < 2 ) continue;
                                        bool faceNeighbour = false;
                                        for( const auto& x : cf[o] )
                                            if( !nfBoundary[x.first] && std::find(S.begin(), S.end(), other(x.first, o)) != S.end() )
                                                faceNeighbour = true;
                                        if( !faceNeighbour ) continue;
                                        bestA = ag; bestG = g;
                                    }
                            if( bestG < 0 ) break;
                            S.push_back(nfOwn[bestG]);
                            R.push_back(bestG);
                            cand c; c.kind = 4; c.cells = S; c.pt = -1; c.to = Zero;
                            c.after = evalMerge(S, c.before);
                            if( c.after.pass() ) { cands.push_back(std::move(c)); break; }
                        }
                        reach.insert(reach.end(), S.begin(), S.end());
                    }
                }
                lapKind(4);
                // kind 5, pyramid split of the cell behind a bad wall face
                if( rs.groupMerges && b.second >= 0 && nfBoundary[b.second] && !faceDead[b.second] )
                {
                    bool anyPass = false;
                    for( const cand& x : cands ) if( x.kind != 2 && x.after.pass() ) anyPass = true;
                    if( !anyPass )
                    {
                        // apex straight behind the face (a flat pyramid keeps
                        // the old centre on the right side of every triangle),
                        // optionally leaning towards the old centre; the best
                        // of a few heights is offered
                        const label f = b.second;
                        const scalar size = std::sqrt(mag(fA[f]));
                        const vector inward = -fA[f]/max(mag(fA[f]), VSMALL);
                        // (the centre of a cell of next to no volume, some of its faces turned over, can
                        // lie anywhere: a split leaning towards it put points 300 m away on a propeller)
                        scalar reachOf = 0;
                        for( const auto& y : cf[nfOwn[f]] )
                            for( const label v : nf[y.first] ) reachOf = max(reachOf, magSqr(P[v] - fC[f]));
                        vector toCentre = CC[nfOwn[f]] - fC[f];
                        if( magSqr(toCentre) > reachOf ) toCentre = Zero;
                        cand bestC; bool have = false;
                        for( const scalar lean : {0.0, 0.1, 0.25} )
                            for( const scalar h : {0.5, 0.35, 0.25, 0.15, 0.08, 0.04} )
                            {
                                cand c; c.kind = 5; c.cells = {nfOwn[f]}; c.pt = -1;
                                c.to = fC[f] + h*size*inward + lean*h*toCentre;
                                c.after = evalSplit(f, c.to, c.before);
                                if( !have || c.after.nInv < bestC.after.nInv
                                 || (c.after.nInv == bestC.after.nInv && c.after.mx < bestC.after.mx) )
                                { bestC = c; have = true; }
                            }
                        if( have ) cands.push_back(bestC);
                    }
                }
                // (kind 5 as well) a wall face on the wrong side of its cell: handed, with the cone in front
                // of it, to the neighbour on its side
                if( rs.groupMerges && b.second >= 0 && nfBoundary[b.second] && !faceDead[b.second] )
                {
                    const label f = b.second, c = nfOwn[f];
                    static const bool coneDebug = std::getenv("CFMESH_CONE_DEBUG");
                    if( coneDebug )
                    {
                        # pragma omp critical(coneDebugPrint)
                        Info<< "CONEITEM face at " << fC[f] << " cell " << CC[c] << " vol " << VV[c] << " score " << boundaryScore(f, fA[f], CC[c]) << endl;
                    }
                    if( VV[c] > 0 && boundaryScore(f, fA[f], CC[c]) >= INVALID )
                    {
                        // corners of the cell on the faces next to f
                        std::vector<label> apex, next;
                        for( const auto& y : cf[c] )
                        {
                            if( y.first == f || faceDead[y.first] ) continue;
                            bool touches = false;
                            for( const label v : nf[y.first] ) for( const label w : nf[f] ) if( v == w ) touches = true;
                            if( !touches ) continue;
                            if( !nfBoundary[y.first] ) next.push_back(nfOwn[y.first] == c ? nfNei[y.first] : nfOwn[y.first]);
                            for( const label v : nf[y.first] )
                                if( std::find(nf[f].begin(), nf[f].end(), v) == nf[f].end() && std::find(apex.begin(), apex.end(), v) == apex.end() )
                                    apex.push_back(v);
                        }
                        std::sort(next.begin(), next.end());
                        next.erase(std::unique(next.begin(), next.end()), next.end());
                        if( next.size() > 16 )
                        {
                            std::map<label, scalar> shared;
                            for( const auto& y : cf[c] ) if( !nfBoundary[y.first] ) shared[other(y.first, c)] += mag(fA[y.first]);
                            std::stable_sort(next.begin(), next.end(), [&](const label a, const label b) { return shared[a] > shared[b]; });
                            next.resize(16);
                            std::sort(next.begin(), next.end());
                        }
                        cand bestC; bool have = false;
                        // (of many corners the 48 nearest to the face. With more than 24 none was tried: a cell
                        // of 72 faces round the edge of a propeller's blade, 17 of them triangles of one wall)
                        if( apex.size() > 48 )
                        {
                            std::sort(apex.begin(), apex.end(), [&](const label v, const label w)
                            {
                                const scalar dv = magSqr(P[v] - fC[f]), dw = magSqr(P[w] - fC[f]);
                                return dv < dw || (dv == dw && v < w);
                            });
                            apex.resize(48);
                        }
                        {
                            for( const label B : apex )
                                for( const label X : next )
                                {
                                    if( !inCut.empty() && inCut[X] ) continue;
                                    cand x; x.kind = 5; x.cone = true; x.g = f; x.pt = B; x.to = Zero; x.cells = {c, X};
                                    x.after = evalCone(f, B, X, x.before);
                                    if( coneDebug )
                                    {
                                        # pragma omp critical(coneDebugPrint)
                                        Info<< "CONE face at " << fC[f] << " cell " << CC[c] << " vol " << VV[c] << " apex " << P[B] << " into cell at " << CC[X]
                                            << " vol " << VV[X] << ": invalid " << x.after.nInv << " worst " << x.after.mx << endl;
                                    }
                                    if( x.after.nInv >= 1000000 ) continue;
                                    // the valid one; of two valid ones the larger receiving cell unless it is clearly worse
                                    const bool better2 = !have || x.after.nInv < bestC.after.nInv
                                     || (x.after.nInv == bestC.after.nInv && x.after.nInv > 0 && x.after.mx < bestC.after.mx)
                                     || (x.after.nInv == 0 && bestC.after.nInv == 0
                                         && ((VV[X] > 2*VV[bestC.cells[1]] && x.after.mx < max(scalar(1), 1.5*bestC.after.mx))
                                          || (VV[X] >= 0.5*VV[bestC.cells[1]] && x.after.mx < bestC.after.mx)));
                                    if( better2 ) { bestC = x; have = true; }
                                }
                        }
                        if( have && bestC.after.nInv == 0 )
                        {
                            // the cells behind the faces that are cut are read as well
                            coneEdit E;
                            if( coneFaces(f, c, bestC.pt, E) )
                                for( const auto& y : E.rest )
                                    if( !nfBoundary[y.first] ) bestC.cells.push_back(nfOwn[y.first] == c ? nfNei[y.first] : nfOwn[y.first]);
                            for( const label q : bestC.cells ) if( std::find(reach.begin(), reach.end(), q) == reach.end() ) reach.push_back(q);
                            bool free = true;
                            if( !inCut.empty() ) for( const label q : bestC.cells ) if( inCut[q] ) free = false;
                            if( free ) cands.push_back(bestC);
                        }
                    }
                }
                // (kind 5 as well) an invalid cell round a sharp edge, where no change but absorbing it brings
                // its region within the targets: cut in two along the edge
                if( rs.groupMerges && !rs.smallCellsOnly && before >= INVALID )
                {
                    bool mended = false;
                    for( const cand& x : cands ) if( x.kind != 2 && x.after.pass() ) mended = true;
                    std::vector<std::pair<point, vector>> planes;
                    if( !mended )
                        for( const label c : I )
                        {
                            if( VV[c] <= 0 || cellScore(c) < INVALID ) continue;
                            const size_t nFirst = slicePlanes(c, planes);
                            static const bool cutDebug = std::getenv("CFMESH_CONE_DEBUG");
                            if( cutDebug )
                            {
                                # pragma omp critical(coneDebugPrint)
                                {
                                label nw = 0, nb = 0;
                                for( const auto& y : cf[c] ) if( !faceDead[y.first] ) ++(nfBoundary[y.first] ? nw : nb);
                                Info<< "CUTCELL " << CC[c] << " size " << std::cbrt(VV[c]) << " faces " << nb << " + " << nw << " wall, planes " << label(planes.size());
                                for( const auto& pl : planes )
                                {
                                    coneEdit E; rscore b4;
                                    if( !sliceFaces(c, pl.first, pl.second, E) ) { Info<< " noring"; continue; }
                                    const rscore a = evalSlice(c, pl.first, pl.second, b4);
                                    if( a.nInv >= 1000000 ) Info<< " flake"; else Info<< " " << a.nInv << "/" << b4.nInv << ":" << a.mx;
                                }
                                Info<< endl;
                                {
                                    label iBest = -1, nLeast = 1000000;
                                    for( size_t i = 0; i < planes.size(); ++i )
                                    {
                                        rscore b4; const rscore a = evalSlice(c, planes[i].first, planes[i].second, b4);
                                        if( a.nInv < nLeast ) { nLeast = a.nInv; iBest = i; }
                                    }
                                    rscore b4;
                                    if( iBest >= 0 && nLeast > 0 ) evalSlice(c, planes[iBest].first, planes[iBest].second, b4, true);
                                }
                                for( const auto& y : cf[c] )
                                {
                                    const label g = y.first;
                                    if( faceDead[g] ) continue;
                                    const scalar s = nfBoundary[g] ? boundaryScore(g, fA[g], CC[c]) : internalScore(g, fA[g], CC[nfOwn[g]], CC[nfNei[g]]);
                                    if( s >= INVALID ) Info<< "    fails: " << (nfBoundary[g] ? "wall" : "inside") << " face at " << fC[g] << " area " << mag(fA[g])/std::pow(max(VV[c], scalar(1e-30)), 2.0/3.0) << " normal " << fA[g]/max(mag(fA[g]), VSMALL) << endl;
                                }
                                }
                            }
                            cand bestC; bool have = false;
                            for( size_t i = 0; i < planes.size(); ++i )
                            {
                                if( i >= nFirst && have ) break;
                                const auto& pl = planes[i];
                                cand x; x.kind = 5; x.slice = true; x.pt = -1; x.cells = {c}; x.to = pl.first; x.axis = pl.second;
                                x.after = evalSlice(c, pl.first, pl.second, x.before);
                                if( x.after.nInv > 0 ) continue;
                                if( !have || x.after.mx < bestC.after.mx ) { bestC = x; have = true; }
                            }
                            if( !have ) continue;
                            // (the cells behind the faces that are cut are read, and changed, as well)
                            coneEdit E;
                            if( !sliceFaces(c, bestC.to, bestC.axis, E) ) continue;
                            for( const auto& y : E.rest )
                                if( !nfBoundary[y.first] ) bestC.cells.push_back(nfOwn[y.first] == c ? nfNei[y.first] : nfOwn[y.first]);
                            bool free = true;
                            for( const label q : bestC.cells ) if( touched[q] ) free = false;
                            if( !free ) continue;
                            for( const label q : bestC.cells ) if( std::find(reach.begin(), reach.end(), q) == reach.end() ) reach.push_back(q);
                            cands.push_back(bestC);
                        }
                }
                // (kind 5 as well) a face above the targets with an edge of next to no length: its two ends as one
                if( rs.groupMerges && !rs.smallCellsOnly && b.second >= 0 && !faceDead[b.second] )
                {
                    bool mended = false;
                    for( const cand& x : cands ) if( x.kind != 2 && x.after.pass() ) mended = true;
                    if( !mended )
                    {
                        scalar least = GREAT;
                        for( const label c : I ) least = min(least, VV[c]);
                        const poly q = nf[b.second];
                        cand bestC; bool have = false;
                        if( least > 0 )
                            for( size_t i = 0; i < q.size(); ++i )
                            {
                                const label u = q[i], v = q[(i + 1) % q.size()];
                                if( mag(P[u] - P[v]) > 0.15*std::cbrt(least) ) continue;
                                for( const int turn : {0, 1} )
                                {
                                    cand x; x.kind = 5; x.join = true; x.pt = turn ? v : u; x.g = turn ? u : v; x.to = Zero;
                                    x.after = evalJoin(x.pt, x.g, x.before);
                                    if( x.after.nInv >= 1000000 ) continue;
                                    if( !have || x.after.nInv < bestC.after.nInv || (x.after.nInv == bestC.after.nInv && x.after.mx < bestC.after.mx) )
                                    { bestC = x; have = true; }
                                }
                            }
                        if( have )
                        {
                            bestC.cells = joinCells(bestC.pt, bestC.g);
                            for( const label c : bestC.cells ) if( std::find(reach.begin(), reach.end(), c) == reach.end() ) reach.push_back(c);
                            cands.push_back(bestC);
                        }
                    }
                }
                lapKind(5);
                for( const cand& x : cands ) if( x.kind >= 0 && x.kind <= 5 && x.kind != 3 ) ++nKindT[me][x.kind == 0 ? 1 : x.kind == 1 ? 2 : x.kind == 2 ? 3 : x.kind];
                // a change that brings its region within the targets (combining
                // faces, merges, moves, chain merges, a pyramid split, then
                // absorbing), else the largest improvement
                const cand* best = nullptr;
                // The small cells outside the layers: only merges with one neighbour, and only those that
                // leave the merged cell valid and its faces and shape within the bar below, or no worse than
                // the worst the two cells have now. Of those that end the smallness, the one whose worst
                // face scores best. Where every neighbour is as small (a cluster of slivers at a junction
                // of walls), the largest merged cell: it is looked at again in the next round.
                if( rs.smallCellsOnly )
                {
                    const cand* bestSmall = nullptr;
                    for( const cand& x : cands )
                    {
                        if( x.kind != 0 || x.after.nInv > 0 || x.vol <= 0 ) continue;
                        // how far under the limit the smallest of the two is. A cell under a fifth of
                        // the limit (a flake between a cell and the wall, a corner the cut left) merges
                        // whenever the result is within the targets but for the angle of its faces,
                        // which may reach 85 degrees: a few faces between the target and that are
                        // less harm to a solver than a cell a hundredth of its neighbours. A larger
                        // one does no such harm as it is, and merges only where the result is as
                        // good as the two cells are now, or within half the targets. (Up to the
                        // targets: a pipe and a cylinder along the grid, without one cell under a
                        // hundredth of a neighbour, went from 28 and 38 degrees to 60 and 53.)
                        scalar under = 0;
                        for( const label c : x.cells ) under = max(under, tooSmall(c));
                        const bool tiny = under >= 5;
                        const scalar bar = (tiny || x.before.nInv > 0) ? scalar(1) : scalar(0.5);
                        if( !(x.after.mx <= bar || (x.before.nInv == 0 && x.after.mx <= x.before.mx)
                           || (tiny && x.parts[0] <= 1 && x.parts[1] <= max(rs.maxNonOrtho, scalar(85)))) ) continue;
                        scalar ref = 0;
                        for( const label c : x.cells )
                            ref = max(ref, smallRef(c, x.cells.size() == 2 ? x.cells[c == x.cells[0] ? 1 : 0] : label(-1)));
                        if( x.vol >= rs.minVolumeFraction*ref )
                        {
                            if( !best || x.after.mx < best->after.mx ) best = &x;
                        }
                        else if( !bestSmall || x.vol > bestSmall->vol ) bestSmall = &x;
                    }
                    if( !best ) best = bestSmall;
                }
                if( !rs.smallCellsOnly )
                for( const int kind : {3, 0, 1, 4, 5, 2} )
                {
                    // (before absorbing: a wall face handed over that leaves its cells valid, see below)
                    // (before a cell the size of its neighbours is absorbed, which leaves a pit of that size
                    // in the wall: a change that leaves everything valid and close to the targets. Among
                    // them a wall face handed to the neighbour on its side, see below. Not for a small
                    // cell: there a change above the targets costs a quality pass and absorbing costs
                    // nothing that shows - Rotor 37 with layers, 83 faces handed over whatever the cell's
                    // size: skewness 3.73 after the repair, a second pass, 80 cells absorbed instead of 40.)
                    if( kind == 2 && !best )
                    {
                        bool bigAbsorb = false;
                        for( const cand& x : cands ) if( x.kind == 2 && x.big ) bigAbsorb = true;
                        if( bigAbsorb )
                        {
                            for( const cand& x : cands )
                                if( x.kind != 2 && x.after.nInv == 0 && x.after.mx <= 1.25 && better(x.after, x.before)
                                 && (!best || x.after.mx < best->after.mx) ) best = &x;
                            // (a wall face handed over, whatever its distance from the targets: the quality
                            // passes mend a skewed face, nothing mends a pit)
                            if( !best )
                                for( const cand& x : cands )
                                    if( !best && x.kind == 5 && (x.cone || x.slice) && x.after.nInv == 0 && better(x.after, x.before) ) best = &x;
                        }
                    }
                    for( const cand& x : cands )
                        if( !best )
                        if( x.kind == kind && x.after.pass() ) best = &x;
                }
                // A wall face handed over leaves both cells valid for good; a merge that is only near the
                // targets keeps the sliver, and the merged cell fails again when a point moves. (Keeping
                // such a cell from being absorbed while a merge left it valid was tried: all six merged
                // cells of a wing's tip failed in a later round and were absorbed then, twice the size.)
                if( !best && !rs.smallCellsOnly )
                {
                    bool bigCell = false;
                    for( const cand& x : cands ) if( x.kind == 5 && (x.cone || x.slice) && substantialWallCell(x.cells[0]) ) bigCell = true;
                    if( bigCell )
                        for( const cand& x : cands )
                            if( !best && x.kind == 5 && (x.cone || x.slice) && x.after.nInv == 0 && x.after.mx <= 1.25 && better(x.after, x.before) ) best = &x;
                }
                if( !best && !rs.smallCellsOnly )
                {
                    scalar bestGain = 0;
                    for( const cand& x : cands )
                    {
                        if( !better(x.after, x.before) ) continue;
                        const scalar gain = x.before.value(INVALID) - x.after.value(INVALID);
                        if( !best || gain > bestGain ) { best = &x; bestGain = gain; }
                    }
                }
                // No change improves the worst face of the region, and the item is a face of the boundary:
                // the faces over the targets one by one. That face combined with another in its plane,
                // where that brings some of them within the targets and leaves nothing invalid and the
                // worst no worse.
                // (The worst face of a region is often another than the one the item is about, and one no
                // change of the region mends: a sliver along an outlet with three outlet faces at
                // skewness 3.56 to 3.60 and a face of 82.4 degrees to its neighbour, over the 80 the repair
                // aims at and within what the mesh check allows. Combining two of the outlet faces brought
                // all three under 3.5; judged by the worst face alone it changed nothing and was not made,
                // and the quality loop refined there for a second pass. Points moved by the same rule were
                // tried with it: that mesh had 239 face-tet failures for 216, and with the moves alone a
                // cell failed the mesh check in the first pass.)
                // (Judged with the cells' centres as the combined face leaves them: see evalCombineExact.
                // By the centres as they are, a box at 33 degrees to the grid had a face of its sliver
                // go from under 3.5 to 3.68 by such a change. Faces between cells combined by this rule
                // too: of 114 boxes, prisms and round rims three meshes changed, and the repair of the
                // quality pass left one of them at skewness 3.63 for 3.52.)
                if( !best && !rs.smallCellsOnly && b.second >= 0 && nfBoundary[b.second] )
                {
                    label bestOver = 0; scalar bestMx = 0;
                    for( const cand& x : cands )
                    {
                        if( x.kind != 3 ) continue;
                        rscore eb;
                        const rscore ea = evalCombineExact(b.second, x.g, x.loop, eb);
                        if( eb.nInv != 0 || ea.nInv != 0 || ea.mx > eb.mx || ea.nOver >= eb.nOver ) continue;
                        if( !best || ea.nOver < bestOver || (ea.nOver == bestOver && ea.mx < bestMx) ) { best = &x; bestOver = ea.nOver; bestMx = ea.mx; }
                    }
                }
                // A small wall face that looks the wrong way, folded back against a larger one of its cell and patch (a
                // sliver over a blade's thin edge, turned by 125 degrees from the wall beside it): the two as one face,
                // where that looks as the larger one does and leaves the region valid. No point of the wall moves.
                // (Rather than the cell absorbed into the wall, which cuts the edge back by a cell.)
                if
                (
                    (!best || best->kind == 2) && !rs.smallCellsOnly && !rs.keepBoundaryFaces && b.second >= 0
                 && nfBoundary[b.second] && !faceDead[b.second] && !oneNeighbourCell(nfOwn[b.second])
                 && boundaryScore(b.second, fA[b.second], CC[nfOwn[b.second]]) >= INVALID
                )
                {
                    const label f = b.second, c = nfOwn[f];
                    label nLive = 0;
                    for( const auto& y : cf[c] ) if( !faceDead[y.first] ) ++nLive;
                    cand bestC; bool have = false;
                    if( nLive > 4 )
                        for( const auto& y : cf[c] )
                        {
                            const label g = y.first;
                            if( g == f || faceDead[g] || !nfBoundary[g] || (nfPatch && (*nfPatch)[g] != (*nfPatch)[f]) ) continue;
                            if( mag(fA[g]) < 2*mag(fA[f]) ) continue;
                            cand x; x.kind = 3; x.pt = -1; x.to = Zero; x.g = g;
                            if( !mergedLoop(f, g, x.loop) ) continue;
                            vector A; point C;
                            polyGeometry(x.loop, P, A, C);
                            if( (A & fA[g]) < 0.94*mag(A)*mag(fA[g]) ) continue;
                            x.after = evalCombineExact(f, g, x.loop, x.before);
                            if( x.after.nInv > 0 || x.after.mx > 1.25 || !better(x.after, x.before) ) continue;
                            if( !have || x.after.mx < bestC.after.mx ) { bestC = x; have = true; }
                        }
                    if( have )
                    {
                        cands.push_back(bestC);
                        best = &cands.back();
                    }
                }
                std::string report;
                if( !best )
                {
                    scalar bk[6] = {GREAT, GREAT, GREAT, GREAT, GREAT, GREAT};
                    for( const cand& x : cands ) bk[x.kind] = min(bk[x.kind], x.after.value(INVALID) - x.before.value(INVALID));
                    OStringStream os;
                    os  << (b.second < 0 ? "cell" : (nfBoundary[b.second] ? "wall face" : "face"))
                        << " score " << before << ", cells";
                    for( const label c : I )
                    {
                        label nb = 0, nw = 0;
                        for( const auto& y : cf[c] ) (nfBoundary[y.first] ? nw : nb)++;
                        os  << " [vol " << VV[c] << " (" << VV[c]/max(largestNeighbourVol(c), VSMALL)
                            << " of largest neighbour), " << nb << " internal + " << nw << " wall faces, centre "
                            << CC[c] << "]";
                    }
                    os  << "; best change (after - before) merge " << bk[0] << ", move " << bk[1] << ", absorb " << bk[2]
                        << ", combine faces " << bk[3] << ", chain merge " << bk[4] << ", pyramid split " << bk[5];
                    if( rs.smallCellsOnly )
                    {
                        // the neighbours it could have joined, and what each merge would give
                        label nLayerNb = 0, nBusy = 0;
                        for( const label c : I )
                            for( const auto& y : cf[c] )
                            {
                                if( nfBoundary[y.first] ) continue;
                                const label o = other(y.first, c);
                                if( !(cellRef && o < label(cellRef->size()) && (*cellRef)[o] != 0) ) ++nLayerNb;
                                else if( touched[o] ) ++nBusy;
                            }
                        os  << "; " << nLayerNb << " faces to layer cells, " << nBusy << " to cells changed this round; merges tried:";
                        for( const cand& x : cands )
                        {
                            if( x.kind != 0 ) continue;
                            os  << " [with a cell of volume " << (x.cells.size() > 1 ? VV[x.cells[1]] : scalar(0))
                                << ": merged volume " << x.vol << ", " << x.after.nInv << " invalid, score "
                                << x.after.mx << " (before " << x.before.mx << ", " << x.before.nInv << " invalid)]";
                        }
                    }
                    report = os.str();
                }
            D.found = best != nullptr;
            if( best ) D.best = *best;
            // (the faces a merge combines, for the one chosen only: the same evaluation again)
            if( best && (best->kind == 0 || best->kind == 4) )
            {
                rscore again;
                // A merge can cure skewness while joining sound wall
                // panels into a folded polygon. Try the same cells with
                // the original panels. Do not turn a valid merge into an
                // absorption or alter the layer front before extrusion.
                bool folded=false;
                scalar v=0;
                const auto combined=evalMerge
                (
                    D.best.cells,again,&D.best.ops,&v,nullptr,&folded
                );
                if( folded && combined.pass() && !rs.convexBoundaryCombines
                 && !rs.smallCellsOnly )
                {
                    std::vector<comboOp> separate;
                    bool bad=false;
                    scalar volume=0;
                    const auto keep=evalMerge
                    (
                        D.best.cells,again,&separate,&volume,nullptr,&bad,true
                    );
                    if( !bad && keep.pass() && keep.mx<=combined.mx+1e-9
                     && mag(volume-v)<=0.01*v )
                        D.best.ops.swap(separate);
                }
            }
            D.report = report;
            for( int k = 0; k < 6; ++k ) D.tried[k] = GREAT;
            for( const cand& x : cands ) D.tried[x.kind] = min(D.tried[x.kind], x.after.value(INVALID));
        };

        // A look reads the mesh and changes nothing, so several can be made
        // at once. When the loop below comes to an item that needs a look,
        // it has the next items that need one looked at with it, on the
        // threads there are; it then goes on through the items in its order
        // as before, and takes a look made ahead unless a change made since
        // lies within what that look read (such an item is looked at again
        // when its turn comes). The changes and their order are those of
        // one thread. (All items are not looked at ahead of the loop: on a
        // mesh with many changes close together the loop passes most of
        // them over, because an earlier change of the round has touched
        // their cells, and looking at them costs eight times the work.)
        auto cellsOf = [&](const std::pair<scalar, label>& b)
        {
            std::vector<label> I;
            if( b.second < 0 ) I.push_back(-1 - b.second);
            else
            {
                I.push_back(nfOwn[b.second]);
                if( !nfBoundary[b.second] ) I.push_back(nfNei[b.second]);
            }
            return I;
        };
        auto keyOf = [&](const std::pair<scalar, label>& b)
        {
            std::vector<label> key;
            if( b.second < 0 ) key = {label(-1), uid[-1 - b.second]};
            else { key = nf[b.second]; std::sort(key.begin(), key.end()); }
            return key;
        };
        auto isQuiet = [&](const std::vector<label>& key) -> bool
        {
            const auto it = quiet.find(key);
            if( it == quiet.end() || it->second.stamp < allChangedStamp ) return false;
            for( const label u : it->second.read ) if( changedStamp[u] > it->second.stamp ) return false;
            return true;
        };
        // (rounds that go on from others: the items settled there are looked at once more, only to find
        // the cells the look reads. They stay settled until one of those changes)
        // (all at once: nothing changes here. One after the other, 19 000 of them on a turbine took 3 s of each repair)
        if( phase && phase->isSettled && round == phase->start )
        {
            const label nB = bad.size();
            std::vector<char> isOne(nB, 0);                 // 1: settled, 2: with its cells
            std::vector<quietItem> found(nB);
            eachThenHelp(nB, 16, nB < 64 ? label(1) : nThreads, [&](const label i)
            {
                const auto& b = bad[i];
                if( !phase->isSettled(keyOf(b)) ) return;
                isOne[i] = 1;
                if( changedBefore ) return;
                const std::vector<label> I = cellsOf(b);
                scalar before = 0;
                if( rs.smallCellsOnly ) { for( const label c : I ) before = max(before, min(tooSmall(c), 0.5*INVALID)); }
                else for( const label c : I ) before = max(before, cellScore(c));
                if( before <= 1 ) return;
                decision D;
                decide(b, I, before, D);
                std::vector<label> reads;
                ringCellsInto(D.reach, 3, reads, ringS[threadNo()]);
                found[i].stamp = stamp;
                found[i].read.reserve(reads.size());
                for( const label c : reads ) found[i].read.push_back(uid[c]);
                found[i].report = D.report;
                isOne[i] = 2;
            });
            for( label i = 0; i < nB; ++i )
            {
                if( !isOne[i] ) continue;
                const std::vector<label> key = keyOf(bad[i]);
                phase->settledIn.push_back(key);
                if( isOne[i] == 2 ) quiet[key] = std::move(found[i]);
            }
        }
        std::vector<decision> ahead;
        std::vector<char> lookedAhead;
        std::vector<label> nearChange;                  // per cell: the stamp of the last change within four rings
        nearChangePtr = &nearChange;
        // (not for the small cells outside the layers: a look there tries a few merges of two
        // cells and costs less than keeping account, after each of tens of thousands of merges,
        // of the cells within four rings whose looks it has made stale. Rotor 37, 37 600 looks:
        // 38 s with the looks made ahead on 6 threads, 5 s one after the other, the same merges.)
        if( nThreads > 1 && bad.size() >= 16 && !rs.smallCellsOnly && !getenv("CFMESH_REPAIR_SERIAL") )
        {
            ahead.resize(bad.size());
            lookedAhead.assign(bad.size(), 0);
            nearChange.assign(nCells, label(-1));
        }
        // The small cells outside the layers: every look the loop below will need is made at the
        // round's start, at once on the threads there are, with the cells it reads (three rings
        // round its cells, as for the items passed over) and the stamp of the last change before
        // it. In its turn the loop takes such a look while none of those cells has changed since:
        // a look made then reads what this one read, as it was, and finds the same. Otherwise it
        // has the look made again, with those of the next items whose looks are out of date (or
        // were not made: passed over then, no longer now), at once. The changes and their order
        // are those of one thread. (The looks made ahead above cost more than they saved here:
        // after each of tens of thousands of merges they marked four rings of cells.)
        tPre += wall() - tick;
        std::vector<decision> early;
        std::vector<std::vector<label>> earlyRead;
        std::vector<label> earlyStamp;
        std::vector<scalar> earlyBefore;
        std::vector<char> earlyMade, earlyStale, earlyBatch;
        if( rs.smallCellsOnly && nThreads > 1 && bad.size() >= 64 && !getenv("CFMESH_REPAIR_SERIAL") )
        {
            const auto tE0 = std::chrono::steady_clock::now();
            const label nB = bad.size();
            early.resize(nB);
            earlyRead.resize(nB);
            earlyStamp.assign(nB, stamp);
            earlyBefore.assign(nB, 0);
            earlyMade.assign(nB, 0);
            earlyStale.assign(nB, 0);
            earlyBatch.assign(nB, 0);
            eachThenHelp(nB, 16, nThreads, [&](const label i)
            {
                const std::vector<label> J = cellsOf(bad[i]);
                scalar bj = 0;
                for( const label c : J ) bj = max(bj, min(tooSmall(c), 0.5*INVALID));
                earlyBefore[i] = bj;
                if( bj <= 1 || (!checkQuiet && isQuiet(keyOf(bad[i]))) ) return;
                decide(bad[i], J, bj, early[i]);
                ringCellsInto(early[i].reach, 3, earlyRead[i], ringS[threadNo()]);
                earlyMade[i] = 1;
            });
            tEarly += std::chrono::duration<double>(std::chrono::steady_clock::now() - tE0).count();
        }
        // (a look made at once is good while none of the cells it read has changed since)
        auto earlyFresh = [&](const size_t i) -> bool
        {
            if( !earlyMade[i] || earlyStale[i] ) return false;
            for( const label c : earlyRead[i] ) if( changedStamp[uid[c]] > earlyStamp[i] ) { earlyStale[i] = 1; return false; }
            return true;
        };
        // items found with a cell changed in this round: such a cell stays so to the round's end,
        // so the search for the next items to look at passes them by without reading them again
        // (with tens of thousands of items close together that search took most of the time)
        std::vector<char> outThisRound(bad.size(), 0);
        const auto lookedOut = [&](const std::vector<label>& cells) -> bool
        {
            if( looksAt.empty() || cells.empty() ) return false;
            for( const label c : cells )
                if( uid[c] >= label(looksAt.size()) || looksAt[uid[c]] < mostLooks ) return false;
            return true;
        };
        // First looks at a stretch of the list, at once. Where little changes any more (what the blocks of a very large place
        // left) nearly every one is still good in its turn, and the stretches grow to all of the list; where much does, they
        // cost more than they save. (In batches from the start, 26 000 looks kept three of 32 threads at work. All of the list
        // at once: 1500 cells of folded layers side by side, 23 rounds, 35 000 looks of which 68 were still good, as most are
        // mended together with one before them: 27 s on 32 threads, 1.4 s on one.)
        bool inStretches = !lookedAhead.empty() && bad.size() >= 256 && (stretchUsed*nThreads >= 2 || 2*changesLast <= changesThen);
        size_t stretchEnd = 0, stretch = max(label(256), 8*nThreads);
        label stretchMade = 0, usedBefore = 0;
        const auto stretchDone = [&]()
        {
            if( !stretchMade ) return;
            stretchUsed = scalar(nAhead - nAgainUsed - usedBefore)/stretchMade;
            stretchMade = 0;
        };
        const auto nextStretch = [&](const size_t from)
        {
            const bool first = !stretchEnd;
            stretchDone();
            if( !first && stretchUsed*nThreads < 2 ) { inStretches = false; return; }
            if( !first && stretchUsed > 0.3 ) stretch *= 4;
            stretchEnd = min(bad.size(), from + stretch);
            usedBefore = nAhead - nAgainUsed;
            const scalar tD0 = wall(), cD0 = scopeTimer::cpuNow();
            std::atomic<label> nMade(0);
            eachThenHelp(label(stretchEnd - from), max(label(1), min(label(16), label(stretchEnd - from)/(8*nThreads))), nThreads, [&](const label k)
            {
                const label i = from + k;
                if( lookedAhead[i] ) return;
                const std::vector<label> J = cellsOf(bad[i]);
                for( const label c : J ) if( touched[c] ) return;
                if( lookedOut(J) ) return;
                scalar bj = 0;
                for( const label c : J ) bj = max(bj, cellScore(c));
                if( bj <= 1 || (!checkQuiet && isQuiet(keyOf(bad[i]))) ) return;
                decide(bad[i], J, bj, ahead[i]);
                ahead[i].made = stamp;
                lookedAhead[i] = 1;
                ++nMade;
            });
            stretchMade = nMade;
            tAhead += wall() - tD0;
            cpuAhead += scopeTimer::cpuNow() - cD0;
        };
        for( size_t badI = 0; badI < bad.size(); ++badI )
        {
            if( inStretches && badI >= stretchEnd ) nextStretch(badI);
            const std::pair<scalar, label>& b = bad[badI];
            const std::vector<label> I = cellsOf(b);
            bool skip = false;
            for( const label c : I ) if( touched[c] ) skip = true;
            if( skip ) continue;
            if( lookedOut(I) ) continue;
            // the neighbourhood's current score
            scalar before = 0;
            if( rs.smallCellsOnly ) { for( const label c : I ) before = max(before, min(tooSmall(c), 0.5*INVALID)); }
            else for( const label c : I ) before = max(before, cellScore(c));
            if( before <= 1 ) continue;            // fixed by an earlier change

            // nothing to do for it at the last look, and nothing it read
            // has changed since: passed over
            const std::vector<label> quietKey = keyOf(b);
            bool wasQuiet = false;
            {
                const auto it = quiet.find(quietKey);
                if( it != quiet.end() )
                {
                    bool same = it->second.stamp >= allChangedStamp;
                    for( const label u : it->second.read )
                        if( changedStamp[u] > it->second.stamp ) { same = false; break; }
                    if( same && !checkQuiet )
                    {
                        if( label(unresolved.size()) < nUnresolvedShown ) unresolved.push_back(it->second.report);
                        ++nPassedOver;
                        continue;
                    }
                    wasQuiet = same;
                    if( !same ) quiet.erase(it);
                }
            }
            ++nLooks;
            if( !looksAt.empty() )
                for( const label c : I )
                {
                    if( uid[c] >= label(looksAt.size()) ) looksAt.resize(uid[c] + 1, 0);
                    ++looksAt[uid[c]];
                }

            decision here;
            decision* D = &here;
            auto stillGood = [&](const size_t i) -> bool
            {
                if( !lookedAhead[i] ) return false;
                for( const label c : ahead[i].reach ) if( nearChange[c] > ahead[i].made ) return false;
                return true;
            };
            // (the look made at once, while none of the cells it read has changed since; else it
            // is made again, with those of the next items that need one, at once)
            const bool useEarly = !earlyMade.empty();
            if( useEarly )
            {
                // (and made for the score the item has now)
                if( earlyBefore[badI] == before && earlyFresh(badI) ) { ++nEarly; if( earlyBatch[badI] ) ++nRemadeUsed; }
                else
                {
                    const scalar tD0 = wall(), cD0 = scopeTimer::cpuNow();
                    // (as many as are likely to be still good in their turn)
                    const label most = max(label(1), label(2*nThreads*scalar(nRemadeUsed + 8)/scalar(nRemade + 8)));
                    std::vector<label> batch{label(badI)};
                    std::vector<scalar> beforeOf{before};
                    const size_t searchEnd = min(bad.size(), badI + 1 + size_t(4*most + 16));
                    for( size_t j = badI + 1; j < searchEnd && label(batch.size()) < most; ++j )
                    {
                        if( outThisRound[j] ) continue;
                        const std::vector<label> J = cellsOf(bad[j]);
                        bool skipJ = false;
                        for( const label c : J ) if( touched[c] ) skipJ = true;
                        if( skipJ ) { outThisRound[j] = 1; continue; }
                        scalar bj = 0;
                        for( const label c : J ) bj = max(bj, min(tooSmall(c), 0.5*INVALID));
                        if( bj <= 1 ) continue;
                        if( earlyMade[j] ) { if( earlyBefore[j] == bj && earlyFresh(j) ) continue; }
                        else if( !checkQuiet && isQuiet(keyOf(bad[j])) ) continue;
                        batch.push_back(j);
                        beforeOf.push_back(bj);
                    }
                    const label n = batch.size();
                    eachThenHelp(n, 1, n > 1 ? nThreads : label(1), [&](const label k)
                    {
                        const label j = batch[k];
                        early[j] = decision();
                        earlyBefore[j] = beforeOf[k];
                        decide(bad[j], cellsOf(bad[j]), beforeOf[k], early[j]);
                        ringCellsInto(early[j].reach, 3, earlyRead[j], ringS[threadNo()]);
                        earlyStamp[j] = stamp;
                        earlyMade[j] = 1;
                        earlyStale[j] = 0;
                        earlyBatch[j] = k > 0;
                    });
                    nRemade += n - 1;
                    tDecide += wall() - tD0;
                    cpuDecide += scopeTimer::cpuNow() - cD0;
                }
                D = &early[badI];
            }
            else if( lookedAhead.empty() )
            {
                const scalar tD0 = wall(), cD0 = scopeTimer::cpuNow();
                decide(b, I, before, here);
                tDecide += wall() - tD0;
                cpuDecide += scopeTimer::cpuNow() - cD0;
            }
            else
            {
                if( stillGood(badI) ) { ++nAhead; if( ahead[badI].again ) ++nAgainUsed; }
                else
                {
                    // This item and the next ones that need a look, at once.
                    // How many: as many as are likely to be still good when
                    // the loop comes to them (where the changes lie close
                    // together most are not, and looking ahead only costs).
                    const label most =
                        max(label(1), label(2*nThreads*scalar(nAgainUsed + 8)/scalar(nAgain - nAgainFirst + 8)));
                    std::vector<label> batch{label(badI)};
                    std::vector<scalar> beforeOf{before};
                    ++nAgainFirst;
                    // (in a bounded stretch of the list: with tens of thousands of items, most
                    // of them looked at already or quiet, searching all of it each time took
                    // most of the pass. Which items are looked at ahead changes no decision.)
                    const size_t searchEnd = min(bad.size(), badI + 1 + size_t(max(label(256), 16*most)));
                    for( size_t j = badI + 1; j < searchEnd && label(batch.size()) < most; ++j )
                    {
                        if( outThisRound[j] || stillGood(j) ) continue;
                        const std::vector<label> J = cellsOf(bad[j]);
                        bool skipJ = false;
                        for( const label c : J ) if( touched[c] ) skipJ = true;
                        if( !skipJ && lookedOut(J) ) skipJ = true;
                        if( skipJ ) { outThisRound[j] = 1; continue; }
                        scalar bj = 0;
                        if( rs.smallCellsOnly ) { for( const label c : J ) bj = max(bj, min(tooSmall(c), 0.5*INVALID)); }
                        else for( const label c : J ) bj = max(bj, cellScore(c));
                        if( bj <= 1 || (!checkQuiet && isQuiet(keyOf(bad[j]))) ) continue;
                        batch.push_back(j);
                        beforeOf.push_back(bj);
                    }
                    const label n = batch.size();
                    const scalar tD0 = wall(), cD0 = scopeTimer::cpuNow();
                    eachThenHelp(n, 1, n > 1 ? nThreads : label(1), [&](const label k)
                    {
                        const label j = batch[k];
                        ahead[j] = decision();
                        decide(bad[j], cellsOf(bad[j]), beforeOf[k], ahead[j]);
                        ahead[j].made = stamp;
                        ahead[j].again = k > 0;
                        lookedAhead[j] = 1;
                    });
                    nAgain += n;
                    tAhead += wall() - tD0;
                    cpuAhead += scopeTimer::cpuNow() - cD0;
                }
                D = &ahead[badI];
                // (CFMESH_REPAIR_CHECK_AHEAD: the look taken against one made now)
                if( checkAhead )
                {
                    decide(b, I, before, here);
                    const decision& A = ahead[badI];
                    bool same = A.found == here.found;
                    if( same && A.found )
                        same = A.best.kind == here.best.kind && A.best.cells == here.best.cells && A.best.pt == here.best.pt
                            && A.best.to == here.best.to && A.best.g == here.best.g && A.best.loop == here.best.loop;
                    if( !same ) ++nAheadWrong;
                }
            }
            const cand* best = D->found ? &D->best : nullptr;
            const std::string& report = D->report;
            const std::vector<label>& reach = D->reach;
            if( !best && label(unresolved.size()) < nUnresolvedShown ) unresolved.push_back(report);
            if( !best )
            {
                // last resort for an inverted tiny cell: drop it
                bool droppedOne = false;
                for( const label c : I )
                    if( cellScore(c) >= INVALID && (VV[c] <= 0 || VV[c] < rs.dropFraction*largestNeighbourVol(c)) )
                    {
                        bool onWall = false;
                        for( const auto& y : cf[c] ) if( nfBoundary[y.first] && absorbable(y.first) ) onWall = true;
                        if( !onWall || !wallStaysClosed(c) || !replacementWithinDistance(c) ) continue;
                        markChanged({c});
                        removeCell(c); noteRemoved(c); touch(c); ++st.dropped; ++changes;
                        droppedOne = true;
                        break;
                    }
                if( !droppedOne ) { if( !changedBefore )
                {
                    // nothing to do for it: remembered with the cells it read, when none of them has
                    // changed in this round (nor anything before the loop). The search stops at the
                    // first such cell: nothing is remembered then. A look made at the round's start
                    // and taken has them already: none of them changed, so they are the cells a
                    // search now finds.
                    const scalar tQ0 = wall();
                    const std::vector<label>* read = nullptr;
                    if( useEarly )
                    {
                        // (a look made after a change of this round: the cells it read are the cells a
                        // search finds now, and one of them may have been changed in the round)
                        bool settled = true;
                        if( earlyStamp[badI] > roundStamp )
                            for( const label c : earlyRead[badI] ) if( changedStamp[uid[c]] > roundStamp ) { settled = false; break; }
                        if( settled ) read = &earlyRead[badI];
                    }
                    else if( ringCellsInto(reach, 3, ringOut, ringS[0], roundStamp) ) read = &ringOut;
                    if( read )
                    {
                        quietItem q;
                        q.stamp = stamp;
                        q.read.reserve(read->size());
                        for( const label c : *read ) q.read.push_back(uid[c]);
                        q.report = report;
                        quiet[quietKey] = std::move(q);
                    }
                    tQuietIn += wall() - tQ0;
                } }
                else if( wasQuiet ) ++nQuietWrong;
                continue;
            }
            if( wasQuiet ) ++nQuietWrong;       // (CFMESH_REPAIR_CHECK_QUIET: it would have been passed over)
            for( const auto& at : traceAt )
            {
                bool near = false;
                for( const label c : best->cells ) if( magSqr(CC[c] - at.first) < sqr(at.second) ) near = true;
                if( !near ) continue;
                static const char* const what[6] = {"merge", "move", "absorb", "combine", "chain merge", "split"};
                # pragma omp critical(repairAtPrint)
                {
                    Info<< "REPAIR_AT round " << round << ' ' << what[best->kind] << (best->cone ? " cone" : best->slice ? " slice" : best->join ? " join" : "")
                        << " for " << (b.second < 0 ? "cell" : nfBoundary[b.second] ? "wall face" : "face") << " score " << before
                        << ", invalid " << best->before.nInv << ">" << best->after.nInv << " worst " << best->before.mx << ">" << best->after.mx << ", cells";
                    for( const label c : best->cells )
                    {
                        label nb = 0, nw = 0;
                        for( const auto& y : cf[c] ) if( !faceDead[y.first] ) ++(nfBoundary[y.first] ? nw : nb);
                        Info<< " [" << CC[c] << " size " << std::cbrt(max(VV[c], scalar(0))) << " faces " << nb << "+" << nw << "]";
                    }
                    Info<< endl;
                }
            }
            if( best->kind == 0 || best->kind == 4 )
            {
                markChanged(best->cells);
                for( const label c : best->cells ) { into[c] = best->cells[0]; touch(c); }
                for( const comboOp& op : best->ops )
                {
                    setLoop(op.keep, op.loop);
                    polyGeometry(nf[op.keep], P, fA[op.keep], fC[op.keep]);
                    for( const label g : op.dead ) faceDead[g] = 1;
                    ++st.combined;
                }
                ++(best->kind == 4 ? st.chainMerges : best->cells.size() == 2 ? st.merges : st.groupMerges);
                st.mergedCells += best->cells.size() - 1;
            }
            else if( best->kind == 1 )
            {
                std::vector<label> at;
                for( const label f : pFaces[best->pt] ) { at.push_back(nfOwn[f]); if( !nfBoundary[f] ) at.push_back(nfNei[f]); }
                markChanged(at);
                applyMove(best->pt, best->to); ++st.moves;
            }
            else if( best->kind == 5 && best->cone )
            {
                cones.push_back({best->g, best->pt, best->cells[1]});      // applied after the round
                markChanged(best->cells);
                for( const label q : best->cells ) touch(q);
                ++st.splits; ++nCones;
            }
            else if( best->kind == 5 && best->join )
            {
                std::vector<std::pair<label, poly>> loops;
                if( joinCells(best->pt, best->g).empty() || !joinLoops(best->pt, best->g, loops) ) continue;
                markChanged(best->cells);
                for( const auto& x : loops )
                {
                    if( x.second.empty() ) { faceDead[x.first] = 1; continue; }
                    setLoop(x.first, x.second);
                    polyGeometry(nf[x.first], P, fA[x.first], fC[x.first]);
                }
                for( const label q : best->cells ) touch(q);
                ++st.joins;
            }
            else if( best->kind == 5 && best->slice )
            {
                coneOp op{-1, -1, -1};
                op.cell = best->cells[0]; op.at = best->to; op.axis = best->axis;
                cones.push_back(op);                                       // applied after the round
                markChanged(best->cells);
                if( inCut.empty() ) inCut.assign(nCells, 0);
                for( const label q : best->cells ) { touch(q); inCut[q] = 1; }
                ++st.slices;
            }
            else if( best->kind == 5 )
            {
                splits.push_back({b.second, best->to});      // applied after the round
                markChanged({nfOwn[b.second]});
                touch(nfOwn[b.second]);
                ++st.splits;
            }
            else if( best->kind == 3 )
            {
                const label f = b.second;
                {
                    std::vector<label> at{nfOwn[f], nfOwn[best->g]};
                    if( !nfBoundary[f] ) at.push_back(nfNei[f]);
                    if( !nfBoundary[best->g] ) at.push_back(nfNei[best->g]);
                    markChanged(at);
                }
                setLoop(f, best->loop);
                polyGeometry(nf[f], P, fA[f], fC[f]);
                faceDead[best->g] = 1;
                touch(nfOwn[f]);
                if( !nfBoundary[f] ) touch(nfNei[f]);
                ++st.combined;
            }
            else
            {
                const label c = best->cells[0];
                markChanged({c});
                if( !rs.columnDepth.empty() && nfPatch )
                {
                    scalar limit = 0;
                    const scalar depth = pitDepthOf(c, limit);
                    if( limit > 0 )
                    {
                        pitDepth.resize(P.size(), 0);
                        for( const auto& y : cf[c] )
                            for( const label v : nf[y.first] ) pitDepth[v] = max(pitDepth[v], depth);
                    }
                    // a column (its pit as deep as the layers, or deeper than wide), tall against the cells round it: the lump
                    // its pit leaves shows (noted for the caller, which can thin the layers there)
                    if( limit > 0 && depth >= limit )
                    {
                        scalar aw = 0, full = 0;
                        point at = Zero;
                        for( const auto& y : cf[c] )
                        {
                            if( !nfBoundary[y.first] ) continue;
                            const scalar a = max(mag(fA[y.first]), VSMALL);
                            at += a*fC[y.first]; aw += a;
                            const label pI = (*nfPatch)[y.first];
                            if( pI >= 0 && pI < label(rs.columnDepth.size()) ) full = max(full, rs.columnDepth[pI]/0.75);
                        }
                        if( aw > 0 && depth >= 0.1*std::cbrt(max(largestNeighbourVol(c), scalar(0))) )
                        {
                            st.columnsAbsorbed.push_back(std::make_pair(at/aw, depth));
                            st.columnsAbsorbedFull.push_back(full);
                        }
                    }
                }
                if( std::getenv("CFMESH_ABSORB_DEBUG") )
                {
                    if( std::getenv("CFMESH_ABSORB_DUMP") )
                    {
                        Info<< "ABSORBCELL centre " << CC[c] << " vol " << VV[c] << " open " << label(cellOpen(c)) << nl;
                        for( const auto& y : cf[c] )
                        {
                            const label f = y.first;
                            scalar skew = 0, angle = 0;
                            const scalar sc = nfBoundary[f]
                                ? boundaryScore(f, fA[f], CC[nfOwn[f]], &skew)
                                : internalScore(f, fA[f], CC[nfOwn[f]], CC[nfNei[f]], &skew, &angle);
                            Info<< "   face " << f << (nfBoundary[f] ? " WALL patch " : " internal ") << (nfBoundary[f] && nfPatch ? (*nfPatch)[f] : label(-1))
                                << " owner " << label(nfOwn[f] == c) << " score " << sc << " skew " << skew << " angle " << angle
                                << " area " << mag(fA[f]) << " centre " << fC[f] << " other cell centre "
                                << (nfBoundary[f] ? point(0, 0, 0) : CC[other(f, c)]) << " points";
                            for( const label v : nf[f] ) Info<< " " << P[v];
                            Info<< nl;
                        }
                    }
                    label nb = 0, nw = 0; scalar aw = 0, at = 0, worstSkew = 0, worstAngle = 0; label nInv = 0;
                    for( const auto& y : cf[c] )
                    {
                        const label f = y.first;
                        (nfBoundary[f] ? nw : nb)++;
                        at += mag(fA[f]); if( nfBoundary[f] ) aw += mag(fA[f]);
                        scalar skew = 0, angle = 0;
                        const scalar sc = nfBoundary[f]
                            ? boundaryScore(f, fA[f], CC[nfOwn[f]], &skew)
                            : internalScore(f, fA[f], CC[nfOwn[f]], CC[nfNei[f]], &skew, &angle);
                        if( sc >= INVALID ) ++nInv;
                        worstSkew = max(worstSkew, skew); worstAngle = max(worstAngle, angle);
                    }
                    const scalar* bk = D->tried;
                    Info<< "ABSORB round " << round << " cell at " << CC[c] << " vol " << VV[c] << " size " << std::cbrt(max(VV[c], scalar(0)))
                        << " of largest neighbour " << VV[c]/max(largestNeighbourVol(c), VSMALL)
                        << "; faces " << nb << " internal + " << nw << " wall, wall share of area " << aw/max(at, VSMALL)
                        << "; invalid faces " << nInv << ", worst skew " << worstSkew << ", worst angle " << worstAngle
                        << "; column " << label(best->big) << "; score before " << best->before.value(INVALID) << "; best after: merge " << bk[0] << " move " << bk[1]
                        << " absorb " << bk[2] << " combine " << bk[3] << " chain " << bk[4] << " split " << bk[5] << endl;
                }
                removeCell(c); touch(c); ++st.absorbed;
                const scalar size = std::cbrt(max(VV[c], scalar(0)));
                st.maxAbsorbedSize = max(st.maxAbsorbedSize, size);
                if( st.absorbed <= 40 )
                    st.absorbedAt.push_back(std::make_pair(CC[c], size));
                noteRemoved(c);
            }
            ++changes;
            if( rs.smallCellsOnly && b.first >= 5 ) ++tinyChanges;
        }
        lap(tChanges);
        if( !changes ) break;
        changesLast = changes;
        stretchDone();
        if( stretchEnd ) changesThen = changes;
        // The small cells outside the layers: nearly all merges are made in the first two or three
        // rounds. After those a round finds one or two (a cell that grows one neighbour at a time and
        // stays small) and costs as much as the first: every round rebuilds the lists of the whole mesh.
        // A propeller on a fine grid, 1.8 million cells: 5792 merges in the first round, 537 in the
        // second, 31 in the third, then 41 in 27 rounds of 3 s. So the rounds end with the first that
        // makes under a hundredth of the first round's merges, unless it still merged a cell under a
        // fifth of the limit: those are the cells a solver fails on, and they are worth a round each.
        if( rs.smallCellsOnly )
        {
            if( roundTrace ) Info<< "REPAIRSMALL round " << round + 1 << " merges " << changes << " of them of a cell under a fifth of the limit " << tinyChanges << endl;
            if( round == 0 ) firstRoundChanges = changes;
            else if( !tinyChanges && 100*changes < firstRoundChanges ) smallDone = true;
        }
        rebuild = false;
        // pyramid splits: a new point, a new cell and its side triangles
        // (owner: the old cell, the lower label; outward from it)
        for( const splitOp& op : splits )
        {
            rebuild = true;
            const label f = op.face, c = nfOwn[f];
            const label X = P.size();
            P.push_back(op.apex);
            const label cNew = nCells++;
            uid.push_back(nextUid++); changedStamp.push_back(stamp);
            into.push_back(cNew); dropCell.push_back(0);
            if( cellRef ) cellRef->push_back(0);        // made on purpose: never "too small"
            if( cellTag ) cellTag->push_back(-1);
            if( nfPatch ) cellPatch.push_back(-1);
            const poly L = nf[f];
            for( size_t i = 0; i < L.size(); ++i )
            {
                // stored pointing from the old cell into the pyramid: the
                // wall face's own order a -> b, then the apex (see evalSplit)
                poly tri{L[i], L[(i + 1) % L.size()], X};
                nf.push_back(tri); nfOwn.push_back(c); nfNei.push_back(cNew); nfBoundary.push_back(0);
                if( nfPatch ) nfPatch->push_back(-1);
                if( faceTag ) faceTag->push_back(-1);
                faceDead.push_back(0);
            }
            nfOwn[f] = cNew;
        }
        // wall faces handed to a neighbour: the cone becomes a cell of its own, which is then merged
        // into that neighbour with the merges below
        for( const coneOp& op : cones )
        {
            const bool sliced = op.cell >= 0;
            const label f = op.face, c = sliced ? op.cell : nfOwn[f];
            coneEdit E;
            // (cannot be: the cells were kept for this change)
            if( sliced ? !sliceFaces(c, op.at, op.axis, E) : !coneFaces(f, c, op.apex, E) ) continue;
            rebuild = true;
            const label cNew = nCells++;
            uid.push_back(nextUid++); changedStamp.push_back(stamp);
            into.push_back(sliced ? cNew : op.into); dropCell.push_back(0);
            if( cellRef ) cellRef->push_back(0);
            if( cellTag ) cellTag->push_back(-1);
            if( nfPatch ) cellPatch.push_back(-1);
            auto newFace = [&](const poly& loop, const label own, const label nei, const label patch)
            {
                // (remapCells turns a face whose owner comes after its neighbour)
                nf.push_back(loop); nfOwn.push_back(own); nfNei.push_back(nei); nfBoundary.push_back(nei < 0 ? 1 : 0);
                if( nfPatch ) nfPatch->push_back(patch);
                // The remainder keeps the original tag. The splice appends this new face.
                if( faceTag ) faceTag->push_back(-1);
                faceDead.push_back(0);
            };
            for( const auto& x : E.tri )
            {
                const label g = x.first;
                if( nfBoundary[g] ) newFace(x.second, cNew, -1, nfPatch ? (*nfPatch)[g] : label(-1));
                else newFace(x.second, cNew, nfOwn[g] == c ? nfNei[g] : nfOwn[g], -1);
            }
            for( const auto& x : E.rest )
            {
                poly q = x.second;
                if( nfOwn[x.first] != c ) std::reverse(q.begin(), q.end());
                nf[x.first] = q;
            }
            for( const label g : E.whole ) { if( nfOwn[g] == c ) nfOwn[g] = cNew; else nfNei[g] = cNew; }
            for( const poly& t : E.cut ) newFace(t, c, cNew, -1);
            if( !sliced ) nfOwn[f] = cNew;
            else
            {
                // (the new cell stays, and where nothing is merged in this round the cells are not numbered
                // anew: its faces towards the cells before it are turned here)
                const auto turn = [&](const label g)
                {
                    if( nfBoundary[g] || nfOwn[g] < nfNei[g] ) return;
                    std::swap(nfOwn[g], nfNei[g]);
                    std::reverse(nf[g].begin(), nf[g].end());
                };
                for( const label g : E.whole ) turn(g);
                for( label g = nf.size() - label(E.tri.size() + E.cut.size()); g < label(nf.size()); ++g ) turn(g);
            }
        }
        // combined faces: drop the absorbed ones
        if( std::find(faceDead.begin(), faceDead.end(), 1) != faceDead.end() )
        {
            rebuild = true;
            const label n = faceDead.size();
            rawList<char> keep(n);
            # ifdef USE_OMP
            # pragma omp parallel for num_threads(listThreads(n)) schedule(static)
            # endif
            for( label f = 0; f < n; ++f ) keep[f] = !faceDead[f];
            compactFaces(keep, nf, nfOwn, nfNei, nfBoundary, nfPatch, faceTag);
        }
        // apply merges and removals
        rawList<label> newId;
        const label n = numberInOrder(newId, nCells, [&](const label c) { return into[c] == c && !dropCell[c]; });
        if( n < nCells )
        {
            rebuild = true;
            // (in the order of the cells: a merged cell takes the new label of the one it goes into)
            std::vector<label> gone;
            gatherInOrder<label>(nCells, gone, [&](const label c, std::vector<label>& mine)
                { if( into[c] != c || dropCell[c] ) mine.push_back(c); });
            for( const label c : gone ) if( into[c] != c ) newId[c] = newId[into[c]];
            if( cellTag ) for( const label c : gone ) (*cellTag)[c] = -1;
            for( const label c : gone ) uid[c] = -1;
            st.isolated += remapCells(nf, nfOwn, nfNei, nfBoundary, nCells, std::move(newId), n, nfPatch, nfPatch ? &cellPatch : nullptr, cellRef, faceTag, cellTag, &uid);
        }
        lap(tApply);
    }
    scalar tKind[6] = {0, 0, 0, 0, 0, 0}; label nKind[6] = {0, 0, 0, 0, 0, 0};
    for( label t = 0; t < nThreads; ++t ) for( int k = 0; k < 6; ++k ) { tKind[k] += tKindT[t][k]; nKind[k] += nKindT[t][k]; }
    if( !oneOfMany && tLists + tGeometry + tScores + tChanges + tApply > 5 )
        Info<< "Repair: time over " << st.rounds << " rounds on " << nCells << " cells: lists of faces per cell and point "
            << tLists << " s, geometry " << tGeometry << " s, scores " << tScores << " s, choosing changes " << tChanges
            << " s, applying them " << tApply << " s; " << nLooks << " looks at faces and cells above the targets, "
            << nPassedOver << " passed over because nothing near them had changed, " << nAhead
            << " taken from the looks made ahead on " << nThreads << " threads, " << nEarly
            << " from the looks made at a round's start, " << nAgain
            << " looks made again in batches after a change nearby; time by kind of change tried (candidates): combine "
            << tKind[0] << " (" << nKind[0] << "), merges " << tKind[1] << " (" << nKind[1] << "), moves " << tKind[2] << " (" << nKind[2]
            << "), absorb " << tKind[3] << " (" << nKind[3] << "), chain merges " << tKind[4] << " (" << nKind[4] << "), pyramid split "
            << tKind[5] << " (" << nKind[5] << ")" << endl;
    if( !oneOfMany && scopeTimer::active() && st.rounds > 0 )
    {
        // (the rounds' parts as scopes, with their CPU time; the small cells outside the layers apart)
        static const char* const names[2][7] =
        {
            {"repair rounds: lists", "repair rounds: geometry", "repair rounds: scores", "repair rounds: choosing changes",
             "repair rounds: applying them", "  choosing: looks one by one", "  choosing: looks made ahead at once"},
            {"small-cell rounds: lists", "small-cell rounds: geometry", "small-cell rounds: scores", "small-cell rounds: choosing changes",
             "small-cell rounds: applying them", "  small-cell choosing: looks one by one", "  small-cell choosing: looks made ahead at once"}
        };
        const int s = rs.smallCellsOnly ? 1 : 0;
        for( int k = 0; k < 5; ++k ) scopeTimer::add(names[s][k], *tSection[k], cpuSection[k]);
        scopeTimer::add(names[s][5], tDecide, cpuDecide);
        scopeTimer::add(names[s][6], tAhead, cpuAhead);
    }
    if( checkQuiet )
        Info<< "Repair: CHECK_QUIET: " << nQuietWrong << " items that would have been passed over had a change found for them" << endl;
    if( checkAhead )
        Info<< "Repair: CHECK_AHEAD: " << nAheadWrong << " of " << nAhead << " looks made ahead differ from a look made in their turn" << endl;

    if( nCones && !oneOfMany )
        Info<< "Repair: " << nCones << " wall faces that stood on the wrong side of their cell (cells that wrap round a sharp"
            << " edge of the surface) were handed, with the piece of cell in front of them, to the neighbouring cell on their side" << endl;
    if( !oneOfMany && !(phase && phase->stopped) )
        for( const std::string& u : unresolved ) Info<< "Repair: unresolved " << u.c_str() << endl;
    if( phase )
    {
        // what the next stretch of rounds has to know
        std::vector<label> cellOf(nextUid, -1);
        for( label c = 0; c < nCells; ++c ) if( uid[c] >= 0 ) cellOf[uid[c]] = c;
        for( const auto& q : quiet )
        {
            if( q.second.stamp < allChangedStamp ) continue;
            bool same = true;
            for( const label u : q.second.read ) if( changedStamp[u] > q.second.stamp ) { same = false; break; }
            if( !same ) continue;
            std::vector<label> key(q.first);
            if( key[0] < 0 && (key[1] = cellOf[key[1]]) < 0 ) continue;
            phase->settledOut.push_back(std::move(key));
        }
        if( !looksAt.empty() )
        {
            phase->looksOut.assign(nCells, 0);
            for( label c = 0; c < nCells; ++c )
                if( uid[c] >= 0 && uid[c] < label(looksAt.size()) ) phase->looksOut[c] = looksAt[uid[c]];
        }
        if( phase->stopped ) return;
    }
    if( mode == 1 ) return;

    // what is left
    {
        const label nF = nf.size();
        // (all in parallel: what is wrong is gathered in the order of the cells and faces)
        cutCellFacesOfCells(nfOwn, nfNei, nfBoundary, nCells, cf);
        fA.resize(nF); fC.resize(nF);
        # ifdef USE_OMP
        # pragma omp parallel for num_threads(threadBudget::requested()) schedule(static)
        # endif
        for( label f = 0; f < nF; ++f ) polyGeometry(nf[f], P, fA[f], fC[f]);
        CC.resize(nCells); VV.resize(nCells);
        rawList<scalar> aspectOf(nCells);
        scalar mostAspect = st.maxAspect;
        # ifdef USE_OMP
        # pragma omp parallel for num_threads(threadBudget::requested()) schedule(static) reduction(max : mostAspect)
        # endif
        for( label c = 0; c < nCells; ++c )
        {
            cellGeom(cf[c], CC[c], VV[c]);
            aspectOf[c] = cellAspect(cf[c], VV[c]);
            mostAspect = max(mostAspect, aspectOf[c]);
        }
        st.maxAspect = mostAspect;
        // last check: a cell of fewer than four faces is illegal for
        // checkMesh whatever its shape. No repair step should leave one;
        // if one does, say so and where.
        label nFewFaces = 0;
        std::vector<point> fewFacesAt;
        std::vector<label> wrong;
        gatherInOrder<label>(nCells, wrong, [&](const label c, std::vector<label>& mine)
            { if( aspectOf[c] > 1000 || (cf[c].size() > 0 && cf[c].size() < 4) ) mine.push_back(c); });
        for( const label c : wrong )
        {
            if( aspectOf[c] > 1000 ) { ++st.badAspect; ++st.failCheckMesh; st.failAt.push_back(CC[c]); }
            if( cf[c].size() > 0 && cf[c].size() < 4 )
            {
                ++nFewFaces; ++st.failCheckMesh; st.failAt.push_back(CC[c]);
                if( fewFacesAt.size() < 10 ) fewFacesAt.push_back(CC[c]);
            }
        }
        // small cells left: under a tenth of the largest neighbour (what an
        // explicit solver's time step feels), and under the asked fraction
        {
            label nTenth = 0, nAsked = 0, nTiny = 0;
            scalar worst = GREAT;
            # ifdef USE_OMP
            # pragma omp parallel for num_threads(threadBudget::requested()) schedule(static) reduction(+ : nTenth, nAsked, nTiny) reduction(min : worst)
            # endif
            for( label c = 0; c < nCells; ++c )
            {
                if( VV[c] <= 0 ) continue;
                scalar v = 0;
                for( const auto& x : cf[c] ) if( !nfBoundary[x.first] ) v = max(v, VV[other(x.first, c)]);
                if( v <= 0 ) continue;
                const scalar ratio = VV[c]/v;
                worst = min(worst, ratio);
                if( ratio < 0.1 ) ++nTenth;
                if( rs.smallCellsOnly ) { const scalar u = tooSmall(c); if( u > 1 ) ++nAsked; if( u >= 5 ) ++nTiny; }
                else if
                (
                    rs.minVolumeFraction > 0 && cellRef && c < label(cellRef->size())
                 && VV[c] < rs.minVolumeFraction*(*cellRef)[c]
                ) ++nAsked;
            }
            Info<< "Cut cells: small cells: " << nTenth << " under a tenth of their largest neighbour's volume"
                << " (smallest " << worst << ")";
            if( rs.minVolumeFraction > 0 && cellRef )
                Info<< "; " << nAsked << " under the asked " << rs.minVolumeFraction
                    << (rs.smallCellsOnly ? " of their largest neighbour outside the layers" : " of their grid cell");
            st.smallLeft = nAsked;
            st.smallTinyLeft = nTiny;
            Info<< endl;
        }
        if( nFewFaces )
        {
            Info<< "Cut cells: WARNING: " << nFewFaces << " cells with fewer than four faces after the repair"
                << " (checkMesh: illegal cells). At:";
            for( const point& x : fewFacesAt ) Info<< ' ' << x;
            Info<< endl;
        }
        // and no cell may be open: the area vectors of its faces, each seen
        // from the cell, must add up to nothing. A face stored the wrong way
        // round is the only way to break that; no step should, and if one
        // does it is said here, with the place, and counted as a failure.
        {
            label nOpen = 0;
            std::vector<point> openAt;
            wrong.clear();
            gatherInOrder<label>(nCells, wrong, [&](const label c, std::vector<label>& mine) { if( cellOpen(c) ) mine.push_back(c); });
            for( const label c : wrong )
            {
                ++nOpen; ++st.failCheckMesh; st.failAt.push_back(CC[c]);
                if( openAt.size() < 10 ) openAt.push_back(CC[c]);
            }
            if( nOpen )
            {
                Info<< "Cut cells: WARNING: " << nOpen << " open cells after the repair"
                    << " (checkMesh: open cells; the mesh is not usable). At:";
                for( const point& x : openAt ) Info<< ' ' << x;
                Info<< endl;
            }
        }
        label nBadWall = 0, nBadInternal = 0, nBadSkew = 0, nBadOrtho = 0;
        scalar mostSkew = st.maxSkew, mostAngle = st.maxOrtho;
        // (the faces that fail - second 2: a pyramid that is not valid, 1: the rest - or are over the skewness accepted)
        std::vector<std::pair<label, char>> faceAt;
        const label nBlocks = nF < 50000 ? label(1) : label(8*nThreads);
        std::vector<std::vector<std::pair<label, char>>> faceOf(nBlocks);
        # ifdef USE_OMP
        # pragma omp parallel for num_threads(threadBudget::requested()) schedule(dynamic, 1) if( nBlocks > 1 ) \
            reduction(+ : nBadWall, nBadInternal, nBadSkew, nBadOrtho) reduction(max : mostSkew, mostAngle)
        # endif
        for( label b = 0; b < nBlocks; ++b )
        {
            const label end = label((long long)(nF)*(b + 1)/nBlocks);
            for( label f = label((long long)(nF)*b/nBlocks); f < end; ++f )
            {
                scalar skew = 0, angle = 0;
                const scalar s = nfBoundary[f]
                    ? boundaryScore(f, fA[f], CC[nfOwn[f]], &skew)
                    : internalScore(f, fA[f], CC[nfOwn[f]], CC[nfNei[f]], &skew, &angle);
                if( s >= INVALID ) { if( !nfBoundary[f] ) ++nBadInternal; faceOf[b].push_back({f, 2}); continue; }
                mostSkew = max(mostSkew, skew);
                bool fails = skew > 4;
                if( nfBoundary[f] ) { if( s > 1 ) ++nBadWall; }
                else
                {
                    mostAngle = max(mostAngle, angle);
                    if( s > 1 ) ++nBadInternal;
                    if( skew > rs.maxSkew ) ++nBadSkew;
                    if( angle > rs.maxNonOrtho ) ++nBadOrtho;
                    if( angle >= 90 ) fails = true;
                }
                if( fails ) faceOf[b].push_back({f, 1});
                else if( skew >= rs.acceptedSkew ) faceOf[b].push_back({f, 0});
            }
        }
        joinLists(faceOf, faceAt);
        for( const auto& x : faceAt )
        {
            if( x.second == 2 ) ++st.badPyr;
            if( x.second ) ++st.failCheckMesh;
            st.failAt.push_back(fC[x.first]);
        }
        st.badWall += nBadWall; st.badInternal += nBadInternal; st.badSkew += nBadSkew; st.badOrtho += nBadOrtho;
        st.maxSkew = mostSkew; st.maxOrtho = mostAngle;
    }
}

//- Repair the places one by one, many at once. The cells round the faces and cells above the targets
//  fall into islands that share no cell that may change; each is taken out, repaired on one thread as a
//  mesh of its own and put back. (As one part, the repair went through its items in one order and looked
//  ahead to keep the threads busy: most of those looks were out of date when their turn came. A rotor's
//  first mesh, 18.7 million cells: 96 000 looks for the 26 000 needed, 5.8 of 32 threads at work, and
//  all of it twice, because a change had reached the edge of the part somewhere.) An island is taken larger
//  where a change reached its edge, and only that one is repaired again. What an island becomes does not
//  depend on the others, nor on the number of threads, nor on whether it lies in the whole mesh or in a
//  window of it. False: not done (an edge reached again and again); the mesh is as it was.
//  In blocks (blocks 0, 1, 2 ...): where there is a very large island. Islands are cut into blocks of about fifty
//  thousand cells, and the cells at the borders of the blocks stay as they are. The blocks are repaired at once, each
//  on one thread. (An island of 5.7 million cells, a turbine whose parts all touch: its items wait for each
//  other in one order, and 14 threads did the work of four, 195 s for four rounds.) What is left at the borders is for
//  the next call, with other borders, and in the end for the islands that remain, which are small then. Where
//  the blocks lie does not depend on the number of threads. False: no island is that large.
bool repairCutMeshParts
(
    std::vector<point>& P,
    std::vector<poly>& nf, std::vector<label>& nfOwn, std::vector<label>& nfNei,
    std::vector<char>& nfBoundary, label& nCells,
    const std::vector<scalar>& maxMove,
    const cutCellMesher::repairSettings& rs,
    repairStats& st,
    std::vector<label>* nfPatch,
    const slidePlanes* slideNormal,
    const std::vector<char>* wallPatch,
    std::vector<scalar>* cellRef,
    const std::vector<label>& seed,
    repairProgress* prog = nullptr,     // rounds that go on from others, and may stop (see repairPhase)
    const label blocks = -1             // 0 or more: the very large islands, in blocks (the borders differ with it)
)
{
    const label nC0 = nCells, nF0 = nf.size(), nP0 = P.size();
    // (a place of more cells than this stops after a few rounds; what is left of it is a few small ones)
    const label largePlace = 60000;
    const label blockCells = 50000;
    // (nor does a block of more than 5000 cells have more than 250 to mend: they are what it costs. A block of 43 000 cells
    // round a compressor's blade tip took 14.6 s, all the others of the 70 together 19.7 s of one thread, and the step 14.7 s
    // on 32; with these limits 2 s and the same mesh quality. With 100 to mend in 2500 cells too much is left at the borders)
    // (Not where there are many: these are small cells to merge, a thirtieth of the work each, and enough for every thread.
    // A turbine, 309 000 of them: 2783 blocks instead of 390, a third of the cells left at the borders each time, and
    // more faces above the skewness limit in the end)
    const label blockMend = seed.size() < 15000 ? 250 : labelMax, blockLeast = blockMend < labelMax ? 5000 : blockCells;
    // (cells to mend from which on places are taken in blocks that are not very large)
    const label blockSeeds = 800;
    const label stopAt = prog ? prog->start + (prog->start ? 6 : 4) : label(-1);
    const label firstRings = 5, reachedRings = 12, attempts = 8;
    const int nThr = max(label(1), label(threadBudget::requested()));
    const auto now = []() { return std::chrono::duration<double>(std::chrono::steady_clock::now().time_since_epoch()).count(); };

    // labels of the whole mesh, in order, and the place of each in the list
    struct place
    {
        std::vector<label> all;
        std::vector<label> dense;       // (for a large part: by label)
        void make(const label n)
        {
            if( listThreads(all.size()) > 1 )
            {
                // (by marks on the labels there are, on every thread: a wing's edge from tip to tip is
                // one part, with ten million labels to sort)
                fillList(dense, n, label(-1));
                const size_t m = all.size();
                # ifdef USE_OMP
                # pragma omp parallel for num_threads(listThreads(m)) schedule(static)
                # endif
                for( size_t i = 0; i < m; ++i ) __atomic_store_n(&dense[all[i]], label(0), __ATOMIC_RELAXED);
                all.clear();
                gatherInOrder<label>(n, all, [&](const label x, std::vector<label>& mine) { if( dense[x] == 0 ) mine.push_back(x); });
                numberInOrder(dense, n, [&](const label x) { return dense[x] == 0; });
                if( label(all.size()) <= n/50 ) drop();
                return;
            }
            std::sort(all.begin(), all.end());
            all.erase(std::unique(all.begin(), all.end()), all.end());
            if( label(all.size()) > n/50 )
            {
                dense.assign(n, -1);
                for( size_t i = 0; i < all.size(); ++i ) dense[all[i]] = i;
            }
        }
        label at(const label x) const
        {
            if( !dense.empty() ) return dense[x];
            const auto it = std::lower_bound(all.begin(), all.end(), x);
            return it != all.end() && *it == x ? label(it - all.begin()) : label(-1);
        }
        void drop() { std::vector<label>().swap(dense); }
    };
    struct part
    {
        label root = -1, nActive = 0;
        std::vector<label> cells;       // those that may change, then (after make) the neighbours' ring as well
        place cell, point_, face;
        std::vector<point> Ps, Ps0;
        std::vector<poly> sf;
        std::vector<label> sOwn, sNei, sPatch, sTag, cTag;
        std::vector<char> sBnd;
        std::vector<scalar> refS;
        label nSub = 0;
        repairStats stats;
        repairPhase phase;
        std::vector<label> reached;
        double took = 0, cost = 0;      // (cost: what it is expected to take)
    };
    std::vector<std::unique_ptr<part>> parts;

    // by cell, the rings that may still be added beyond it (see repairCutMeshLocal): 0 or more may change
    std::vector<label> left(nC0, -2);
    const auto spread = [&](const label top)
    {
        for( label k = top; k >= 0; --k )
        {
            std::vector<label> add;
            # ifdef USE_OMP
            # pragma omp parallel num_threads(nThr)
            # endif
            {
                std::vector<label> mine;
                # ifdef USE_OMP
                # pragma omp for schedule(static) nowait
                # endif
                for( label f = 0; f < nF0; ++f )
                {
                    if( nfBoundary[f] ) continue;
                    const label a = nfOwn[f], b = nfNei[f];
                    if( left[a] == k && left[b] < k - 1 ) mine.push_back(b);
                    else if( left[b] == k && left[a] < k - 1 ) mine.push_back(a);
                }
                # ifdef USE_OMP
                # pragma omp critical(cutCellRepairRing)
                # endif
                add.insert(add.end(), mine.begin(), mine.end());
            }
            for( const label c : add ) left[c] = max(left[c], k - 1);
        }
    };
    for( const label c : seed ) left[c] = firstRings;
    spread(firstRings);

    const double t0 = now();
    label nMade = 0, nFirst = 0;
    double longest = 0, inAll = 0;
    label longestCells = 0;
    bool done = false;
    bool widened = false;
    label nVeryLarge = 0, nPlaces = 0, nAsTheyWere = 0;
    for( label attempt = 0; attempt < attempts && !done; ++attempt )
    {
        // the cells of the parts with their neighbours' rings, and the faces of each, in order
        std::vector<label> inPart;
        rawList<label> idOf;
        numberInOrder(idOf, nC0, [&](const label c) { return left[c] >= -1; });
        gatherInOrder<label>(nC0, inPart, [&](const label c, std::vector<label>& mine) { if( left[c] >= -1 ) mine.push_back(c); });
        std::vector<label> faces;
        gatherInOrder<label>(nF0, faces, [&](const label f, std::vector<label>& mine)
            { if( idOf[nfOwn[f]] >= 0 || (!nfBoundary[f] && idOf[nfNei[f]] >= 0) ) mine.push_back(f); });
        const label nFaces = faces.size();
        flatLists<label> facesOf;
        facesOf.make(inPart.size(), nFaces, [&](const label i, const auto& put)
        {
            const label f = faces[i], a = idOf[nfOwn[f]], b = nfBoundary[f] ? label(-1) : idOf[nfNei[f]];
            if( a >= 0 ) put(a, f);
            if( b >= 0 ) put(b, f);
        }, std::less<label>());
        joinedSets islands(inPart.size());
        # ifdef USE_OMP
        # pragma omp parallel for num_threads(listThreads(nFaces)) schedule(static)
        # endif
        for( label i = 0; i < nFaces; ++i )
        {
            const label f = faces[i];
            if( !nfBoundary[f] && left[nfOwn[f]] >= 0 && left[nfNei[f]] >= 0 ) islands.join(idOf[nfOwn[f]], idOf[nfNei[f]]);
        }
        const rawList<label>& top = islands.roots();
        // the islands, in the order of their first cell; those that are as they were, with no change at
        // their edge, stay as they were repaired
        std::vector<std::unique_ptr<part>> next;
        std::vector<label> partOf(inPart.size(), -1);
        for( size_t i = 0; i < inPart.size(); ++i )
        {
            if( left[inPart[i]] < 0 ) continue;
            const label r = top[i];
            if( partOf[r] < 0 )
            {
                partOf[r] = next.size();
                next.emplace_back(new part);
                next.back()->root = inPart[r];
            }
            partOf[i] = partOf[r];
            next[partOf[i]]->cells.push_back(inPart[i]);
        }
        for( auto& q : next ) q->nActive = q->cells.size();
        if( blocks >= 0 && !widened )
        {
            widened = true;
            // the blocks: an island halved across its longest side again and again, by the number of its cells
            rawList<label> blockOf;
            fillList(blockOf, nC0, label(-1));
            label nBig = 0, nBlocks = 0;
            for( const auto& q : next ) if( q->nActive >= 5*largePlace ) ++nBig;
            // (the first time only where there is a very large one: a place is repaired whole if it can be)
            // (or many cells to mend in all: the wider rings that places with many of them get below join them. A car's
            // walls, no island over 300 000 cells at first: one of 1.2 million then, 8 of the 12 s the step took)
            if( !nBig && !blocks && label(seed.size()) < blockSeeds ) return false;
            // (The small islands along with them, each a block. They waited at first: what the first blocks left of a
            // turbine were thousands of them, and with the wider rings that the last step gives them they were one
            // island of 2.6 million cells again, 28 000 items in one order.)
            for( const auto& q : next )
            {
                const label nQ = q->nActive;
                label nMendQ = 0;
                if( nQ <= blockCells && nQ > blockLeast ) for( const label c : q->cells ) nMendQ += left[c] == firstRings;
                if( nQ <= blockCells && nMendQ <= blockMend )
                {
                    for( const label c : q->cells ) blockOf[c] = nBlocks;
                    ++nBlocks;
                    continue;
                }
                // (each with its size, and whether it is one of those to be mended)
                struct spot { point at; scalar h; label cell; };
                std::vector<spot> S(nQ);
                const auto toMend = [&](const spot& s) { return left[s.cell] == firstRings; };
                # ifdef USE_OMP
                # pragma omp parallel for num_threads(listThreads(nQ)) schedule(static)
                # endif
                for( label i = 0; i < nQ; ++i )
                {
                    point at = Zero, lo(GREAT, GREAT, GREAT), hi(-GREAT, -GREAT, -GREAT);
                    label m = 0;
                    for( const label f : facesOf[idOf[q->cells[i]]] )
                        for( const label v : nf[f] ) { at += P[v]; lo = min(lo, P[v]); hi = max(hi, P[v]); ++m; }
                    S[i] = spot{at/scalar(max(m, label(1))), m ? cmptMax(hi - lo) : scalar(0), q->cells[i]};
                }
                // Where to cut a group of them: of 255 planes across each axis with a quarter of the cells or more on
                // either side, the one with the fewest cells to mend within four cells of it. (Halved by their
                // number, the blocks of the second time had their borders where those of the first had been: what
                // is left to mend crowds there. Of 56 000 cells 27 000 were held at the borders again.)
                const label nBins = 256;
                struct cutAt { direction axis; scalar lo, w; label bin; };
                const auto binOf = [nBins](const scalar x, const scalar lo, const scalar w)
                {
                    return min(nBins - 1, max(label(0), label((x - lo)/w)));
                };
                const auto bestCut = [&](const label from, const label to, const int nThrIn) -> cutAt
                {
                    point lo = S[from].at, hi = lo;
                    for( label i = from; i < to; ++i ) { lo = min(lo, S[i].at); hi = max(hi, S[i].at); }
                    std::vector<long> nIn(3*nBins, 0), mend(3*(nBins + 1), 0), all(3*(nBins + 1), 0);
                    vector w = (hi - lo)/scalar(nBins);
                    # ifdef USE_OMP
                    # pragma omp parallel num_threads(nThrIn) if( nThrIn > 1 )
                    # endif
                    {
                        std::vector<long> n1(nIn.size(), 0), m1(mend.size(), 0), a1(all.size(), 0);
                        # ifdef USE_OMP
                        # pragma omp for schedule(static) nowait
                        # endif
                        for( label i = from; i < to; ++i )
                            for( direction d = 0; d < 3; ++d )
                            {
                                if( w[d] <= VSMALL ) continue;
                                const scalar x = S[i].at[d], reach = 4*S[i].h;
                                ++n1[d*nBins + binOf(x, lo[d], w[d])];
                                // (the planes near it: b from first to last)
                                const label first = label(std::ceil(max(scalar(0), (x - reach - lo[d])/w[d])));
                                const label last = label(std::floor(min(scalar(nBins - 1), (x + reach - lo[d])/w[d])));
                                if( first > last ) continue;
                                const label at = d*(nBins + 1);
                                ++a1[at + first]; --a1[at + last + 1];
                                if( toMend(S[i]) ) { ++m1[at + first]; --m1[at + last + 1]; }
                            }
                        # ifdef USE_OMP
                        # pragma omp critical(cutRepairBlocks)
                        # endif
                        {
                            for( size_t i = 0; i < n1.size(); ++i ) nIn[i] += n1[i];
                            for( size_t i = 0; i < m1.size(); ++i ) { mend[i] += m1[i]; all[i] += a1[i]; }
                        }
                    }
                    cutAt best{0, 0, 0, -1};
                    scalar least = GREAT;
                    const long n = to - from;
                    for( direction d = 0; d < 3; ++d )
                    {
                        if( w[d] <= VSMALL ) continue;
                        long before = 0, m = 0, a = 0;
                        for( label b = 0; b < nBins; ++b )
                        {
                            m += mend[d*(nBins + 1) + b]; a += all[d*(nBins + 1) + b];
                            if( b && 4*before >= n && 4*(n - before) >= n )
                            {
                                // (the cells near it count a little, and the middle is best among equals)
                                const scalar cost = m + 0.02*a + 1e-3*mag(scalar(2*before - n))/n;
                                if( cost < least ) { least = cost; best = cutAt{d, lo[d], w[d], b}; }
                            }
                            before += nIn[d*nBins + b];
                        }
                    }
                    return best;
                };
                const auto divide = [&](const label from, const label to, const int nThrIn) -> label
                {
                    if( to - from <= blockLeast ) return -1;
                    if( to - from <= blockCells )
                    {
                        label n = 0;
                        for( label i = from; i < to; ++i ) n += toMend(S[i]);
                        if( n <= blockMend ) return -1;
                    }
                    const cutAt c = bestCut(from, to, nThrIn);
                    if( c.bin > 0 )
                        return std::partition(S.begin() + from, S.begin() + to, [&](const spot& s)
                            { return binOf(s.at[c.axis], c.lo, c.w) < c.bin; }) - S.begin();
                    // (no such plane: in two halves)
                    const label mid = from + (to - from)/2;
                    std::nth_element(S.begin() + from, S.begin() + mid, S.begin() + to, [](const spot& a, const spot& b)
                    {
                        const scalar x = a.at.x() + a.at.y() + a.at.z(), y = b.at.x() + b.at.y() + b.at.z();
                        return x < y || (x == y && a.cell < b.cell);
                    });
                    return mid;
                };
                std::vector<std::pair<label, label>> open{{label(0), nQ}};
                while( open.size() )
                {
                    // (large ones one after the other on all threads, the others all at once)
                    std::vector<std::pair<label, label>> halves;
                    std::vector<label> cut(open.size(), -1);
                    const label nOpen = open.size();
                    const auto large = [&](const label k) { return nOpen < nThr && open[k].second - open[k].first > 200000; };
                    for( label k = 0; k < nOpen; ++k ) if( large(k) ) cut[k] = divide(open[k].first, open[k].second, nThr);
                    # ifdef USE_OMP
                    # pragma omp parallel for num_threads(nThr) schedule(dynamic, 1)
                    # endif
                    for( label k = 0; k < nOpen; ++k ) if( !large(k) ) cut[k] = divide(open[k].first, open[k].second, 1);
                    for( label k = 0; k < nOpen; ++k )
                    {
                        if( cut[k] < 0 )
                        {
                            for( label i = open[k].first; i < open[k].second; ++i ) blockOf[S[i].cell] = nBlocks;
                            ++nBlocks;
                            continue;
                        }
                        halves.push_back({open[k].first, cut[k]});
                        halves.push_back({cut[k], open[k].second});
                    }
                    open.swap(halves);
                }
            }
            // the cells at a border are the neighbours' ring of the blocks on both sides (-1), and the next two
            // rings are held (0 and 1)
            rawList<label> away;
            fillList(away, nC0, label(3));
            for( label k = 0; k < 3; ++k )
            {
                # ifdef USE_OMP
                # pragma omp parallel for num_threads(listThreads(nFaces)) schedule(static)
                # endif
                for( label i = 0; i < nFaces; ++i )
                {
                    const label f = faces[i];
                    if( nfBoundary[f] ) continue;
                    const label a = nfOwn[f], b = nfNei[f];
                    if( blockOf[a] < 0 || blockOf[b] < 0 ) continue;
                    if( k == 0 )
                    {
                        if( blockOf[a] == blockOf[b] ) continue;
                        __atomic_store_n(&away[a], label(0), __ATOMIC_RELAXED);
                        __atomic_store_n(&away[b], label(0), __ATOMIC_RELAXED);
                        continue;
                    }
                    const label x = __atomic_load_n(&away[a], __ATOMIC_RELAXED), y = __atomic_load_n(&away[b], __ATOMIC_RELAXED);
                    if( x == k - 1 && y > k ) __atomic_store_n(&away[b], k, __ATOMIC_RELAXED);
                    else if( y == k - 1 && x > k ) __atomic_store_n(&away[a], k, __ATOMIC_RELAXED);
                }
            }
            # ifdef USE_OMP
            # pragma omp parallel for num_threads(listThreads(nC0)) schedule(static)
            # endif
            for( label c = 0; c < nC0; ++c )
            {
                if( left[c] < 0 ) continue;
                if( blockOf[c] < 0 ) left[c] = -2;
                else if( away[c] < 3 ) left[c] = min(left[c], away[c] - 1);
            }
            nVeryLarge = nBig;
            nPlaces = next.size();
            continue;
        }
        // A very large island gets the wider rings before it is repaired at all. They cost it next to
        // nothing, and a change that reached the edge of the narrow ones had all of it repaired again
        // (a turbine of touching parts: 5.7 of 11 million cells in one island, 200 s each time).
        if( !widened )
        {
            widened = true;
            bool grew = false;
            for( const auto& q : next )
            {
                if( q->nActive >= 5*largePlace )
                {
                    for( const label c : q->cells )
                        if( left[c] <= 1 ) { left[c] = reachedRings; grew = true; }
                    continue;
                }
                // (and one with many cells to mend: what it costs are the looks at them, not the cells round them.
                // A car, 2500 faces above the targets in two places next to each other: 40 s of all threads for
                // each, then for both together again.)
                label nMend = 0;
                for( const label c : q->cells ) if( left[c] == firstRings ) ++nMend;
                if( nMend < 500 ) continue;
                for( const label c : q->cells ) if( left[c] == firstRings ) left[c] = reachedRings;
                grew = true;
            }
            if( grew ) { spread(reachedRings); continue; }
        }
        {
            size_t j = 0;
            for( auto& p : parts )
            {
                while( j < next.size() && next[j]->root < p->root ) ++j;
                if( j < next.size() && next[j]->root == p->root && next[j]->nActive == p->nActive && p->reached.empty() )
                    next[j].swap(p);
            }
        }
        // (what a part is expected to take, on one thread: as the parts it is made of did, by their cells)
        for( auto& q : next ) q->cost = 5e-4*q->nActive;
        if( attempt > 0 )
        {
            std::vector<double> before(next.size(), 0);
            std::vector<label> cellsBefore(next.size(), 0);
            for( const auto& p : parts )
            {
                if( !p || p->root < 0 ) continue;
                const label i = partOf[idOf[p->root]];
                if( i >= 0 ) { before[i] += p->took; cellsBefore[i] += p->nActive; }
            }
            for( size_t i = 0; i < next.size(); ++i )
                if( cellsBefore[i] ) next[i]->cost = before[i]*min(scalar(2), scalar(next[i]->nActive)/cellsBefore[i]);
        }
        parts.swap(next);
        next.clear();
        std::vector<label> todo;
        for( size_t i = 0; i < parts.size(); ++i ) if( parts[i]->stats.rounds == 0 && parts[i]->cTag.empty() ) todo.push_back(i);
        // (the dearest first, so that none is left over at the end)
        std::stable_sort(todo.begin(), todo.end(), [&](const label a, const label b) { return parts[a]->cost > parts[b]->cost; });
        if( nMade == 0 ) nFirst = todo.size();
        nMade += todo.size();

        // (one that is most of all there is - the edge of a wing from tip to tip - by itself on all threads,
        // before the others. Only then: an island of 40 000 cells took 25 s on one thread and 15 to 24 s on 32)
        double costLeft = 0;
        for( const label t : todo ) costLeft += parts[t]->cost;
        label nAlone = 0;
        while( nThr > 1 && nAlone < label(todo.size()) && parts[todo[nAlone]]->cost > max(1.0, 0.5*costLeft) )
            costLeft -= parts[todo[nAlone++]]->cost;
        const auto repairOne = [&](const label t)
        {
            part& p = *parts[todo[t]];
            const double tP = now();
            // the neighbours' ring, the faces and points
            // (on every thread where the part is repaired by itself: the lists of a part of a million cells
            // took longer than the repair of it)
            p.cell.all = p.cells;
            gatherInOrder<label>(p.cells.size(), p.cell.all, [&](const label i, std::vector<label>& mine)
            {
                const label c = p.cells[i];
                for( const label f : facesOf[idOf[c]] )
                {
                    if( nfBoundary[f] ) continue;
                    const label o = nfOwn[f] == c ? nfNei[f] : nfOwn[f];
                    if( left[o] < 0 ) mine.push_back(o);
                }
            });
            p.cell.make(nC0);
            gatherInOrder<label>(p.cell.all.size(), p.face.all, [&](const label i, std::vector<label>& mine)
                { for( const label f : facesOf[idOf[p.cell.all[i]]] ) mine.push_back(f); });
            p.face.make(nF0);
            gatherInOrder<label>(p.face.all.size(), p.point_.all, [&](const label i, std::vector<label>& mine)
                { for( const label v : nf[p.face.all[i]] ) mine.push_back(v); });
            p.point_.make(nP0);
            const std::vector<label>& subCell = p.cell.all;
            const std::vector<label>& subPoint = p.point_.all;
            const label nS = subCell.size(), nSP = subPoint.size(), nSF = p.face.all.size();
            p.Ps.resize(nSP);
            std::vector<scalar> maxMoveS(nSP, 0);
            slidePlanes slideS;
            if( slideNormal ) { slideS.normal.assign(nSP, vector::zero); slideS.border.resize(nSP); }
            # ifdef USE_OMP
            # pragma omp parallel for num_threads(listThreads(nSP)) schedule(static)
            # endif
            for( label i = 0; i < nSP; ++i )
            {
                const label v = subPoint[i];
                p.Ps[i] = P[v];
                if( v < label(maxMove.size()) ) maxMoveS[i] = maxMove[v];
                if( slideNormal && v < label(slideNormal->normal.size()) ) slideS.normal[i] = slideNormal->normal[v];
                if( slideNormal && v < label(slideNormal->border.size()) ) slideS.border[i] = slideNormal->border[v];
            }
            copyList(p.Ps0, p.Ps);
            p.sf.resize(nSF); p.sOwn.resize(nSF); p.sNei.resize(nSF); p.sBnd.resize(nSF); p.sPatch.resize(nSF); p.sTag.resize(nSF);
            # ifdef USE_OMP
            # pragma omp parallel for num_threads(listThreads(nSF)) schedule(static)
            # endif
            for( label k = 0; k < nSF; ++k )
            {
                const label f = p.face.all[k];
                poly q(nf[f].size());
                for( size_t i = 0; i < q.size(); ++i ) q[i] = p.point_.at(nf[f][i]);
                const label a = p.cell.at(nfOwn[f]), b = nfBoundary[f] ? label(-1) : p.cell.at(nfNei[f]);
                // (a face with one cell outside the part stands in as a boundary face of the other, which
                // is in the neighbours' ring: it gives that cell its shape)
                if( nfBoundary[f] || (a >= 0 && b >= 0) )
                {
                    p.sOwn[k] = a; p.sNei[k] = b; p.sBnd[k] = nfBoundary[f];
                    p.sPatch[k] = nfPatch ? (*nfPatch)[f] : label(-1);
                    p.sTag[k] = f;
                }
                else
                {
                    if( a < 0 ) std::reverse(q.begin(), q.end());
                    p.sOwn[k] = a < 0 ? b : a; p.sNei[k] = -1; p.sBnd[k] = 1;
                    p.sPatch[k] = -1;
                    p.sTag[k] = -2;
                }
                p.sf[k].swap(q);
            }
            std::vector<poly> sf0;
            copyList(sf0, p.sf);
            const std::vector<label> sOwn0(p.sOwn), sNei0(p.sNei), sTag0(p.sTag);
            p.refS.assign(cellRef ? nS : 0, 0);
            if( cellRef ) for( label k = 0; k < nS; ++k ) if( subCell[k] < label(cellRef->size()) ) p.refS[k] = (*cellRef)[subCell[k]];
            p.cTag.resize(nS);
            std::iota(p.cTag.begin(), p.cTag.end(), 0);
            std::vector<char> frozen(nS, 0);
            for( label k = 0; k < nS; ++k ) frozen[k] = blocks >= 0 ? (left[subCell[k]] <= 1 ? 2 : 0) : left[subCell[k]] < 0;
            p.nSub = nS;
            if( prog )
            {
                p.phase.start = prog->start;
                p.phase.atEdge = false;
                p.phase.mayStop = p.nActive >= largePlace && stopAt + 3 < rs.rounds;
                p.phase.stopAt = stopAt;
                p.phase.base.resize(nSP);
                for( label i = 0; i < nSP; ++i )
                    p.phase.base[i] = subPoint[i] < label(prog->base.size()) ? prog->base[subPoint[i]] : p.Ps[i];
                if( label(prog->looks.size()) == nC0 )
                {
                    p.phase.looks.resize(nS);
                    for( label k = 0; k < nS; ++k ) p.phase.looks[k] = prog->looks[subCell[k]];
                }
                if( !prog->settled.empty() )
                    p.phase.isSettled = [&p, prog](const std::vector<label>& key) -> bool
                    {
                        std::vector<label> g(key);
                        if( g[0] < 0 ) g[1] = p.cell.all[g[1]];
                        else for( label& v : g ) v = p.point_.all[v];
                        return prog->settled.count(g) > 0;
                    };
            }
            // nothing may have changed in the outer two rings and the neighbours' ring (see repairCutMeshLocal)
            // (a block: the ring next to the cells that may change can have two faces towards one of them united)
            const label atEdge = blocks >= 0 ? 0 : 1;
            const auto guard = [&](const label s) { return s >= 0 && left[subCell[s]] <= atEdge; };
            std::vector<char> hit(nS, 0);
            const auto findHits = [&]()
            {
                std::vector<label> nowCell(nS, -1);
                for( label k = 0; k < p.nSub; ++k ) if( p.cTag[k] >= 0 ) nowCell[p.cTag[k]] = k;
                const auto hitAt = [&](const label s) { if( s >= 0 ) __atomic_store_n(&hit[s], char(1), __ATOMIC_RELAXED); };
                for( label k = 0; k < nS; ++k ) if( guard(k) && nowCell[k] < 0 ) hitAt(k);
                std::vector<label> nowFace(nSF, -1);
                const label nNow = p.sf.size();
                # ifdef USE_OMP
                # pragma omp parallel for num_threads(listThreads(nNow)) schedule(static)
                # endif
                for( label k = 0; k < nNow; ++k ) if( p.sTag[k] >= 0 ) nowFace[p.face.at(p.sTag[k])] = k;
                # ifdef USE_OMP
                # pragma omp parallel for num_threads(listThreads(nSF)) schedule(static)
                # endif
                for( label j = 0; j < nSF; ++j )
                {
                    if( !guard(sOwn0[j]) && !guard(sNei0[j]) ) continue;
                    for( const label v : sf0[j] )
                        if( p.Ps[v] != p.Ps0[v] ) { hitAt(sOwn0[j]); hitAt(sNei0[j]); break; }
                    if( sTag0[j] < 0 ) continue;                 // a stand-in
                    const label k = nowFace[j];
                    if( k < 0 || p.sf[k] != sf0[j] || p.cTag[p.sOwn[k]] != sOwn0[j]
                     || (sNei0[j] < 0) != (p.sNei[k] < 0) || (sNei0[j] >= 0 && p.cTag[p.sNei[k]] != sNei0[j]) )
                    {
                        hitAt(sOwn0[j]); hitAt(sNei0[j]);
                    }
                }
                for( size_t k = 0; k < p.sf.size(); ++k )
                    if( p.sTag[k] == -1 && (guard(p.cTag[p.sOwn[k]]) || (p.sNei[k] >= 0 && guard(p.cTag[p.sNei[k]]))) )
                    {
                        hitAt(p.cTag[p.sOwn[k]]);
                        if( p.sNei[k] >= 0 ) hitAt(p.cTag[p.sNei[k]]);
                    }
            };
            if( prog && blocks < 0 )
                p.phase.reachedEdge = [&]() -> bool
                {
                    std::fill(hit.begin(), hit.end(), char(0));
                    findHits();
                    return std::find(hit.begin(), hit.end(), char(1)) != hit.end();
                };
            repairCutMesh(p.Ps, p.sf, p.sOwn, p.sNei, p.sBnd, p.nSub, maxMoveS, rs, p.stats, nfPatch ? &p.sPatch : nullptr,
                          slideNormal ? &slideS : nullptr, wallPatch, cellRef ? &p.refS : nullptr,
                          &p.sTag, &p.cTag, &frozen, nullptr, 1, -1, -1, -1, prog ? &p.phase : nullptr);

            p.phase.reachedEdge = nullptr;
            std::fill(hit.begin(), hit.end(), char(0));
            findHits();
            // (stopped on the way: larger all round, what the rounds left would have changed is not known)
            if( p.phase.atEdge ) for( label k = 0; k < nS; ++k ) if( guard(k) ) hit[k] = 1;
            for( label k = 0; k < nS; ++k ) if( hit[k] ) p.reached.push_back(subCell[k]);
            dropLists(sf0);
            p.cell.drop(); p.face.drop(); p.point_.drop();
            p.took = now() - tP;
        };
        for( label t = 0; t < nAlone; ++t ) repairOne(t);
        eachThenHelp(label(todo.size()) - nAlone, 1, nThr, [&](const label t) { repairOne(nAlone + t); });
        done = true;
        label nReached = 0;
        for( const label t : todo )
        {
            const part& p = *parts[t];
            inAll += p.took;
            if( p.took > longest ) { longest = p.took; longestCells = p.nActive; }
            if( p.reached.empty() ) continue;
            if( blocks >= 0 ) continue;
            done = false; ++nReached;
            for( const label c : p.reached ) left[c] = max(left[c], reachedRings);
        }
        if( blocks >= 0 )
        {
            // (a block with a change at its edge after all, by a step that does not ask which cells are held:
            // as it was, and for the next call)
            for( auto& p : parts )
            {
                if( p->reached.empty() ) { next.emplace_back(std::move(p)); continue; }
                for( const label c : p->cells ) left[c] = -2;
                ++nAsTheyWere;
            }
            parts.swap(next);
            next.clear();
            break;
        }
        // a point moved by two islands (they meet at a point or an edge only): one island from now on
        if( done )
        {
            std::vector<std::pair<label, label>> movedBy;
            for( size_t i = 0; i < parts.size(); ++i )
                for( size_t v = 0; v < parts[i]->Ps0.size(); ++v )
                    if( parts[i]->Ps[v] != parts[i]->Ps0[v] ) movedBy.push_back({parts[i]->point_.all[v], label(i)});
            std::sort(movedBy.begin(), movedBy.end());
            for( size_t i = 1; i < movedBy.size(); ++i )
                if( movedBy[i].first == movedBy[i - 1].first )
                    for( const label q : {movedBy[i].second, movedBy[i - 1].second} )
                    {
                        part& p = *parts[q];
                        done = false;
                        for( const label c : p.cells ) if( left[c] == firstRings ) { left[c] = reachedRings; p.reached.push_back(c); }
                        if( p.reached.empty() ) { p.reached = p.cells; for( const label c : p.cells ) left[c] = max(left[c], reachedRings); }
                    }
        }
        if( !done )
        {
            spread(reachedRings);
            if( attempt + 1 < attempts && nReached )
                Info<< "Repair: a change reached the edge of " << nReached << " of " << label(todo.size())
                    << " places; these are taken larger" << endl;
        }
    }
    if( !done ) return false;

    // ---- put them back
    // cells: those that are still there keep their order; new ones follow, place by place
    std::vector<char> goneCell(nC0, 0);
    const label nParts = parts.size();
    for( label i = 0; i < nParts; ++i )
    {
        const part& p = *parts[i];
        std::vector<char> there(p.cell.all.size(), 0);
        for( label k = 0; k < p.nSub; ++k ) if( p.cTag[k] >= 0 ) there[p.cTag[k]] = 1;
        for( size_t k = 0; k < there.size(); ++k ) if( !there[k] ) goneCell[p.cell.all[k]] = 1;
    }
    rawList<label> newId;
    label n = numberInOrder(newId, nC0, [&](const label c) { return !goneCell[c]; });
    std::vector<std::vector<label>> gid(nParts), gp(nParts);
    label nNewFaces = 0;
    for( label i = 0; i < nParts; ++i )
    {
        const part& p = *parts[i];
        gid[i].resize(p.nSub);
        for( label k = 0; k < p.nSub; ++k ) gid[i][k] = p.cTag[k] >= 0 ? newId[p.cell.all[p.cTag[k]]] : n++;
        const label nSP = p.Ps0.size();
        gp[i].resize(p.Ps.size());
        for( size_t v = 0; v < p.Ps.size(); ++v )
        {
            if( label(v) < nSP )
            {
                gp[i][v] = p.point_.all[v];
                if( p.Ps[v] != p.Ps0[v] ) P[gp[i][v]] = p.Ps[v];
            }
            else { gp[i][v] = P.size(); P.push_back(p.Ps[v]); }
        }
        for( const label g : p.sTag ) if( g == -1 ) ++nNewFaces;
    }
    if( cellRef )
    {
        std::vector<scalar> r2;
        fillList(r2, n, scalar(0));
        const label nRef = min(nC0, label(cellRef->size()));
        # ifdef USE_OMP
        # pragma omp parallel for num_threads(nThr) schedule(static)
        # endif
        for( label c = 0; c < nRef; ++c ) if( newId[c] >= 0 ) r2[newId[c]] = (*cellRef)[c];
        for( label i = 0; i < nParts; ++i )
            for( label k = 0; k < parts[i]->nSub; ++k ) r2[gid[i][k]] = parts[i]->refS[k];
        cellRef->swap(r2);
    }
    // faces: 1: written from its place, 2: gone; the others take the new labels of their cells
    rawList<char> state;
    fillList(state, nF0, char(0));
    const auto write = [&](const label at, const label i, const size_t k)
    {
        const part& p = *parts[i];
        poly& q = nf[at];
        q.resize(p.sf[k].size());
        for( size_t j = 0; j < q.size(); ++j ) q[j] = gp[i][p.sf[k][j]];
        nfOwn[at] = gid[i][p.sOwn[k]];
        nfNei[at] = p.sBnd[k] ? label(-1) : gid[i][p.sNei[k]];
        nfBoundary[at] = p.sBnd[k];
        if( nfPatch ) (*nfPatch)[at] = p.sPatch[k];
    };
    // (a face of two cells of neighbours' rings may be in more than one part: none of them changed it. And a
    // face of a cell that may change can stand in for it in the part next door, where the cell behind it is in
    // the neighbours' ring of both: so all are marked first, and only then those that are still there. Marked
    // part by part, whether such a face was lost depended on the threads: 25 faces of a delta wing)
    // (the faces of the parts a piece at a time: one part may have most of them)
    struct piece { label part, from, to; };
    const auto inPieces = [&](const auto& sizeOf)
    {
        std::vector<piece> of;
        for( label i = 0; i < nParts; ++i )
            for( label k = 0, m = sizeOf(*parts[i]); k < m; k += 20000 ) of.push_back({i, k, min(m, k + 20000)});
        return of;
    };
    const std::vector<piece> before = inPieces([](const part& p) { return label(p.face.all.size()); });
    const std::vector<piece> after = inPieces([](const part& p) { return label(p.sf.size()); });
    const label nBefore = before.size(), nAfter = after.size();
    # ifdef USE_OMP
    # pragma omp parallel for num_threads(nThr) schedule(dynamic, 1)
    # endif
    for( label i = 0; i < nBefore; ++i )
    {
        const piece& w = before[i];
        const std::vector<label>& of = parts[w.part]->face.all;
        for( label k = w.from; k < w.to; ++k )
        {
            const label f = of[k];
            if( left[nfOwn[f]] >= 0 || (!nfBoundary[f] && left[nfNei[f]] >= 0) ) __atomic_store_n(&state[f], char(2), __ATOMIC_RELAXED);
        }
    }
    # ifdef USE_OMP
    # pragma omp parallel for num_threads(nThr) schedule(dynamic, 1)
    # endif
    for( label i = 0; i < nAfter; ++i )
    {
        const piece& w = after[i];
        const std::vector<label>& tag = parts[w.part]->sTag;
        for( label k = w.from; k < w.to; ++k )
            if( tag[k] >= 0 && __atomic_load_n(&state[tag[k]], __ATOMIC_RELAXED) == 2 ) __atomic_store_n(&state[tag[k]], char(1), __ATOMIC_RELAXED);
    }
    # ifdef USE_OMP
    # pragma omp parallel for num_threads(nThr) schedule(static)
    # endif
    for( label f = 0; f < nF0; ++f )
        if( !state[f] )
        {
            nfOwn[f] = newId[nfOwn[f]];
            if( !nfBoundary[f] ) nfNei[f] = newId[nfNei[f]];
        }
    # ifdef USE_OMP
    # pragma omp parallel for num_threads(nThr) schedule(dynamic, 1)
    # endif
    for( label i = 0; i < nAfter; ++i )
    {
        const piece& w = after[i];
        const std::vector<label>& tag = parts[w.part]->sTag;
        for( label k = w.from; k < w.to; ++k ) if( tag[k] >= 0 && state[tag[k]] == 1 ) write(tag[k], w.part, k);
    }
    # ifdef USE_OMP
    # pragma omp parallel for num_threads(nThr) schedule(static)
    # endif
    for( label f = 0; f < nF0; ++f ) state[f] = state[f] != 2;
    label kF = compactFaces(state, nf, nfOwn, nfNei, nfBoundary, nfPatch, nullptr);
    nf.resize(kF + nNewFaces); nfOwn.resize(kF + nNewFaces, -1); nfNei.resize(kF + nNewFaces, -1); nfBoundary.resize(kF + nNewFaces, 0);
    if( nfPatch ) nfPatch->resize(kF + nNewFaces, -1);
    for( label i = 0; i < nParts; ++i )
        for( size_t k = 0; k < parts[i]->sf.size(); ++k ) if( parts[i]->sTag[k] == -1 ) write(kF++, i, k);
    nCells = n;
    if( prog )
    {
        // what the rounds remember, with the labels as they are now
        for( label i = 0; i < nParts; ++i )
            for( const std::vector<label>& key : parts[i]->phase.settledIn )
            {
                std::vector<label> g(key);
                if( g[0] < 0 ) g[1] = parts[i]->cell.all[g[1]];
                else for( label& v : g ) v = parts[i]->point_.all[v];
                prog->settled.erase(g);
            }
        repairProgress::items now;
        for( const std::vector<label>& key : prog->settled )
        {
            if( key[0] >= 0 ) { now.insert(key); continue; }
            if( newId[key[1]] >= 0 ) now.insert({label(-1), newId[key[1]]});
        }
        std::vector<label> looks;
        if( label(prog->looks.size()) == nC0 || (rs.nextMesh && cutCellMesher::localRepairRounds()) )
        {
            fillList(looks, n, label(0));
            if( label(prog->looks.size()) == nC0 )
            {
                # ifdef USE_OMP
                # pragma omp parallel for num_threads(nThr) schedule(static)
                # endif
                for( label c = 0; c < nC0; ++c ) if( newId[c] >= 0 ) looks[newId[c]] = prog->looks[c];
            }
        }
        prog->active.clear();
        label nStopped = 0;
        for( label i = 0; i < nParts; ++i )
        {
            const repairPhase& ph = parts[i]->phase;
            for( const std::vector<label>& key : ph.settledOut )
            {
                std::vector<label> g(key);
                if( g[0] < 0 ) g[1] = gid[i][g[1]];
                else for( label& v : g ) v = gp[i][v];
                now.insert(std::move(g));
            }
            if( !looks.empty() )
                for( size_t k = 0; k < ph.looksOut.size(); ++k ) looks[gid[i][k]] = max(looks[gid[i][k]], ph.looksOut[k]);
            if( !ph.stopped ) continue;
            ++nStopped;
            for( const label k : ph.active ) prog->active.push_back(gid[i][k]);
        }
        prog->settled.swap(now);
        prog->looks.swap(looks);
        for( size_t v = prog->base.size(); v < P.size(); ++v ) prog->base.push_back(P[v]);
        if( blocks < 0 ) prog->start = stopAt;
        std::sort(prog->active.begin(), prog->active.end());
        prog->active.erase(std::unique(prog->active.begin(), prog->active.end()), prog->active.end());
        if( nStopped )
            Info<< "Repair: " << nStopped << " large places stopped after round " << stopAt << "; from here on only round the "
                << label(prog->active.size()) << " cells where something may still change" << endl;
    }

    for( label i = 0; i < nParts; ++i )
    {
        const repairStats& s = parts[i]->stats;
        st.merges += s.merges; st.groupMerges += s.groupMerges; st.chainMerges += s.chainMerges; st.mergedCells += s.mergedCells;
        st.moves += s.moves; st.dropped += s.dropped; st.absorbed += s.absorbed; st.isolated += s.isolated;
        st.combined += s.combined; st.splits += s.splits; st.slices += s.slices; st.joins += s.joins; st.rounds = max(st.rounds, s.rounds);
        st.maxAbsorbedSize = max(st.maxAbsorbedSize, s.maxAbsorbedSize);
        st.absorbedAt.insert(st.absorbedAt.end(), s.absorbedAt.begin(), s.absorbedAt.end());
        st.columnsAbsorbed.insert(st.columnsAbsorbed.end(), s.columnsAbsorbed.begin(), s.columnsAbsorbed.end());
        st.columnsAbsorbedFull.insert(st.columnsAbsorbedFull.end(), s.columnsAbsorbedFull.begin(), s.columnsAbsorbedFull.end());
    }
    if( blocks >= 0 )
    {
        Info<< "Repair: " << nPlaces << " places (" << nVeryLarge << " of them very large) repaired as " << nFirst
            << " blocks at once, " << label(seed.size()) << " cells to mend, in " << now() - t0 << " s (" << inAll << " s of one thread; the longest " << longest << " s, " << longestCells
            << " cells); " << nAsTheyWere << " blocks stay as they were" << endl;
        return true;
    }
    Info<< "Repair: " << nFirst << " places apart from each other repaired at once, " << nMade - nFirst << " of them again and larger, in "
        << now() - t0 << " s (" << inAll << " s of one thread; the longest " << longest << " s, " << longestCells << " cells)" << endl;
    return true;
}

//- repairCutMesh, run on the part of the mesh that needs it.
//  The repair works in rounds, and every round rebuilt the addressing and the
//  geometry of the whole mesh and renumbered it: on a sphere of 1.9 million
//  cells 17 of the 20 seconds, to change 130 cells. Here the cells round the
//  faces and cells above the targets are taken out (a few rings of cells
//  that may change, and one more ring that is only there as their
//  neighbours), repaired as a mesh of their own, and put back. The labels
//  keep their order both ways, so every choice comes out as it would on the
//  whole mesh. If a change reaches the outer two rings, that is not certain
//  any more: the part is taken larger (12 rings), and where that part is too
//  large or a change reaches its edge as well, larger only where a change
//  reached the edge: 12 more rings round those cells, up to three times.
//  Failing that the whole mesh is repaired as before. (Offset layers of 18
//  cells, 18.7 million cells: the changes of chain merges up the layer
//  stacks reached the edge of the 5 rings in every pass, 12 rings were more
//  than a third of the mesh, and the 40 rounds of the part, 55 to 78 s, were
//  made again on the whole mesh, 132 to 159 s.) Any part whose outer rings
//  stay as they were gives what the whole mesh gives, so the mesh is the
//  same whichever part is taken. CFMESH_REPAIR_WHOLE in the environment
//  switches this off.
void repairCutMeshLocal
(
    std::vector<point>& P,
    std::vector<poly>& nf, std::vector<label>& nfOwn, std::vector<label>& nfNei,
    std::vector<char>& nfBoundary, label& nCells,
    const std::vector<scalar>& maxMove,
    const cutCellMesher::repairSettings& rs,
    repairStats& st,
    std::vector<label>* nfPatch = nullptr,
    const slidePlanes* slideNormal = nullptr,
    const std::vector<char>* wallPatch = nullptr,
    std::vector<scalar>* cellRef = nullptr
)
{
    auto whole = [&]()
    {
        scopeTimer wholeTimer_("cut-cell repair: whole mesh");
        repairCutMesh(P, nf, nfOwn, nfNei, nfBoundary, nCells, maxMove, rs, st, nfPatch, slideNormal, wallPatch, cellRef);
    };
    // (where the time goes, with CFMESH_TIMINGS)
    auto since = [](const std::chrono::steady_clock::time_point& t0)
    {
        return std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count();
    };
    if( cutCellMesher::repairOnlyChecks() )
    {
        repairCutMesh(P, nf, nfOwn, nfNei, nfBoundary, nCells, maxMove, rs, st, nfPatch, slideNormal, wallPatch, cellRef,
                      nullptr, nullptr, nullptr, nullptr, 2);
        return;
    }
    const label nC0 = nCells;
    const label nF0 = nf.size();
    const label nP0 = P.size();
    if( nC0 < 5000 || getenv("CFMESH_REPAIR_WHOLE") ) { whole(); return; }

    // the cells of what is above the targets; if there is nothing, that
    // call has done all there is to do, the closing statistics included
    // (not for the small cells outside the layers: they lie along every layered wall, in islands as long as it)
    const bool apart = cutCellMesher::localRepairRounds() && !rs.smallCellsOnly && !getenv("CFMESH_REPAIR_ONE_PART");
    // (very large places in blocks: a mesh of any size, however much of it is above the targets, keeps every
    // thread at work. CFMESH_REPAIR_NO_BLOCKS in the environment switches this off)
    const bool inBlocks = apart && nC0 >= 300000 && !getenv("CFMESH_REPAIR_NO_BLOCKS");
    // (CFMESH_REPAIR_ALL_ROUNDS in the environment: every round on all of the mesh or place, as before)
    const bool stretches = cutCellMesher::localRepairRounds() && !getenv("CFMESH_REPAIR_ALL_ROUNDS");
    repairProgress prog;
    // the rounds from where they stopped, on the places left, until none is left
    const auto goOn = [&](std::vector<label> places) -> bool
    {
        scopeTimer apartTimer_("cut-cell repair: the places one by one, many at once");
        while( places.size() )
        {
            prog.active.clear();
            if( !repairCutMeshParts(P, nf, nfOwn, nfNei, nfBoundary, nCells, maxMove, rs, st, nfPatch, slideNormal, wallPatch,
                                    cellRef, places, stretches ? &prog : nullptr) )
            {
                if( !prog.start ) return false;
                // (a change reached the edge of a place again and again: all of the mesh, from here on)
                Info<< "Repair: the places left did not stay apart; the rounds go on on the whole mesh" << endl;
                repairPhase rest;
                rest.start = prog.start;
                rest.base = prog.base;
                rest.looks = prog.looks;
                rest.isSettled = [&prog](const std::vector<label>& key) { return prog.settled.count(key) > 0; };
                repairCutMesh(P, nf, nfOwn, nfNei, nfBoundary, nCells, maxMove, rs, st, nfPatch, slideNormal, wallPatch, cellRef,
                              nullptr, nullptr, nullptr, nullptr, 1, -1, -1, -1, &rest);
                return true;
            }
            places.swap(prog.active);
        }
        return true;
    };
    const auto close = [&]()
    {
        scopeTimer closeTimer_("cut-cell repair: closing statistics");
        repairCutMesh(P, nf, nfOwn, nfNei, nfBoundary, nCells, maxMove, rs, st, nfPatch, slideNormal, wallPatch, cellRef,
                      nullptr, nullptr, nullptr, nullptr, 2);
    };
    std::vector<label> seed;
    if( stretches ) copyList(prog.base, P);
    repairPhase first;
    first.mayStop = stretches && rs.smallCellsOnly;
    {
        scopeTimer probeTimer_("cut-cell repair: probe (or whole mesh)");
        repairStats probe;
        repairCutMesh(P, nf, nfOwn, nfNei, nfBoundary, nCells, maxMove, rs, probe, nfPatch, slideNormal, wallPatch, cellRef,
                      nullptr, nullptr, nullptr, &seed, 0, apart ? label(-1) : label(nC0/20), 5, inBlocks ? label(-1) : label(nC0/3),
                      first.mayStop ? &first : nullptr);
        // (seed -1: more cells than a part is taken for, and that call went on as the repair of
        // the whole mesh. Every caller hands in empty stats, as the probe's were.)
        if( seed.empty() || seed[0] < 0 )
        {
            st = probe;
            if( !first.stopped ) return;
        }
    }
    if( first.stopped )
    {
        // the first rounds are done on all of the mesh, the others where something may still change
        Info<< "Repair: after round " << first.start << " only round the " << label(first.active.size())
            << " cells where something may still change" << endl;
        prog.start = first.start;
        for( size_t v = prog.base.size(); v < P.size(); ++v ) prog.base.push_back(P[v]);
        prog.looks.swap(first.looksOut);
        prog.settled.insert(first.settledOut.begin(), first.settledOut.end());
        std::vector<label> places(first.active);
        first = repairPhase();
        goOn(places);
        close();
        return;
    }
    if( inBlocks )
        for( label turn = 0; turn < 6; ++turn )
        {
            // (a few are done as places of their own, with no borders)
            if( turn && seed.size() < 1000 ) break;
            {
                scopeTimer blocksTimer_("cut-cell repair: very large places in blocks");
                if( !repairCutMeshParts(P, nf, nfOwn, nfNei, nfBoundary, nCells, maxMove, rs, st, nfPatch, slideNormal, wallPatch,
                                        cellRef, seed, stretches ? &prog : nullptr, turn) ) break;
            }
            // what is above the targets now
            scopeTimer probeTimer_("cut-cell repair: probe (or whole mesh)");
            repairStats probe;
            const label nBefore = seed.size();
            seed.clear();
            repairCutMesh(P, nf, nfOwn, nfNei, nfBoundary, nCells, maxMove, rs, probe, nfPatch, slideNormal, wallPatch, cellRef,
                          nullptr, nullptr, nullptr, &seed, 0);
            Info<< "Repair: " << label(seed.size()) << " cells at faces or cells above the targets are left of " << nBefore << endl;
            // (what other borders do not mend either is no matter of the borders)
            if( turn && 10.0*seed.size() > 9.0*nBefore ) break;
            // (nor are blocks of any use where they leave most of not so many: the borders run through all of it, as with
            // the cells round a thin rim)
            if( seed.size() < 4000 && 10.0*seed.size() > 6.0*nBefore ) break;
            if( seed.empty() ) { close(); return; }
        }
    if( apart )
    {
        if( goOn(seed) ) { close(); return; }
        Info<< "Repair: the places did not stay apart; repairing them as one part" << endl;
    }
    if( label(seed.size()) > nC0/20 ) { whole(); return; }

    // the cells (of the whole mesh) where a change reached the edge of a part taken out
    std::vector<label> reached;
    std::vector<char> isReached;
    const label reachedRings = 12, reachedAttempts = 3;
    // (many cells above the targets: with 5 rings a change reached the edge somewhere nearly every time, and the
    // part was repaired twice, 2 x 220 s in a window on a rotor. The mesh is the same whatever the rings, as long
    // as no change reaches the edge)
    label firstRings = seed.size() > 2000 ? 12 : 5;
    for( label attempt = 0; attempt < 2 + reachedAttempts; ++attempt )
    {
        // 0: 5 rings round the cells above the targets, 1: 12 rings; then 5 rings round them and
        // 12 round the cells where a change reached the edge of a part before
        if( attempt >= 2 && reached.empty() ) break;
        scopeTimer attemptTimer_(attempt == 0 ? "cut-cell repair: on a part of the mesh"
                               : attempt == 1 ? "cut-cell repair: on a larger part" : "cut-cell repair: on a part larger where it was reached");
        const auto tOut = std::chrono::steady_clock::now();
        const auto cOut = scopeTimer::cpuNow();
        // by cell, the rings that may still be added beyond it: the cells that may change have
        // 0 or more (the cells above the targets R, their neighbours R - 1, ...); -1 is the ring
        // that is there as neighbours only, -2 not in the part. (With R rings round the cells
        // above the targets alone, the ring of a cell, counted from them, is R minus this.)
        const label R = attempt == 1 ? 12 : firstRings;
        std::vector<label> left(nC0, -2);
        for( const label c : seed ) left[c] = R;
        label top = R;
        if( attempt >= 2 )
        {
            for( const label c : reached ) left[c] = max(left[c], reachedRings);
            top = max(top, reachedRings);
        }
        for( label k = top; k >= 0; --k )
        {
            // (found in parallel; which cells get k - 1 does not depend on the order. Every cell
            // given a value so far has k or more, so a cell below k - 1 has none yet: with seeds
            // alone these are the rings as they were counted out from the seeds)
            std::vector<label> add;
            # ifdef USE_OMP
            # pragma omp parallel num_threads(threadBudget::requested())
            # endif
            {
                std::vector<label> mine;
                # ifdef USE_OMP
                # pragma omp for schedule(static) nowait
                # endif
                for( label f = 0; f < nF0; ++f )
                {
                    if( nfBoundary[f] ) continue;
                    const label a = nfOwn[f], b = nfNei[f];
                    if( left[a] == k && left[b] < k - 1 ) mine.push_back(b);
                    else if( left[b] == k && left[a] < k - 1 ) mine.push_back(a);
                }
                # ifdef USE_OMP
                # pragma omp critical(cutCellRepairRing)
                # endif
                add.insert(add.end(), mine.begin(), mine.end());
            }
            for( const label c : add ) left[c] = max(left[c], k - 1);
        }
        std::vector<label> subCell, subId(nC0, -1);
        for( label c = 0; c < nC0; ++c ) if( left[c] >= -1 ) { subId[c] = subCell.size(); subCell.push_back(c); }
        const label nS = subCell.size();
        if( nS > nC0/3 && attempt == 0 && firstRings > 5 )
        {
            firstRings = 5;
            attempt = -1;
            continue;
        }
        if( nS > nC0/3 )
        {
            // (too large for a part: 12 rings round everything, then the part made larger only
            // where a change reached its edge, else the whole mesh)
            if( attempt == 1 && !reached.empty() ) continue;
            break;
        }

        // its faces and points, in their order. A face with one cell
        // outside the part stands in as a boundary face of the other (which
        // is in the neighbours' ring): it gives that cell its shape.
        std::vector<label> pId(nP0, -1), subPoint;
        std::vector<char> inSub(nF0, 0);              // 1: a face of the part, 2: a stand-in
        for( label f = 0; f < nF0; ++f )
        {
            const label a = subId[nfOwn[f]], b = nfBoundary[f] ? label(-1) : subId[nfNei[f]];
            if( a < 0 && b < 0 ) continue;
            inSub[f] = (nfBoundary[f] || (a >= 0 && b >= 0)) ? 1 : 2;
            for( const label v : nf[f] ) pId[v] = 0;
        }
        for( label v = 0; v < nP0; ++v ) if( pId[v] == 0 ) { pId[v] = subPoint.size(); subPoint.push_back(v); }
        const label nSP = subPoint.size();
        std::vector<point> Ps(nSP);
        std::vector<scalar> maxMoveS(nSP, 0);
        slidePlanes slideS;
        if( slideNormal ) { slideS.normal.assign(nSP, vector::zero); slideS.border.resize(nSP); }
        for( label i = 0; i < nSP; ++i )
        {
            const label v = subPoint[i];
            Ps[i] = P[v];
            if( v < label(maxMove.size()) ) maxMoveS[i] = maxMove[v];
            if( slideNormal && v < label(slideNormal->normal.size()) ) slideS.normal[i] = slideNormal->normal[v];
            if( slideNormal && v < label(slideNormal->border.size()) ) slideS.border[i] = slideNormal->border[v];
        }
        const std::vector<point> Ps0(Ps);
        std::vector<poly> sf; std::vector<label> sOwn, sNei, sPatch, sTag; std::vector<char> sBnd;
        for( label f = 0; f < nF0; ++f )
        {
            if( !inSub[f] ) continue;
            poly q(nf[f].size());
            for( size_t i = 0; i < q.size(); ++i ) q[i] = pId[nf[f][i]];
            const label a = subId[nfOwn[f]], b = nfBoundary[f] ? label(-1) : subId[nfNei[f]];
            if( inSub[f] == 1 )
            {
                sOwn.push_back(a); sNei.push_back(b); sBnd.push_back(nfBoundary[f]);
                sPatch.push_back(nfPatch ? (*nfPatch)[f] : label(-1));
                sTag.push_back(f);
            }
            else
            {
                if( a < 0 ) std::reverse(q.begin(), q.end());
                sOwn.push_back(a < 0 ? b : a); sNei.push_back(-1); sBnd.push_back(1);
                sPatch.push_back(-1);
                sTag.push_back(-2);
            }
            sf.push_back(q);
        }
        // as it is now, for the check afterwards
        const std::vector<poly> sf0(sf);
        const std::vector<label> sOwn0(sOwn), sNei0(sNei), sTag0(sTag);
        std::vector<scalar> refS(cellRef ? nS : 0, 0);
        if( cellRef ) for( label k = 0; k < nS; ++k ) if( subCell[k] < label(cellRef->size()) ) refS[k] = (*cellRef)[subCell[k]];
        std::vector<label> cTag(nS);
        std::iota(cTag.begin(), cTag.end(), 0);
        std::vector<char> frozen(nS, 0);
        for( label k = 0; k < nS; ++k ) frozen[k] = left[subCell[k]] == -1;

        scopeTimer::add("cut-cell repair: taking the part out", since(tOut), scopeTimer::cpuNow() - cOut);
        label nSub = nS;
        repairStats stS;
        {
            scopeTimer subTimer_("cut-cell repair: the part's repair");
            repairCutMesh(Ps, sf, sOwn, sNei, sBnd, nSub, maxMoveS, rs, stS, nfPatch ? &sPatch : nullptr,
                          slideNormal ? &slideS : nullptr, wallPatch, cellRef ? &refS : nullptr,
                          &sTag, &cTag, &frozen, nullptr, 1);
        }
        const auto tBack = std::chrono::steady_clock::now();
        const auto cBack = scopeTimer::cpuNow();

        // nothing may have changed in the outer two rings and the
        // neighbours' ring: every such cell still there, with its faces as
        // they were and its points where they were. The cells where
        // something did (hit) are where the next part is taken larger.
        std::vector<label> nowCell(nS, -1);
        for( label k = 0; k < nSub; ++k ) if( cTag[k] >= 0 ) nowCell[cTag[k]] = k;
        auto guard = [&](const label s) { return s >= 0 && left[subCell[s]] <= 1; };
        std::vector<char> hit(nS, 0);
        auto hitAt = [&](const label s) { if( s >= 0 ) hit[s] = 1; };
        for( label k = 0; k < nS; ++k ) if( guard(k) && nowCell[k] < 0 ) hitAt(k);
        std::vector<label> nowFace(nF0, -1);
        for( size_t k = 0; k < sf.size(); ++k ) if( sTag[k] >= 0 ) nowFace[sTag[k]] = k;
        std::vector<char> guardPoint(nSP, 0);
        for( size_t j = 0; j < sf0.size(); ++j )
        {
            if( !guard(sOwn0[j]) && !guard(sNei0[j]) ) continue;
            for( const label v : sf0[j] ) guardPoint[v] = 1;
            if( sTag0[j] < 0 ) continue;                 // a stand-in
            const label k = nowFace[sTag0[j]];
            if( k < 0 || sf[k] != sf0[j] || cTag[sOwn[k]] != sOwn0[j]
             || (sNei0[j] < 0) != (sNei[k] < 0) || (sNei0[j] >= 0 && cTag[sNei[k]] != sNei0[j]) )
            {
                hitAt(sOwn0[j]); hitAt(sNei0[j]);
            }
        }
        for( size_t k = 0; k < sf.size(); ++k )
            if( sTag[k] == -1 && (guard(cTag[sOwn[k]]) || (sNei[k] >= 0 && guard(cTag[sNei[k]]))) )
            {
                hitAt(cTag[sOwn[k]]);
                if( sNei[k] >= 0 ) hitAt(cTag[sNei[k]]);
            }
        bool moved = false;
        for( label i = 0; i < nSP; ++i ) if( guardPoint[i] && Ps[i] != Ps0[i] ) moved = true;
        if( moved )
            for( size_t j = 0; j < sf0.size(); ++j )
            {
                if( !guard(sOwn0[j]) && !guard(sNei0[j]) ) continue;
                for( const label v : sf0[j] )
                    if( Ps[v] != Ps0[v] ) { hitAt(sOwn0[j]); hitAt(sNei0[j]); break; }
            }
        label nHit = 0;
        for( label k = 0; k < nS; ++k )
        {
            if( !hit[k] ) continue;
            ++nHit;
            if( isReached.empty() ) isReached.assign(nC0, 0);
            if( !isReached[subCell[k]] ) { isReached[subCell[k]] = 1; reached.push_back(subCell[k]); }
        }
        if( nHit )
        {
            Info<< "Repair: a change reached the edge of the part taken out (" << nS << " of " << nC0
                << " cells, " << R << " rings" << (attempt >= 2 ? " and more round where it was reached" : "")
                << "; at " << nHit << " cells); "
                << (attempt + 1 < 2 + reachedAttempts ? "taking a larger part" : "repairing the whole mesh") << endl;
            scopeTimer::add("cut-cell repair: checking and putting the part back", since(tBack), scopeTimer::cpuNow() - cBack);
            continue;
        }

        // ---- put it back
        // cells: those that are still there keep their order; new ones follow
        std::vector<label> newId(nC0, -1);
        label n = 0;
        for( label c = 0; c < nC0; ++c )
            if( subId[c] < 0 || nowCell[subId[c]] >= 0 ) newId[c] = n++;
        std::vector<label> gid(nSub, -1);               // cell of the part -> cell of the whole mesh
        for( label k = 0; k < nSub; ++k ) gid[k] = cTag[k] >= 0 ? newId[subCell[cTag[k]]] : n++;
        if( cellRef )
        {
            std::vector<scalar> r2(n, 0);
            for( label c = 0; c < nC0 && c < label(cellRef->size()); ++c ) if( newId[c] >= 0 ) r2[newId[c]] = (*cellRef)[c];
            for( label k = 0; k < nSub; ++k ) r2[gid[k]] = refS[k];
            cellRef->swap(r2);
        }
        // points: moved ones, and new ones at the end
        std::vector<label> gp(Ps.size());
        for( size_t i = 0; i < Ps.size(); ++i )
        {
            if( label(i) < nSP ) { gp[i] = subPoint[i]; P[gp[i]] = Ps[i]; }
            else { gp[i] = P.size(); P.push_back(Ps[i]); }
        }
        // faces: the others as they were, the part's as they are now, new ones at the end.
        // In place: a face only moves down (to k <= f), so the lists are rewritten as they
        // are read, without second lists of every face (whose making cost more than this)
        auto setSub = [&](const label at, const size_t k)
        {
            poly& q = nf[at];
            q.resize(sf[k].size());
            for( size_t i = 0; i < q.size(); ++i ) q[i] = gp[sf[k][i]];
            nfOwn[at] = gid[sOwn[k]];
            nfNei[at] = sBnd[k] ? label(-1) : gid[sNei[k]];
            nfBoundary[at] = sBnd[k];
            if( nfPatch ) (*nfPatch)[at] = sPatch[k];
        };
        label kF = 0;
        for( label f = 0; f < nF0; ++f )
        {
            if( inSub[f] == 1 )
            {
                if( nowFace[f] >= 0 ) setSub(kF++, nowFace[f]);
                continue;
            }
            const label o = newId[nfOwn[f]];
            const label nb = nfBoundary[f] ? label(-1) : newId[nfNei[f]];
            if( kF != f )
            {
                nf[kF].swap(nf[f]);
                nfBoundary[kF] = nfBoundary[f];
                if( nfPatch ) (*nfPatch)[kF] = (*nfPatch)[f];
            }
            nfOwn[kF] = o;
            nfNei[kF] = nb;
            ++kF;
        }
        nf.resize(kF); nfOwn.resize(kF); nfNei.resize(kF); nfBoundary.resize(kF);
        if( nfPatch ) nfPatch->resize(kF);
        for( size_t k = 0; k < sf.size(); ++k )
            if( sTag[k] == -1 )
            {
                nf.push_back(poly()); nfOwn.push_back(-1); nfNei.push_back(-1); nfBoundary.push_back(0);
                if( nfPatch ) nfPatch->push_back(-1);
                setSub(label(nf.size()) - 1, k);
            }
        nCells = n;

        Info<< "Repair: done on " << nS << " of " << nC0 << " cells, round " << label(seed.size())
            << " cells of faces and cells above the targets" << endl;
        scopeTimer::add("cut-cell repair: checking and putting the part back", since(tBack), scopeTimer::cpuNow() - cBack);
        // what was done, and the closing statistics of the whole mesh
        st = stS;
        scopeTimer closeTimer_("cut-cell repair: closing statistics");
        repairCutMesh(P, nf, nfOwn, nfNei, nfBoundary, nCells, maxMove, rs, st, nfPatch, slideNormal, wallPatch, cellRef,
                      nullptr, nullptr, nullptr, nullptr, 2);
        return;
    }
    whole();
}
