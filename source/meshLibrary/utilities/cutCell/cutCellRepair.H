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

// One high-valence cell can have thousands of trial merges at a single
// bad face. Score disjoint result slots against the frozen mesh, leaving
// selection and application in the original candidate order. A taskloop
// joins its tasks before returning and reuses an outer repair team.
template<class Score>
void scoreMergeCandidates(size_t first, size_t end, label threads, const Score& score)
{
    # ifdef USE_OMP
    if( threads > 1 && end - first >= 128 )
    {
        auto tasks = [&]()
        {
            # pragma omp taskloop grainsize(32)
            for( size_t i = first; i < end; ++i ) score(i);
        };
        if( omp_in_parallel() ) tasks();
        else
        {
            # pragma omp parallel num_threads(threads)
            {
                # pragma omp single
                tasks();
            }
        }
        return;
    }
    # endif
    for( size_t i = first; i < end; ++i ) score(i);
}

struct repairStats
{
    label merges = 0, groupMerges = 0, chainMerges = 0, mergedCells = 0, moves = 0, dropped = 0, absorbed = 0, isolated = 0, combined = 0, splits = 0;
    label rounds = 0;
    label badInternal = 0, badSkew = 0, badOrtho = 0, badPyr = 0, badWall = 0, failCheckMesh = 0;
    scalar maxSkew = 0, maxOrtho = 0;
    scalar maxAbsorbedSize = 0;                         // cube root of the volume
    label smallTinyLeft = 0;                            // smallCellsOnly: of those, under a fifth of that fraction
    label smallLeft = 0;                                // cells left under the asked fraction of their grid cell
    scalar maxAspect = 0;
    label badAspect = 0;
    std::vector<std::pair<point, scalar>> absorbedAt;
    std::vector<std::pair<point, scalar>> columnsAbsorbed;      // whole layer columns absorbed: where they stood on the wall, and their height
    std::vector<scalar> columnsAbsorbedFull;                    // with each: the layers' thickness asked for on that wall
};

//- renumber cells (newId -1: removed, equal ids: merged); faces inside a
//- merged cell disappear, faces of removed cells become boundary of the
//- other side. Cells left without internal faces are removed as well.
label remapCells
(
    std::vector<poly>& nf, std::vector<label>& nfOwn, std::vector<label>& nfNei,
    std::vector<char>& nfBoundary, label& nCells, std::vector<label> newId, label n,
    std::vector<label>* nfPatch = nullptr,              // patch of boundary faces
    const std::vector<label>* cellPatch = nullptr,      // patch for faces of removed cells
    std::vector<scalar>* cellRef = nullptr,             // a value per cell, renumbered with the cells (largest of merged cells;
                                                        // 0 is no value: a cell with one keeps it, also a negative one)
    std::vector<label>* faceTag = nullptr,              // a tag per face, kept with the face
    std::vector<label>* cellTag = nullptr,              // a tag per cell (-1 on cells merged away: the cell that stays keeps its own)
    std::vector<label>* cellUid = nullptr               // another such label per cell
)
{
    label nIsolated = 0;
    for( label pass = 0; pass < 10; ++pass )
    {
        if( cellUid )
        {
            std::vector<label> u2(n, -1);
            for( size_t c = 0; c < cellUid->size() && c < newId.size(); ++c )
                if( newId[c] >= 0 ) u2[newId[c]] = max(u2[newId[c]], (*cellUid)[c]);
            cellUid->swap(u2);
        }
        if( cellTag )
        {
            std::vector<label> t2(n, -1);
            for( size_t c = 0; c < cellTag->size() && c < newId.size(); ++c )
                if( newId[c] >= 0 ) t2[newId[c]] = max(t2[newId[c]], (*cellTag)[c]);
            cellTag->swap(t2);
        }
        std::vector<label> g2;
        if( cellRef )
        {
            std::vector<scalar> r2(n, 0);
            for( size_t c = 0; c < cellRef->size() && c < newId.size(); ++c )
                if( newId[c] >= 0 )
                {
                    scalar& r = r2[newId[c]];
                    const scalar v = (*cellRef)[c];
                    if( r == 0 ) r = v; else if( v != 0 ) r = max(r, v);
                }
            cellRef->swap(r2);
        }
        std::vector<poly> nf2; std::vector<label> o2, n2, p2; std::vector<char> b2;
        for( size_t f = 0; f < nf.size(); ++f )
        {
            const label a = newId[nfOwn[f]];
            const label b = nfBoundary[f] ? label(-1) : newId[nfNei[f]];
            if( a < 0 && b < 0 ) continue;
            if( a >= 0 && b >= 0 && a == b ) continue;
            poly& pf = nf[f];                    // moved, not copied (nf is replaced below)
            label patch = nfPatch ? (*nfPatch)[f] : label(-1);
            if( a >= 0 && b >= 0 )
            {
                if( a < b ) { o2.push_back(a); n2.push_back(b); }
                else { std::reverse(pf.begin(), pf.end()); o2.push_back(b); n2.push_back(a); }
                b2.push_back(0);
            }
            else
            {
                if( !nfBoundary[f] && cellPatch )        // the removed side's patch
                    patch = (*cellPatch)[a < 0 ? nfOwn[f] : nfNei[f]];
                if( a >= 0 ) { o2.push_back(a); n2.push_back(-1); b2.push_back(1); }
                else { std::reverse(pf.begin(), pf.end()); o2.push_back(b); n2.push_back(-1); b2.push_back(1); }
            }
            nf2.push_back(std::move(pf));
            p2.push_back(patch);
            if( faceTag ) g2.push_back((*faceTag)[f]);
        }
        nf.swap(nf2); nfOwn.swap(o2); nfNei.swap(n2); nfBoundary.swap(b2);
        if( nfPatch ) nfPatch->swap(p2);
        if( faceTag ) faceTag->swap(g2);
        cellPatch = nullptr;
        nCells = n;
        // cells without an internal face
        std::vector<char> hasInternal(nCells, 0);
        for( size_t f = 0; f < nf.size(); ++f )
            if( !nfBoundary[f] ) hasInternal[nfOwn[f]] = hasInternal[nfNei[f]] = 1;
        label nLone = 0;
        newId.assign(nCells, -1);
        n = 0;
        for( label c = 0; c < nCells; ++c )
        {
            if( hasInternal[c] || nCells == 1 ) newId[c] = n++;
            else ++nLone;
        }
        if( !nLone ) break;
        nIsolated += nLone;
    }
    return nIsolated;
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
void repairCutMesh
(
    std::vector<point>& P,
    std::vector<poly>& nf, std::vector<label>& nfOwn, std::vector<label>& nfNei,
    std::vector<char>& nfBoundary, label& nCells,
    const std::vector<scalar>& maxMove,
    const cutCellMesher::repairSettings& rs,
    repairStats& st,
    std::vector<label>* nfPatch = nullptr,
    const std::vector<vector>* slideNormal = nullptr,  // boundary points: move in this plane
    const std::vector<char>* wallPatch = nullptr,      // by patch: cells may be absorbed into it
    std::vector<scalar>* cellRef = nullptr,            // by cell: the volume of the grid cell it was cut from
    // for repairCutMeshLocal, which runs this on a part of the mesh:
    std::vector<label>* faceTag = nullptr,             // by face: its label in the whole mesh (-1 on faces made here)
    std::vector<label>* cellTag = nullptr,             // by cell: its label at the start (-1 on cells made here)
    const std::vector<char>* frozenByTag = nullptr,    // by starting label: a cell that is only there as a neighbour
    std::vector<label>* probeBad = nullptr,            // if given: only find the cells of what is above the targets
    const int mode = 0                                 // 1: without the closing statistics, 2: only those
)
{
    const scalar INVALID = 1e6;
    auto frozenCell = [&](const label c) -> bool
    {
        return frozenByTag && cellTag && (*cellTag)[c] >= 0 && (*frozenByTag)[(*cellTag)[c]];
    };
    // a point never ends up farther than maxMove from where it started,
    // however many rounds move it
    const std::vector<point> P0(P);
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
    std::vector<std::vector<std::pair<label, bool>>> cf;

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
        return boundaryScoreG(fC[f], nf[f], S, Ca, skewOut);
    };
    // cell centre and volume (OpenFOAM's pyramid decomposition)
    auto cellGeom = [&](const std::vector<std::pair<label, bool>>& faces, point& C, scalar& V)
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
    auto cellAspect = [&](const std::vector<std::pair<label, bool>>& faces, const scalar V) -> scalar
    {
        vector sm = Zero;
        for( const auto& x : faces ) sm += cmptMag(fA[x.first]);
        const scalar mn = min(sm.x(), min(sm.y(), sm.z())), mxc = max(sm.x(), max(sm.y(), sm.z()));
        const scalar v = max(scalar(1e-300), V);
        return max(mxc/(mn + 1e-150), (sm.x() + sm.y() + sm.z())/6.0/std::pow(v, 2.0/3.0));
    };
    auto aspectScore = [&](const std::vector<std::pair<label, bool>>& faces, const scalar V)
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
    std::vector<std::vector<label>> pFaces;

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
    std::map<std::vector<label>, quietItem> quiet;
    std::vector<label> uid(nCells);
    std::iota(uid.begin(), uid.end(), 0);
    label nextUid = nCells;
    std::vector<label> changedStamp(nCells, 0);          // by uid
    label stamp = 0, allChangedStamp = 0;
    label nLooks = 0, nPassedOver = 0, nAhead = 0, nAgain = 0, nAgainFirst = 0, nAgainUsed = 0;
    label nCones = 0;       // wall faces handed to the neighbour on their side
    // time of a look by kind of change tried: combine faces, merges, moves, absorb, chain merges, pyramid split
    # ifdef USE_OMP
    const label nThreads = max(label(1), label(threadBudget::requested()));
    auto threadNo = []() -> label { return omp_get_thread_num(); };
    # else
    const label nThreads = 1;
    auto threadNo = []() -> label { return 0; };
    # endif
    const bool batchMerges = rs.maxWallRepairDistance > 0 && nThreads > 1
        && !getenv("CFMESH_REPAIR_SERIAL");
    std::vector<std::array<scalar, 6>> tKindT(nThreads, std::array<scalar, 6>{{0, 0, 0, 0, 0, 0}});
    std::vector<std::array<label, 6>> nKindT(nThreads, std::array<label, 6>{{0, 0, 0, 0, 0, 0}});
    const bool checkQuiet = getenv("CFMESH_REPAIR_CHECK_QUIET");
    const bool roundTrace = getenv("CFMESH_REPAIR_ROUNDS");
    label nQuietWrong = 0;
    const bool checkAhead = getenv("CFMESH_REPAIR_CHECK_AHEAD");
    label nAheadWrong = 0;
    std::vector<label> ringMark;                         // per cell: the search that reached it last
    label ringSearch = 0;
    // where the rounds' time goes (printed when the repair took a while)
    scalar tLists = 0, tGeometry = 0, tScores = 0, tChanges = 0, tApply = 0;
    label fewestFailing = labelMax, sinceFewer = 0;
    // (the small cells outside the layers: the merges of the first round, and whether the rounds have run out, see below)
    label firstRoundChanges = 0; bool smallDone = false;
    auto wall = []() { return std::chrono::duration<double>(std::chrono::steady_clock::now().time_since_epoch()).count(); };
    for( label round = 0; round < hardRounds && mode != 2; ++round )
    {
        scalar tick = wall();
        auto lap = [&](scalar& sum) { const scalar now = wall(); sum += now - tick; tick = now; };
        const label nF = nf.size();
        if( rebuild )
        {
            // (inner lists are cleared, not reallocated; geometry in parallel)
            cf.resize(nCells);
            for( label c = 0; c < nCells; ++c ) cf[c].clear();
            for( label f = 0; f < nF; ++f )
            {
                cf[nfOwn[f]].push_back({f, true});
                if( !nfBoundary[f] ) cf[nfNei[f]].push_back({f, false});
            }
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
            pFaces.resize(P.size());
            for( size_t v = 0; v < P.size(); ++v ) pFaces[v].clear();
            for( label f = 0; f < nF; ++f ) for( const label v : nf[f] ) pFaces[v].push_back(f);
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
            return;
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
        if( rs.smallCellsOnly && (round >= rs.rounds || smallDone) ) break;
        if( round >= rs.rounds )
        {
            label nFail = 0;
            for( const auto& b : bad )
            {
                if( b.first >= INVALID ) { ++nFail; continue; }
                if( b.second < 0 ) { if( b.first*rs.maxAspect > 1000 ) ++nFail; continue; }
                const label f = b.second;
                scalar skew = 0, angle = 0;
                if( nfBoundary[f] ) boundaryScore(f, fA[f], CC[nfOwn[f]], &skew);
                else internalScore(f, fA[f], CC[nfOwn[f]], CC[nfNei[f]], &skew, &angle);
                if( skew > 4 || angle >= 90 ) ++nFail;
            }
            if( !nFail ) break;
            // Beyond the rounds asked for, the repair goes on only for
            // faces checkMesh would reject. Where their number has not come
            // down for ten rounds it will not: what is left is not the
            // repair's to mend (cells turned inside out by a layer split on
            // a poor surface, propeller 2026-11-28: 103 rounds of 3.5 s, on
            // a part of the mesh and again on the whole, changed nothing).
            if( nFail < fewestFailing ) { fewestFailing = nFail; sinceFewer = 0; }
            else if( ++sinceFewer >= 10 )
            {
                Info<< "Repair: " << nFail << " faces or cells that checkMesh rejects have not become fewer in ten rounds"
                    << " (round " << round + 1 << "); the repair stops there" << endl;
                break;
            }
        }
        st.rounds = round + 1;
        std::sort(bad.rbegin(), bad.rend());
        // (a round over millions of cells can take a while: never go silent)
        if( round % 10 == 9 || nCells > 2000000 )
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
                << " changes " << tChanges << " apply " << tApply << "; looks " << nLooks << " passed over " << nPassedOver << " ahead " << nAhead << " again " << nAgain;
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

        // boundary edge use (only where the wall must stay a closed 2-manifold)
        std::unordered_map<unsigned long long, label> bEdgeUse;
        if( rs.keepManifold )
            for( label f = 0; f < nF; ++f )
                if( nfBoundary[f] )
                    for( size_t i = 0; i < nf[f].size(); ++i )
                        ++bEdgeUse[edgeKey(nf[f][i], nf[f][(i + 1) % nf[f].size()])];
        std::vector<char> faceDead(nF, 0);

        std::vector<label> into(nCells);
        std::iota(into.begin(), into.end(), 0);
        std::vector<char> touched(nCells, 0), dropCell(nCells, 0);
        // patch for the faces a removed cell leaves behind: that of its
        // largest wall face
        std::vector<label> cellPatch(nfPatch ? nCells : 0, -1);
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
                const auto it = bEdgeUse.find(kv.first);
                const label n = (it == bEdgeUse.end() ? 0 : it->second) + kv.second;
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
                for( size_t i = 0; i < pf.size(); ++i ) bEdgeUse[edgeKey(pf[i], pf[(i + 1) % pf.size()])] += dv;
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
            void add(const scalar sc, const scalar inv) { if( sc >= inv ) ++nInv; else mx = max(mx, sc); }
            bool pass() const { return nInv == 0 && mx <= 1; }
            scalar value(const scalar inv) const { return nInv*inv + mx; }
        };
        auto better = [](const rscore& a, const rscore& b)
        {
            return a.nInv < b.nInv || (a.nInv == b.nInv && a.mx < 0.995*b.mx);
        };
        rscore NOTALLOWED; NOTALLOWED.nInv = labelMax/2;
        auto scoreFaces = [&](const std::vector<label>& cells)
        {
            rscore r;
            std::vector<label> fs;
            for( const label c : cells ) for( const auto& x : cf[c] ) fs.push_back(x.first);
            std::sort(fs.begin(), fs.end());
            fs.erase(std::unique(fs.begin(), fs.end()), fs.end());
            for( const label f : fs ) r.add(faceScore(f), INVALID);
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
        auto evalMerge = [&](const std::vector<label>& S, rscore& before,
                             std::vector<comboOp>* ops = nullptr, scalar* volOut = nullptr,
                             scalar* partsOut = nullptr) -> rscore
        {
            before = scoreFaces(S);
            auto inS = [&](const label c) { return std::find(S.begin(), S.end(), c) != S.end(); };
            // outer faces, oriented out of the merged cell
            struct vface { vector A; point c; poly pts; label nb; };   // nb: neighbour cell, -1 boundary
            std::vector<std::pair<label, bool>> F;
            for( const label c : S )
                for( const auto& x : cf[c] )
                    if( nfBoundary[x.first] || !inS(other(x.first, c)) ) F.push_back(x);
            const label nFo = F.size();
            // groups of faces with the same neighbour / patch
            std::vector<label> comp(nFo, -1);
            std::vector<vface> V;
            std::map<long, std::vector<label>> byKey;
            for( label i = 0; i < nFo; ++i )
            {
                const label f = F[i].first;
                const long key = nfBoundary[f] ? -2 - long(nfPatch ? (*nfPatch)[f] : 0)
                                               : long(F[i].second ? nfNei[f] : nfOwn[f]);
                byKey[key].push_back(i);
            }
            auto outward = [&](const label i) -> vector { return F[i].second ? fA[F[i].first] : vector(-fA[F[i].first]); };
            std::map<label, label> facesLostBy;     // neighbour cell: faces it loses to combinations in this merge
            for( const auto& kv : byKey )
            {
                const std::vector<label>& g = kv.second;
                if( g.size() < 2 || (rs.keepBoundaryFaces && nfBoundary[F[g[0]].first]) ) continue;
                // grow regions of edge-connected faces within combineCos of the seed's normal
                std::unordered_map<unsigned long long, std::vector<label>> edgeFaces;
                for( const label i : g )
                {
                    const poly& pf = nf[F[i].first];
                    for( size_t k = 0; k < pf.size(); ++k ) edgeFaces[edgeKey(pf[k], pf[(k + 1) % pf.size()])].push_back(i);
                }
                for( const label seed : g )
                {
                    if( comp[seed] >= 0 ) continue;
                    const vector n0 = outward(seed)/max(mag(outward(seed)), VSMALL);
                    std::vector<label> region{seed}, stack{seed};
                    comp[seed] = seed;
                    while( !stack.empty() )
                    {
                        const label i = stack.back(); stack.pop_back();
                        const poly& pf = nf[F[i].first];
                        for( size_t k = 0; k < pf.size(); ++k )
                            for( const label j : edgeFaces[edgeKey(pf[k], pf[(k + 1) % pf.size()])] )
                            {
                                if( comp[j] >= 0 ) continue;
                                const vector aj = outward(j);
                                if( (aj & n0) < combineCos*mag(aj) ) continue;
                                comp[j] = seed; region.push_back(j); stack.push_back(j);
                            }
                    }
                    if( region.size() < 2 ) { comp[seed] = -1; continue; }
                    // outline of the region (directed edges out of S; shared edges cancel)
                    std::map<std::pair<label, label>, char> E;
                    for( const label i : region )
                    {
                        poly pf = nf[F[i].first];
                        if( !F[i].second ) std::reverse(pf.begin(), pf.end());
                        for( size_t k = 0; k < pf.size(); ++k ) E[{pf[k], pf[(k + 1) % pf.size()]}] = 1;
                    }
                    std::map<label, label> next;
                    bool ok = true;
                    for( const auto& e : E )
                    {
                        if( E.count({e.first.second, e.first.first}) ) continue;
                        if( next.count(e.first.first) ) { ok = false; break; }
                        next[e.first.first] = e.first.second;
                    }
                    poly loop;
                    if( ok && next.size() >= 3 )
                    {
                        label v = next.begin()->first;
                        for( size_t k = 0; k <= next.size(); ++k )
                        {
                            loop.push_back(v);
                            const auto it = next.find(v);
                            if( it == next.end() ) { ok = false; break; }
                            v = it->second;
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
                                if( next.count(w) ) continue;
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
                        const label other = label(kv.first);
                        label live = 0;
                        for( const auto& y : cf[other] ) if( !faceDead[y.first] ) ++live;
                        label& lost = facesLostBy[other];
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
                    vf.pts = loop;
                    polyGeometry(loop, P, vf.A, vf.c);
                    vf.nb = nfBoundary[F[seed].first] ? label(-1) : label(kv.first);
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
                }
            }
            for( label i = 0; i < nFo; ++i )
            {
                if( comp[i] >= 0 ) continue;
                const label f = F[i].first;
                V.push_back({outward(i), fC[f], nf[f], nfBoundary[f] ? label(-1) : (F[i].second ? nfNei[f] : nfOwn[f])});
            }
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
                    const scalar sc = boundaryScoreG(x.c, x.pts, x.A, C);
                    r.add(sc, INVALID);
                    if( sc < INVALID ) noAngle = max(noAngle, sc);
                }
                else
                {
                    scalar skew = 0, angle = 0;
                    const scalar sc = internalScoreG(x.c, x.pts, x.A, C, CC[x.nb], &skew, &angle);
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
        auto substantialWallCell = [&](const label c) -> bool
        {
            scalar reference = largestNeighbourVol(c);
            if( cellRef && c < label(cellRef->size()) && (*cellRef)[c] > 0 )
                reference = min(reference, (*cellRef)[c]);
            return VV[c] >= rs.absorbFraction*reference;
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
                    if( nfBoundary[y.first] && mag(fA[y.first]) > VSMALL ) wn.push_back(fA[y.first]/mag(fA[y.first]));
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
        struct moveCache
        {
            label pt = -1;                                  // the point
            std::vector<label> cells;                       // sorted
            rscore before;
            std::vector<label> faces;                       // the cells' faces, sorted
            std::vector<label> faceAt;                      // per such face: index among pFaces[point], or -1
            std::vector<std::vector<label>> cellFaceAt;     // per cell, per face of it: the same
            // (scratch)
            std::vector<vector> lA; std::vector<point> lC, lCC, Q; std::vector<scalar> lVV; poly idx;
        };
        std::vector<moveCache> moveCacheT(nThreads);
        auto evalMove = [&](const label p, const point& x, rscore& before) -> rscore
        {
            moveCache& mc = moveCacheT[threadNo()];
            const std::vector<label>& F = pFaces[p];
            if( p != mc.pt )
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
                mc.faceAt.resize(mc.faces.size());
                for( size_t k = 0; k < mc.faces.size(); ++k ) mc.faceAt[k] = at(mc.faces[k]);
                mc.pt = p;
            }
            const std::vector<label>& cs = mc.cells;
            before = mc.before;
            // The faces at p and the cells at p with the point at x, worked
            // out beside the mesh's own values, which stay as they are (the
            // point used to be moved, scored and put back: no two looks could
            // run at once). The arithmetic is that of polyGeometry, cellGeom
            // and scoreFaces, operation for operation.
            std::vector<vector>& lA = mc.lA; std::vector<point>& lC = mc.lC;
            lA.resize(F.size()); lC.resize(F.size());
            for( size_t k = 0; k < F.size(); ++k )
            {
                const poly& pf = nf[F[k]];
                mc.Q.resize(pf.size()); mc.idx.resize(pf.size());
                for( size_t i = 0; i < pf.size(); ++i ) { mc.Q[i] = pf[i] == p ? x : P[pf[i]]; mc.idx[i] = i; }
                polyGeometry(mc.idx, mc.Q, lA[k], lC[k]);
            }
            std::vector<point>& lCC = mc.lCC; std::vector<scalar>& lVV = mc.lVV;
            lCC.resize(cs.size()); lVV.resize(cs.size());
            for( size_t m = 0; m < cs.size(); ++m )
            {
                const auto& faces = cf[cs[m]];
                const std::vector<label>& where = mc.cellFaceAt[m];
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
            }
            auto cellCentreOf = [&](const label c) -> const point&
            {
                const auto it = std::lower_bound(cs.begin(), cs.end(), c);
                return (it != cs.end() && *it == c) ? lCC[it - cs.begin()] : CC[c];
            };
            rscore r;
            for( size_t k = 0; k < mc.faces.size(); ++k )
            {
                const label f = mc.faces[k];
                const vector& fa = mc.faceAt[k] >= 0 ? lA[mc.faceAt[k]] : fA[f];
                const point& fc = mc.faceAt[k] >= 0 ? lC[mc.faceAt[k]] : fC[f];
                r.add
                (
                    nfBoundary[f]
                  ? boundaryScoreG(fc, nf[f], fa, cellCentreOf(nfOwn[f]), nullptr, p, &x)
                  : internalScoreG(fc, nf[f], fa, cellCentreOf(nfOwn[f]), cellCentreOf(nfNei[f]),
                                   nullptr, nullptr, p, &x),
                    INVALID
                );
            }
            for( size_t m = 0; m < cs.size(); ++m )
            {
                const label c = cs[m];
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
            return r;
        };
        auto applyMove = [&](const label p, const point& x)
        {
            for( moveCache& mc : moveCacheT ) mc.pt = -1;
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
            if( v3 <= VSMALL ) { ++r.nInv; return r; }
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
            if( w3 <= VSMALL ) { ++r.nInv; return r; }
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
            auto geom = [&](const std::vector<hface>& F, point& C, scalar& V, vector& sm)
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
            point C1, C2; scalar V1, V2; vector s1, s2;
            geom(A1, C1, V1, s1); geom(A2, C2, V2, s2);
            rscore r;
            if( V1 <= VSMALL || V2 <= VSMALL || A1.size() < 4 || A2.size() < 4 ) { ++r.nInv; return r; }
            // (the cone must be a small part of the cell: what is handed over is a sliver)
            if( V2 - VV[X] > 0.25*VV[c] || V2 - VV[X] <= 0 ) return bad;
            auto aspect = [&](const vector& a, const scalar V)
            {
                const scalar mn = min(a.x(), min(a.y(), a.z())), mxc = max(a.x(), max(a.y(), a.z()));
                return max(mxc/(mn + 1e-150), (a.x() + a.y() + a.z())/6.0/std::pow(max(V, scalar(1e-300)), 2.0/3.0))/rs.maxAspect;
            };
            r.add(aspect(s1, V1), INVALID); r.add(aspect(s2, V2), INVALID);
            auto score = [&](const std::vector<hface>& F, const point& Cme, const point& Cpartner, const bool withPartner)
            {
                for( const hface& h : F )
                {
                    if( h.other == -1 ) r.add(boundaryScoreG(h.C, h.loop, h.A, Cme), INVALID);
                    else if( h.other == -2 ) { if( withPartner ) r.add(internalScoreG(h.C, h.loop, h.A, Cme, Cpartner), INVALID); }
                    else r.add(internalScoreG(h.C, h.loop, h.A, Cme, CC[h.other]), INVALID);
                }
            };
            score(A1, C1, C2, true);
            score(A2, C2, C1, false);
            return r;
        };
        struct coneOp { label face, apex, into; };
        std::vector<coneOp> cones;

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
                if( faceDead[f] || !nfBoundary[f] ) continue;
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
                    nf[g] = loop;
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
            Info<< "Repair: " << nUnitedAll << " of " << nSmallAll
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
                if( faceDead[f] || nfBoundary[f] ) continue;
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
                        nf[f] = loop;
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
        // the cells within k rings of some cells, by shared points
        ringMark.resize(nCells, 0);
        auto ringCells = [&](const std::vector<label>& seed, const label k)
        {
            std::vector<label> out;
            ++ringSearch;
            for( const label c : seed ) if( ringMark[c] != ringSearch ) { ringMark[c] = ringSearch; out.push_back(c); }
            size_t from = 0;
            for( label ring = 0; ring < k; ++ring )
            {
                const size_t to = out.size();
                for( size_t i = from; i < to; ++i )
                    for( const auto& x : cf[out[i]] )
                        for( const label v : nf[x.first] )
                            for( const label g : pFaces[v] )
                                for( const label o : {nfOwn[g], nfBoundary[g] ? label(-1) : nfNei[g]} )
                                    if( o >= 0 && ringMark[o] != ringSearch ) { ringMark[o] = ringSearch; out.push_back(o); }
                from = to;
            }
            return out;
        };
        // a change at these cells: they and the cells sharing a point with
        // them carry its stamp
        std::vector<label>* nearChangePtr = nullptr;     // (set below, when looks are made ahead)
        auto markChanged = [&](const std::vector<label>& cells)
        {
            ++stamp;
            for( const label c : ringCells(cells, 1) ) changedStamp[uid[c]] = stamp;
            if( nearChangePtr && !nearChangePtr->empty() )
                for( const label c : ringCells(cells, 4) ) (*nearChangePtr)[c] = stamp;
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
        struct cand { rscore before, after; int kind; std::vector<label> cells; label pt; point to; label g = -1; poly loop; std::vector<comboOp> ops; bool big = false; bool cone = false; scalar vol = 0; scalar parts[2] = {0, 0}; };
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
            const label me = threadNo();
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
                const size_t firstMerge = cands.size();
                auto addMerge = [&](const std::vector<label>& S, const int kind = 0)
                {
                    cand c; c.kind = kind; c.cells = S; c.pt = -1; c.to = Zero;
                    if( !batchMerges ) c.after = evalMerge(S, c.before, &c.ops, &c.vol, c.parts);
                    cands.push_back(c);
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
                if( batchMerges )
                    scoreMergeCandidates(firstMerge, cands.size(), nThreads, [&](size_t i)
                    {
                        cand& c = cands[i];
                        c.after = evalMerge(c.cells, c.before, &c.ops, &c.vol, c.parts);
                    });
                lapKind(1);
                if( rs.moves )
                {
                    std::vector<label> pts;
                    for( const label c : I ) for( const auto& x : cf[c] ) for( const label v : nf[x.first] ) if( v < label(maxMove.size()) && maxMove[v] > 0 ) pts.push_back(v);
                    std::sort(pts.begin(), pts.end());
                    pts.erase(std::unique(pts.begin(), pts.end()), pts.end());
                    for( const label p : pts )
                    {
                        // the point's cells must not have been changed this round
                        bool free = true;
                        for( const label f : pFaces[p] )
                            if( touched[nfOwn[f]] || (!nfBoundary[f] && touched[nfNei[f]]) ) free = false;
                        if( !free ) continue;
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
                        const bool slide = slideNormal && mag((*slideNormal)[p]) > 0.5;
                        if( slide )
                        {
                            // boundary point on a flat patch: also along the
                            // plane's own axes
                            const vector& n = (*slideNormal)[p];
                            vector t1 = n ^ vector(1, 0, 0);
                            if( mag(t1) < 0.5 ) t1 = n ^ vector(0, 1, 0);
                            t1 /= mag(t1);
                            const vector t2 = n ^ t1;
                            for( const scalar sc : {-0.5, 0.5, -1.0, 1.0} ) { moves.push_back(sc*mm*t1); moves.push_back(sc*mm*t2); }
                        }
                        for( vector m : moves )
                        {
                            if( slide ) m -= ((*slideNormal)[p] & m)*(*slideNormal)[p];
                            // within maxMove of the starting position
                            const vector off = P[p] + m - P0[p];
                            if( mag(off) > mm ) m = P0[p] + off*(mm/mag(off)) - P[p];
                            if( mag(m) < 1e-6*mm ) continue;
                            cand c; c.kind = 1; c.pt = p; c.to = P[p] + m;
                            c.after = evalMove(p, c.to, c.before);
                            cands.push_back(c);
                        }
                    }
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
                    if( rs.smallCellsOnly ) continue;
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
                    x.after = evalAbsorb(c, fails ? rs.absorbInvalidFraction : rs.absorbFraction, x.before);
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
                            c.after = evalMerge(S, c.before, &c.ops);
                            if( c.after.pass() ) { cands.push_back(c); anyPass = true; break; }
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
                            c.after = evalMerge(S, c.before, &c.ops);
                            if( c.after.pass() ) { cands.push_back(c); break; }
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
                        const vector toCentre = CC[nfOwn[f]] - fC[f];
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
                        cand bestC; bool have = false;
                        if( apex.size() <= 24 )
                            for( const label B : apex )
                                for( const label X : next )
                                {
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
                        if( have && bestC.after.nInv == 0 )
                        {
                            // the cells behind the faces that are cut are read as well
                            coneEdit E;
                            if( coneFaces(f, c, bestC.pt, E) )
                                for( const auto& y : E.rest )
                                    if( !nfBoundary[y.first] ) bestC.cells.push_back(nfOwn[y.first] == c ? nfNei[y.first] : nfOwn[y.first]);
                            for( const label q : bestC.cells ) if( std::find(reach.begin(), reach.end(), q) == reach.end() ) reach.push_back(q);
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
                                    if( !best && x.kind == 5 && x.cone && x.after.nInv == 0 && better(x.after, x.before) ) best = &x;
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
                    for( const cand& x : cands ) if( x.kind == 5 && x.cone && substantialWallCell(x.cells[0]) ) bigCell = true;
                    if( bigCell )
                        for( const cand& x : cands )
                            if( !best && x.kind == 5 && x.cone && x.after.nInv == 0 && x.after.mx <= 1.25 && better(x.after, x.before) ) best = &x;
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
        // items found with a cell changed in this round: such a cell stays so to the round's end,
        // so the search for the next items to look at passes them by without reading them again
        // (with tens of thousands of items close together that search took most of the time)
        std::vector<char> outThisRound(bad.size(), 0);
        for( size_t badI = 0; badI < bad.size(); ++badI )
        {
            const std::pair<scalar, label>& b = bad[badI];
            const std::vector<label> I = cellsOf(b);
            bool skip = false;
            for( const label c : I ) if( touched[c] ) skip = true;
            if( skip ) continue;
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

            decision here;
            decision* D = &here;
            auto stillGood = [&](const size_t i) -> bool
            {
                if( !lookedAhead[i] ) return false;
                for( const label c : ahead[i].reach ) if( nearChange[c] > ahead[i].made ) return false;
                return true;
            };
            if( lookedAhead.empty() ) decide(b, I, before, here);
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
                        if( skipJ ) { outThisRound[j] = 1; continue; }
                        scalar bj = 0;
                        if( rs.smallCellsOnly ) { for( const label c : J ) bj = max(bj, min(tooSmall(c), 0.5*INVALID)); }
                        else for( const label c : J ) bj = max(bj, cellScore(c));
                        if( bj <= 1 || (!checkQuiet && isQuiet(keyOf(bad[j]))) ) continue;
                        batch.push_back(j);
                        beforeOf.push_back(bj);
                    }
                    const label n = batch.size();
                    # ifdef USE_OMP
                    # pragma omp parallel for num_threads(nThreads) schedule(dynamic, 1) if( n > 1 )
                    # endif
                    for( label k = 0; k < n; ++k )
                    {
                        const label j = batch[k];
                        ahead[j] = decision();
                        decide(bad[j], cellsOf(bad[j]), beforeOf[k], ahead[j]);
                        ahead[j].made = stamp;
                        ahead[j].again = k > 0;
                        lookedAhead[j] = 1;
                    }
                    nAgain += n;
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
                if( !droppedOne )
                {
                    // nothing to do for it: remembered with the cells it read
                    quietItem q;
                    q.stamp = stamp;
                    bool settled = !changedBefore;
                    for( const label c : ringCells(reach, 3) )
                    {
                        q.read.push_back(uid[c]);
                        if( changedStamp[uid[c]] > roundStamp ) settled = false;
                    }
                    q.report = report;
                    if( settled ) quiet[quietKey] = std::move(q);
                }
                else if( wasQuiet ) ++nQuietWrong;
                continue;
            }
            if( wasQuiet ) ++nQuietWrong;       // (CFMESH_REPAIR_CHECK_QUIET: it would have been passed over)
            if( best->kind == 0 || best->kind == 4 )
            {
                markChanged(best->cells);
                for( const label c : best->cells ) { into[c] = best->cells[0]; touch(c); }
                for( const comboOp& op : best->ops )
                {
                    nf[op.keep] = op.loop;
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
                nf[f] = best->loop;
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
            const label f = op.face, c = nfOwn[f];
            coneEdit E;
            if( !coneFaces(f, c, op.apex, E) ) continue;      // (cannot be: the cells were kept for this change)
            rebuild = true;
            const label cNew = nCells++;
            uid.push_back(nextUid++); changedStamp.push_back(stamp);
            into.push_back(op.into); dropCell.push_back(0);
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
            nfOwn[f] = cNew;
        }
        // combined faces: drop the absorbed ones
        if( std::find(faceDead.begin(), faceDead.end(), 1) != faceDead.end() )
        {
            rebuild = true;
            label k = 0;
            for( label f = 0; f < label(nf.size()); ++f )
            {
                if( faceDead[f] ) continue;
                if( k != f )
                {
                    nf[k].swap(nf[f]); nfOwn[k] = nfOwn[f]; nfNei[k] = nfNei[f]; nfBoundary[k] = nfBoundary[f];
                    if( nfPatch ) (*nfPatch)[k] = (*nfPatch)[f];
                    if( faceTag ) (*faceTag)[k] = (*faceTag)[f];
                }
                ++k;
            }
            nf.resize(k); nfOwn.resize(k); nfNei.resize(k); nfBoundary.resize(k);
            if( nfPatch ) nfPatch->resize(k);
            if( faceTag ) faceTag->resize(k);
        }
        // apply merges and removals
        bool topo = false;
        for( label c = 0; c < nCells; ++c ) if( into[c] != c || dropCell[c] ) topo = true;
        if( topo )
        {
            rebuild = true;
            std::vector<label> newId(nCells, -1);
            label n = 0;
            for( label c = 0; c < nCells; ++c ) if( into[c] == c && !dropCell[c] ) newId[c] = n++;
            for( label c = 0; c < nCells; ++c ) if( into[c] != c ) newId[c] = newId[into[c]];
            if( cellTag )
                for( label c = 0; c < nCells; ++c ) if( into[c] != c || dropCell[c] ) (*cellTag)[c] = -1;
            for( label c = 0; c < nCells; ++c ) if( into[c] != c || dropCell[c] ) uid[c] = -1;
            st.isolated += remapCells(nf, nfOwn, nfNei, nfBoundary, nCells, newId, n, nfPatch, nfPatch ? &cellPatch : nullptr, cellRef, faceTag, cellTag, &uid);
        }
        lap(tApply);
    }
    scalar tKind[6] = {0, 0, 0, 0, 0, 0}; label nKind[6] = {0, 0, 0, 0, 0, 0};
    for( label t = 0; t < nThreads; ++t ) for( int k = 0; k < 6; ++k ) { tKind[k] += tKindT[t][k]; nKind[k] += nKindT[t][k]; }
    if( tLists + tGeometry + tScores + tChanges + tApply > 5 )
        Info<< "Repair: time over " << st.rounds << " rounds on " << nCells << " cells: lists of faces per cell and point "
            << tLists << " s, geometry " << tGeometry << " s, scores " << tScores << " s, choosing changes " << tChanges
            << " s, applying them " << tApply << " s; " << nLooks << " looks at faces and cells above the targets, "
            << nPassedOver << " passed over because nothing near them had changed, " << nAhead
            << " taken from the looks made ahead on " << nThreads << " threads, " << nAgain
            << " looks made again in batches after a change nearby; time by kind of change tried (candidates): combine "
            << tKind[0] << " (" << nKind[0] << "), merges " << tKind[1] << " (" << nKind[1] << "), moves " << tKind[2] << " (" << nKind[2]
            << "), absorb " << tKind[3] << " (" << nKind[3] << "), chain merges " << tKind[4] << " (" << nKind[4] << "), pyramid split "
            << tKind[5] << " (" << nKind[5] << ")" << endl;
    if( checkQuiet )
        Info<< "Repair: CHECK_QUIET: " << nQuietWrong << " items that would have been passed over had a change found for them" << endl;
    if( checkAhead )
        Info<< "Repair: CHECK_AHEAD: " << nAheadWrong << " of " << nAhead << " looks made ahead differ from a look made in their turn" << endl;

    if( nCones )
        Info<< "Repair: " << nCones << " wall faces that stood on the wrong side of their cell (cells that wrap round a sharp"
            << " edge of the surface) were handed, with the piece of cell in front of them, to the neighbouring cell on their side" << endl;
    for( const std::string& u : unresolved ) Info<< "Repair: unresolved " << u.c_str() << endl;
    if( mode == 1 ) return;

    // what is left
    {
        const label nF = nf.size();
        cf.assign(nCells, {});
        for( label f = 0; f < nF; ++f )
        {
            cf[nfOwn[f]].push_back({f, true});
            if( !nfBoundary[f] ) cf[nfNei[f]].push_back({f, false});
        }
        fA.resize(nF); fC.resize(nF);
        for( label f = 0; f < nF; ++f ) polyGeometry(nf[f], P, fA[f], fC[f]);
        CC.resize(nCells); VV.resize(nCells);
        // last check: a cell of fewer than four faces is illegal for
        // checkMesh whatever its shape. No repair step should leave one;
        // if one does, say so and where.
        label nFewFaces = 0;
        std::vector<point> fewFacesAt;
        for( label c = 0; c < nCells; ++c )
        {
            cellGeom(cf[c], CC[c], VV[c]);
            const scalar a = cellAspect(cf[c], VV[c]);
            st.maxAspect = max(st.maxAspect, a);
            if( a > 1000 ) { ++st.badAspect; ++st.failCheckMesh; }
            if( cf[c].size() > 0 && cf[c].size() < 4 )
            {
                ++nFewFaces; ++st.failCheckMesh;
                if( fewFacesAt.size() < 10 ) fewFacesAt.push_back(CC[c]);
            }
        }
        // small cells left: under a tenth of the largest neighbour (what an
        // explicit solver's time step feels), and under the asked fraction
        {
            label nTenth = 0, nAsked = 0, nTiny = 0;
            scalar worst = GREAT;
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
            for( label c = 0; c < nCells; ++c )
            {
                vector sum = Zero; scalar sumMag = 0;
                for( const auto& x : cf[c] )
                {
                    sum += x.second ? fA[x.first] : vector(-fA[x.first]);
                    sumMag += mag(fA[x.first]);
                }
                if( sumMag > VSMALL && mag(sum) > 1e-6*sumMag )
                {
                    ++nOpen; ++st.failCheckMesh;
                    if( openAt.size() < 10 ) openAt.push_back(CC[c]);
                }
            }
            if( nOpen )
            {
                Info<< "Cut cells: WARNING: " << nOpen << " open cells after the repair"
                    << " (checkMesh: open cells; the mesh is not usable). At:";
                for( const point& x : openAt ) Info<< ' ' << x;
                Info<< endl;
            }
        }
        for( label f = 0; f < nF; ++f )
        {
            scalar skew = 0, angle = 0;
            if( nfBoundary[f] )
            {
                const scalar s = boundaryScore(f, fA[f], CC[nfOwn[f]], &skew);
                if( s >= INVALID ) { ++st.badPyr; ++st.failCheckMesh; continue; }
                st.maxSkew = max(st.maxSkew, skew);
                if( s > 1 ) ++st.badWall;
                if( skew > 4 ) ++st.failCheckMesh;
            }
            else
            {
                const scalar s = internalScore(f, fA[f], CC[nfOwn[f]], CC[nfNei[f]], &skew, &angle);
                if( s >= INVALID ) { ++st.badInternal; ++st.badPyr; ++st.failCheckMesh; continue; }
                st.maxSkew = max(st.maxSkew, skew);
                st.maxOrtho = max(st.maxOrtho, angle);
                if( s > 1 ) ++st.badInternal;
                if( skew > rs.maxSkew ) ++st.badSkew;
                if( angle > rs.maxNonOrtho ) ++st.badOrtho;
                if( skew > 4 || angle >= 90 ) ++st.failCheckMesh;
            }
        }
    }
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
//  any more: the part is taken larger once, and failing that the whole mesh
//  is repaired as before. CFMESH_REPAIR_WHOLE in the environment switches
//  this off.
void repairCutMeshLocal
(
    std::vector<point>& P,
    std::vector<poly>& nf, std::vector<label>& nfOwn, std::vector<label>& nfNei,
    std::vector<char>& nfBoundary, label& nCells,
    const std::vector<scalar>& maxMove,
    const cutCellMesher::repairSettings& rs,
    repairStats& st,
    std::vector<label>* nfPatch = nullptr,
    const std::vector<vector>* slideNormal = nullptr,
    const std::vector<char>* wallPatch = nullptr,
    std::vector<scalar>* cellRef = nullptr
)
{
    auto whole = [&]()
    {
        repairCutMesh(P, nf, nfOwn, nfNei, nfBoundary, nCells, maxMove, rs, st, nfPatch, slideNormal, wallPatch, cellRef);
    };
    const label nC0 = nCells;
    const label nF0 = nf.size();
    const label nP0 = P.size();
    if( nC0 < 100000 || getenv("CFMESH_REPAIR_WHOLE") ) { whole(); return; }

    // the cells of what is above the targets; if there is nothing, that
    // call has done all there is to do, the closing statistics included
    std::vector<label> seed;
    {
        repairStats probe;
        repairCutMesh(P, nf, nfOwn, nfNei, nfBoundary, nCells, maxMove, rs, probe, nfPatch, slideNormal, wallPatch, cellRef,
                      nullptr, nullptr, nullptr, &seed);
        if( seed.empty() ) { st = probe; return; }
    }
    if( label(seed.size()) > nC0/20 ) { whole(); return; }

    for( label attempt = 0; attempt < 2; ++attempt )
    {
        scopeTimer attemptTimer_(attempt == 0 ? "cut-cell repair: on a part of the mesh" : "cut-cell repair: on a larger part");
        // cells that may change: rings 0 .. R (0: the cells above the
        // targets); ring R + 1 is there as neighbours only
        const label R = attempt == 0 ? 5 : 12;
        std::vector<label> ring(nC0, -1);
        for( const label c : seed ) ring[c] = 0;
        for( label k = 1; k <= R + 1; ++k )
        {
            std::vector<label> add;
            for( label f = 0; f < nF0; ++f )
            {
                if( nfBoundary[f] ) continue;
                const label a = nfOwn[f], b = nfNei[f];
                if( ring[a] == k - 1 && ring[b] < 0 ) add.push_back(b);
                else if( ring[b] == k - 1 && ring[a] < 0 ) add.push_back(a);
            }
            for( const label c : add ) if( ring[c] < 0 ) ring[c] = k;
        }
        std::vector<label> subCell, subId(nC0, -1);
        for( label c = 0; c < nC0; ++c ) if( ring[c] >= 0 ) { subId[c] = subCell.size(); subCell.push_back(c); }
        const label nS = subCell.size();
        if( nS > nC0/3 ) break;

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
        std::vector<vector> slideS(slideNormal ? nSP : 0, vector::zero);
        for( label i = 0; i < nSP; ++i )
        {
            const label v = subPoint[i];
            Ps[i] = P[v];
            if( v < label(maxMove.size()) ) maxMoveS[i] = maxMove[v];
            if( slideNormal && v < label(slideNormal->size()) ) slideS[i] = (*slideNormal)[v];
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
        for( label k = 0; k < nS; ++k ) frozen[k] = ring[subCell[k]] == R + 1;

        label nSub = nS;
        repairStats stS;
        repairCutMesh(Ps, sf, sOwn, sNei, sBnd, nSub, maxMoveS, rs, stS, nfPatch ? &sPatch : nullptr,
                      slideNormal ? &slideS : nullptr, wallPatch, cellRef ? &refS : nullptr,
                      &sTag, &cTag, &frozen, nullptr, 1);

        // nothing may have changed in the outer two rings and the
        // neighbours' ring: every such cell still there, with its faces as
        // they were and its points where they were
        std::vector<label> nowCell(nS, -1);
        for( label k = 0; k < nSub; ++k ) if( cTag[k] >= 0 ) nowCell[cTag[k]] = k;
        auto guard = [&](const label s) { return s >= 0 && ring[subCell[s]] >= R - 1; };
        bool ok = true;
        for( label k = 0; k < nS && ok; ++k ) if( guard(k) && nowCell[k] < 0 ) ok = false;
        std::vector<label> nowFace(nF0, -1);
        for( size_t k = 0; k < sf.size(); ++k ) if( sTag[k] >= 0 ) nowFace[sTag[k]] = k;
        std::vector<char> guardPoint(nSP, 0);
        for( size_t j = 0; j < sf0.size() && ok; ++j )
        {
            if( !guard(sOwn0[j]) && !guard(sNei0[j]) ) continue;
            for( const label v : sf0[j] ) guardPoint[v] = 1;
            if( sTag0[j] < 0 ) continue;                 // a stand-in
            const label k = nowFace[sTag0[j]];
            if( k < 0 || sf[k] != sf0[j] || cTag[sOwn[k]] != sOwn0[j]
             || (sNei0[j] < 0) != (sNei[k] < 0) || (sNei0[j] >= 0 && cTag[sNei[k]] != sNei0[j]) ) ok = false;
        }
        for( size_t k = 0; k < sf.size() && ok; ++k )
            if( sTag[k] == -1 && (guard(cTag[sOwn[k]]) || (sNei[k] >= 0 && guard(cTag[sNei[k]]))) ) ok = false;
        for( label i = 0; i < nSP && ok; ++i ) if( guardPoint[i] && Ps[i] != Ps0[i] ) ok = false;
        if( !ok )
        {
            Info<< "Repair: a change reached the edge of the part taken out (" << nS << " of " << nC0
                << " cells, " << R << " rings); " << (attempt == 0 ? "taking a larger part" : "repairing the whole mesh") << endl;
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
        // faces: the others as they were, the part's as they are now, new ones at the end
        std::vector<poly> nf2; std::vector<label> o2, n2, p2; std::vector<char> b2;
        nf2.reserve(nF0); o2.reserve(nF0); n2.reserve(nF0); b2.reserve(nF0);
        auto putSub = [&](const size_t k)
        {
            poly q(sf[k].size());
            for( size_t i = 0; i < q.size(); ++i ) q[i] = gp[sf[k][i]];
            nf2.push_back(q);
            o2.push_back(gid[sOwn[k]]);
            n2.push_back(sBnd[k] ? label(-1) : gid[sNei[k]]);
            b2.push_back(sBnd[k]);
            if( nfPatch ) p2.push_back(sPatch[k]);
        };
        for( label f = 0; f < nF0; ++f )
        {
            if( inSub[f] == 1 )
            {
                if( nowFace[f] >= 0 ) putSub(nowFace[f]);
                continue;
            }
            nf2.push_back(std::move(nf[f]));
            o2.push_back(newId[nfOwn[f]]);
            n2.push_back(nfBoundary[f] ? label(-1) : newId[nfNei[f]]);
            b2.push_back(nfBoundary[f]);
            if( nfPatch ) p2.push_back((*nfPatch)[f]);
        }
        for( size_t k = 0; k < sf.size(); ++k ) if( sTag[k] == -1 ) putSub(k);
        nf.swap(nf2); nfOwn.swap(o2); nfNei.swap(n2); nfBoundary.swap(b2);
        if( nfPatch ) nfPatch->swap(p2);
        nCells = n;

        Info<< "Repair: done on " << nS << " of " << nC0 << " cells, round " << label(seed.size())
            << " cells of faces and cells above the targets" << endl;
        // what was done, and the closing statistics of the whole mesh
        st = stS;
        repairCutMesh(P, nf, nfOwn, nfNei, nfBoundary, nCells, maxMove, rs, st, nfPatch, slideNormal, wallPatch, cellRef,
                      nullptr, nullptr, nullptr, nullptr, 2);
        return;
    }
    whole();
}
