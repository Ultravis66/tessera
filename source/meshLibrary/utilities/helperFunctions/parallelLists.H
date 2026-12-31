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
\*---------------------------------------------------------------------------*/

/*---------------------------------------------------------------------------*\
    parallelLists

    The list work round the large loops, on every thread: filling and copying
    lists of the whole mesh, numbering what stays, gathering what each item
    adds, and the lists of lists (the faces of each cell) in one piece of
    memory. One element after the other, these steps between the loops kept
    the other threads waiting, the longer the more threads there are.

    Every function gives what the same loop on one thread gives, for any
    number of threads. None keeps a list as long as the mesh for each thread.
    Inside a parallel region, and for short lists, they run on one thread.
\*---------------------------------------------------------------------------*/

#ifndef parallelLists_H
#define parallelLists_H

#include "label.H"
#include "threadBudget.H"

#include <algorithm>
#include <cstring>
#include <chrono>
#include <memory>
#include <mutex>
#include <queue>
#include <thread>
#include <type_traits>
#include <unordered_map>
#include <utility>
#include <vector>

namespace Foam
{

//- memory that is not written when a list is made or grown: the threads that fill the list
//  touch it first (std::vector writes zeros on one thread, and the loop after it writes again).
//  Only for lists that are filled before they are read.
template<class T>
struct unwritten : public std::allocator<T>
{
    template<class U> struct rebind { typedef unwritten<U> other; };

    unwritten() = default;
    template<class U> unwritten(const unwritten<U>&) {}

    template<class U> void construct(U* p) { ::new(static_cast<void*>(p)) U; }
    template<class U, class... A> void construct(U* p, A&&... a)
    {
        ::new(static_cast<void*>(p)) U(std::forward<A>(a)...);
    }
};

template<class T> using rawList = std::vector<T, unwritten<T>>;

//- the threads worth waking for a loop over n items: one inside a parallel region, or for few
inline int listThreads(const size_t n)
{
    # ifdef USE_OMP
    if( n >= 50000 && !omp_in_parallel() ) return threadBudget::requested();
    # endif
    return 1;
}

//- The lists in a list given back to the memory, on every thread (the faces of a mesh of a million cells, one after the
//- other: 0.2 s whenever a mesh or a copy of one goes). The list keeps its length
template<class List>
inline void freeInnerLists(List& list, const size_t n)
{
    if( listThreads(n) < 2 ) return;
    # ifdef USE_OMP
    # pragma omp parallel for num_threads(threadBudget::requested()) schedule(static)
    # endif
    for( size_t i = 0; i < n; ++i )
    {
        typename std::remove_reference<decltype(list[i])>::type none;
        std::swap(list[i], none);
    }
}

//- of a faceList or a cellList
template<class List>
inline void forgetInnerLists(List& all)
{
    freeInnerLists(all, size_t(all.size()));
}

//- Room for n items in v. A new piece of memory costs its first writing: the system hands it out page
//  by page, 4 kB at a time. Here every thread writes to some of the pages, so that a list which must
//  then be made by one thread (a std::vector writes its new items) does not wait for them all.
template<class List>
void makeRoom(List& v, const size_t n)
{
    if( n <= v.capacity() ) return;
    v.reserve(n);
    const size_t page = 4096, used = v.size()*sizeof(typename List::value_type), all = n*sizeof(typename List::value_type);
    const int nThr = listThreads(n);
    if( nThr < 2 ) return;
    volatile char* const at = reinterpret_cast<volatile char*>(v.data());
    # ifdef USE_OMP
    # pragma omp parallel for num_threads(nThr) schedule(static)
    # endif
    for( size_t i = (used + page - 1)/page; i < all/page; ++i ) at[i*page] = 0;
}

//- v: n times this value
template<class List, class T>
void fillList(List& v, const size_t n, const T& value)
{
    const int nThr = listThreads(n);
    if( nThr < 2 ) { v.assign(n, value); return; }
    // (what it held is not carried over to a larger piece of memory)
    if( v.capacity() < n ) List().swap(v);
    v.resize(n);
    # ifdef USE_OMP
    # pragma omp parallel for num_threads(nThr) schedule(static)
    # endif
    for( size_t i = 0; i < n; ++i ) v[i] = value;
}

//- v: 0, 1, 2 ... n - 1
template<class List>
void countList(List& v, const size_t n)
{
    v.resize(n);
    # ifdef USE_OMP
    # pragma omp parallel for num_threads(listThreads(n)) schedule(static)
    # endif
    for( size_t i = 0; i < n; ++i ) v[i] = i;
}

//- to: a copy of from
template<class List, class From>
void copyList(List& to, const From& from)
{
    const size_t n = from.size();
    if( to.capacity() < n ) List().swap(to);
    to.resize(n);
    # ifdef USE_OMP
    # pragma omp parallel for num_threads(listThreads(n)) schedule(static)
    # endif
    for( size_t i = 0; i < n; ++i ) to[i] = from[i];
}

//- a list of lists, emptied: every list handed back by the thread that made it, where a loop over all
//  of them in equal shares filled them
template<class T>
void dropLists(std::vector<std::vector<T>>& v)
{
    const size_t n = v.size();
    const int nThr = listThreads(n);
    # ifdef USE_OMP
    # pragma omp parallel for num_threads(nThr) schedule(static) if( nThr > 1 )
    # endif
    for( size_t i = 0; i < n; ++i ) std::vector<T>().swap(v[i]);
    std::vector<std::vector<T>>().swap(v);
}

//- n items that are more than numbers (faces, cells), made and destroyed on the threads that work with
//  them. (A faceList is written once by one thread when it is made, and looked through by one when it goes.)
template<class T>
class itemsOnThreads
{
    const label n_;
    T* const v_;

public:

    explicit itemsOnThreads(const label n)
    :
        n_(n),
        v_(static_cast<T*>(::operator new(n*sizeof(T))))
    {
        # ifdef USE_OMP
        # pragma omp parallel for num_threads(listThreads(n)) schedule(static)
        # endif
        for( label i = 0; i < n; ++i ) ::new(static_cast<void*>(v_ + i)) T;
    }

    ~itemsOnThreads()
    {
        # ifdef USE_OMP
        # pragma omp parallel for num_threads(listThreads(n_)) schedule(static)
        # endif
        for( label i = 0; i < n_; ++i ) v_[i].~T();
        ::operator delete(v_);
    }

    itemsOnThreads(const itemsOnThreads&) = delete;
    void operator=(const itemsOnThreads&) = delete;

    label size() const { return n_; }
    T& operator[](const label i) { return v_[i]; }
    const T& operator[](const label i) const { return v_[i]; }
};

//- numbers 0, 1, 2 ... in number for the items with keep(i), in their order, and -1 for the
//  others; returns how many are kept
template<class List, class Keep>
label numberInOrder(List& number, const label n, const Keep& keep)
{
    number.resize(n);
    const int nThr = listThreads(n);
    if( nThr < 2 )
    {
        label k = 0;
        for( label i = 0; i < n; ++i ) number[i] = keep(i) ? k++ : label(-1);
        return k;
    }
    const label nBlocks = 4*nThr;
    std::vector<label> first(nBlocks + 1, 0);
    const auto at = [&](const label b) { return label((long long)(n)*b/nBlocks); };
    # ifdef USE_OMP
    # pragma omp parallel num_threads(nThr)
    # endif
    {
        # ifdef USE_OMP
        # pragma omp for schedule(static)
        # endif
        for( label b = 0; b < nBlocks; ++b )
        {
            label k = 0;
            for( label i = at(b); i < at(b + 1); ++i ) if( keep(i) ) ++k;
            first[b + 1] = k;
        }
        # ifdef USE_OMP
        # pragma omp single
        # endif
        for( label b = 0; b < nBlocks; ++b ) first[b + 1] += first[b];
        # ifdef USE_OMP
        # pragma omp for schedule(static)
        # endif
        for( label b = 0; b < nBlocks; ++b )
        {
            label k = first[b];
            for( label i = at(b); i < at(b + 1); ++i ) number[i] = keep(i) ? k++ : label(-1);
        }
    }
    return first[nBlocks];
}

//- each of the n values from v[from] on: the sum of these values up to it; returns the sum of all
template<class List>
size_t runningSums(List& v, const label from, const label n)
{
    typedef typename List::value_type T;
    const int nThr = listThreads(n);
    if( nThr < 2 )
    {
        size_t s = 0;
        for( label i = from; i < from + n; ++i ) { s += v[i]; v[i] = T(s); }
        return s;
    }
    const label nBlocks = 4*nThr;
    std::vector<size_t> before(nBlocks + 1, 0);
    const auto at = [&](const label b) { return from + label((long long)(n)*b/nBlocks); };
    # ifdef USE_OMP
    # pragma omp parallel num_threads(nThr)
    # endif
    {
        # ifdef USE_OMP
        # pragma omp for schedule(static)
        # endif
        for( label b = 0; b < nBlocks; ++b )
        {
            size_t s = 0;
            for( label i = at(b); i < at(b + 1); ++i ) s += v[i];
            before[b + 1] = s;
        }
        # ifdef USE_OMP
        # pragma omp single
        # endif
        for( label b = 0; b < nBlocks; ++b ) before[b + 1] += before[b];
        # ifdef USE_OMP
        # pragma omp for schedule(static)
        # endif
        for( label b = 0; b < nBlocks; ++b )
        {
            size_t s = before[b];
            for( label i = at(b); i < at(b + 1); ++i ) { s += v[i]; v[i] = T(s); }
        }
    }
    return before[nBlocks];
}

//- the lists of the blocks, one after the other, at the end of out (the blocks' lists are emptied)
template<class T, class List>
void joinLists(std::vector<std::vector<T>>& blocks, List& out)
{
    const label nBlocks = blocks.size();
    std::vector<size_t> at(nBlocks + 1, out.size());
    for( label b = 0; b < nBlocks; ++b ) at[b + 1] = at[b] + blocks[b].size();
    out.resize(at[nBlocks]);
    # ifdef USE_OMP
    # pragma omp parallel for num_threads(listThreads(at[nBlocks] - at[0])) schedule(dynamic, 1)
    # endif
    for( label b = 0; b < nBlocks; ++b )
    {
        std::move(blocks[b].begin(), blocks[b].end(), out.begin() + at[b]);
        std::vector<T>().swap(blocks[b]);
    }
}

//- what the items add to a list, in the order of the items: add(i, list) for each
//  (the items in blocks, a list for each block, joined in the order of the blocks)
template<class T, class List, class Add>
void gatherInOrder(const label n, List& out, const Add& add)
{
    const int nThr = listThreads(n);
    if( nThr < 2 )
    {
        std::vector<T> mine;
        for( label i = 0; i < n; ++i ) add(i, mine);
        out.insert(out.end(), mine.begin(), mine.end());
        return;
    }
    const label nBlocks = 8*nThr;
    std::vector<std::vector<T>> of(nBlocks);
    # ifdef USE_OMP
    # pragma omp parallel for num_threads(nThr) schedule(dynamic, 1)
    # endif
    for( label b = 0; b < nBlocks; ++b )
    {
        std::vector<T> mine;
        const label end = label((long long)(n)*(b + 1)/nBlocks);
        for( label i = label((long long)(n)*b/nBlocks); i < end; ++i ) add(i, mine);
        of[b].swap(mine);
    }
    joinLists(of, out);
}

//- The items that others lead to, each once: lead(i, met) calls met(j) for the items j that i leads to. For what must
//  be made again after a few points moved: a list of what they touch, where a mark for every item of the mesh was
//  cleared, set by one thread and looked through each time. The order of the list depends on the threads: only for
//  items that are worked on each for itself.
class metOnce
{
    std::vector<label> in_;     // for each item: the last pass that met it
    label pass_ = 0;

public:

    template<class Lead>
    void operator()(const label n, const label size, std::vector<label>& out, const Lead& lead)
    {
        if( label(in_.size()) != size ) { fillList(in_, size, label(0)); pass_ = 0; }
        ++pass_;
        out.clear();
        # ifdef USE_OMP
        const int nThr = n < 2000 || omp_in_parallel() ? 1 : threadBudget::requested();
        # else
        const int nThr = 1;
        # endif
        if( nThr < 2 )
        {
            const auto met = [&](const label j) { if( in_[j] != pass_ ) { in_[j] = pass_; out.push_back(j); } };
            for( label i = 0; i < n; ++i ) lead(i, met);
            return;
        }
        std::vector<std::vector<label>> of(nThr);
        # ifdef USE_OMP
        # pragma omp parallel num_threads(nThr)
        # endif
        {
            std::vector<label> mine;
            const auto met = [&](const label j)
            {
                if( __atomic_load_n(&in_[j], __ATOMIC_RELAXED) == pass_ ) return;
                if( __atomic_exchange_n(&in_[j], pass_, __ATOMIC_RELAXED) != pass_ ) mine.push_back(j);
            };
            # ifdef USE_OMP
            # pragma omp for schedule(static)
            # endif
            for( label i = 0; i < n; ++i ) lead(i, met);
            # ifdef USE_OMP
            of[omp_get_thread_num()].swap(mine);
            # else
            of[0].swap(mine);
            # endif
        }
        joinLists(of, out);
    }
};

//- each(i) for a list of items worked on each for itself: all threads or, for a few, one
template<class Each>
void eachItem(const std::vector<label>& items, const Each& each, const label few = 2000)
{
    const label n = items.size();
    # ifdef USE_OMP
    const int nThr = n < few || omp_in_parallel() ? 1 : threadBudget::requested();
    # pragma omp parallel for num_threads(nThr) if( nThr > 1 ) schedule(static)
    # endif
    for( label i = 0; i < n; ++i ) each(items[i]);
}

//- What n items add up to by group: add(i, sums) puts item i into the sums of its groups, join(a, b) adds the sum b
//  to a. The items in blocks, as many as n and nGroups ask for, not the threads, and the blocks' sums joined in their
//  order: the last digit of a sum is the same at any number of threads. (Under 40 000 items: one block, a plain loop.)
template<class S, class Add, class Join>
void sumByGroup(const label n, const label nGroups, std::vector<S>& sums, const S& zero, const Add& add, const Join& join)
{
    const label nBlocks = std::max(label(1), std::min(label(256), label(n/std::max(label(20000), 4*nGroups))));
    if( nBlocks < 2 )
    {
        sums.assign(nGroups, zero);
        for( label i = 0; i < n; ++i ) add(i, sums);
        return;
    }
    std::vector<std::vector<S>> of(nBlocks);
    # ifdef USE_OMP
    # pragma omp parallel for num_threads(listThreads(n)) schedule(dynamic, 1)
    # endif
    for( label b = 0; b < nBlocks; ++b )
    {
        std::vector<S> mine(nGroups, zero);
        const label end = label((long long)(n)*(b + 1)/nBlocks);
        for( label i = label((long long)(n)*b/nBlocks); i < end; ++i ) add(i, mine);
        of[b].swap(mine);
    }
    sums.swap(of[0]);
    for( label b = 1; b < nBlocks; ++b ) for( label g = 0; g < nGroups; ++g ) join(sums[g], of[b][g]);
}

//- the items of each group, in their order; groupOf(i) is -1 for an item in none
template<class GroupOf>
void listByGroup(const label n, const label nGroups, std::vector<std::vector<label>>& lists, const GroupOf& groupOf)
{
    lists.assign(nGroups, std::vector<label>());
    const int nThr = listThreads(n);
    const label nBlocks = std::min(label(4*nThr), label(n/std::max(label(20000), 4*nGroups)));
    if( nThr < 2 || nBlocks < 2 )
    {
        for( label i = 0; i < n; ++i ) { const label g = groupOf(i); if( g >= 0 ) lists[g].push_back(i); }
        return;
    }
    const auto at = [&](const label b) { return label((long long)(n)*b/nBlocks); };
    std::vector<std::vector<label>> next(nBlocks);
    # ifdef USE_OMP
    # pragma omp parallel num_threads(nThr)
    # endif
    {
        # ifdef USE_OMP
        # pragma omp for schedule(dynamic, 1)
        # endif
        for( label b = 0; b < nBlocks; ++b )
        {
            next[b].assign(nGroups, 0);
            for( label i = at(b); i < at(b + 1); ++i ) { const label g = groupOf(i); if( g >= 0 ) ++next[b][g]; }
        }
        # ifdef USE_OMP
        # pragma omp for schedule(dynamic, 1)
        # endif
        for( label g = 0; g < nGroups; ++g )
        {
            label k = 0;
            for( label b = 0; b < nBlocks; ++b ) { const label here = next[b][g]; next[b][g] = k; k += here; }
            lists[g].resize(k);
        }
        # ifdef USE_OMP
        # pragma omp for schedule(dynamic, 1)
        # endif
        for( label b = 0; b < nBlocks; ++b )
            for( label i = at(b); i < at(b + 1); ++i ) { const label g = groupOf(i); if( g >= 0 ) lists[g][next[b][g]++] = i; }
    }
}

//- the values of the items that stay, at their new labels (number, n of them; -1: gone)
template<class List, class Number, class T>
void keepNumbered(List& v, const Number& number, const label n, const T& none)
{
    List to;
    fillList(to, n, none);
    const label nOld = std::min(v.size(), number.size());
    # ifdef USE_OMP
    # pragma omp parallel for num_threads(listThreads(nOld)) schedule(static)
    # endif
    for( label i = 0; i < nOld; ++i ) if( number[i] >= 0 ) to[number[i]] = v[i];
    v.swap(to);
}

//- Items joined into sets, by any number of threads at once. The root of a set is its lowest item,
//  whatever the order in which they were joined.
class joinedSets
{
    // (an item's entry: a lower item of its set, or itself: the root. Only a root is ever put under
    // another item, by compare-and-swap; an entry moved up to a later item of the way stays right)
    rawList<label> up_;

public:

    explicit joinedSets(const label n) { countList(up_, n); }

    label root(label x)
    {
        for( ;; )
        {
            const label p = __atomic_load_n(&up_[x], __ATOMIC_RELAXED);
            if( p == x ) return x;
            const label q = __atomic_load_n(&up_[p], __ATOMIC_RELAXED);
            if( q == p ) return p;
            __atomic_store_n(&up_[x], q, __ATOMIC_RELAXED);
            x = q;
        }
    }

    void join(label a, label b)
    {
        for( ;; )
        {
            a = root(a); b = root(b);
            if( a == b ) return;
            if( a < b ) std::swap(a, b);
            label was = a;
            if( __atomic_compare_exchange_n(&up_[a], &was, b, false, __ATOMIC_RELAXED, __ATOMIC_RELAXED) ) return;
        }
    }

    //- the root of every item
    const rawList<label>& roots()
    {
        const label n = up_.size();
        # ifdef USE_OMP
        # pragma omp parallel for num_threads(listThreads(n)) schedule(static)
        # endif
        for( label x = 0; x < n; ++x )
        {
            // (not by root(), which also moves up the entries it passes: one that another thread had just given
            // its root was put back under an item on the way to it: in 3 of 900 rounds of tests/regression/joined_sets.C,
            // and once on a turbine, where a triangle was in no patch and the mesher ended with a
            // segmentation fault. Here each entry is written once, by its own turn)
            label r = x;
            for( label p; (p = __atomic_load_n(&up_[r], __ATOMIC_RELAXED)) != r; ) r = p;
            __atomic_store_n(&up_[x], r, __ATOMIC_RELAXED);
        }
        return up_;
    }

    //- how many items each set has, at its root (0 at the others)
    //  (roots() comes first. Added a run of items at a time: most lie in one set, and every
    //  thread adding each of its items to one number would wait for the others)
    rawList<label> sizes() const
    {
        const label n = up_.size();
        rawList<label> size;
        fillList(size, n, label(0));
        # ifdef USE_OMP
        # pragma omp parallel num_threads(listThreads(n))
        # endif
        {
            label at = -1, k = 0;
            # ifdef USE_OMP
            # pragma omp for schedule(static) nowait
            # endif
            for( label x = 0; x < n; ++x )
            {
                if( up_[x] != at )
                {
                    if( k ) __atomic_fetch_add(&size[at], k, __ATOMIC_RELAXED);
                    at = up_[x];
                    k = 0;
                }
                ++k;
            }
            if( k ) __atomic_fetch_add(&size[at], k, __ATOMIC_RELAXED);
        }
        return size;
    }
};

//- Lists of items in one piece of memory: list i is items[start[i]] to items[start[i + 1]].
//  (As a vector of vectors the faces of the cells of 13 million cells were 13 million pieces of
//  memory, made by the threads and handed back one after the other on one.)
template<class T>
class flatLists
{
    rawList<size_t> start_;
    rawList<T> items_;

public:

    struct range
    {
        const T* first;
        const T* last;
        const T* begin() const { return first; }
        const T* end() const { return last; }
        size_t size() const { return last - first; }
        const T& operator[](const size_t i) const { return first[i]; }
    };

    range operator[](const size_t i) const
    {
        return range{items_.data() + start_[i], items_.data() + start_[i + 1]};
    }

    size_t size() const { return start_.empty() ? 0 : start_.size() - 1; }

    //- The lists of n: each(j, put) calls put(i, item) for every list i that thing j has an item in.
    //  Each list in the order before(x, y) gives, for any number of threads: a strict order in which no
    //  two different items of a list are equal.
    template<class Each, class Before>
    void make(const label n, const label nThings, const Each& each, const Before& before)
    {
        const int nThr = listThreads(std::max(n, nThings));
        if( nThr < 2 )
        {
            start_.assign(n + 2, 0);
            for( label j = 0; j < nThings; ++j ) each(j, [&](const label i, const T&) { ++start_[i + 2]; });
            for( label i = 0; i < n; ++i ) start_[i + 2] += start_[i + 1];
            items_.resize(start_[n + 1]);
            // (start_[i + 1] is where the next item of list i goes: its end when all are in)
            for( label j = 0; j < nThings; ++j ) each(j, [&](const label i, const T& x) { items_[start_[i + 1]++] = x; });
            start_.pop_back();
            // (in the order asked for, as below: it need not be that of the things)
            for( label i = 0; i < n; ++i )
                if( !std::is_sorted(items_.begin() + start_[i], items_.begin() + start_[i + 1], before) )
                    std::sort(items_.begin() + start_[i], items_.begin() + start_[i + 1], before);
            return;
        }
        // counted, filled in any order (the place of each item taken from the end of its list),
        // and each list sorted
        fillList(start_, size_t(n) + 1, size_t(0));
        # ifdef USE_OMP
        # pragma omp parallel for num_threads(nThr) schedule(static)
        # endif
        for( label j = 0; j < nThings; ++j )
            each(j, [&](const label i, const T&) { __atomic_fetch_add(&start_[i], size_t(1), __ATOMIC_RELAXED); });
        // (to where each list ends)
        start_[n] = runningSums(start_, 0, n);
        if( items_.capacity() < start_[n] ) rawList<T>().swap(items_);
        items_.resize(start_[n]);
        # ifdef USE_OMP
        # pragma omp parallel num_threads(nThr)
        # endif
        {
            # ifdef USE_OMP
            # pragma omp for schedule(static)
            # endif
            for( label j = 0; j < nThings; ++j )
                each(j, [&](const label i, const T& x) { items_[__atomic_sub_fetch(&start_[i], size_t(1), __ATOMIC_RELAXED)] = x; });
            // (start_[i] is where list i starts now)
            # ifdef USE_OMP
            # pragma omp for schedule(static)
            # endif
            for( label i = 0; i < n; ++i ) std::sort(items_.begin() + start_[i], items_.begin() + start_[i + 1], before);
        }
    }
};

//- Things with a key, numbered in the order they are first met, by any number of threads: the edges of
//  a grid, by their two points, met once in every face round them.
class keyNumbers
{
    rawList<unsigned long long> key_;   // of all that are met, in their order
    rawList<label> number_;             // of each; -1: met before
    flatLists<label> slots_;
    int shift_ = 63;

    label slot(const unsigned long long key) const { return label((key*0x9E3779B97F4A7C15ULL) >> shift_); }

public:

    //- add(i, list) adds the things met at item i to a list, keyOf(thing) is the key of one; firsts: those
    //  with a number, in the order of their numbers
    template<class T, class Add, class KeyOf>
    void make(const label n, std::vector<T>& firsts, const Add& add, const KeyOf& keyOf)
    {
        std::vector<T> met;
        gatherInOrder<T>(n, met, add);
        const label m = met.size();
        const int nThr = listThreads(m);
        key_.resize(m);
        # ifdef USE_OMP
        # pragma omp parallel for num_threads(nThr) schedule(static)
        # endif
        for( label j = 0; j < m; ++j ) key_[j] = keyOf(met[j]);
        int bits = 1;
        while( bits < 30 && (label(1) << bits) < m ) ++bits;        // (2^31 is no label)
        shift_ = 64 - bits;
        slots_.make(label(1) << bits, m, [&](const label j, const auto& put) { put(slot(key_[j]), j); }, std::less<label>());
        const label nFirst = numberInOrder(number_, m, [&](const label j)
        {
            for( const label i : slots_[slot(key_[j])] ) if( key_[i] == key_[j] ) return i == j;
            return false;
        });
        firsts.resize(nFirst);
        # ifdef USE_OMP
        # pragma omp parallel for num_threads(nThr) schedule(static)
        # endif
        for( label j = 0; j < m; ++j ) if( number_[j] >= 0 ) firsts[number_[j]] = met[j];
    }

    //- the number of what has this key, -1: none
    label find(const unsigned long long key) const
    {
        if( slots_.size() ) for( const label i : slots_[slot(key)] ) if( key_[i] == key ) return number_[i];
        return -1;
    }
};

//- Work on items that touch the same places (cells, say), as if one after the
//  other in the order given: an item starts as soon as the earlier items it
//  has to do with are done, whatever the others do. touches(i, add) names the
//  places of item i: add(place, true) where it changes something, with false
//  where it only reads. work(i, thread) does it. The result is that of one
//  thread.
template<class Touches, class Work>
void inTurn(const label n, Touches touches, Work work)
{
    const int nThreads = listThreads(n < 2 ? 0 : labelMax);
    if( nThreads < 2 )
    {
        for(label i = 0; i < n; ++i) work(i, 0);
        return;
    }

    std::vector<std::vector<std::pair<label, bool>>> places(n);     // (true: only read)
    std::vector<std::vector<label>> next(n);
    # pragma omp parallel for num_threads(nThreads) schedule(dynamic, 4)
    for(label i = 0; i < n; ++i)
    {
        std::vector<std::pair<label, bool>>& mine = places[i];
        touches(i, [&](const label place, const bool changes) { mine.push_back(std::make_pair(place, !changes)); });
        std::sort(mine.begin(), mine.end());
        const auto same = [](const std::pair<label, bool>& a, const std::pair<label, bool>& b) { return a.first == b.first; };
        mine.erase(std::unique(mine.begin(), mine.end(), same), mine.end());
    }

    std::vector<label> waitsFor(n, 0), chain(n, 1);
    {
        struct last { label change = -1; std::vector<label> reads; };
        std::unordered_map<label, last> lastAt;
        std::vector<label> before;
        for(label i = 0; i < n; ++i)
        {
            before.clear();
            for(const auto& place : places[i])
            {
                last& at = lastAt[place.first];
                if( at.change >= 0 ) before.push_back(at.change);
                if( place.second ) { at.reads.push_back(i); continue; }
                before.insert(before.end(), at.reads.begin(), at.reads.end());
                at.reads.clear();
                at.change = i;
            }
            std::sort(before.begin(), before.end());
            before.erase(std::unique(before.begin(), before.end()), before.end());
            for(const label b : before) next[b].push_back(i);
            waitsFor[i] = before.size();
        }
        // (those with the longest row of others behind them first)
        for(label i = n - 1; i >= 0; --i)
            for(const label a : next[i]) chain[i] = std::max(chain[i], chain[a] + 1);
    }

    std::priority_queue<std::pair<label, label>> ready;
    for(label i = 0; i < n; ++i) if( !waitsFor[i] ) ready.push(std::make_pair(chain[i], -i));
    std::mutex guard;
    label nLeft = n;
    # pragma omp parallel num_threads(nThreads)
    {
        # ifdef USE_OMP
        const int threadI = omp_get_thread_num();
        # else
        const int threadI = 0;
        # endif
        label mine = -1;
        while( true )
        {
            bool all = false;
            {
                std::lock_guard<std::mutex> lock(guard);
                if( mine >= 0 )
                {
                    --nLeft;
                    for(const label a : next[mine])
                        if( --waitsFor[a] == 0 ) ready.push(std::make_pair(chain[a], -a));
                }
                mine = -1;
                all = nLeft == 0;
                if( !ready.empty() ) { mine = -ready.top().second; ready.pop(); }
            }
            if( all ) break;
            if( mine >= 0 ) work(mine, threadI);
            else std::this_thread::sleep_for(std::chrono::microseconds(20));
        }
    }
}

//- As inTurn, for work that mostly changes nothing in the end: searches for a
//  better place that seldom find one. All are made ahead, at once, with things
//  as they are; what an item would change is only kept in its turn, when all
//  earlier ones it has to do with are settled. An item made before one of
//  these did change something is made again. attempt(i, thread) works on item i,
//  changes nothing and returns whether it would; keep(i) makes the change.
//  Several attempts may run while keep(j) changes what they read: those are
//  the ones made again.
template<class Touches, class Attempt, class Keep>
void inTurnAhead(const label n, Touches touches, Attempt attempt, Keep keep)
{
    const int nThreads = listThreads(n < 2 ? 0 : labelMax);
    if( nThreads < 2 )
    {
        for(label i = 0; i < n; ++i) if( attempt(i, 0) ) keep(i);
        return;
    }

    std::vector<std::vector<std::pair<label, bool>>> places(n);     // (true: only read)
    std::vector<std::vector<label>> next(n);
    std::vector<label> waitsFor(n, 0);
    # pragma omp parallel for num_threads(nThreads) schedule(dynamic, 4)
    for(label i = 0; i < n; ++i)
    {
        std::vector<std::pair<label, bool>>& mine = places[i];
        touches(i, [&](const label place, const bool changes) { mine.push_back(std::make_pair(place, !changes)); });
        std::sort(mine.begin(), mine.end());
        const auto same = [](const std::pair<label, bool>& a, const std::pair<label, bool>& b) { return a.first == b.first; };
        mine.erase(std::unique(mine.begin(), mine.end(), same), mine.end());
    }
    {
        // all earlier items at a place, not only the last: each of them may be the one that changes something
        std::unordered_map<label, std::vector<std::pair<label, bool>>> at;
        std::vector<label> seenBy(n, -1);
        for(label i = 0; i < n; ++i)
            for(const auto& place : places[i])
            {
                auto& items = at[place.first];
                for(const auto& other : items)
                {
                    if( (place.second && other.second) || seenBy[other.first] == i ) continue;
                    seenBy[other.first] = i;
                    next[other.first].push_back(i);
                    ++waitsFor[i];
                }
                items.push_back(std::make_pair(i, place.second));
            }
    }

    enum state : char { toMake, running, runningInVain, made, settled };
    std::vector<state> is(n, toMake);
    std::vector<char> changes(n, 0);
    // (first those that will not have to be made again, then the earliest)
    std::priority_queue<std::pair<bool, label>> queue;
    for(label i = 0; i < n; ++i) queue.push(std::make_pair(waitsFor[i] == 0, -i));
    std::mutex guard;
    label nLeft = n;
    # pragma omp parallel num_threads(nThreads)
    {
        # ifdef USE_OMP
        const int threadI = omp_get_thread_num();
        # else
        const int threadI = 0;
        # endif
        label mine = -1;
        bool found = false;
        std::vector<label> toSettle;
        while( true )
        {
            bool all = false;
            {
                std::lock_guard<std::mutex> lock(guard);
                if( mine >= 0 )
                {
                    if( is[mine] == runningInVain )
                    {
                        is[mine] = toMake;
                        queue.push(std::make_pair(waitsFor[mine] == 0, -mine));
                    }
                    else
                    {
                        is[mine] = made;
                        changes[mine] = found;
                        if( !waitsFor[mine] ) toSettle.push_back(mine);
                    }
                }
                while( !toSettle.empty() )
                {
                    const label i = toSettle.back();
                    toSettle.pop_back();
                    is[i] = settled;
                    --nLeft;
                    if( changes[i] ) keep(i);
                    for(const label a : next[i])
                    {
                        --waitsFor[a];
                        if( changes[i] && is[a] == running ) is[a] = runningInVain;
                        if( changes[i] && is[a] == made )
                        {
                            is[a] = toMake;
                            queue.push(std::make_pair(waitsFor[a] == 0, -a));
                        }
                        else if( !waitsFor[a] )
                        {
                            if( is[a] == made ) toSettle.push_back(a);
                            else if( is[a] == toMake ) queue.push(std::make_pair(true, -a));
                        }
                    }
                }
                mine = -1;
                all = nLeft == 0;
                while( mine < 0 && !queue.empty() )
                {
                    const label i = -queue.top().second;
                    queue.pop();
                    if( is[i] == toMake ) { mine = i; is[i] = running; }
                }
            }
            if( all ) break;
            if( mine >= 0 ) found = attempt(mine, threadI);
            else std::this_thread::sleep_for(std::chrono::microseconds(20));
        }
    }
}

} // End namespace Foam

#endif

// ************************************************************************* //
