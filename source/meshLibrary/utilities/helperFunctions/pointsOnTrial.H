/*---------------------------------------------------------------------------*\
  =========                 |
  \\      /  F ield         | cfMesh: A library for mesh generation
   \\    /   O peration     |
    \\  /    A nd           |
     \\/     M anipulation  |
-------------------------------------------------------------------------------
License
    This file is part of cfMesh.

    cfMesh is free software; you can redistribute it and/or modify it
    under the terms of the GNU General Public License as published by the
    Free Software Foundation; either version 3 of the License, or (at your
    option) any later version.

Class
    pointsOnTrial

Description
    The points of a mesh for several threads that each try moves of a few of
    them at once. While a thread has a trial open, the points it moves are its
    own: it sees them moved, the others and the mesh do not. With no trial open
    a point is that of the mesh. The moves of a trial come out as a list, to be
    made in the mesh (or not) later.

\*---------------------------------------------------------------------------*/

#ifndef pointsOnTrial_H
#define pointsOnTrial_H

#include "pointFieldPMG.H"
#include "face.H"
#include "DynList.H"

#include <vector>
#include <sys/mman.h>

namespace Foam
{

class pointsOnTrial
{
public:

    typedef std::vector<std::pair<label, point>> moves;

    //- something worked out from the points of a face or a cell
    struct value
    {
        vector a = vector::zero, b = vector::zero;
        scalar s = 0;
        bool sound = true;
    };

    //- What a thread has moved: a mark for every point of the mesh, one bit
    //  each, and room for all of them, of which the system only hands out the
    //  small pages that are written.
    class trial
    {
        friend class pointsOnTrial;
        std::vector<unsigned long long> marks_;
        std::vector<label> moved_;
        point* own_ = nullptr;
        size_t bytes_ = 0;

        //- When a point was last moved, and when one was that had not been moved before (counted, never the same
        //  number twice)
        unsigned long long count_ = 0, moved_at_ = 0, more_at_ = 0;

        //- What was worked out, for the last face or cell with a number that ends like this
        static const label nKept = 2048, nKinds = 6;
        struct kept
        {
            unsigned long long at = 0;
            label of = -1;
            bool moved = false;
            value what;
        };
        std::vector<kept> kept_[nKinds];

        bool has(const label p) const { return marks_[p >> 6] >> (p & 63) & 1; }

        void open(const label n)
        {
            if( bytes_ == n*sizeof(point) ) return;
            close();
            marks_.assign((n >> 6) + 1, 0);
            void* room = mmap(nullptr, n*sizeof(point), PROT_READ | PROT_WRITE, MAP_PRIVATE | MAP_ANONYMOUS | MAP_NORESERVE, -1, 0);
            if( room == MAP_FAILED ) FatalErrorInFunction << "no room for the points of a trial" << exit(FatalError);
            bytes_ = n*sizeof(point);
            madvise(room, bytes_, MADV_NOHUGEPAGE);
            own_ = static_cast<point*>(room);
        }

        void close()
        {
            if( own_ ) munmap(own_, bytes_);
            own_ = nullptr;
            bytes_ = 0;
        }

    public:

        trial() {}
        ~trial() { close(); }
        trial(const trial&) = delete;
        void operator=(const trial&) = delete;
    };

private:

    pointFieldPMG& points_;

    //- (one load for a thread to know its trial, not a call: this is asked for every point read)
    static trial*& now()
    {
        static thread_local trial* t __attribute__((tls_model("initial-exec"))) = nullptr;
        return t;
    }

public:

    explicit pointsOnTrial(pointFieldPMG& points) : points_(points) {}

    label size() const { return points_.size(); }

    const point& operator[](const label p) const
    {
        const trial* t = now();
        return t && t->has(p) ? t->own_[p] : points_[p];
    }

    //- a point to be moved
    point& at(const label p)
    {
        trial* t = now();
        if( !t ) return points_[p];
        if( !t->has(p) )
        {
            t->own_[p] = points_[p];
            t->moved_.push_back(p);
            t->marks_[p >> 6] |= 1ULL << (p & 63);
            t->more_at_ = t->count_ + 1;
        }
        t->moved_at_ = ++t->count_;
        return t->own_[p];
    }

    void start(trial& t) const
    {
        t.open(points_.size());
        t.moved_at_ = t.more_at_ = ++t.count_;
        now() = &t;
    }

    //- the end of this thread's trial: what is somewhere else now
    moves stop() const
    {
        trial& t = *now();
        now() = nullptr;
        moves changed;
        for(const label p : t.moved_)
        {
            t.marks_[p >> 6] = 0;
            if( t.own_[p] != points_[p] ) changed.push_back(std::make_pair(p, t.own_[p]));
        }
        t.moved_.clear();
        return changed;
    }

    void make(const moves& changed)
    {
        for(const auto& m : changed) points_[m.first] = m.second;
    }

    //- has this thread's trial moved a point of the face?
    bool moved(const face& f) const
    {
        const trial* t = now();
        if( t ) forAll(f, pI) if( t->has(f[pI]) ) return true;
        return false;
    }

    //- What work(value, moved) makes of the points for face or cell "of", worked out once for as long as the trial
    //  leaves the points it is made of where they are. A search tries hundreds of places for a few points and asks
    //  for the same faces and cells again and again. work sets moved when the trial has moved one of the points used;
    //  kind: what is worked out, 0 to 5. With no trial open nothing is kept.
    template<class Work>
    value remembered(const int kind, const label of, bool& moved, const Work& work) const
    {
        trial* t = now();
        if( !t )
        {
            value v;
            work(v, moved);
            return v;
        }
        std::vector<trial::kept>& all = t->kept_[kind];
        if( all.empty() ) all.resize(trial::nKept);
        trial::kept& k = all[of & (trial::nKept - 1)];
        if( k.of != of || k.at != (k.moved ? t->moved_at_ : t->more_at_) )
        {
            value v;
            bool mine = false;
            work(v, mine);
            k.what = v;
            k.of = of;
            k.moved = mine;
            k.at = mine ? t->moved_at_ : t->more_at_;
        }
        moved |= k.moved;
        return k.what;
    }

    //- the same as below for a face of the mesh, whose centre and area are remembered (kind 0)
    scalar pyramid(const label faceI, const face& f, const point& apex) const
    {
        bool any = false;
        const value v = remembered(0, faceI, any, [&](value& r, bool& mine)
        {
            DynList<point, 32> corners;
            forAll(f, pI) corners.append(operator[](f[pI]));
            r.a = face::area(corners);
            r.b = face::centre(corners);
            mine = moved(f);
        });
        return (1.0/3.0)*(v.a & (apex - v.b));
    }

    //- the volume of the pyramid on this face (as pyramidPointFaceRef::mag)
    scalar pyramid(const face& f, const point& apex) const
    {
        DynList<point, 32> corners;
        forAll(f, pI) corners.append(operator[](f[pI]));
        return (1.0/3.0)*(face::area(corners) & (apex - face::centre(corners)));
    }
};

} // End namespace Foam

#endif

// ************************************************************************* //
