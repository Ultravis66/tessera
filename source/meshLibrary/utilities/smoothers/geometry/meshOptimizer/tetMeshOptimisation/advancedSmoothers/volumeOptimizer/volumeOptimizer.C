/*---------------------------------------------------------------------------*\
  =========                 |
  \\      /  F ield         | cfMesh: A library for mesh generation
   \\    /   O peration     |
    \\  /    A nd           | Author: Franjo Juretic (franjo.juretic@c-fields.com)
     \\/     M anipulation  | Copyright (C) Creative Fields, Ltd.
-------------------------------------------------------------------------------
License
    This file is part of cfMesh.

    cfMesh is free software; you can redistribute it and/or modify it
    under the terms of the GNU General Public License as published by the
    Free Software Foundation; either version 3 of the License, or (at your
    option) any later version.

    cfMesh is distributed in the hope that it will be useful, but WITHOUT
    ANY WARRANTY; without even the implied warranty of MERCHANTABILITY or
    FITNESS FOR A PARTICULAR PURPOSE.  See the GNU General Public License
    for more details.

    You should have received a copy of the GNU General Public License
    along with cfMesh.  If not, see <http://www.gnu.org/licenses/>.

Description

\*---------------------------------------------------------------------------*/

#include "demandDrivenData.H"
#include "volumeOptimizer.H"
#include "partTetMeshSimplex.H"

//#define DEBUGSmooth

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

const vector volumeOptimizer::dirVecs[8] =
    {
        vector(-1.0, -1.0, -1.0),
        vector(1.0, -1.0, -1.0),
        vector(-1.0, 1.0, -1.0),
        vector(1.0, 1.0, -1.0),
        vector(-1.0, -1.0, 1.0),
        vector(1.0, -1.0, 1.0),
        vector(-1.0, 1.0, 1.0),
        vector(1.0, 1.0, 1.0)
    };

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

volumeOptimizer::volumeOptimizer(partTetMeshSimplex& simplex)
:
    simplexSmoother(simplex)
{}

volumeOptimizer::~volumeOptimizer()
{}

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //
// Member functions

void volumeOptimizer::optimizeNodePosition(const scalar tol)
{
    point& p = points_[pointI_];
    const point centre = 0.5*(bb_.max() + bb_.min());
    const scalar size = bb_.mag();
    if( !(size > VSMALL) )
    {
        p = centre;
        return;
    }

    // everything relative to the centre of the box, in units of its diagonal
    static thread_local simplexFunction function;
    static thread_local std::vector<vector> normals;
    const scalar scale = 1.0/size;
    function.clear(tets_.size());
    normals.resize(tets_.size());
    forAll(tets_, tetI)
    {
        const partTet& pt = tets_[tetI];
        const vector a = scale*(points_[pt.a()] - centre), b = scale*(points_[pt.b()] - centre), c = scale*(points_[pt.c()] - centre);
        function.set(tetI, a.v_, b.v_, c.v_);
        normals[tetI] = (b - a) ^ (c - a);
    }

    //- find the optimum using divide and conquer
    point best;
    const scalar func = optimiseDivideAndConquer(function, best, 0.5*scale*(bb_.max() - bb_.min()), tol);

    //- check if the location can be improved using the steepest descent
    point descended = best;
    if( optimiseSteepestDescent(function, normals, descended, tol) <= func ) best = descended;

    p = centre + size*best;
}

scalar volumeOptimizer::optimiseDivideAndConquer
(
    const simplexFunction& function, point& p, const vector& half, const scalar tol
)
{
    p = point::zero;
    vector d = half;
    scalar funcBefore, funcAfter(function.value(p.v_));
    label iter(0);
    do
    {
        //- the best of the centres of the eight parts of the box is the centre of the next one, half as wide
        funcBefore = funcAfter;
        funcAfter = VGREAT;
        point best = p;
        for(label i=0;i<8;++i)
        {
            const point q = p + 0.5*cmptMultiply(dirVecs[i], d);
            const scalar func = function.value(q.v_);
            if( func < funcAfter )
            {
                best = q;
                funcAfter = func;
            }
        }
        p = best;
        d *= 0.5;
        if( mag(funcAfter - funcBefore) < tol*funcAfter ) break;
    } while( ++iter < 10 );

    return funcAfter;
}

scalar volumeOptimizer::optimiseSteepestDescent
(
    const simplexFunction& function, const std::vector<vector>& normals, point& p, const scalar tol
)
{
    scalar funcBefore, funcAfter(function.value(p.v_));
    label iter(0);
    bool finished;
    do
    {
        finished = false;
        const point pOrig = p;
        funcBefore = funcAfter;

        vector gradF;
        scalar h[6];
        function.derivatives(p.v_, gradF.v_, h);
        const tensor gradGradF(h[0], h[1], h[2], h[1], h[3], h[4], h[2], h[4], h[5]);

        const scalar determinant = Foam::det(gradGradF);
        if( determinant > SMALL )
        {
            const vector disp = (inv(gradGradF, determinant) & gradF);
            p = pOrig - disp;
            funcAfter = function.value(p.v_);

            scalar relax(0.8);
            label nLoops(0);
            while( funcAfter > funcBefore )
            {
                p = pOrig - relax*disp;
                relax *= 0.5;
                funcAfter = function.value(p.v_);
                if( funcAfter < funcBefore )
                    continue;
                if( ++nLoops == 5 )
                {
                    //- it seems that this direction is wrong, stop the loop
                    p = pOrig;
                    finished = true;
                    funcAfter = funcBefore;
                }
            }

            if( mag(funcBefore - funcAfter) < tol*funcBefore )
                finished = true;
        }
        else
        {
            //- move away from the triangles of the tets without volume
            //- this is usually needed to move the point off the zero volume
            for( const vector& n : normals )
            {
                const scalar twice = mag(n);
                if( twice <= VSMALL ) continue;
                if( function.volume(label(&n - normals.data()), p.v_) < SMALL ) p += 0.01*n/twice;
            }
            funcAfter = function.value(p.v_);
        }
    } while( (++iter < 10) && !finished );

    return funcAfter;
}

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace Foam

// ************************************************************************* //
