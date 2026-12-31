/*---------------------------------------------------------------------------*\
    This file is part of cfMesh (Tessera).

    cfMesh is free software; you can redistribute it and/or modify it
    under the terms of the GNU General Public License as published by the
    Free Software Foundation; either version 3 of the License, or (at your
    option) any later version. See <http://www.gnu.org/licenses/>.

Class
    Foam::simplexFunction

Description
    What volumeOptimizer makes least: the sum over the tets round a point p
    of L/Vs^(2/3), with L the sum of the squared edges from p to the opposite
    triangle a, b, c, and Vs the volume, kept above zero.

    The triangle does not move, so per tet the volume is a plane in p and L a
    distance to the triangle's centre: V = n & p + c, L = 3 |p - g|^2 + s.
    These eight numbers are worked out once. Then four tets go at a time
    (in vector registers), and the cube roots are done without pow. A mesh asks for the function a hundred times per
    point, and it took nine tenths of the time of the smoothing.

    The arithmetic is the same whatever the width of the registers, so the
    mesh does not depend on the machine.

\*---------------------------------------------------------------------------*/

#ifndef simplexFunction_H
#define simplexFunction_H

#include <vector>

namespace Foam
{

class simplexFunction
{
    //- rows of four tets: n (3 numbers), c, g (3), s, four of each
    std::vector<double> rows_;
    mutable std::vector<double> work_;
    int n_ = 0;

public:

    static constexpr int width = 4, numbers = 8;

    //- start again, for that many tets
    void clear(const int nTets);

    //- tet i: the triangle a, b, c opposite to p, in the order in which the volume is positive
    void set(const int i, const double a[3], const double b[3], const double c[3]);

    //- the volume of tet i with p
    double volume(const int i, const double p[3]) const
    {
        const double* row = &rows_[(i/width)*width*numbers + i%width];
        return row[0]*p[0] + row[width]*p[1] + row[2*width]*p[2] + row[3*width];
    }

    //- the function at p
    double value(const double p[3]) const;

    //- its gradient, and its second derivatives (xx, xy, xz, yy, yz, zz)
    void derivatives(const double p[3], double gradient[3], double second[6]) const;
};

}

#endif
