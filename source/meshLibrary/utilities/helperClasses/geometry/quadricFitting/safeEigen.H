/*---------------------------------------------------------------------------*\
  Tessera: a cartesian mesher for OpenFOAM, based on cfMesh
  Copyright (C) 2026 Mitchell Stolk
  SPDX-License-Identifier: GPL-3.0-or-later
  This file is part of Tessera, free software under the GNU General Public
  License version 3 or (at your option) any later version: see COPYING.
\*---------------------------------------------------------------------------*/
/*
    Eigenvalues of a symmetric tensor that never fail. OpenFOAM's eigenValues(symmTensor) solves the
    characteristic cubic and stops the run when rounding makes a double root complex: "Complex eigenvalues
    detected", for the normals round an edge of a turned cube (eigenvalues 0, 2, 2). The same values as
    OpenFOAM's wherever that succeeds; Jacobi rotations where it would stop.
*/
#ifndef safeEigen_H
#define safeEigen_H

#include "tensor.H"
#include "symmTensor.H"
#include "cubicEqn.H"

namespace Foam
{

inline vector safeEigenValues(const symmTensor& t)
{
    const scalar b = -t.xx() - t.yy() - t.zz();
    const scalar c = t.xx()*t.yy() + t.xx()*t.zz() + t.yy()*t.zz()
      - t.xy()*t.yx() - t.yz()*t.zy() - t.zx()*t.xz();
    const scalar d = -t.xx()*t.yy()*t.zz() - t.xy()*t.yz()*t.zx() - t.xz()*t.zy()*t.yx()
      + t.xx()*t.yz()*t.zy() + t.yy()*t.zx()*t.xz() + t.zz()*t.xy()*t.yx();
    const Roots<3> roots = cubicEqn(1, b, c, d).roots(true);
    bool sound = true;
    for( direction i = 0; i < 3; ++i )
        if( roots.type(i) == rootType::complex || roots.type(i) == rootType::nan ) sound = false;
    if( sound ) return eigenValues(t);

    scalar a[3][3] = {{t.xx(), t.xy(), t.xz()}, {t.xy(), t.yy(), t.yz()}, {t.xz(), t.yz(), t.zz()}};
    for( label sweep = 0; sweep < 50; ++sweep )
    {
        const scalar off = sqr(a[0][1]) + sqr(a[0][2]) + sqr(a[1][2]);
        if( !(off > 1e-30*(sqr(a[0][0]) + sqr(a[1][1]) + sqr(a[2][2]))) ) break;
        for( label p = 0; p < 2; ++p )
            for( label q = p + 1; q < 3; ++q )
            {
                if( mag(a[p][q]) < VSMALL ) continue;
                const scalar theta = (a[q][q] - a[p][p])/(2*a[p][q]);
                const scalar tn = (theta < 0 ? -1 : 1)/(mag(theta) + Foam::sqrt(sqr(theta) + 1));
                const scalar cs = 1/Foam::sqrt(sqr(tn) + 1), sn = tn*cs;
                for( label k = 0; k < 3; ++k )
                {
                    const scalar kp = a[k][p], kq = a[k][q];
                    a[k][p] = cs*kp - sn*kq;
                    a[k][q] = sn*kp + cs*kq;
                }
                for( label k = 0; k < 3; ++k )
                {
                    const scalar pk = a[p][k], qk = a[q][k];
                    a[p][k] = cs*pk - sn*qk;
                    a[q][k] = sn*pk + cs*qk;
                }
            }
    }
    scalar x = a[0][0], y = a[1][1], z = a[2][2];
    if( x > y ) Swap(x, y);
    if( y > z ) Swap(y, z);
    if( x > y ) Swap(x, y);
    return vector(x, y, z);
}

inline tensor safeEigenVectors(const symmTensor& t)
{
    return eigenVectors(t, safeEigenValues(t));
}

} // End namespace Foam

#endif
