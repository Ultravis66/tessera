/*---------------------------------------------------------------------------*\
    This file is part of cfMesh (Tessera).

    cfMesh is free software; you can redistribute it and/or modify it
    under the terms of the GNU General Public License as published by the
    Free Software Foundation; either version 3 of the License, or (at your
    option) any later version. See <http://www.gnu.org/licenses/>.

\*---------------------------------------------------------------------------*/

// (no fused multiply-add: with it the last digit would depend on the machine)
#if defined(__GNUC__) && !defined(__clang__)
#pragma GCC optimize ("O3,fp-contract=off")
#pragma GCC diagnostic ignored "-Wpsabi"
#endif

#include "simplexFunction.H"
#include <cmath>
#include <cstring>
#ifdef __SSE2__
#include <emmintrin.h>
#endif

#if defined(__GNUC__) && !defined(__clang__) && defined(__x86_64__)
#define EVERY_WIDTH __attribute__((target_clones("avx2", "default")))
#else
#define EVERY_WIDTH
#endif
#define INLINE inline __attribute__((always_inline))

namespace
{
typedef double reals __attribute__((vector_size(32), aligned(8)));
typedef unsigned long long bits __attribute__((vector_size(32), aligned(8)));

const double tiny = 1e-15;      // (SMALL of a double)

INLINE void load(reals& x, const double* from) { std::memcpy(&x, from, sizeof(x)); }

INLINE void root(reals& x)
{
#ifdef __SSE2__
    __m128d a = {x[0], x[1]}, b = {x[2], x[3]};
    a = _mm_sqrt_pd(a); b = _mm_sqrt_pd(b);
    x = reals{a[0], a[1], b[0], b[1]};
#else
    for( int j = 0; j < 4; ++j ) x[j] = std::sqrt(x[j]);
#endif
}

//- x^(-1/3) of positive numbers: a third of the exponent, then Newton's steps, each of which doubles the digits
INLINE void inverseCubeRoot(reals& y, const reals& x)
{
    bits i = (bits)x;
    i = i >> 2; i += i >> 2; i += i >> 4; i += i >> 8; i += i >> 16;
    y = (reals)(0x553EF0FF289DD796ull - i);
    for( int k = 0; k < 4; ++k ) y += y*(1.0 - x*y*y*y)*(1.0/3.0);
}

//- volume and squared edges of four tets
INLINE void volumeAndEdges(reals& V, reals& L, const double* row, const double p[3])
{
    reals nx, ny, nz, c, gx, gy, gz, s;
    load(nx, row); load(ny, row + 4); load(nz, row + 8); load(c, row + 12);
    load(gx, row + 16); load(gy, row + 20); load(gz, row + 24); load(s, row + 28);
    V = nx*p[0] + ny*p[1] + nz*p[2] + c;
    gx = p[0] - gx; gy = p[1] - gy; gz = p[2] - gz;
    L = 3.0*(gx*gx + gy*gy + gz*gz) + s;
}

//- the volume kept above zero, (V + sqrt(V^2 + K))/2, without the loss of digits for V below zero; and that root
INLINE void keepAbove(reals& u, reals& stab, const reals& V, const double K)
{
    stab = V*V + K;
    root(stab);
    const reals one = V*0.0 + 1.0, low = one*1e-300;
    const reals below = V < 0.0 ? stab - V : one;
    u = V < 0.0 ? 0.5*K/below : 0.5*(V + stab);
    u = u > low ? u : low;
}

INLINE double sum(const reals& x)
{
    return (x[0] + x[1]) + (x[2] + x[3]);
}

//- what is added to V^2, from the smallest volume and the longest edges
INLINE double stabilisation(const reals& least, const reals& longest)
{
    double Vmin = least[0], Lmax = longest[0];
    for( int j = 1; j < 4; ++j )
    {
        if( least[j] < Vmin ) Vmin = least[j];
        if( longest[j] > Lmax ) Lmax = longest[j];
    }
    return Vmin < tiny*Lmax ? tiny*Lmax : 0.0;
}
}


void Foam::simplexFunction::clear(const int nTets)
{
    n_ = (nTets + width - 1)/width;
    rows_.assign(size_t(n_)*width*numbers, 0.0);
    work_.resize(size_t(n_)*2*width);
    // (the places left over in the last row: so large a volume that they add nothing)
    if( n_ ) for( int j = 0; j < width; ++j ) rows_[(size_t(n_) - 1)*width*numbers + 3*width + j] = 1e60;
}


void Foam::simplexFunction::set(const int i, const double a[3], const double b[3], const double c[3])
{
    double* row = &rows_[size_t(i/width)*width*numbers + i%width];
    const double u[3] = {b[0] - a[0], b[1] - a[1], b[2] - a[2]}, v[3] = {c[0] - a[0], c[1] - a[1], c[2] - a[2]};
    const double n[3] = {(u[1]*v[2] - u[2]*v[1])/6, (u[2]*v[0] - u[0]*v[2])/6, (u[0]*v[1] - u[1]*v[0])/6};
    double s = 0;
    for( int k = 0; k < 3; ++k )
    {
        const double g = (a[k] + b[k] + c[k])/3;
        s += (a[k] - g)*(a[k] - g) + (b[k] - g)*(b[k] - g) + (c[k] - g)*(c[k] - g);
        row[k*width] = n[k];
        row[(4 + k)*width] = g;
    }
    row[3*width] = -(n[0]*a[0] + n[1]*a[1] + n[2]*a[2]);
    row[7*width] = s;
}


EVERY_WIDTH double Foam::simplexFunction::value(const double p[3]) const
{
    if( !n_ ) return 0;
    const double* rows = rows_.data();
    reals V, L, least = {}, longest = {};
    double* kept = work_.data();
    for( int r = 0; r < n_; ++r, kept += 2*width )
    {
        volumeAndEdges(V, L, rows + r*width*numbers, p);
        std::memcpy(kept, &V, sizeof(V)); std::memcpy(kept + width, &L, sizeof(L));
        if( r == 0 ) { least = V; longest = L; continue; }
        least = V < least ? V : least;
        longest = L > longest ? L : longest;
    }
    kept = work_.data();
    const double K = stabilisation(least, longest);
    reals total = least*0.0;
    for( int r = 0; r < n_; ++r, kept += 2*width )
    {
        load(V, kept); load(L, kept + width);
        reals u = V, y;
        if( K > 0 ) { reals stab; keepAbove(u, stab, V, K); }
        inverseCubeRoot(y, u);
        total += L*y*y;
    }
    return sum(total);
}


EVERY_WIDTH void Foam::simplexFunction::derivatives(const double p[3], double gradient[3], double second[6]) const
{
    for( int k = 0; k < 3; ++k ) gradient[k] = 0;
    for( int k = 0; k < 6; ++k ) second[k] = 0;
    if( !n_ ) return;
    const double* rows = rows_.data();
    reals V, L, least = {}, longest = {};
    double* kept = work_.data();
    for( int r = 0; r < n_; ++r, kept += 2*width )
    {
        volumeAndEdges(V, L, rows + r*width*numbers, p);
        std::memcpy(kept, &V, sizeof(V)); std::memcpy(kept + width, &L, sizeof(L));
        if( r == 0 ) { least = V; longest = L; continue; }
        least = V < least ? V : least;
        longest = L > longest ? L : longest;
    }
    kept = work_.data();
    const double K = stabilisation(least, longest);
    const reals zero = least*0.0;
    reals fx = zero, fy = zero, fz = zero, xx = zero, xy = zero, xz = zero, yy = zero, yz = zero, zz = zero;
    for( int r = 0; r < n_; ++r, kept += 2*width )
    {
        const double* row = rows + r*width*numbers;
        load(V, kept); load(L, kept + width);
        // u(V), its first derivative and its second, over u
        reals u, stab, y;
        keepAbove(u, stab, V, K);
        const reals a = 0.5*(1.0 + V/stab)/u, b = 0.5*K/(stab*stab*stab)/u;
        inverseCubeRoot(y, u);
        const reals w = y*y;                                        // u^(-2/3)
        const reals d1 = (-2.0/3.0)*w*a;                            // its derivative by V, and the second one
        const reals d2 = (10.0/9.0)*w*a*a - (2.0/3.0)*w*b;
        reals nx, ny, nz, gx, gy, gz;
        load(nx, row); load(ny, row + 4); load(nz, row + 8);
        load(gx, row + 16); load(gy, row + 20); load(gz, row + 24);
        gx = 6.0*(p[0] - gx); gy = 6.0*(p[1] - gy); gz = 6.0*(p[2] - gz);     // the gradient of L
        const reals e = L*d1, h = L*d2, m = 6.0*w;
        fx += gx*w + e*nx; fy += gy*w + e*ny; fz += gz*w + e*nz;
        xx += m + 2.0*d1*gx*nx + h*nx*nx;
        yy += m + 2.0*d1*gy*ny + h*ny*ny;
        zz += m + 2.0*d1*gz*nz + h*nz*nz;
        xy += d1*(gx*ny + gy*nx) + h*nx*ny;
        xz += d1*(gx*nz + gz*nx) + h*nx*nz;
        yz += d1*(gy*nz + gz*ny) + h*ny*nz;
    }
    gradient[0] = sum(fx); gradient[1] = sum(fy); gradient[2] = sum(fz);
    second[0] = sum(xx); second[1] = sum(xy); second[2] = sum(xz);
    second[3] = sum(yy); second[4] = sum(yz); second[5] = sum(zz);
}
