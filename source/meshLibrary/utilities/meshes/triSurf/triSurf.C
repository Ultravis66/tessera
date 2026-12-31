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

#include "triSurf.H"
#include "demandDrivenData.H"
#include "IFstream.H"
#include "OFstream.H"
#include "gzstream.h"
#include "triSurface.H"
#include "IStringStream.H"
#include "threadBudget.H"
#include <algorithm>
#include <cstdio>
#include <cstdlib>
#include <string>
#include <vector>

#include "helperFunctions.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace
{
// A number of a text that ends with a zero, as strtod and strtol read it; false: none there.
bool numberAt(const char*& s, label& x)
{
    const char* p = s;
    const bool minus = *p == '-';
    if( minus ) ++p;
    if( *p < '0' || *p > '9' ) return false;
    long v = 0;
    for( ; *p >= '0' && *p <= '9'; ++p ) { v = 10*v + (*p - '0'); if( v > labelMax ) return false; }
    x = minus ? -v : v;
    s = p;
    return true;
}
bool numberAt(const char*& s, scalar& x)
{
    // (up to 15 digits and a power of ten up to 22, both without an error of their own: one operation, rounded once)
    static const double powers[] = {1e0,1e1,1e2,1e3,1e4,1e5,1e6,1e7,1e8,1e9,1e10,1e11,1e12,1e13,1e14,1e15,1e16,1e17,1e18,1e19,1e20,
                                    1e21,1e22};
    const char* p = s;
    const bool minus = *p == '-';
    if( minus ) ++p;
    long v = 0;
    int digits = 0, power = 0;
    const char* const first = p;
    for( ; *p >= '0' && *p <= '9'; ++p ) { if( digits < 18 ) v = 10*v + (*p - '0'); if( v ) ++digits; }
    bool any = p != first;
    if( *p == '.' )
        for( ++p; *p >= '0' && *p <= '9'; ++p ) { if( digits < 18 ) v = 10*v + (*p - '0'); if( v ) ++digits; --power; any = true; }
    if( any && digits <= 15 )
    {
        bool plain = true;
        if( *p == 'e' || *p == 'E' )
        {
            const char* q = p + 1;
            if( *q == '+' ) ++q;
            label e = 0;
            if( numberAt(q, e) && e > -1000 && e < 1000 ) { power += e; p = q; } else plain = false;
        }
        if( plain && power >= -22 && power <= 22 && (*p == ' ' || *p == ')' || *p == '\n' || *p == '\t' || *p == '\r') )
        {
            const double m = double(v);
            const double y = power < 0 ? m/powers[-power] : m*powers[power];
            x = minus ? -y : y;
            s = p;
            return true;
        }
    }
    char* after = nullptr;
    x = std::strtod(s, &after);
    if( after == s ) return false;
    s = after;
    return true;
}

// The patches, points and triangles of a surface file read on all threads; rest: what follows them in the file.
// A car of 8.5 million triangles, 420 MB: 4 s with the stream's reader. The lists are told by their opening brackets:
// a point has one, a triangle two, so every piece of the file knows from the number of them before it where in which
// list it begins. False, with nothing read, for a file that looks any other way: the stream reads it then.
bool readLists(const fileName& fName, geometricSurfacePatchList& patches, pointField& points,
               LongList<labelledTri>& triangles, std::string& rest)
{
    std::vector<char> text;
    {
        std::FILE* file = std::fopen(fName.c_str(), "rb");
        if( !file ) return false;
        std::fseek(file, 0, SEEK_END);
        const long size = std::ftell(file);
        std::fseek(file, 0, SEEK_SET);
        // (small ones: nothing to gain)
        if( size < 4000000 ) { std::fclose(file); return false; }
        text.resize(size + 1);
        const size_t got = std::fread(text.data(), 1, size, file);
        std::fclose(file);
        if( long(got) != size ) return false;
        text[size] = 0;
    }
    const char* const begin = text.data();
    const char* const end = begin + text.size() - 1;
    const auto space = [](const char c) { return c == ' ' || c == '\n' || c == '\t' || c == '\r'; };
    // the number of items of a list that begins at p, which goes to its opening bracket; -1: something else
    const auto listAt = [&](const char*& p) -> label
    {
        while( p < end && space(*p) ) ++p;
        label n = 0;
        if( !numberAt(p, n) || n < 0 ) return -1;
        while( p < end && space(*p) ) ++p;
        return p < end && *p == '(' ? n : label(-1);
    };
    const char* p = begin;
    if( listAt(p) < 0 ) return false;
    while( p < end && *p != ')' ) ++p;                      // (no brackets within the list of patches)
    if( p == end ) return false;
    const std::string patchText(begin, ++p);
    if( std::count(patchText.begin(), patchText.end(), '(') != 1 || patchText.find('/') != std::string::npos ) return false;
    const label nPoints = listAt(p);
    if( nPoints < 0 ) return false;
    const char* const from = p + 1;

    const label nPieces = 8*max(label(1), label(threadBudget::requested()));
    const long length = end - from;
    const auto pieceAt = [&](const label i) { return from + length*i/nPieces; };
    std::vector<long> open(nPieces + 1, 0);
    # ifdef USE_OMP
    # pragma omp parallel for num_threads(threadBudget::requested()) schedule(static)
    # endif
    for( label i = 0; i < nPieces; ++i ) open[i + 1] = std::count(pieceAt(i), pieceAt(i + 1), '(');
    for( label i = 0; i < nPieces; ++i ) open[i + 1] += open[i];
    // the place of the bracket with the number k after `from`
    const auto bracket = [&](const long k) -> const char*
    {
        if( k >= open[nPieces] ) return nullptr;
        const label i = label(std::upper_bound(open.begin(), open.end(), k) - open.begin()) - 1;
        const char* q = pieceAt(i);
        for( long at = open[i]; ; ++q ) if( *q == '(' && at++ == k ) return q;
    };
    const char* triList = bracket(nPoints);
    if( !triList ) return false;
    // (back to the number before it)
    const char* q = triList;
    while( q > from && *q != ')' ) --q;
    ++q;
    const char* const pointsEnd = q;
    const label nTri = listAt(q);
    if( nTri < 0 || q != triList ) return false;
    const long firstTri = long(nPoints) + 1;
    const char* after = nTri ? bracket(firstTri + 2*long(nTri) - 1) : triList;
    if( !after ) return false;
    for( label k = nTri ? 3 : 1; k > 0; ++after )           // (the last triangle's two, and the list's)
    {
        if( after >= end ) return false;
        if( *after == ')' ) --k;
    }

    points.setSize(nPoints);
    triangles.setSize(nTri);
    bool good = true;
    # ifdef USE_OMP
    # pragma omp parallel for num_threads(threadBudget::requested()) schedule(dynamic, 1) reduction(&& : good)
    # endif
    for( label i = 0; i < nPieces; ++i )
    {
        const char* const last = pieceAt(i + 1);
        long at = open[i];
        const auto next = [&](const char*& s, auto& x)
        {
            while( s < end && (space(*s) || *s == ')') ) ++s;
            return numberAt(s, x);
        };
        for( const char* s = pieceAt(i); s < last && good; ++s )
        {
            if( *s != '(' ) continue;
            const long k = at++;
            const char* r = s + 1;
            if( k < nPoints )
            {
                scalar x[3];
                for( label d = 0; d < 3; ++d ) if( !next(r, x[d]) ) good = false;
                while( r < end && space(*r) ) ++r;
                if( *r != ')' ) good = false;
                if( good ) points[k] = point(x[0], x[1], x[2]);
            }
            else if( k >= firstTri && k < firstTri + 2*long(nTri) && (k - firstTri) % 2 )
            {
                label x[4];
                for( label d = 0; d < 4; ++d ) if( !next(r, x[d]) ) good = false;
                while( r < end && space(*r) ) ++r;
                if( *r != ')' ) good = false;
                if( good ) triangles[(k - firstTri)/2] = labelledTri(x[0], x[1], x[2], x[3]);
            }
        }
    }
    if( !good || pointsEnd == from ) { points.clear(); triangles.clear(); return false; }
    IStringStream named(patchText);
    named >> patches;
    rest.assign(after, end);
    return true;
}
}

void triSurf::readFromFTR(const fileName& fName)
{
    std::string rest;
    if( readLists(fName, triSurfFacets::patches_, triSurfPoints::points_, triSurfFacets::triangles_, rest) )
        return;

    IFstream fStream(fName);

    fStream >> triSurfFacets::patches_;

    fStream >> triSurfPoints::points_;

    fStream >> triSurfFacets::triangles_;
}

void triSurf::writeToFTR(const fileName& fName) const
{
    OFstream fStream(fName);

    fStream << triSurfFacets::patches_;

    fStream << nl;

    fStream << triSurfPoints::points_;

    fStream << nl;

    fStream << triSurfFacets::triangles_;
}

void triSurf::readFromFMS(const fileName& fName)
{
    std::string rest;
    autoPtr<Istream> streamPtr;
    if( readLists(fName, triSurfFacets::patches_, triSurfPoints::points_, triSurfFacets::triangles_, rest) )
        streamPtr.reset(new IStringStream(rest));
    else
    {
        streamPtr.reset(new IFstream(fName));

        //- read the list of patches defined on the surface mesh
        streamPtr() >> triSurfFacets::patches_;

        //- read points
        streamPtr() >> triSurfPoints::points_;

        //- read surface triangles
        streamPtr() >> triSurfFacets::triangles_;
    }
    Istream& fStream = streamPtr();

    //- read feature edges
    fStream >> triSurfFeatureEdges::featureEdges_;

    List<meshSubset> subsets;

    //- read point subsets
    fStream >> subsets;
    forAll(subsets, subsetI)
        triSurfPoints::pointSubsets_.insert(subsetI, subsets[subsetI]);

    subsets.clear();

    //- read facet subsets
    fStream >> subsets;
    forAll(subsets, subsetI)
        triSurfFacets::facetSubsets_.insert(subsetI, subsets[subsetI]);

    subsets.clear();

    //- read subsets on feature edges
    fStream >> subsets;
    forAll(subsets, subsetI)
        triSurfFeatureEdges::featureEdgeSubsets_.insert
        (
            subsetI,
            subsets[subsetI]
        );
}

void triSurf::writeToFMS(const fileName& fName) const
{
    OFstream fStream(fName);

    //- write patches
    fStream << triSurfFacets::patches_;

    fStream << nl;

    //- write points
    fStream << triSurfPoints::points_;

    fStream << nl;

    //- write triangles
    fStream << triSurfFacets::triangles_;

    fStream << nl;

    //- write feature edges
    fStream << triSurfFeatureEdges::featureEdges_;

    fStream << nl;

    //- write point subsets
    List<meshSubset> subsets;
    label i(0);
    subsets.setSize(pointSubsets_.size());
    forAllConstIter(Map<meshSubset>, pointSubsets_, it)
        subsets[i++] = it();
    fStream << subsets;

    fStream << nl;

    //- write subsets of facets
    subsets.setSize(triSurfFacets::facetSubsets_.size());
    i = 0;
    forAllConstIter(Map<meshSubset>, triSurfFacets::facetSubsets_, it)
        subsets[i++] = it();
    fStream << subsets;

    fStream << nl;

    //- write subets of feature edges
    subsets.setSize(triSurfFeatureEdges::featureEdgeSubsets_.size());
    i = 0;
    forAllConstIter
    (
        Map<meshSubset>,
        triSurfFeatureEdges::featureEdgeSubsets_,
        it
    )
        subsets[i++] = it();
    fStream << subsets;
}

void triSurf::topologyCheck()
{
    const pointField& pts = this->points();
    const LongList<labelledTri>& trias = this->facets();

    //- check for inf and nan points
    # ifdef USE_OMP
    # pragma omp parallel for schedule(dynamic, 100)
    # endif
    forAll(pts, pointI)
    {
        const point& p = pts[pointI];

        if( help::isnan(p) || help::isinf(p) )
        {
            # ifdef USE_OMP
            # pragma omp critical
            # endif
            {
                FatalErrorIn
                (
                    "void triSurf::topologyCheck()"
                ) << "Point " << pointI << " has invalid coordinates "
                  << p << exit(FatalError);
            }
        }
    }

    //- check whether the nodes are within the scope
    //- report duplicate nodes in the same triangle
    # ifdef USE_OMP
    # pragma omp parallel for schedule(dynamic, 100)
    # endif
    forAll(trias, triI)
    {
        const labelledTri& ltri = trias[triI];

        forAll(ltri, pI)
        {
            if( ltri[pI] < 0 || (ltri[pI] >= pts.size()) )
            {
                # ifdef USE_OMP
                # pragma omp critical
                # endif
                FatalErrorIn
                (
                    "void triSurf::topologyCheck()"
                ) << "Point " << ltri[pI] << " in triangle " << ltri
                  << " is out of scope 0 " << pts.size() << exit(FatalError);
            }

            if( ltri[pI] == ltri[(pI+1)%3] || ltri[pI] == ltri[(pI+2)%3] )
            {
                # ifdef USE_OMP
                # pragma omp critical
                # endif
                WarningIn
                (
                    "void triSurf::topologyCheck()"
                ) << "Triangle " << ltri << " has duplicated points. "
                  << "This may cause problems in the meshing process!" << endl;
            }
        }
    }

    //- check feature edges
    const edgeLongList& featureEdges = this->featureEdges();

    # ifdef USE_OMP
    # pragma omp parallel for schedule(dynamic, 100)
    # endif
    forAll(featureEdges, eI)
    {
        const edge& fe = featureEdges[eI];

        forAll(fe, pI)
        {
            if( fe[pI] < 0 || (fe[pI] >= pts.size()) )
            {
                # ifdef USE_OMP
                # pragma omp critical
                # endif
                FatalErrorIn
                (
                    "void triSurf::topologyCheck()"
                ) << "Feature edge " << fe << " point " << fe[pI]
                  << " is out of scope 0 " << pts.size() << exit(FatalError);
            }
        }

        if( fe.start() == fe.end() )
        {
            # ifdef USE_OMP
            # pragma omp critical
            # endif
            WarningIn
            (
                "void triSurf::topologyCheck()"
            ) << "Feature edge " << fe << " has duplicated points. "
              << "This may cause problems in the meshing process!" << endl;
        }
    }

    //- check point subsets
    DynList<label> subsetIds;
    this->pointSubsetIndices(subsetIds);
    forAll(subsetIds, i)
    {
        labelLongList elmts;
        this->pointsInSubset(subsetIds[i], elmts);

        forAll(elmts, elmtI)
        {
            const label elI = elmts[elmtI];

            if( elI < 0 || elI >= pts.size() )
            {
                # ifdef USE_OMP
                # pragma omp critical
                # endif
                FatalErrorIn
                (
                    "void triSurf::topologyCheck()"
                ) << "Point " << elI << " in point subset "
                  << this->pointSubsetName(subsetIds[i])
                  << " is out of scope 0 " << pts.size() << exit(FatalError);
            }
        }
    }

    //- check face subsets
    subsetIds.clear();
    this->facetSubsetIndices(subsetIds);
    forAll(subsetIds, i)
    {
        labelLongList elmts;
        this->facetsInSubset(subsetIds[i], elmts);

        forAll(elmts, elmtI)
        {
            const label elI = elmts[elmtI];

            if( elI < 0 || elI >= trias.size() )
            {
                # ifdef USE_OMP
                # pragma omp critical
                # endif
                FatalErrorIn
                (
                    "void triSurf::topologyCheck()"
                ) << "Triangle " << elI << " in facet subset "
                  << this->facetSubsetName(subsetIds[i])
                  << " is out of scope 0 " << trias.size() << exit(FatalError);
            }
        }
    }

    //- check feature edge subsets
    subsetIds.clear();
    this->edgeSubsetIndices(subsetIds);
    forAll(subsetIds, i)
    {
        labelLongList elmts;
        this->edgesInSubset(subsetIds[i], elmts);

        forAll(elmts, elmtI)
        {
            const label elI = elmts[elmtI];

            if( elI < 0 || elI >= featureEdges.size() )
            {
                # ifdef USE_OMP
                # pragma omp critical
                # endif
                FatalErrorIn
                (
                    "void triSurf::topologyCheck()"
                ) << "Feature edge " << elI << " in edge subset "
                  << this->edgeSubsetName(subsetIds[i])
                  << " is out of scope 0 " << featureEdges.size()
                  << exit(FatalError);
            }
        }
    }
}

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

triSurf::triSurf()
:
    triSurfPoints(),
    triSurfFacets(),
    triSurfFeatureEdges(),
    triSurfAddressing(triSurfPoints::points_, triSurfFacets::triangles_)
{}

//- Construct from parts
triSurf::triSurf
(
    const LongList<labelledTri>& triangles,
    const geometricSurfacePatchList& patches,
    const edgeLongList& featureEdges,
    const pointField& points
)
:
    triSurfPoints(points),
    triSurfFacets(triangles, patches),
    triSurfFeatureEdges(featureEdges),
    triSurfAddressing(triSurfPoints::points_, triSurfFacets::triangles_)
{
    topologyCheck();
}

//- Read from file
triSurf::triSurf(const fileName& fName)
:
    triSurfPoints(),
    triSurfFacets(),
    triSurfFeatureEdges(),
    triSurfAddressing(triSurfPoints::points_, triSurfFacets::triangles_)
{
    readSurface(fName);

    topologyCheck();
}

// * * * * * * * * * * * * * * * * Destructor  * * * * * * * * * * * * * * * //

triSurf::~triSurf()
{}

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

void triSurf::readSurface(const fileName& fName)
{
    if( fName.ext() == "fms" || fName.ext() == "FMS" )
    {
        readFromFMS(fName);
    }
    else if( fName.ext() == "ftr" || fName.ext() == "FTR" )
    {
        readFromFTR(fName);
    }
    else
    {
        triSurface copySurface(fName);

        //- copy the points
        triSurfPoints::points_.setSize(copySurface.points().size());
        forAll(copySurface.points(), pI)
            triSurfPoints::points_[pI] = copySurface.points()[pI];

        //- copy the triangles
        triSurfFacets::triangles_.setSize(copySurface.size());
        forAll(copySurface, tI)
            triSurfFacets::triangles_[tI] = copySurface[tI];

        //- copy patches
        triSurfFacets::patches_ = copySurface.patches();

        // The exchange readers in OpenFOAM 13/14 synthesize "empty" where
        // the file supplies no OpenFOAM boundary type. Preserve genuine
        // native types (including compressed FTR) and meshDict overrides.
        const word format = fName.ext() == "gz" ? fName.lessExt().ext() : fName.ext();
        const bool geometryOnly =
            format == "stl" || format == "stlb" || format == "obj"
         || format == "gts" || format == "off" || format == "tri"
         || format == "ac" || format == "nas" || format == "vtk";
        if( geometryOnly )
            forAll(triSurfFacets::patches_, i)
                if( triSurfFacets::patches_[i].geometricType() == "empty" )
                    triSurfFacets::patches_[i].geometricType() = "patch";
    }
}

void triSurf::writeSurface(const fileName& fName) const
{
    if( fName.ext() == "fms" || fName.ext() == "FMS" )
    {
        writeToFMS(fName);
    }
    else if( fName.ext() == "ftr" || fName.ext() == "FTR" )
    {
        writeToFTR(fName);
    }
    else
    {
        const pointField& pts = this->points();
        const LongList<labelledTri>& facets = this->facets();
        const geometricSurfacePatchList& patches = this->patches();

        List<labelledTri> newTrias(facets.size());
        forAll(facets, tI)
            newTrias[tI] = facets[tI];

        triSurface newSurf(newTrias, patches, pts);
        newSurf.write(fName);
    }
}

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace Foam

// ************************************************************************* //
