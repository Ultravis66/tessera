/*---------------------------------------------------------------------------*\
  Tessera: a cartesian mesher for OpenFOAM, based on cfMesh
  Copyright (C) 2026 Mitchell Stolk
  SPDX-License-Identifier: GPL-3.0-or-later
  This file is part of Tessera, free software under the GNU General Public
  License version 3 or (at your option) any later version: see COPYING.
\*---------------------------------------------------------------------------*/

/*---------------------------------------------------------------------------*\
    writeAsciiListParallel: a long list written in ASCII with the text of its
    entries made on several threads.

    The file is the same, byte for byte, as OpenFOAM's own operator<< for a
    UList writes it: the size and the brackets are written by OpenFOAM, every
    entry by OpenFOAM's own operator<< for it, into a string stream with the
    precision and flags of the file; the pieces are put into the file in the
    order of the list. Before it is used the result is compared with
    OpenFOAM's own writer on the first entries of the list; a short or uniform
    list, a list of a contiguous type in binary (one block, already fast), a
    stream that is not a std::ostream, or any difference in that comparison:
    false, and the caller writes the list the usual way. (A list of faces in
    binary is written entry by entry by OpenFOAM too, and is made here the
    same way.)
\*---------------------------------------------------------------------------*/

#ifndef asciiListWriter_H
#define asciiListWriter_H

#include "UList.H"
#include "SubList.H"
#include "OSstream.H"
#include "OStringStream.H"
#include "OFstream.H"
#include "token.H"
#include "labelIOList.H"
#include "threadBudget.H"

#include <string>
#include <vector>

# ifdef USE_OMP
#include <omp.h>
# endif

namespace Foam
{

namespace asciiListWriterDetail
{

//- the text of entries [start, end) as OpenFOAM writes them in a long list
template<class T>
inline std::string entriesText
(
    const UList<T>& L, const label start, const label end,
    const IOstream::streamFormat format, const int precision,
    const std::ios_base::fmtflags flags
)
{
    OStringStream oss(format);
    oss.precision(precision);
    oss.stdStream().flags(flags);
    for( label i = start; i < end; ++i )
        oss << nl << L[i];
    return oss.str();
}

} // End namespace asciiListWriterDetail


template<class T>
inline bool writeAsciiListParallel(Ostream& os, const UList<T>& L)
{
    # ifndef USE_OMP
    return false;
    # else
    // ASCII; or binary for a list of lists (faces), which OpenFOAM also
    // writes entry by entry (a list of a contiguous type is one block there)
    const bool ascii = os.format() == IOstream::ASCII;
    if( (!ascii && contiguous<T>()) || L.size() < 100000 )
        return false;
    OSstream* osp = dynamic_cast<OSstream*>(&os);
    if( !osp )
        return false;
    // (a file or a string only: a stream that adds text of its own when it
    // writes, as Pout's processor prefix, is written entry by entry)
    if( !dynamic_cast<OFstream*>(&os) && !dynamic_cast<OStringStream*>(&os) )
        return false;
    const int nThreads = threadBudget::requested();
    if( nThreads < 2 )
        return false;

    const int precision = osp->precision();
    const std::ios_base::fmtflags flags = osp->stdStream().flags();
    const label n = L.size();

    // a uniform list is written another way (only lists of contiguous types)
    if( contiguous<T>() )
    {
        bool uniform = true;
        # pragma omp parallel for num_threads(nThreads) schedule(static) \
            reduction(&& : uniform)
        for( label i = 1; i < n; ++i )
            if( L[i] != L[0] )
                uniform = false;
        if( uniform )
            return false;
    }

    // OpenFOAM's own text of the first entries against this writer's
    {
        const label nTest = 32;
        const SubList<T> head(L, nTest, 0);
        OStringStream stock(os.format());
        stock.precision(precision);
        stock.stdStream().flags(flags);
        stock << head;
        OStringStream mine(os.format());
        mine.precision(precision);
        mine.stdStream().flags(flags);
        mine << nl << nTest << nl << token::BEGIN_LIST;
        mine.stdStream()
            << asciiListWriterDetail::entriesText(L, 0, nTest, os.format(), precision, flags);
        mine << nl << token::END_LIST << nl;
        if( stock.str() != mine.str() )
            return false;
    }

    // Write size and start delimiter (as UList's operator<<)
    os << nl << n << nl << token::BEGIN_LIST;

    // the entries, in pieces made on the threads and written in order; a
    // batch of pieces at a time keeps the memory small
    const label pieceSize = 16384;
    const label nPieces = (n + pieceSize - 1)/pieceSize;
    const label batch = 8*nThreads;
    std::vector<std::string> text(batch);
    std::ostream& out = osp->stdStream();
    for( label first = 0; first < nPieces; first += batch )
    {
        const label last = Foam::min(first + batch, nPieces);
        # pragma omp parallel for num_threads(nThreads) schedule(dynamic, 1)
        for( label p = first; p < last; ++p )
        {
            const label start = p*pieceSize;
            const label end = Foam::min(start + pieceSize, n);
            text[p - first] = asciiListWriterDetail::entriesText
            (
                L, start, end, os.format(), precision, flags
            );
        }
        for( label p = first; p < last; ++p )
        {
            out.write(text[p - first].data(), text[p - first].size());
            std::string().swap(text[p - first]);
        }
    }

    // Write end delimiter
    os << nl << token::END_LIST << nl;
    os.check("writeAsciiListParallel(Ostream&, const UList&)");
    return true;
    # endif
}

//- A labelIOList (owner, neighbour) whose ASCII file is written as above
class asciiParallelLabelIOList
:
    public labelIOList
{
public:

    asciiParallelLabelIOList(const IOobject& io, const label size)
    :
        labelIOList(io, size)
    {}

    virtual bool writeData(Ostream& os) const
    {
        if( !writeAsciiListParallel(os, static_cast<const labelUList&>(*this)) )
            os << static_cast<const labelList&>(*this);
        return os.good();
    }
};

} // End namespace Foam

#endif
