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

#ifndef matchingNames_H
#define matchingNames_H

#include "labelList.H"
#include "wordList.H"
#include "stringListOps.H"

namespace Foam
{

//- The numbers of the names a pattern matches, as findStrings gives them. A pattern without a special character
//  matches its own name alone, and is compared with them: a hull whose surface is split into 3123 patches had
//  each of these names tried against all the others as a regular expression, 1.6 s of one thread in every mesh.
template<class NameOf>
labelList matchingNames(const word& pattern, const label n, const NameOf& nameOf)
{
    if( pattern.empty() || pattern.find_first_of("\\^$.|?*+()[]{}") != std::string::npos )
    {
        wordList names(n);
        forAll(names, i) names[i] = nameOf(i);
        return findStrings(pattern, names);
    }
    labelList found(n);
    label nFound = 0;
    for( label i = 0; i < n; ++i ) if( nameOf(i) == pattern ) found[nFound++] = i;
    found.setSize(nFound);
    return found;
}

}

#endif
