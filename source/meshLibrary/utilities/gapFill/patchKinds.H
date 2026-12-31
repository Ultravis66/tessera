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

Class
    Foam::patchKinds

Description
    What the patch types in meshDict (renameBoundary) say of each patch of the
    surface; an STL carries none. A closed piece of the surface that is walls
    all over, through one that has an inlet or a far field, is a body in that
    domain however large it is (a block of terrain under a box, a wing through
    the whole far field), where shapes and sizes cannot tell the two apart.

\*---------------------------------------------------------------------------*/

#ifndef patchKinds_H
#define patchKinds_H

#include "triSurf.H"
#include "dictionary.H"
#include <string>
#include <vector>

namespace Foam
{

//- the entries of renameBoundary/newPatchNames: written as a dictionary, or as a list of entries
inline dictionary newPatchNamesAsked(const dictionary& meshDict)
{
    // schema-path: renameDict = /renameBoundary
    const dictionary renameDict = meshDict.subOrEmptyDict("renameBoundary");
    if( renameDict.isDict("newPatchNames") ) return renameDict.subDict("newPatchNames");
    dictionary names;
    if( renameDict.found("newPatchNames") )
    {
        const PtrList<entry> list(renameDict.lookup("newPatchNames"));
        forAll(list, i) if( list[i].isDict() ) names.add(list[i].keyword(), list[i].dict());
    }
    return names;
}

//- the type that each patch of the surface is given in the mesh, empty where the dictionary gives none
inline std::vector<word> patchTypesAsked(const triSurf& surf, const dictionary& meshDict)
{
    // schema-path: renameDict = /renameBoundary
    const dictionary renameDict = meshDict.subOrEmptyDict("renameBoundary");
    // schema-path: names = /renameBoundary/newPatchNames
    const dictionary names = newPatchNamesAsked(meshDict);
    word otherType;
    renameDict.readIfPresent("defaultType", otherType);
    std::vector<word> types(surf.patches().size());
    for( label r = 0; r < label(types.size()); ++r )
    {
        word name = surf.patches()[r].name();
        if( !names.isDict(name) )
        {
            // (a patch the mesher has split: name_<number>)
            const std::string::size_type us = name.rfind('_');
            if( us != std::string::npos && us > 0 && us + 1 < name.size()
             && name.find_first_not_of("0123456789", us + 1) == std::string::npos ) name = word(name.substr(0, us));
        }
        word type(otherType);
        if( names.isDict(name) ) names.subDict(name).readIfPresent("type", type);
        types[r] = type;
    }
    return types;
}

//- of each patch of the surface: 2 a wall, 1 something else, 0 no type is given
inline std::vector<char> patchKinds(const triSurf& surf, const dictionary& meshDict)
{
    std::vector<char> kind;
    for( const word& type : patchTypesAsked(surf, meshDict) ) kind.push_back(type.empty() ? 0 : type == "wall" ? 2 : 1);
    return kind;
}

} // End namespace Foam

#endif

// ************************************************************************* //
