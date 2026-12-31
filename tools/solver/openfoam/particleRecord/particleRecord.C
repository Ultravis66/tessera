/*---------------------------------------------------------------------------*\
  Tessera: add-on library for OpenFOAM
  Copyright (C) 2026 Mitchell Stolk
  SPDX-License-Identifier: GPL-3.0-or-later
\*---------------------------------------------------------------------------*/

#include "particleRecord.H"
#include "OSspecific.H"
#include "OFstream.H"
#include "ListListOps.H"
#include "PstreamReduceOps.H"
#include "addToRunTimeSelectionTable.H"
#include "momentumCloud.H"
#include "collidingCloud.H"
#include "mppicCloud.H"
#include "thermoCloud.H"
#include "reactingCloud.H"
#include "reactingMultiphaseCloud.H"
#include "sprayCloud.H"

#include <fstream>

namespace Foam
{
namespace functionObjects
{
    defineTypeNameAndDebug(particleRecord, 0);
    addToRunTimeSelectionTable(functionObject, particleRecord, dictionary);
}

//- All ranks' values on the master, in one list
template<class Type>
static List<Type> together(const UList<Type>& mine)
{
    List<List<Type>> all(Pstream::nProcs());
    all[Pstream::myProcNo()] = mine;
    Pstream::gatherList(all);
    return
        ListListOps::combine<List<Type>>(all, accessOp<List<Type>>());
}

//- Legacy VTK keeps its numbers big-endian
static void put(std::ostream& os, const scalar value)
{
    const float f = float(value);
    const char* b = reinterpret_cast<const char*>(&f);
    #if __BYTE_ORDER__ == __ORDER_LITTLE_ENDIAN__
    const char s[4] = {b[3], b[2], b[1], b[0]};
    os.write(s, 4);
    #else
    os.write(b, 4);
    #endif
}

static void put(std::ostream& os, const List<vector>& v)
{
    forAll(v, i)
    {
        for (direction c = 0; c < 3; c++)
        {
            put(os, v[i][c]);
        }
    }
    os << "\n";
}

static void put(std::ostream& os, const word& name, const List<scalar>& v)
{
    os << name.c_str() << " 1 " << v.size() << " float\n";
    forAll(v, i)
    {
        put(os, v[i]);
    }
    os << "\n";
}
}


template<class Parcel>
bool Foam::functionObjects::particleRecord::add(points& p) const
{
    typedef lagrangian::Cloud<Parcel> cloudType;
    const HashTable<const cloudType*> clouds(mesh_.lookupClass<cloudType>());

    forAllConstIter(typename HashTable<const cloudType*>, clouds, c)
    {
        forAllConstIter(typename cloudType, *c(), i)
        {
            const Parcel& a = i();
            p.x.append(a.position(mesh_));
            p.U.append(a.U());
            p.d.append(a.d());
            p.age.append(a.age());
            p.nParticle.append(a.nParticle());
            p.rho.append(a.rho());
            p.active.append(a.moving() ? 1 : 0);
        }
    }

    return clouds.size();
}


template<class Parcel>
bool Foam::functionObjects::particleRecord::addThermo(points& p) const
{
    typedef lagrangian::Cloud<Parcel> cloudType;
    const HashTable<const cloudType*> clouds(mesh_.lookupClass<cloudType>());

    forAllConstIter(typename HashTable<const cloudType*>, clouds, c)
    {
        forAllConstIter(typename cloudType, *c(), i)
        {
            p.T.append(i().T());
        }
    }

    return add<Parcel>(p);
}


Foam::functionObjects::particleRecord::particleRecord
(
    const word& name,
    const Time& runTime,
    const dictionary& dict
)
:
    fvMeshFunctionObject(name, runTime, dict),
    file_("particles")
{
    read(dict);
}


bool Foam::functionObjects::particleRecord::read(const dictionary& dict)
{
    file_ = dict.lookupOrDefault<word>("file", "particles");
    return fvMeshFunctionObject::read(dict);
}


bool Foam::functionObjects::particleRecord::write()
{
    points p;

    add<momentumParcel>(p);
    add<collidingParcel>(p);
    add<mppicParcel>(p);
    const bool hot =
        addThermo<thermoParcel>(p)
      | addThermo<reactingParcel>(p)
      | addThermo<reactingMultiphaseParcel>(p)
      | addThermo<sprayParcel>(p);

    const List<vector> x(together(p.x)), U(together(p.U));
    const List<scalar> d(together(p.d)), age(together(p.age));
    const List<scalar> nParticle(together(p.nParticle)), rho(together(p.rho));
    const List<scalar> active(together(p.active)), T(together(p.T));

    if (!Pstream::master())
    {
        return true;
    }

    const fileName folder
    (
        time_.globalPath()/"postProcessing"
       /(mesh_.name() == polyMesh::defaultRegion ? word::null : mesh_.name())
       /name()/time_.name()
    );
    mkDir(folder);

    std::ofstream os((folder/(file_ + ".vtk")).c_str(), std::ios::binary);
    os  << "# vtk DataFile Version 2.0\nparticles\nBINARY\nDATASET POLYDATA\n"
        << "POINTS " << x.size() << " float\n";
    put(os, x);

    // (the temperature is there for every particle, or it is left out)
    const bool warm = hot && T.size() == x.size();
    os  << "POINT_DATA " << x.size() << "\nFIELD attributes "
        << (warm ? 7 : 6) << "\n"
        << "U 3 " << U.size() << " float\n";
    put(os, U);
    put(os, "d", d);
    put(os, "age", age);
    put(os, "nParticle", nParticle);
    put(os, "rho", rho);
    put(os, "active", active);
    if (warm)
    {
        put(os, "T", T);
    }

    return true;
}
