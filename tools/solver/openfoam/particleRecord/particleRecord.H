/*---------------------------------------------------------------------------*\
  Tessera: add-on library for OpenFOAM
  Copyright (C) 2026 Mitchell Stolk
  SPDX-License-Identifier: GPL-3.0-or-later
-------------------------------------------------------------------------------
Class
    Foam::functionObjects::particleRecord

Description
    Writes the particles of the case's parcel clouds as points of one legacy
    VTK file (binary, one file also in a parallel run), at its own interval:
        postProcessing/<name>/<time>/<file>.vtk
    with U, d, age, nParticle, rho, active (0: stuck) and, for the clouds with
    heat, T. For the views recorded during a run; OpenFOAM itself saves
    particles only together with the whole solution.

    particles1
    {
        type            particleRecord;
        libs            ("libparticleRecord.so");
        file            layer1;         // name of the file, default particles
        writeControl    timeStep;
        writeInterval   10;
    }
\*---------------------------------------------------------------------------*/

#ifndef particleRecord_H
#define particleRecord_H

#include "fvMeshFunctionObject.H"
#include "DynamicList.H"
#include "vectorList.H"

namespace Foam
{
namespace functionObjects
{

class particleRecord
:
    public fvMeshFunctionObject
{
    //- Name of the file, without its ending
    word file_;

    //- What is written: positions, velocities, and the numbers by name
    struct points
    {
        DynamicList<vector> x, U;
        DynamicList<scalar> d, age, nParticle, rho, active, T;
    };

    //- Add the particles of the clouds of one kind; true if there is such a cloud
    template<class Parcel>
    bool add(points&) const;

    //- The same for the kinds that have a temperature
    template<class Parcel>
    bool addThermo(points&) const;

public:

    TypeName("particleRecord");

    particleRecord(const word& name, const Time& runTime, const dictionary&);

    particleRecord(const particleRecord&) = delete;

    virtual ~particleRecord()
    {}

    virtual bool read(const dictionary&);

    virtual wordList fields() const
    {
        return wordList::null();
    }

    virtual bool execute()
    {
        return true;
    }

    virtual bool write();

    void operator=(const particleRecord&) = delete;
};

}
}

#endif
