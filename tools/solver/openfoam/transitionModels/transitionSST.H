/*---------------------------------------------------------------------------*\
  Tessera: add-on library for OpenFOAM
  Derived from OpenFOAM's kOmegaSSTLM,
      Copyright (C) The OpenFOAM Foundation
  Modifications Copyright (C) 2026 Mitchell Stolk
  SPDX-License-Identifier: GPL-3.0-or-later
-------------------------------------------------------------------------------
License
    This file is part of Tessera. It is a modified version of a file of
    OpenFOAM, which is free software under the same licence.

    This file is free software: you can redistribute it and/or modify it
    under the terms of the GNU General Public License as published by
    the Free Software Foundation, either version 3 of the License, or
    (at your option) any later version.

    This file is distributed in the hope that it will be useful, but
    WITHOUT ANY WARRANTY; without even the implied warranty of
    MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the GNU
    General Public License for more details.

    You should have received a copy of the GNU General Public License
    along with this file.  If not, see <http://www.gnu.org/licenses/>.
\*---------------------------------------------------------------------------*/

/*---------------------------------------------------------------------------*\
    transitionSST: OpenFOAM's k-omega SST with laminar-turbulent transition
    (kOmegaSSTLM: Langtry and Menter 2009, gamma and Re-theta) with two changes.

    1. The speed. The model takes the turbulence intensity and the thickness of
       the boundary layer from |U|, the speed of the fluid. In a rotating frame
       (MRF) OpenFOAM's U is the absolute velocity, but a blade meets the
       relative one: a propeller at 0.7 of its radius saw 4.5 m/s instead of
       9.4, twice the turbulence intensity, and turned turbulent too early.
       Here it is U less the frame's velocity in the cells of a frame. The
       velocity gradients stay those of U: strain and vorticity against the
       undisturbed fluid, which has none in either frame.
    2. The free stream's turbulence can be held. k and omega set at an inlet die
       away on the way to the body, by a lot when it is far. With kFreeStream and
       omegaFreeStream (both above 0) each equation gets a constant source equal
       to its own decay at those values (Spalart and Rumsey, AIAA Journal 45
       (10), 2007), so the values set are the values that arrive. In a boundary
       layer, where k and omega are much larger, the sources do not matter.

    Without a frame and without the two values it is kOmegaSSTLM.

        RAS
        {
            model             transitionSST;
            kFreeStream       3e-3;     // optional, m2/s2
            omegaFreeStream   280;      // optional, 1/s
        }

    Not for a mesh that moves (the speed is not taken relative to the mesh).
\*---------------------------------------------------------------------------*/

#ifndef transitionSST_H
#define transitionSST_H

#include "kOmegaSSTLM.H"

namespace Foam
{
namespace RASModels
{

template<class BasicMomentumTransportModel>
class transitionSST
:
    public kOmegaSSTLM<BasicMomentumTransportModel>
{
protected:

    // Protected data

        //- The free stream's turbulence to hold (0: let it die away)
        dimensionedScalar kFreeStream_;
        dimensionedScalar omegaFreeStream_;


    // Protected member functions

        //- The velocity relative to the rotating frame, where there is one
        tmp<volVectorField> relativeU() const;

        //- Sources that balance the free stream's own decay
        virtual tmp<fvScalarMatrix> kSource() const;
        virtual tmp<fvScalarMatrix> omegaSource() const;

        //- The free stream's blending function as OpenFOAM 14 has it: 13 divides
        //  by the vorticity, which is 0 in a uniform flow
        tmp<volScalarField::Internal> Fthetat
        (
            const volScalarField::Internal& Us,
            const volScalarField::Internal& Omega,
            const volScalarField::Internal& nu
        ) const;

        //- The intermittency and Re-theta equations, with the relative speed
        void correctReThetatGammaInt();


public:

    typedef typename BasicMomentumTransportModel::alphaField alphaField;
    typedef typename BasicMomentumTransportModel::rhoField rhoField;

    TypeName("transitionSST");

    transitionSST
    (
        const alphaField& alpha,
        const rhoField& rho,
        const volVectorField& U,
        const surfaceScalarField& alphaRhoPhi,
        const surfaceScalarField& phi,
        const viscosity& viscosity,
        const word& type = typeName
    );

    transitionSST(const transitionSST&) = delete;

    virtual ~transitionSST()
    {}

    virtual bool read();

    virtual void correct();

    void operator=(const transitionSST&) = delete;
};

} // End namespace RASModels
} // End namespace Foam

#ifdef NoRepository
    #include "transitionSST.C"
#endif

#endif
