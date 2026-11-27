/*---------------------------------------------------------------------------*\
  =========                 |
  \\      /  F ield         | OpenFOAM: The Open Source CFD Toolbox
   \\    /   O peration     | Website:  https://openfoam.org
    \\  /    A nd           | Copyright (C) 2023-2025 OpenFOAM Foundation
     \\/     M anipulation  |
-------------------------------------------------------------------------------
License
    This file is part of OpenFOAM.

    OpenFOAM is free software: you can redistribute it and/or modify it
    under the terms of the GNU General Public License as published by
    the Free Software Foundation, either version 3 of the License, or
    (at your option) any later version.

    OpenFOAM is distributed in the hope that it will be useful, but WITHOUT
    ANY WARRANTY; without even the implied warranty of MERCHANTABILITY or
    FITNESS FOR A PARTICULAR PURPOSE.  See the GNU General Public License
    for more details.

    You should have received a copy of the GNU General Public License
    along with OpenFOAM.  If not, see <http://www.gnu.org/licenses/>.

\*---------------------------------------------------------------------------*/

#include "densityFluid.H"
#include "fvcSmooth.H"

// * * * * * * * * * * * * * Private Member Functions  * * * * * * * * * * * //

void Foam::solvers::densityFluid::setRDeltaT(const surfaceScalarField& amaxSf)
{
    volScalarField& rDeltaT = trDeltaT.ref();

    const dictionary& pimpleDict = pimple.dict();

    // (the automatic Courant number of the implicit step, where asked for)
    const scalar maxCo
    (
        autoCfl_ ? cfl_ : pimpleDict.lookupOrDefault<scalar>("maxCo", 0.8)
    );

    const scalar rDeltaTSmoothingCoeff
    (
        pimpleDict.lookupOrDefault<scalar>
        (
            "rDeltaTSmoothingCoeff",
            0.02
        )
    );

    // Set the reciprocal time-step from the local Courant number
    rDeltaT.internalFieldRef() = fvc::surfaceSum(amaxSf)/((2*maxCo)*mesh.V());

    // Clip to user-defined maximum and minimum time-steps
    scalar minRDeltaT = gMin(rDeltaT.primitiveField());
    if (pimpleDict.found("maxDeltaT") || minRDeltaT < rootVSmall)
    {
        const scalar clipRDeltaT = 1/pimpleDict.lookup<scalar>("maxDeltaT");
        rDeltaT.max(clipRDeltaT);
        minRDeltaT = max(minRDeltaT, clipRDeltaT);
    }
    if (pimpleDict.found("minDeltaT"))
    {
        const scalar clipRDeltaT = 1/pimpleDict.lookup<scalar>("minDeltaT");
        rDeltaT.min(clipRDeltaT);
        minRDeltaT = min(minRDeltaT, clipRDeltaT);
    }

    Info<< "Flow time scale min/max = "
        << gMin(1/rDeltaT.primitiveField()) << ", " << 1/minRDeltaT << endl;

    // Update the boundary values of the reciprocal time-step
    rDeltaT.correctBoundaryConditions();

    fvc::smooth(rDeltaT, rDeltaTSmoothingCoeff);

    Info<< "Smoothed flow time scale min/max = "
        << gMin(1/rDeltaT.primitiveField())
        << ", " << gMax(1/rDeltaT.primitiveField()) << endl;
}


void Foam::solvers::densityFluid::readCfl()
{
    const dictionary& pimpleDict = pimple.dict();

    if (!implicit_ || !pimpleDict.found("cflMax"))
    {
        if (!implicit_ && pimpleDict.found("cflMax") && resPrev_ < 0)
        {
            // (said once: resPrev_ marks it)
            resPrev_ = 0;
            WarningInFunction
                << "cflStart, cflMin and cflMax act with the implicit step"
                << " only (PIMPLE { implicit yes; }); maxCo is used" << endl;
        }
        autoCfl_ = false;
        return;
    }

    // (read every step, so they can be changed while the case runs)
    cflMax_ = pimpleDict.lookup<scalar>("cflMax");
    maxUpdate_ = pimpleDict.lookupOrDefault<scalar>("maxUpdate", 0.2);
    cflMin_ = min(pimpleDict.lookupOrDefault<scalar>("cflMin", 1.0), cflMax_);
    cflStart_ =
        min
        (
            max(pimpleDict.lookupOrDefault<scalar>("cflStart", cflMin_), cflMin_),
            cflMax_
        );

    if (cflMin_ <= 0)
    {
        FatalErrorInFunction
            << "cflMin must be above 0 (cflStart " << cflStart_
            << ", cflMin " << cflMin_ << ", cflMax " << cflMax_ << ")"
            << exit(FatalError);
    }

    if (!autoCfl_)
    {
        // the first step with it: from the starting value
        autoCfl_ = true;
        cfl_ = cflStart_;
        resPrev_ = -1;
        resTopRho_ = resTopU_ = resTopE_ = 0;
        cflBad_ = great;
        relaxNeed_ = 4;
        winSum_ = 0;
        winN_ = winRises_ = goodWindows_ = 0;
        trialHalvings_ = 0;
        trialFrom_ = trialRate_ = 0;
        patternsOff_ = 0;
        patternsOffNext_ = 200;
    }

    cfl_ = min(max(cfl_, cflMin_), cflMax_);
}


void Foam::solvers::densityFluid::updateCfl
(
    const scalar resRho,
    const scalar resU,
    const scalar resE,
    const label nDanger,
    const label nBig,
    const label nMid,
    const scalar chgMax,
    const label nCells,
    const label nGuarded
)
{
    if (!autoCfl_)
    {
        return;
    }

    // One number for the three residuals: each against the largest it has
    // had in this run (so none counts by its units), the largest of the three
    resTopRho_ = max(resTopRho_, resRho);
    resTopU_ = max(resTopU_, resU);
    resTopE_ = max(resTopE_, resE);

    const scalar res =
        max
        (
            resRho/max(resTopRho_, vSmall),
            max(resU/max(resTopU_, vSmall), resE/max(resTopE_, vSmall))
        );

    const scalar used = cfl_;
    word what("first step");

    // The rule. The Courant number is pushed towards cflMax all the time and
    // taken down, not below cflMin, when a step was too long.
    //
    // Every step, the size of the change the step wanted says so first (SU2
    // and the commercial solvers judge by it): where more than a few cells
    // (one in a thousand) wanted their density or pressure changed by over
    // maxUpdate, the Courant number comes down in proportion (maxUpdate
    // over the largest change wanted, between 0.5 and 0.9 a step); where
    // that many wanted over half of maxUpdate it is held; otherwise it
    // rises by as much as the residual fell, 5 to 30 % a step. It is halved
    // when the residual more than doubled, or when in that many cells the
    // change would not have left them positive or a provisional state in
    // the sweeps was not physical (in fewer cells it is held for the step:
    // their own change is scaled back, and single cells must not set the
    // step of the whole mesh).
    //
    // The residual's history is used for one thing only, and with a check.
    // Fifty steps over which the residual did not come down by a factor 1.8
    // while going up and down (a quarter of the steps up) or rising, once
    // it is below a tenth of its largest, MAY be a cycle of the implicit
    // sweep at too long a step (AUSM+-up with the K 5 limiter above 25: the
    // residual goes round at 0.1 to 0.4 % for ever), and may as well be the
    // flow's own slow waves (a channel at Mach 0.1: the residual swings
    // with the pressure waves at any Courant number, and comes down in the
    // mean). A shorter step tells the two apart: the number is halved and
    // the next fifty steps are measured, up to three times. Where the
    // residual then falls at least four times as fast and at least a decade
    // in 100 steps (a cycle that is broken converges at once; the slow
    // waves do neither) the step WAS too long: the number stays, and twice it is
    // remembered as too long (not approached nearer than half, that is,
    // not above the number that works; raised by a quarter after 200 good
    // steps, twice as many each time it is found too long again). Where
    // three halvings
    // change nothing it was not the step: the number goes back to where it
    // was, and the residual's history is not asked again for 200 steps,
    // twice as long after every such trial in vain (to 1600).
    //
    // (Before this check, a rise over ten steps or a fall slower than at a
    // lower number each took the number down for good: on the Mach 0.1 bump
    // it sat at 1 to 1.4 for 2000 steps, the residual down 1000-fold only
    // after 1590 steps; a fixed 20 does it in a third of that.)
    auto down = [&]()
    {
        cfl_ =
            max
            (
                cflMin_,
                cfl_*min(max(maxUpdate_/max(chgMax, vSmall), 0.5), 0.9)
            );
    };

    auto newWindow = [&]()
    {
        winSum_ = 0;
        winN_ = winRises_ = 0;
    };

    // (a few cells: at a corner or a starting shock single cells may want
    // more for many steps; their own change is scaled back and that is all)
    const label few = max(label(1), nCells/1000);
    const bool changesBig = maxUpdate_ > 0 && nBig >= few;
    const bool changesMid = maxUpdate_ > 0 && nBig + nMid >= few;

    // how high it may rise now: not during a trial, and not near a number
    // found too long
    const scalar cap =
        trialHalvings_ > 0
      ? used
      : min(cflMax_, cflBad_ < great ? max(cflMin_, 0.5*cflBad_) : cflMax_);

    if (nDanger + nGuarded >= few)
    {
        // in more than a few cells the whole change would not have left
        // density or pressure positive, or a provisional state in the
        // sweeps was not physical: the step was too long
        cfl_ = max(cflMin_, 0.5*cfl_);
        newWindow();
        what = "changes held back";
    }
    else if (res < 1e-10)
    {
        // (at rounding the residual only flickers: nothing to learn from it)
        what = "residual at rounding";
    }
    else if (resPrev_ <= 0)
    {
        // the first step: no residual to compare with yet, but the size of
        // the change it wanted is known
        if (changesBig)
        {
            down();
            what = "first step, changes above " + Foam::name(maxUpdate_);
        }
    }
    else
    {
        const scalar ratio = resPrev_/max(res, vSmall);     // > 1: falling

        if (ratio < 0.5)
        {
            // the residual has more than doubled: halved for now. Not
            // remembered as too long: on a real case (a compressor rotor
            // with its tip gap, shocks and turbulence) the residual doubles
            // in single steps now and then at any Courant number, and with
            // each such step remembered the number was held at its lowest
            // for a whole run.
            cfl_ = max(cflMin_, 0.5*used);
            newWindow();
            what = "residual jumped";
        }
        else
        {
            if (changesBig)
            {
                down();
                what = "changes above " + Foam::name(maxUpdate_);
            }
            else if (nDanger + nGuarded > 0)
            {
                // a few cells only (a corner, the foot of a shock): their
                // own change was scaled back; the number is held this step
                what = "changes held back in a few cells";
            }
            else if (ratio > 1)
            {
                what = "residual falling";
                if (changesMid)
                {
                    what = "residual falling, changes above "
                      + Foam::name(0.5*maxUpdate_);
                }
                else
                {
                    cfl_ = max(cfl_, min(cap, cfl_*min(max(ratio, 1.05), 1.3)));
                }
            }
            else
            {
                what = "residual rising";
            }

            // the window of fifty steps
            winSum_ += log(max(resPrev_, vSmall)/max(res, vSmall));
            if (ratio <= 1) winRises_++;
            if (patternsOff_ > 0) patternsOff_--;

            if (++winN_ >= 50)
            {
                const scalar rate = winSum_/winN_;
                const bool poor =
                    winSum_ < 0.25*log(10.0)
                 && (4*winRises_ >= winN_ || winSum_ <= 0);
                newWindow();

                if (trialHalvings_ > 0)
                {
                    // a trial: does the shorter step make the residual fall?
                    if (rate >= max(4*trialRate_, log(10.0)/100))
                    {
                        // (found too long a second time: asked again
                        // only after twice as many good steps)
                        relaxNeed_ =
                            cflBad_ < great
                          ? min(2*relaxNeed_, label(64))
                          : label(4);
                        cflBad_ = min(cflBad_, 2*used);
                        trialHalvings_ = 0;
                        patternsOffNext_ = 200;
                        goodWindows_ = 0;
                        what = "falls again with the shorter step: "
                          + Foam::name(2*used) + " was too long";
                    }
                    else if (trialHalvings_ < 3 && used > cflMin_*(1 + 1e-6))
                    {
                        cfl_ = max(cflMin_, 0.5*used);
                        trialHalvings_++;
                        what = "no better with the shorter step: halved again";
                    }
                    else
                    {
                        cfl_ = min(cflMax_, max(cfl_, trialFrom_));
                        trialHalvings_ = 0;
                        patternsOff_ = patternsOffNext_;
                        patternsOffNext_ = min(2*patternsOffNext_, label(1600));
                        what = "no better with shorter steps: back to "
                          + Foam::name(cfl_);
                    }
                }
                else if
                (
                    poor
                 && patternsOff_ == 0
                 && res < 0.1
                 && used > cflMin_*(1 + 1e-6)
                )
                {
                    trialFrom_ = used;
                    trialRate_ = max(rate, scalar(0));
                    trialHalvings_ = 1;
                    cfl_ = max(cflMin_, 0.5*used);
                    what = "residual not falling over fifty steps: "
                           "a shorter step is tried";
                }
                else if
                (
                    !poor && cflBad_ < great && ++goodWindows_ >= relaxNeed_
                )
                {
                    // enough good steps: a longer step may be tried again
                    cflBad_ *= 1.25;
                    if (0.5*cflBad_ >= cflMax_)
                    {
                        cflBad_ = great;
                        relaxNeed_ = 4;
                    }
                    goodWindows_ = 0;
                }
            }
        }
    }

    resPrev_ = res;

    Info<< "Courant number (automatic): " << used << " used, " << cfl_
        << " next (" << what << "; residual " << res
        << " of its largest; start " << cflStart_ << ", lowest " << cflMin_
        << ", highest " << cflMax_;
    if (cflBad_ < great)
    {
        Info<< "; " << cflBad_ << " was too long";
    }
    if (trialHalvings_ > 0)
    {
        Info<< "; trying shorter steps";
    }
    Info<< ")" << endl;
}


// ************************************************************************* //
