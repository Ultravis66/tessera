/*---------------------------------------------------------------------------*\
    bodyFixedMotionTest: drives OpenFOAM's rigid body (sixDoFRigidBodyMotion)
    by itself, without a mesh or a flow, to test a solver or a constraint.

        bodyFixedMotionTest <dictionary>

    The dictionary is what a mover in constant/dynamicMeshDict holds (mass,
    centreOfMass, momentOfInertia, orientation, velocity, angularMomentum,
    solver, constraints, libs), with

        testDeltaT      0.001;      // time step
        testSteps       1000;
        testIterations  1;          // calls of the solver per step (the
                                    // flow solver's outer iterations)
        testForce       (0 0 0);    // on the body, in the model's axes
        testTorque      (0 0 0);    // about its centre, in the model's axes

    Each step prints one line

        STATE time  x y z  vx vy vz  wx wy wz  Qxx Qxy Qxz Qyx ... Qzz

    with the centre of rotation, the velocity, the rate of turning (in the
    model's axes) and the orientation (body to model).
\*---------------------------------------------------------------------------*/
#include "sixDoFRigidBodyMotion.H"
#include "IFstream.H"
#include "dictionary.H"
#include "dlLibraryTable.H"
#include <cstdio>

using namespace Foam;

int main(int argc, char *argv[])
{
    if (argc < 2)
    {
        Info<< "usage: bodyFixedMotionTest <dictionary>" << endl;
        return 1;
    }

    IFstream is(argv[1]);
    if (!is.good())
    {
        Info<< "cannot read " << argv[1] << endl;
        return 1;
    }
    const dictionary dict(is);

    if (dict.found("libs"))
    {
        libs.open(dict, "libs");
    }

    sixDoFRigidBodyMotion motion(dict, dict);

    const scalar dt = dict.lookup<scalar>("testDeltaT");
    const label nSteps = dict.lookup<label>("testSteps");
    const label nIter = dict.lookupOrDefault<label>("testIterations", 1);
    const vector f = dict.lookupOrDefault<vector>("testForce", vector::zero);
    const vector tau = dict.lookupOrDefault<vector>("testTorque", vector::zero);

    for (label i = 1; i <= nSteps; ++i)
    {
        motion.newTime();
        for (label k = 0; k < nIter; ++k)
        {
            motion.update(k == 0, f, tau, dt, dt);
        }
        const sixDoFRigidBodyMotion& body = motion;     // the read-only accessors
        const point& x = body.centreOfRotation();
        const vector& v = body.v();
        const vector w = body.omega();
        const tensor& Q = body.orientation();
        std::printf
        (
            "STATE %.12g  %.12g %.12g %.12g  %.12g %.12g %.12g  %.12g %.12g %.12g"
            "  %.12g %.12g %.12g %.12g %.12g %.12g %.12g %.12g %.12g\n",
            double(i*dt),
            double(x.x()), double(x.y()), double(x.z()),
            double(v.x()), double(v.y()), double(v.z()),
            double(w.x()), double(w.y()), double(w.z()),
            double(Q.xx()), double(Q.xy()), double(Q.xz()),
            double(Q.yx()), double(Q.yy()), double(Q.yz()),
            double(Q.zx()), double(Q.zy()), double(Q.zz())
        );
    }
    std::fflush(stdout);

    return 0;
}
