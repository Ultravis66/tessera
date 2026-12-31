# OpenFOAM add-ons of the solver tools

Compiled libraries for OpenFOAM 13 and 14 that the flow setup needs for rotating machinery, moving
bodies and the density-based solver with upwind fluxes. They
are compiled because OpenFOAM refuses run-time compiled (`coded`) models when run as root.

    tools/solver/openfoam/build.sh [prefix]                    # OpenFOAM 13; default prefix <repo>/work/of_models
    OPENFOAM_VERSION=14 tools/solver/openfoam/build.sh [prefix]   # OpenFOAM 14

builds one set per OpenFOAM version into `<prefix>/lib-of<version>` (never into the OpenFOAM user
directory; `<prefix>/lib` stays as a link to `lib-of13`). A case loads them with

    libs ("<prefix>/lib-of$WM_PROJECT_VERSION/libshockFluidMRF.so" "<prefix>/lib-of$WM_PROJECT_VERSION/librotatingFrameWork.so");

OpenFOAM fills in its own version when it loads the library, so the same case runs under either.
The sources are the same for both versions; the few names that differ are in `ofCompat.H` and
behind `#if OF_VERSION >= 14`. (OpenFOAM 14 still has no frame term in the energy equation of
its pressure-based solver, so the work term below is needed there as well.)

Tested under both versions: the flow-setup matrix (`tests/solver/run_matrix.py`, 66 combinations
run for three steps) and the rotating-ring null test (`tests/solver/rotating_ring/run.sh`).

The flow setup (`tools/solver/setup.py`, the GUI's Solver tab) uses them by itself: a compressible
case with a rotating frame gets the work term and, where the frame covers the whole mesh, the
standing-still wall condition; a density-based ("supersonic") case with a rotating frame gets
`shockFluidMRF`, the total-conditions inlet, two stages per step and the freer local time step;
a density-based case whose total-pressure inlet has a given direction gets the new inlet. The
setup refuses to write such a case until the libraries are built and says how to build them.

## librotatingFrameWork: for the pressure-based solver (`fluid`) in a rotating frame

| Name | Kind | What it is for |
|---|---|---|
| `rotatingFrameWork` | fvModel | OpenFOAM's rotating frame (MRF) changes the momentum equation only. The energy equation carries the absolute total enthalpy with the relative flow and has no frame term, so at steady state a rotor adds no work (OpenFOAM issue 4242 describes the symptom: total temperature unchanged through a rotor). This adds the missing source, -(Omega x r) . grad(p). |
| `MRFstationaryWall` | U boundary condition | A wall that stands still inside a rotating frame (a compressor casing). The absolute velocity is zero along the wall, and its part normal to the face is the frame's, so no gas crosses a face that is not exactly on a surface of revolution (a faceted casing leaked about 3 % of the flow as a plain stationary wall). |

## libshockFluidMRF: the density-based solver in a rotating frame

`shockFluidMRF` is OpenFOAM's density-based solver (`shockFluid`, central fluxes of Kurganov
and Tadmor) with a steady rotating frame, one frame over the whole mesh, read from
`constant/MRFProperties`. `solver shockFluidMRF;` in `controlDict`.

What was added to a copy of `shockFluid`:

1. **The frame.** A steady frame is the solver's own moving-mesh form with the frame's velocity
   as the velocity of a mesh that does not move: fluxes relative to the frame, the turning of
   the velocity components (`rho Omega x U`) in the momentum equation, and the pressure work
   with the absolute flux, which is where the rotor's work enters. No energy source is needed.
2. **An inlet that works with this solver**, `totalConditionsInletVelocity`. The stock
   total-pressure inlets take the speed from the flux `phi`, which the pressure-based solvers
   get from the pressure equation. Here `phi` is computed from the boundary velocity itself, so
   such an inlet keeps whatever flux it happened to have. The new condition takes the speed
   from the one wave that reaches a subsonic inlet from inside (its Riemann invariant, from the
   cell at the face) together with the total temperature and the flow direction. Use it with
   the stock `totalPressure` for p and `totalTemperature` for T.
3. **A two-stage time step.** With `PIMPLE { nOuterCorrectors 2; }` each step is the two-stage
   second-order scheme of Heun (the mean of two forward steps). The single forward step
   amplifies any wave the flux scheme does not damp; in a frame that moves faster than sound
   such waves travel round the annulus for ever and second-order reconstruction lets them grow.
   Use two stages for every rotating-frame run.

4. **An implicit step** (`PIMPLE { implicit yes; nOuterCorrectors 1; maxCo 5; }`). The stock
   solver advances every cell on its own, which holds the Courant number to about 0.5. With
   `implicit yes` the conserved variables are advanced by a backward Euler step solved with one
   forward and one backward sweep through the cells (LU-SGS, matrix-free: the change of the
   flux through a face is taken from flux differences and the largest wave speed, so no coupled
   matrix is assembled). The steady state is the same, R(W) = 0 with the solver's own
   second-order residual; only the path to it differs. Cells on other processors and across
   non-conformal couples count as unchanged within a step. For steady runs only.

Also set `rDeltaTSmoothingCoeff 0.5;` in `PIMPLE` for steady runs on meshes with a wide range of
cell sizes: the default, 0.02, lets the local time step grow by only 2 % from cell to cell, which
holds the whole mesh to a few times the smallest cell's step.

### Null test

`tests/solver/rotating_ring/run.sh` runs a ring duct with no blades and slip walls in a frame
turning at Rotor 37's speed (1800 rad/s, the frame moves at 340 to 450 m/s). The exact answer is
uniform axial flow. Measured 2026-11-22 on the 92,160-cell structured mesh:

| Run | Pressure range / mean | Total pressure ratio | Total temperature ratio |
|---|---|---|---|
| stock inlet | first cells at Mach 3, temperature 50 to 1000 K | 0.978 | 1.47 |
| new inlet, one stage, 8000 steps | 7 % and growing | 1.0000 | 1.0000 |
| new inlet, one stage, first-order reconstruction | 1e-5 | 1.0000 | 1.0000 |
| new inlet, two stages, 12000 steps | 1e-5 | 1.0000 | 1.0000 |

| new inlet, implicit, Courant 5, 1500 steps | 3e-5 | 1.0000 | 1.0000 |
| new inlet, implicit, Courant 20, 1500 steps | 6e-4 (still converging) | 1.0000 | 1.0000 |

The viscous ring with the implicit step at Courant 20 reaches the explicit two-stage answer
(mass flow, total pressure and total temperature at the outlet to all printed digits) in 1500
steps instead of 12000.

With viscous walls (hub turning with the frame, casing standing still, k-omega SST) the
two-stage run is steady with a total-pressure loss of 0.46 % and no ripple (one stage: +-20 %).

## libdensityFluid: the density-based solver with a selectable face flux

`densityFluid` (`solver densityFluid;`) is shockFluid with the face flux chosen in
`system/fvSchemes`, in a stationary frame or, where `constant/MRFProperties` has one zone over the
whole mesh, in shockFluidMRF's rotating frame, with shockFluidMRF's two-stage and implicit steps:

    fluxScheme  AUSMPlusUp;            // Kurganov (default) | Tadmor | AUSMPlusUp | HLLC | Roe
    AUSMPlusUpCoeffs { MachInf 0.3; }  // free-stream Mach number; optional Kp, Ku, sigma, soundSpeed
    RoeCoeffs                          // optional; the defaults:
    {
        entropyFix 0.1;                // Harten's fix on the acoustic waves, fraction of |u_n| + c (0: off)
        entropyFixLinear 0;            // the same on the contact and shear waves (0: contacts stay sharp)
        lowMachFix no;                 // Rieper's low-Mach fix of the dissipation
        carbuncleFix yes;              // HLLE at cells next to a strong pressure jump
        shockSensor 0.5;               // ... where |p_N - p_P|/min(p_N, p_P) exceeds this
    }

Kurganov and Tadmor are shockFluid's central fluxes, unchanged (Sod: the stock solver's fields to
the last digit). AUSM+-up (Liou 2006, all speeds), HLLC (Einfeldt wave speeds) and Roe (Roe 1981,
Harten's entropy fix) are upwind fluxes built from the same reconstructed face states
(`reconstruct(rho)`, `reconstruct(U)`, `reconstruct(T)`); all three keep a contact at rest exactly,
which the central flux spreads. Roe's flux without a cure breaks a strong bow shock up (the
carbuncle: Mach 3 cylinder, first order, stand-off 1.43 R instead of 0.76 R); its default
`carbuncleFix` takes HLLE on the faces of cells next to a strong pressure jump, which removes it and
leaves contacts, boundary layers and smooth flow untouched. Use two
stages (`PIMPLE { nOuterCorrectors 2; }`) or `implicit yes`: one forward stage lets the long waves
of a smooth subsonic flow grow. The library line is

    libs ("<prefix>/lib-of$WM_PROJECT_VERSION/libdensityFluid.so");

and, for the total-conditions inlet or a rotating frame, libshockFluidMRF.so beside it.

For steady runs with the implicit step, the face states can come from a smooth cell-based
reconstruction instead (with the face limiters the residual stops at a few per cent wherever there
is a shock; with this one it falls to rounding):

    reconstruction  Venkatakrishnan;                  // faceLimited (default) | Venkatakrishnan
    VenkatakrishnanCoeffs { rangeFraction 0.01; }      // or { K 5; }, the published threshold (default)
    gradSchemes { grad(reconstruction) leastSquares; } // leastSquares when absent
    PIMPLE { implicit yes; cflStart 5; cflMin 1; cflMax 100; }   // the automatic Courant number: from 5, pushed to 100, never under 1

rho, U and p get a least-squares gradient and Venkatakrishnan's limiter per cell. Use
`rangeFraction` (a fraction of each variable's range over the mesh): the published K threshold,
(K h)^3, depends on the cells' size in metres and vanishes on a mesh of millimetre cells, where the
residual then stalls again. The flow setup writes all of this for `numerics.densityFlux` ausm,
hllc or roe and `numerics.densityStepping` implicit. Verification (Sod, a sonic rarefaction, a contact at
rest, a Mach 2 ramp, a Mach 0.1 bump, a laminar flat plate, a Mach 3 cylinder, OpenFOAM 13 and 14):
`tests/solver/density_based/run.py`; numbers and the structure for the implicit stage in
`docs/design/density_based_solver.md`.

The implicit step exchanges the cells' changes across processor, cyclic and non-conformal patches
between its two sweeps (`PIMPLE { implicitCoupling exchange; }`, the default; `lagged` treats the
neighbours as unchanged, as before; `implicitSweeps 2` runs a second sweep pair).

Open boundaries that let acoustic waves leave and keep their set value at the steady state, on p
and U of the same patch with the same entries (T: zeroGradient at an outlet, fixedValue at a
velocity inlet, totalTemperature at a total-pressure inlet):

    outlet { type characteristic; impose pressure; pInf 1e5; relaxationLength 3; sigma 0.1; gamma 1.4; value uniform 1e5; }
    // impose velocity; UInf (34.7 0 0);   or   impose totalPressure; p0 1.2e5; T0 320; direction (1 0 0);

relaxationLength: the size of the domain. A pulse in a duct comes back at 1.4 % of its height
(fixed pressure 92 %, waveTransmissive 24 %); the flow setup writes it for densityFluid in a
stationary frame (`numerics.densityOpenBoundaries characteristic`, the default).

## libbodyFixedMotion: free directions of travel that turn with the body

For a rigid body moved by the flow (OpenFOAM's `sixDoFRigidBodyMotion`). OpenFOAM's own
constraints `line` and `plane` are worked out once, when the case starts, and then hold in space:
a body free to travel "along its own x axis" keeps travelling along where that axis pointed at
the start. `bodyFixedNewmark` is OpenFOAM's Newmark solver with the free directions given in the
body's frame, so that they turn with it:

    solver
    {
        type    bodyFixedNewmark;
        travel  (1 0 0  0 0 0  0 0 0);   // d d for a line along d, I - n n for a plane with normal n
    }

A direction that turns takes the velocity with it without changing the speed (the force that
holds the body on its line is square to its velocity); in a plane the velocity is turned by the
smallest rotation that takes the old plane into the new, so a body free in a plane moves straight
on while it spins about the plane's normal. With the body not turning the numbers are those of
OpenFOAM's Newmark solver.

The flow setup writes it where the free directions are given in a body-fixed coordinate system
and the body can turn them (see the Motion section of the guide).

`bodyFixedMotionTest` (built into `<prefix>/bin-of<version>`) drives the rigid body by itself, with
given forces and no mesh. `tests/solver/body_motion/travel.py` uses it to compare with exact
motions under both OpenFOAM versions: a body free along its own x goes round a circle (to 2.4e-7 m
over two radians of turning at a step of 1 ms) where OpenFOAM's line constraint goes straight on;
the speed along the heading follows the force's component along it; a body free in its own plane
moves straight on while spinning about the normal and round a circle while the plane tilts.

## libprescribedBodyMotion: the walls of a body whose motion is given

`prescribedBodyVelocity` is a condition for `pointMotionU` (the velocity-based mesh motion
solvers): the mesh points on the walls of a body that turns about an axis and travels, each
steadily, to and fro, or both:

    angle(t)  = omega t + amplitude sin(2 pi frequency t)
    travel(t) = velocity t + travelAmplitude sin(2 pi travelFrequency t)

OpenFOAM's own conditions of this kind are the oscillating ones, and they place the points from
where they were when the case started. This one takes the points where they are and gives each
the velocity that carries it exactly where the rigid motion puts it at the end of the step. The
body keeps its shape however far it goes, and since nothing is stored about a start position
the mesh can be replaced on the way by one made with the body further on (the `meshToMesh`
changer in `constant/dynamicMeshDict`), which is how a body is taken any distance without
overset meshes. The flow setup writes it for prescribed motion with the method "a body given by
its walls"; `tools/solver/remesh.py` makes the meshes. Tested without a flow under both versions
(`tests/solver/remesh/run.py`).

## libplacedBodyMotion: OpenFOAM's mover for a body moved by the flow, put right

`placedSixDoFRigidBodyMotion` is OpenFOAM's mover for a rigid body moved by the flow
(`sixDoFRigidBodyMotion`) with one fault put right in each version. The two versions' movers are
different classes, so each has its own source (`placedBodyMotion` for 14, `placedBodyMotion13`
for 13); `build.sh` builds the one that fits into `libplacedBodyMotion.so`, and the mover has the
same name under both.

**OpenFOAM 14** (source `placedBodyMotion`). OpenFOAM 14 builds the transformation of the body's
mesh points as translation `R c0 - c`, rotation `R`, and applies it as `R (p0 - t)`: a point goes
to `R (p0 - R c0 + c)`, where the body's state means `c + R (p0 - c0)` (c0, c: the centre at the
start and now; R: the turning since the start). The two agree for a body that only travels, or
only turns about a centre at the origin. A body that turns and travels, or turns about a centre
away from the origin, stands elsewhere in the mesh than its state says: a flap turned by 23
degrees and moved 59 mm along a line it was held to stood 23 mm aside of that line. The add-on's
mover takes the transformation from the body's own exact transformation of a point; everything
else is inherited. The flow setup uses it for every body moved by the flow under OpenFOAM 14.
Checked without a flow (`tests/solver/remesh/body.py`: the wall points of the body within 2e-11 m
of where the state puts them).

    type    placedSixDoFRigidBodyMotion;
    libs    ("libsixDoFRigidBodyMotion_pointMeshMovers.so");

**OpenFOAM 13** (source `placedBodyMotion13`). OpenFOAM 13's mover puts the body right but turns
the mesh between the body and the rest (between `innerDistance` and `outerDistance`) by
`Q0^T Q` where the body turns by `Q Q0^T` (Q0: the body's frame at the start, Q: now;
`sixDoFRigidBodyMotion::transform(points, scale)` builds its septernion from `Q^T Q0` and applies
it inverted). `Q0^T Q = Q0^T R Q0` is a turn by the body's angle about the axis `Q0^T a` where the
body turns about `a`: the same rotation only if the start frame is the model's axes or a turn
about the body's axis. With any other start frame (a body free about all three axes whose
principal axes are not along x, y, z) the band is turned about another axis than the body and
the mesh folds. The add-on's mover is OpenFOAM 13's (a class derived from it: the forces, the
test mode, the constraints, springs and solver, the state it writes are inherited) with the
points recomputed from the body's state after each of OpenFOAM's steps:

    weight 1 (within innerDistance):  p = c + R (p0 - c0)            the body, as OpenFOAM
    0 < weight < 1:                   p = average((t, q), I; W, 1 - W) applied to p0
    weight 0 (beyond outerDistance):  p = p0

The band is placed as OpenFOAM 14's mover places it (with the add-on for 14): (t, q) is the
body's transformation as a septernion (a point goes to q (p0 - t)), the average weights the
translation and the quaternion (normalised) of it and of no motion, and W is OpenFOAM 14's
weight, OpenFOAM's cosine weight s (1 at innerDistance, 0 at outerDistance) limited as
s/(1 - s)^0.62 against the rest's 1 and normalised. Points of the other boundaries inside the band
stay where their `pointDisplacement` conditions hold them (OpenFOAM 14 moves them along).

Until 2026-11-26 the add-on used OpenFOAM 13's cosine weight s directly, with part s of the
travel and of the rotation about the body's centre. That folded the band in the flow run
`tests/solver/remesh/body_flow.py --free`: the flap, carried across the stream while it turned,
reached 22 degrees and 0.107 m before the 25 degrees and 0.135 m at which the setup makes a new
mesh. The motion of that run replayed on its mesh: inverted faces from 0.198 s, negative cells
from 0.202 s, 102 of them at 0.212 s, where the solver failed (its Courant number rising from
0.19 s). With OpenFOAM 14's weights the same motion keeps the mesh valid to 0.212 s (24.9
degrees, 0.119 m; largest non-orthogonality 80 degrees), as in the flow run under OpenFOAM 14.
The way the travel is mixed in and whether the other boundaries are held made no difference;
the weights did.

    type            motionSolver;
    libs            ("libsixDoFRigidBodyMotion.so");
    motionSolver    placedSixDoFRigidBodyMotion;

The flow setup writes it under OpenFOAM 13 for every body moved by the flow, as it writes the
add-on for 14 under 14 (until 2026-11-26 only where the start frame was not the model's axes). A
body held to fewer free directions keeps the model's axes as its start frame. OpenFOAM 13's own
mover has the same weights as the earlier add-on and folds the band the same way: in
`tests/solver/remesh/body_flow.py --travel` (free along x and about z) its band, replayed from the
run's log, has inverted faces from 0.43 s (23 degrees, 0.118 m since the last new mesh) and the
solver's Courant number goes from 2.3 to 147 and 9e8 in the next steps; with OpenFOAM 14's weights
the same motion keeps the mesh valid (largest non-orthogonality 77.7 degrees). The case is refused
with the build command if the library is missing.

Checked without a flow (`tests/solver/body_motion/mover13.py`, the flap of
`tests/solver/remesh/body.py` freed in all six directions, its principal axes turned by the
plate's 30 degrees and ordered by size so that Q0 is no turn about the body's axis, turning at
3.06 rad/s about an axis that is no principal one, travelling and pulled along x, 0.2 s):

| OpenFOAM 13, after 35 degrees and 74 mm | add-on's mover | OpenFOAM's own mover |
|---|---|---|
| wall points off the body's state | 8.6e-16 m | 8.6e-16 m |
| cells of negative volume (7, 14, 21, 28, 35 degrees) | 0, 0, 0, 0, 0 | 203, 663, 947, 1119, 1483 |
| largest non-orthogonality, faces beyond 70 degrees | 71.3, 3 | 177, 6253 |
| points beyond outerDistance moved | 5e-15 m (rounding of the written points) | the same |

The add-on's band agrees with OpenFOAM 14's formula to 1.7e-14 m, and OpenFOAM 14 with its add-on
gives the same numbers (wall points within 3.1e-11 m, 71.3 degrees, 3 faces); OpenFOAM 14's own
mover leaves the flap 40 mm away from its state. The test then takes the motion of the flow run
above to the setup's re-mesh limits: 25 degrees alone (largest non-orthogonality 48 degrees),
0.135 m alone (52), and along that run's path to 25 degrees with 0.121 m (81); no cell of negative
volume, the mesh passes, under both versions (the earlier add-on: 218 negative cells on that
path). Both limits reached at once, 25 degrees together with 0.138 m, the band does not carry
under either version (14 faces turned inside out, largest non-orthogonality 90 degrees): the
re-mesh limits hold each alone, not together. Check (7): a flap held to travel along y and to
turn about z, carried face-on as in the third mesh of `body_flow.py --travel`, to 25 degrees and
0.131 m: the add-on's mesh passes (81.8 degrees); OpenFOAM 13's own fails (17 negative cells).

Still open (measured 2026-11-26 with `body_flow.py --free`, 0.5 s, both versions): the run
finishes with three new meshes, but (a) at the end of the third mesh the flap had passed both
limits at once (26.5 to 26.7 degrees, 0.146 m: the stop comes a few steps after a limit is
crossed) and the Courant number reached 5.8 (13) and 6.1 (14); (b) under OpenFOAM 13 the points
of the side walls inside the band are held by their `pointDisplacement` condition (fixedValue)
while the band moves past them: with the flap 0.3 m across, near a side wall, the last mesh has
inverted faces at 13.4 degrees and 0.081 m (replay: held 319 inverted faces at 0.5 s; the same
points left free or sliding along the walls, none). OpenFOAM 14 moves those points with the band.

## libtransitionModels: transition models for rotating frames, with the incoming turbulence held

Two turbulence models that let a boundary layer start laminar and turn turbulent by itself. Both are OpenFOAM's
own, with what the runs here needed put in; with neither addition switched on they give OpenFOAM's numbers to
the last digit.

| Model | From | Added |
|---|---|---|
| `transitionSST` | `kOmegaSSTLM` (Langtry and Menter, gamma-Re-theta) | right in a rotating frame; incoming turbulence held |
| `transitionKKL` | `kkLOmega` (Walters and Cokljat, k-kL-omega) | incoming turbulence held |

**Rotating frame.** The onset of gamma-Re-theta is found from the speed at the edge of the boundary layer. In a
rotating frame OpenFOAM solves for the speed over ground, and its model takes that one: on a blade it sees the
advance speed, not the speed the blade meets. `transitionSST` takes the speed relative to the frame
(`MRFProperties`). In a flat-plate test seen from a moving frame its friction is that of the standing case (difference
1.6e-5), while OpenFOAM's model moves the onset from 0.30 to 0.21 m. k-kL-omega works with local quantities and
the wall distance: 0.24 m either way.

**Incoming turbulence held** (`kFreeStream`, `omegaFreeStream` in the model's dictionary; for `transitionKKL`
omega is the dissipation over k, 0.09 times the omega of the SST model). Without mean shear every such model lets the turbulence die away between
the inlet and the body, and both models read their onset from it. Sources that balance the free-stream decay keep
it at the given level (Spalart and Rumsey, AIAA Journal 45(10), 2007); in a boundary layer they are negligible.
Leave the two entries out for OpenFOAM's behaviour.

**OpenFOAM 13.** Its `kOmegaSSTLM` divides by zero where the vorticity is zero, as at a uniform start. The model
here has the formula of OpenFOAM 14, so it is used under 13 in any case.

Which model is written: the setup writes OpenFOAM's own where nothing of the above is needed (no frame, turbulence not
held, OpenFOAM 14), these otherwise.

### Tests

`tests/solver/transition/run.py` (OpenFOAM 13 and 14): the ERCOFTAC flat plate T3A (5.4 m/s, 3.3 % turbulence;
measured onset, the lowest friction, at 0.40 m), at rest and seen from a moving frame, both models against
OpenFOAM's own; a saved SST result taken over by each model; a case copied with its result.

Onset on that plate, by the first cell's y+ (cell centre) and the growth of the layers:

| Mesh at the wall | gamma-Re-theta | k-kL-omega |
|---|---|---|
| y+ 0.4 | 0.30 m | 0.27 m |
| y+ 1, growth 1.24 | 0.30 m | 0.24 m |
| y+ 3, growth 1.10 | 0.30 m | 0.24 m |
| y+ 3, growth 1.24 | 0.30 m | 0.15 m |
| y+ 5 | 0.21 to 0.24 m | 0.15 m |
| y+ 8 | 0.18 m | turbulent from the start |
| y+ 15 | turbulent from the start | not run |

So gamma-Re-theta wants the first cell at y+ 4 or below. k-kL-omega wants thin layers as well: growth 1.1 at y+ 3.
Neither works with wall functions. The wall must not use the blended omega (`omegaWallFunction` with `blended
true`): it spoils the laminar part at y+ 3, and the setup never writes it with these models.

## libporousConduction: a porous block whose solid conducts heat

`thermophysicalTransport` models `porousFourier` (laminar) and `porousEddyDiffusivity` (RAS, LES), OpenFOAM 13 and 14. OpenFOAM's
porous zones slow the fluid down; its energy equation knows nothing of the solid in them. These models are OpenFOAM's own `Fourier`
and `eddyDiffusivity` with the conductivity of the solid added in cell zones:

```
laminar { model porousFourier; }
solidMatrix { fins { cellZone fins; kappa (5 0 0 20 0 0); } }   // xx xy xz yy yz zz, W/(m K)
```

One temperature for solid and fluid. In a cell the two conduct side by side, and two cells stand in series, so the solid ends at
the edge of its zone; at a wall or a coupled region it adds to `kappaEff`, which is what the wall conditions and couples ask for. Only the part along
the line between two cell centres is implicit. The heat stored in the solid is left out.

Tests: `tests/solver/physics/heat.py --run conducting_block`; with a solid region under the block, the case "Cold plate with fins as
a porous block" of the physics validation.

## libparticleRecord: the particles as points, for the recorded views

Function object `particleRecord` (OpenFOAM 13 and 14). It writes the particles of the case's parcel clouds as points of one
binary VTK file per time, `postProcessing/<name>/<time>/<file>.vtk`, with `U`, `d`, `age`, `nParticle`, `rho`, `active`
(0: stuck) and, for clouds with heat, `T`; one file also in a parallel run. OpenFOAM saves particles only with the whole
solution, so a film of a spray would need the whole solution at every frame. The setup writes it for a recorded view with
a Particles layer.

## liblevelRefiner: adaptive refinement of a mesh that has cells of several sizes from the start

`topoChanger` `levelRefiner` (OpenFOAM 14). OpenFOAM's `refiner` splits a hexahedron into eight and keeps neighbours within one
level of each other. It knows the level of a cell from `constant/polyMesh/cellLevel` and `pointLevel`; without these files all
cells count as level 0. The meshes of Tessera have small cells along walls and in refinement regions, so

- small cells were halved on past their neighbours (a dam break past a cylinder on a snapped mesh stopped at 0.24 s, with cells 8.5
  times the size of the one beside them), and
- a coarse cell beside finer ones was never refined.

The flow setup writes the two files when adaptive refinement is on (`physics/_levels.py`: from the way the cells touch, not from
their size). OpenFOAM 14 also accepts a cell of level 1 or more only if its corners lie in one lattice from wall to wall, which
ends at every wall. `levelRefiner` is OpenFOAM's own source with that one function replaced (`protected.C`): a cell can be split
if it has eight corners and each of its six sides is whole or in the four quarters of a finer neighbour. `prepare.sh` makes the
source from the installed OpenFOAM when the add-ons are built, so that corrections there come along; it stops if the function is
not found. Without the add-on, and with OpenFOAM 13, the setup uses `refiner` as before and warns.

Test: `tests/solver/physics/refine_levels.py --run` (the levels against those `snappyHexMesh` writes, cell by cell).

## libjointWalls: omega and epsilon at the walls of a fluid joined to a solid

`jointOmegaWallFunction` and `jointEpsilonWallFunction` are OpenFOAM's `omegaWallFunction` and `epsilonWallFunction` with one line more: the
share of a cell's wall area that is wall is not more than 1. OpenFOAM 13 and 14 work it out as (wall area after the non-conformal
couples are made)/(area of the cell's wall faces) and limit it from below only. Where a fine and a coarse mesh meet in a thin wedge,
a tiny cell can get several times its own area. Both places that use the share, `(1 - f)*omega + f*omegaWall` in the cell and
`f/(1 - f)` in the matrix, then act the wrong way round, and omega grows from step to step until a floating point exception.

The set-up gives them to all walls of the fluid in a case joined from parts (`joined_walls` in `tools/solver/setup.py`), and only there.
While a mesh moves OpenFOAM works out the shares anew after this correction, so there the two are OpenFOAM's own.
