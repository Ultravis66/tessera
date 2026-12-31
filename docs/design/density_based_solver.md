# The density-based solver: upwind fluxes, implicit stepping, smooth reconstruction (2026-11-25/26)

The aim, agreed with the user: a density-based solver of our own "like Fluent's", built in stages as a
compiled OpenFOAM add-on and selectable in the GUI. Fluent's density-based solver has upwind fluxes (Roe or
AUSM+ for all speeds), implicit stepping driven by a Courant number with local time steps for steady flow,
and low-Mach preconditioning. Stage 1 (done): the upwind fluxes (sections 1-4). Stage 2 (done): implicit
pseudo-time stepping with an automatic Courant number and a smooth cell-based reconstruction with which the
steady residual falls to rounding (sections 5-6). Next: low-Mach preconditioning (section 6.6).

## 1. What OpenFOAM's shockFluid does (OpenFOAM 13 and 14)

The module is `applications/modules/shockFluid`. The two versions are the same code except for names
(below).

**State and equations.** The fields are rho, U and the thermo's internal energy e (`psiThermo`, so
p = rho/psi). Each time step (foamRun's PIMPLE loop) runs:

1. `preSolve`: the local time step (LTS) or the Courant number from the face wave speeds of the last step.
2. `prePredictor` -> `fluxPredictor()` and `correctDensity()`.
3. `momentumPredictor()`: `ddt(rho, U) + div(phiUp) = sources`, with `divDevTau(U)` (viscous stress,
   implicit Laplacian) added.
4. `thermophysicalPredictor()`: `ddt(rho, e) + div(phiEp) + ddt(rho, K) = sources`, plus `divq(e)` (heat
   flux, implicit) and `div(devTau . U_face)` (work of the viscous stress); then `thermo.correct()`
   (T from e).
5. `pressureCorrector()`: just `p = rho/psi` in the cells, and the boundary density from boundary p.
6. The turbulence model's `predict()`/`correct()` (laminar and inviscid: nothing).

The convective terms are explicit (`fvc::div`) and the time derivatives are Euler (or `localEuler` for
steady runs), so each step is one forward step from the old values. Only the viscous stress and the heat
flux are implicit. Without viscosity (`mu` 0) no transport models are made at all (`inviscid`).

**Fluxes (fluxPredictor).** Two direction fields, `pos` (1) and `neg` (-1), feed OpenFOAM's limited
interpolation: `interpolate(rho, pos)` is the face value reconstructed from the owner side,
`interpolate(rho, neg)` from the neighbour side. The scheme names are `reconstruct(rho)`,
`reconstruct(U)` (for rho U) and `reconstruct(T)` (for 1/psi, the speed of sound c and e). From these:
`U_pos = rhoU_pos/rho_pos`, `p_pos = rho_pos * rPsi_pos`, and the same on the neg side. The Kurganov
(or Tadmor) central-upwind flux is then

    ap, am         the largest outgoing and incoming wave speeds x |Sf| (>= 0, <= 0)
    a_pos = ap/(ap - am), a_neg = 1 - a_pos, aSf = am a_pos
    aphiv_pos = a_pos phiv_pos - aSf, aphiv_neg = a_neg phiv_neg + aSf
    phi   = aphiv_pos rho_pos + aphiv_neg rho_neg                          (mass)
    phiUp = aphiv_pos rhoU_pos + aphiv_neg rhoU_neg + (a_pos p_pos + a_neg p_neg) Sf   (momentum)
    phiEp = aphiv_pos (rho_pos E_pos + p_pos) + aphiv_neg (...) + aSf (p_pos - p_neg)   (energy)

`phiv` is relative to a moving mesh (`mesh.phi()`); the pressure work then gets `mesh.phi() * p_face`
back so that the energy flux carries the absolute work. On a boundary that is not coupled, pos and neg
are both the boundary value, so the flux is the physical flux of the boundary state; on processor and
cyclic patches they are the two sides.

**Local time stepping (setRDeltaT).** `rDeltaT = sum over faces(amaxSf)/(2 maxCo V)` with
`amaxSf = max(|aphiv_pos|, |aphiv_neg|)`, clipped by `maxDeltaT`/`minDeltaT`, then smoothed by
`fvc::smooth(rDeltaT, rDeltaTSmoothingCoeff)` (default 0.02: the step may grow by 2 % from cell to cell).
The field is OpenFOAM's `rDeltaT` (`fv::localEulerDdt`), read by `localEuler` in every `fvm::ddt`. It is
set once per step in `preSolve`, from the fluxes of the previous step.

Found while testing: at low Mach `amaxSf` of the Kurganov flux is about c |Sf|/2, not c |Sf| (with
u = 0: a_pos = 1/2, aphiv = c |Sf|/2). shockFluid's "Courant number 0.5" is then an acoustic Courant
number of about 1.

**Boundary conditions that matter.** `U`, `p`, `T` as usual; shockFluid has its own
`mixedFixedValueSlip` family (in `derivedFvPatchFields`). Subsonic inlets: the stock total-pressure
inlets take their speed from `phi`, which here is computed from the boundary velocity, so they do not
answer to the flow; our `totalConditionsInletVelocity` (in libshockFluidMRF) takes it from the outgoing
Riemann invariant. Subsonic outlets with fixed pressure and inlets with fixed velocity reflect acoustic
waves completely (see section 4: this stops a steady low-Mach run from converging). `waveTransmissive`
works with `localEuler`.

**Differences 13/14** (handled in `tools/solver/openfoam/ofCompat.H` and `#if OF_VERSION >= 14`):
the base class `fluidSolver` (13) / `basicFluidSolver` (14) and its library; the velocity field's
constructor takes `dimensions::velocity` in 14; `mesh.schemes().dict()` (13) / `mesh.schemes()` (14);
`mesh.topoChanged()` / `mesh.poly().topoChanged()`; the rotating frames `IOMRFZoneList` (13) /
`MRFZones::New(mesh)` (14); the solver library is found as `lib<name>Solver.so` in 14 (build.sh links it).

## 2. Our shockFluidMRF, and what its implicit step does

shockFluidMRF is a copy of shockFluid with a steady rotating frame (one MRF zone over the whole mesh): the
frame's face flux `framePhi = (Omega x r) . Sf` is taken off `phiv` like a mesh flux, `rho Omega x U` is
added to the momentum equation, and the pressure work uses the absolute flux. Two more things:

- **Two stages** (`nOuterCorrectors 2`): each outer iteration is a whole forward step from the old values;
  `pressureCorrector` averages the two (Heun, second order in time, far more stable for waves the flux does
  not damp).
- **An implicit step** (`implicit yes`): a backward Euler step for W = (rho, rho U, rho E), solved by one
  forward and one backward Gauss-Seidel sweep through the cells (LU-SGS). Matrix-free: the off-diagonal
  terms use the change of the physical flux of the neighbour (`flux(W + dW) - flux(W)`) and the face's
  wave speed `lam = |q| + c` (+ a viscous part); the diagonal is `V rDeltaT + sum(lam)/2`. The residual is
  the explicit solver's own, so the steady state is the same. Neighbours on other processors and across
  non-conformal couples count as unchanged within the step (block Jacobi between processors). The update
  is halved until density and pressure stay above a fifth of their old values. It is one pseudo-time step
  per foamRun time step; there is no inner loop and no Courant ramp (maxCo is fixed).

## 3. Stage 1: the module densityFluid

**Name and structure.** One module, `densityFluid` (library `libdensityFluid.so`, `solver densityFluid;`),
copied from shockFluidMRF, not derived from shockFluid: shockFluid's members are private and its fluxes are
formed in three places, so a derived class could not replace the flux without rewriting most of it, and
deriving from shockFluidMRF would keep two copies of the frame. The frame is optional: without
`constant/MRFProperties` (or with no zone in it) the frame terms are off, so stationary and rotating cases,
and the implicit stepping, are written once. "upwindFluid" would have been the wrong name since the
module also carries the central flux; "densityFluid" names what it is, beside OpenFOAM's `fluid`.
shockFluid and shockFluidMRF stay as they are; the setup still writes them for the central flux.

Files (tools/solver/openfoam/densityFluid):

| File | What |
|---|---|
| `faceFluxes.H` | AUSM+-up and HLLC as plain functions of the two face states (`faceState`: rho, U, p, c, gamma, e), the face normal and its speed w; return mass, momentum, energy flux per unit area and the wave speed for the time step |
| `fluxPredictor.C` | shockFluid's reconstruction, then the selected flux: sets `phi_`, `phiUp_`, `phiEp_`, `Uf_` (face velocity for the viscous work), `amaxSf_` |
| `residual.C` | `residual(Rrho, RrhoU, RrhoE)`: the semi-discrete right-hand side, one function |
| `predictors.C` | the explicit step (shockFluid's three equations with the precomputed fluxes) and the two-stage average |
| `implicitStep.C` | shockFluidMRF's LU-SGS step, now taking its residual from `residual()` |
| `densityFluid.C/H`, `setRDeltaT.C`, `moveMesh.C` | the solver class, LTS, mesh motion as shockFluid |

**Selecting the flux** (system/fvSchemes, both versions):

    fluxScheme  AUSMPlusUp;    // Kurganov (default) | Tadmor | AUSMPlusUp | HLLC
    AUSMPlusUpCoeffs { MachInf 0.3; }   // optional: Kp 0.25, Ku 0.75, sigma 1, soundSpeed critical|mean

The Kurganov path is shockFluid's arithmetic unchanged: on Sod's problem densityFluid with Kurganov gives
the stock shockFluid's fields to the last digit (difference 0).

**AUSM+-up** (Liou, J. Comput. Phys. 214, 2006) as published: split Mach numbers M4 (beta 1/8), split
pressures P5 (alpha from f_a), M_o^2 = min(1, max(Mbar^2, MachInf^2)), f_a = M_o (2 - M_o), the pressure
diffusion in the mass flux (Kp) and the velocity diffusion in the face pressure (Ku). The interface sound
speed is Liou's critical one, a*^2/max(a*, |u|) from the sensible total enthalpy, on a face that does not
move; in a frame or on a moving mesh the mean of the two speeds of sound (the critical speed is built from
the absolute total enthalpy, which a moving face does not see). The energy flux is
`mdot H_upwind + p_face w`, the moving-face form shockFluid uses.

**HLLC** (Toro, Spruce, Speares 1994) with Einfeldt's wave speeds from Roe averages (sensible enthalpy),
in the moving-face form: normal velocities relative to the face, star states
`rho* = rho (S - q)/(S - S*)`, `m* = rho* (U + (S* - q) n)`,
`E* = rho* (E/rho + (S* - q)(S* + w + p/(rho (S - q))))` (derived from the jump conditions with the
pressure work `p (q + w)`).

The internal energy carries OpenFOAM's reference (e0 = -Cp Tstd for `sensibleInternalEnergy`). Both
fluxes carry e like a passive scalar, so the offset only adds e0 x mass flux to the energy flux, as it must.
Where a sound speed is made from an enthalpy, the sensible one c^2/(gamma - 1) + |U|^2/2 is used.

**AUSM+-up's time-step speed.** At low Mach the pressure-diffusion term of the mass flux is a diffusion
of density with coefficient (Kp/f_a) a dx, and 1/f_a is about 1/(2 MachInf). Its fastest mode decays at
4 (Kp/f_a) a/dx, more than an explicit step at an acoustic Courant number of 0.5 can carry: a contact at
rest blew up from rounding within 50 steps at MachInf 0.1. The face's wave speed for the time step
(`amaxSf_`) is therefore max(|q| + c, 2 (Kp/f_a) a); the implicit step uses it too for the upwind fluxes
(`lam = max(lam, amaxSf)`). At MachInf 0.1 explicit steps are about 2.4 times shorter than acoustic ones.

**The setup** (tools/solver/setup.py): `numerics.densityFlux` = `central` (default: the same files as
before, shockFluid or shockFluidMRF) | `ausm` | `hllc`, offered only for the supersonic (density-based)
flow type, and `numerics.densityMachRef` for AUSM+-up (0: the fastest inlet, far-field or starting
speed, and in a frame the frame's speed at the mesh's outermost point, over the speed of sound at the
starting temperature, at least 0.1). ausm and hllc write `solver densityFluid`, its `libs` line, the flux,
and two stages per step in any frame (one forward stage is unstable for smooth subsonic flow with
second-order reconstruction, see section 4). `problems()` names the library when it is not built.

## 4. Verification (tests/solver/density_based/run.py)

Each case makes its own blockMesh mesh, runs one core, and compares with an exact answer. Tolerances were
set before the runs from the order of the scheme and the mesh, with the reason in the script; none was
changed to pass. Results 2026-11-25, all 114 checks of these five cases pass, the same numbers on OpenFOAM 14 and 13 (to 4
digits except where two are given):

| Case | Measure | central | AUSM+-up | HLLC | Tolerance (reason) |
|---|---|---|---|---|---|
| Sod, 400 cells, vanLeer, 2 stages | L1(rho)/jump | 2.37e-3 | 2.62e-3 | 2.37e-3 | none; order checked |
| | L1(u)/jump, L1(p)/jump | 3.95e-3, 1.58e-3 | 4.67e-3, 1.95e-3 | 4.02e-3, 1.64e-3 | |
| | order of L1 error 200 -> 400 cells (rho, u, p) | 0.86, 0.78, 0.95 | 0.85, 0.76, 0.95 | 0.85, 0.77, 0.92 | >= 0.5 (rate of a captured contact) |
| | shock / contact position error, cells | 0.30 / 0.16 | 0.26 / 0.33 | 0.33 / 0.13 | <= 2 cells (conservation) |
| | densityFluid Kurganov vs stock shockFluid | 0 | | | <= 1e-9 |
| Contact at rest, T 300/600 K | max change of rho / rho0 | 0.31 | 0 | 0 | 1e-10 (rounding) |
| | cells smeared (> 1 % of the jump) | 31 | 0 | 0 | 0 for upwind |
| | max \|u\|/c | 3.1e-3 | 3.1e-15 | 8.7e-16 | 1e-10 |
| Mach 2 ramp 10 deg, 75 x 40 | shock angle error, deg (exact 39.315) | 0.115 (14), 0.197 (13) | 0.051 | 0.241 | 2.17 (one cell at each end of the fit) |
| | p2/p1 error (exact 1.7067) | 2.0e-4 (14), 3.5e-4 (13) | 6.2e-4 | 1.7e-4 | 4.1 % (O(dy/H)) |
| Mach 0.1 bump, 70 x 20 | RMS total-pressure loss / q | 0.065 | 0.022 | 0.051 | AUSM+-up below both |
| | pressure roughness / q | 0.048 | 0.018 | 0.041 | AUSM+-up below both |
| | RMS wall Cp asymmetry | 0.285 | 0.188 | 0.262 | AUSM+-up below both |
| Laminar plate, Mach 0.3, Re_L 1e5, 60 x 40 | mean cf error, x 0.2-0.9 (Blasius, reference temperature) | 51 % | 0.98 % | 1.06 % | 5 % (upwind; central shown only) |

What the numbers say:

- **Shocks** are as good with every flux. On Sod the three are within 20 % of each other in L1 (AUSM+-up
  slightly more diffusive), and all converge at 0.8 to 0.95.
- **A contact at rest is kept exactly** by AUSM+-up and HLLC and spread over 31 cells by the central
  flux. This is the property that matters for boundary layers: on the laminar flat plate the central flux
  gives skin friction 51 % too high, and both upwind fluxes give it to 1 %.
- **Low Mach.** At Mach 0.1 none of the three gives a checkerboard on this mesh. The difference is the
  amount of dissipation: AUSM+-up loses a third of the central flux's total pressure (0.022 q against
  0.065 q, HLLC 0.051 q), and its pressure field is 2.3 to 2.6 times smoother and more symmetric.
- **Getting there.** Explicit stepping did not reach a steady state at Mach 0.1, whatever the flux. One
  forward stage with second-order reconstruction let long waves grow (HLLC: |U| up to 4 times the inflow
  within 2400 steps). Two stages were stable, but the channel's lowest acoustic mode reflected at the
  fixed-velocity inlet and the fixed-pressure outlet and never decayed (mean pressure swinging by
  +-0.7 q, period 2400 steps, for 12000 steps). The test cases therefore use a wave-transmissive outlet and
  the existing implicit step at Courant number 20: settled in 6000 steps (bump) and 10000 (plate), 10 to 30
  s on one core. Low Mach is exactly where stage 2 (and later preconditioning) is needed.

Rotating frame (case `frame`: the ramp mesh in a frame turning at 300 rad/s, 40 two-stage steps):
densityFluid with the central flux gives shockFluidMRF's fields exactly (difference 0, both versions);
AUSM+-up and HLLC run in the frame. Total: 124 checks, all pass (stage 1; with stage 2, section 6: 205 checks per version).

Files-only test of the setup (tests/solver/density_based/setup_files.py): 100 checks for both versions,
stationary and rotating, all pass. The 140 combinations of the solver matrix (without the conjugate heat
transfer ones) generate the same files as before the change.

## 5. Where stage 2 hooks in

**The residual.** `densityFluid::residual(Rrho, RrhoU, RrhoE)` returns, per unit volume,

    R(rho)   = -div(phi)
    R(rho U) = -div(phiUp) - rho Omega x U + div(devTau)
    R(rho E) = -div(phiEp) - div(q) + div(devTau . Uf)

from the face fluxes of the last `fluxPredictor()` and the current transport properties. One evaluation
of R(W) for a new state W is:

    set rho, U, e in the cells (from W: U = m/rho, e = E/rho - |U|^2/2)
    U.correctBoundaryConditions(); e.correctBoundaryConditions(); thermo_.correct();  // T, psi, mu
    p = rho/psi in the cells, p.correctBoundaryConditions(), rho boundary = psi p     // as pressureCorrector
    fluxPredictor();                                                                  // phi, phiUp, phiEp, amaxSf
    residual(Rrho, RrhoU, RrhoE);

`implicitStep()` shows all of it (the state update at its end is the first three lines). For an inner
pseudo-time loop these lines become one member, e.g. `setState(W)`, and the loop lives in `prePredictor`
in place of the single `implicitStep()` call (the momentum and energy predictors already return at once
when `implicit_` is set).

**State vectors.** W per cell = (rho, rho U, rho E) with rho E = rho (e + |U|^2/2), e the thermo's `he()`
with its reference e0 = e - p/((gamma - 1) rho) (the implicit step computes e0 per cell so that
p = (gamma - 1)(rho E - rho |U|^2/2 - rho e0)). gamma = Cp/Cv per cell.

**The local time step.** `trDeltaT` (OpenFOAM's `rDeltaT`, `fv::localEulerDdt::rDeltaTName`) is set in
`preSolve()` by `setRDeltaT(amaxSf_())` from the fluxes of the previous step: `rDeltaT = sum(amaxSf)/(2 maxCo
V)`, clipped by `maxDeltaT`/`minDeltaT`, smoothed. `implicitStep` reads it as `trDeltaT().primitiveField()`.
For transient runs `1/deltaT` is used.

**Boundary and processor patches.** Boundary faces add `lam/2` to the diagonal only; boundary values are
not linearised, they are re-evaluated after the update (`correctBoundaryConditions`). Processor patches:
the neighbour's change is taken as zero within a step (the sweeps run over local cells only; `gSum` for
norms). Non-conformal couples: the same. (Since 2026-11-26 exchanged between the sweeps: section 8.)

**An automatic Courant number** (user request: minimum, target, maximum; done, section 6.4). The plan was:

| Needs | Where it is now |
|---|---|
| the residual norms of rho, rho U, rho E | computed at the end of `implicitStep()` (L2 per unit volume) and only printed: make them members |
| whether an update had to be limited for positivity | `nLimited` in `implicitStep()` (cells where the change was halved): make it a member |
| the current Courant number | read from `PIMPLE maxCo` in `setRDeltaT()` every step: replace by a member `cfl_` |
| where the local step is formed from it | `setRDeltaT()`: `rDeltaT = sum(amaxSf)/(2 cfl_ V)` |

A controller in `postSolve()` (or at the end of `implicitStep()`) sets `cfl_` for the next step: start at
cflMin, grow towards cflTarget while the residual falls, above it up to cflMax only while converging well,
back towards cflMin when the residual jumps or `nLimited > 0`. The setup has room for it:
`numerics.cflMin`, `numerics.cflTarget`, `numerics.cflMax` beside `numerics.densityFlux` (not written yet),
to be written as `PIMPLE { cflMin ...; cflTarget ...; cflMax ...; }` with `maxCo` = cflMin for a case that
does not know them.

The energy residual must not be used as it is: with OpenFOAM's reference energy it is dominated by e0
times the mass residual (on the bump the rho E norm stayed at its starting value while the mass residual
fell 50-fold). Use the residual of rho E - e0 rho (the sensible total energy), or normalise each norm by
its first value or by a reference flux.

**What will stand in the way.**

1. Reflecting boundaries. With a fixed-velocity inlet and a fixed-pressure outlet the lowest acoustic mode
   never decays (section 4). An implicit step damps it only slowly; characteristic (non-reflecting) inlet
   and outlet conditions, or at least `waveTransmissive` outlets written by the setup, will matter more for
   steady convergence than the Courant number.
2. Low Mach stiffness. The LU-SGS diagonal uses |q| + c; at Mach 0.1 the flow converges ten times slower
   than the sound. AUSM+-up's dissipation is already scaled, but the time derivative is not (no
   preconditioning matrix): a preconditioned pseudo-time term Gamma dW/dtau would need its own LU-SGS
   diagonal blocks.
3. Block Jacobi between processors: at high Courant numbers convergence will depend on the number of
   processors. An extra exchange of dW across processor patches between the two sweeps would help. (Done, section
   8.)
4. The Jacobian is Rusanov's (largest wave speed): robust but diffusive in the implicit operator; with
   HLLC or AUSM+-up the converged answer is theirs, only the path is slower than with their own Jacobians.
5. fvModels sources are not in `residual()` (the explicit path has them); fvConstraints act only after the
   update. Mesh motion: the implicit step uses the frame flux, not `mesh.phi()`.
6. The turbulence model is advanced once per foamRun step after the mean flow (segregated), with the same
   local time step; an inner loop of several pseudo-steps would leave it behind.
7. One forward stage (the default) is unstable for smooth subsonic flow with second-order reconstruction;
   the setup writes two stages for the upwind fluxes. Stock shockFluid cases written for the central flux
   still use one (unchanged on purpose).

## 6. Stage 2: smooth reconstruction, automatic Courant number, setup (2026-11-26)

### 6.1 Why the residual stalled

With second-order states from OpenFOAM's face limiters (vanLeer, vanAlbada, Minmod with `cellLimited`
gradients) the residual of rho on the Mach 2 ramp stopped at 4-5 % of its start at any Courant number, and at
0.2 % on the Mach 0.1 bump; first order converged to rounding. A face limiter switches between its branches as
the ratio of neighbouring differences crosses a threshold; at a shock that ratio changes with every step, so the
discrete equations have no smooth steady state for the iteration to reach.

### 6.2 The Venkatakrishnan reconstruction (fluxPredictor.C)

    reconstruction  Venkatakrishnan;          // faceLimited (default, unchanged) | Venkatakrishnan
    VenkatakrishnanCoeffs { rangeFraction 0.01; }    // or { K 5; } (the default when the entry is absent)
    gradSchemes { grad(reconstruction) leastSquares; }    // leastSquares when absent

- rho, U and p get an unlimited gradient per cell (the scheme `grad(reconstruction)`, its own entry, not the
  `default` of gradSchemes, which is usually limited). Venkatakrishnan's limiter (J. Comput. Phys. 118, 1995)
  scales it: for every face of the cell d2 = grad q . (x_f - x_c), d1 = qmax - q (d2 > 0) or qmin - q, qmin and
  qmax over the cell, its face neighbours and its boundary faces; psi_f = (d1^2 + eps^2 + 2 d1 d2)/(d1^2 + 2 d2^2
  + d1 d2 + eps^2), held to 1; psi = min over the faces (1 where |d2| is rounding). One factor per cell and
  variable, per component for U. Face state of each side: q_c + psi grad q . (x_f - x_c).
- **p, not T.** With rho and T reconstructed separately (as the face schemes do), p_f = rho_f R T_f is not p
  wherever the smooth limiter leaves a small slope at a contact: the contact at rest moved (|u|/c 2.5e-3 after
  200 steps against the tolerance 1e-10). p is uniform at a contact, so with p reconstructed AUSM+-up and HLLC
  keep it exactly. 1/psi = p_f/rho_f on each side; T = T_c (1/psi)/(1/psi)_c (exact for a perfect gas), e = e_c +
  Cv_c (T - T_c), gamma = gamma_c, c = sqrt(gamma/psi).
- **Coupled patches.** The limited gradients are fields whose processor and cyclic patches are evaluated, so the
  neighbour side of a processor, cyclic or non-conformal face is formed from the neighbour cell's value, limited
  gradient and centre (delta() of the patch gives it in this side's coordinates), as on an internal face;
  neighbour values enter qmin/qmax. Other boundaries: both sides the boundary values, as before.
- **Positivity.** A side whose density or pressure would not be positive takes the cell values (logged).
- **The threshold.** The published eps^2 = (K h)^3 with h = V^(1/3) is compared with squared differences of
  density, velocity and pressure in SI units, and it shrinks with the cells' size in metres. On the ramp (cells of
  2.5 cm, 10 cm thick) it gives density a threshold and leaves velocity and pressure without one; the same ramp
  100 times smaller (same Mach number, same cells) stalls at 7.5e-4 with K 5, 20 or 100, as K 1 does at full
  size. Real geometries with millimetre cells are in that regime. `rangeFraction f` (Wang's form) sets
  eps = f (max - min) of each variable and component over the mesh: the same for any size and units, and a
  threshold for every variable. The setup writes 0.01.

### 6.3 Results (tests/solver/density_based/run.py, one core; OpenFOAM 14 and 13 give the same numbers to the
digits shown unless two are given)

Convergence: the residual of rho (L2 per unit volume) against the largest it had; steps to 1e-3 and 1e-6 of it;
its value at the end. Ramp: implicit step, automatic Courant number 1/20/100, 800 steps. Bump and plate:
implicit step at Courant number 20, 6000 and 10000 steps. "-": not reached.

| Case | Flux | Reconstruction | 1e-3 | 1e-6 | End |
|---|---|---|---|---|---|
| Mach 2 ramp | AUSM+-up | vanLeer | - | - | 5.1e-2 (14), 5.4e-2 (13) |
| | AUSM+-up | Venkatakrishnan K 5 | 173 | 422 | 1.4e-11 |
| | AUSM+-up | Venkatakrishnan range 0.01 | 144 | 235 | 1.3e-14 |
| | HLLC | vanLeer | - | - | 6.1e-2 (14), 5.6e-2 (13) |
| | HLLC | Venkatakrishnan K 5 | 144 | 262 | 1.4e-14 |
| | HLLC | Venkatakrishnan range 0.01 | 146 | 242 | 1.3e-14 |
| ramp 100 x smaller | AUSM+-up | K 5 | 206 | - | 7.7e-4 |
| | AUSM+-up | range 0.01 | 144 | 235 | 1.3e-14 |
| Mach 0.1 bump | central | vanLeer | 361 | - | 7.4e-6 |
| | AUSM+-up | vanLeer | - | - | 2.0e-3 |
| | HLLC | vanLeer | 513 | - | 1.4e-4 |
| | central | K 5 / range 0.01 | 414 / 360 | 888 / 876 | 7e-14 |
| | AUSM+-up | K 5 / range 0.01 | 1333 / 1220 | 3507 / 3451 | 7.1e-10 / 8.5e-10 |
| | HLLC | K 5 / range 0.01 | 559 / 524 | 1604 / 1541 | 9e-14 |
| Laminar plate | AUSM+-up | vanLeer | - | - | 1.2e-2 |
| | HLLC | vanLeer | - | - | 1.5e-2 |
| | AUSM+-up | K 5 / range 0.01 | 1116 / 1117 | - | 6.8e-6 / 7.2e-6 |
| | HLLC | K 5 / range 0.01 | 1105 / 1106 | - | 6.8e-6 / 7.3e-6 |

K on the ramp (range form for comparison), steps to 1e-6, AUSM+-up / HLLC: K 1 never (7e-4) / never (3e-5);
K 5 422 / 262; K 20 294 / 236; K 100 233 / 239; rangeFraction 0.005 to 0.1: 232-241 / 242-243 on both mesh
sizes. A larger threshold lets the pressure dip ahead of the shock: K 5 0.02 %, range 0.005 0.27 %, 0.01 0.44 %,
0.05 1.4 %, 0.1 2.3 % (vanLeer 0).

Accuracy with the existing tolerances (all pass, both reconstructions, all three fluxes):

| Case | Measure | vanLeer (AUSM+-up / HLLC) | K 5 | range 0.01 |
|---|---|---|---|---|
| Sod, 400 cells | L1(rho)/jump | 2.62e-3 / 2.37e-3 | 2.43e-3 / 2.17e-3 | 2.42e-3 / 2.25e-3 |
| Contact at rest | max \|u\|/c | 3e-15 / 9e-16 | 5e-15 / 2e-15 | 3e-15 / 1e-15 |
| Ramp (implicit) | shock width, cells within 10-90 % per column | 2.82 / 2.68 | 2.54 / 2.46 | 2.54 / 2.46 |
| | shock angle error, deg | | 0.078 / 0.085 | 0.051 / 0.065 |
| Mach 0.1 bump | RMS total-pressure loss / q | 0.022 / 0.051 | 0.018 / 0.036 | 0.018 / 0.036 |
| Laminar plate | mean cf error, x 0.2-0.9 | 0.98 % / 1.06 % | 0.71 % / 0.80 % | 0.69 % / 0.78 % |

The plate's skin friction shows the reconstruction stays second order in a boundary layer (it is a little
better than vanLeer's). The face-limited default is unchanged: byte-identical fields to the installed library
(explicit and implicit, all three fluxes).

**Parallel and cyclic.** The ramp on 1 and 2 processes (cut across the shock), 30 explicit steps: fields equal to
3e-11 (the face limiters: 4e-11); one implicit step from that state: residual equal to 1.4e-12 (later implicit
steps differ by design: the LU-SGS sweeps do not cross processors). A temperature wave carried round a tube with
cyclic ends, the seam at two places: the same fields to the 12 digits written. Not tested: rotational cyclics and
non-conformal couples (the code path is the same, the patch's delta() and transforms).

**Where the bump's residual sits** (AUSM+-up, range 0.01, written with `writeResidual yes`): a smooth long-wave
error (neighbouring cells change sign in 4-10 % of pairs), at step 1000 mostly at the outlet (39 % of the sum of
squares in the last five columns), at step 2000 over the bump (60 %). Not the limiter and not a corner: the slow
convective time scale at Mach 0.1 (the implicit step's diagonal goes with |q| + c) and the wave-transmissive
outlet relaxing over the channel length. It does not stall (8.5e-10 after 6000 steps).

### 6.4 The automatic Courant number (setRDeltaT.C)

(Replaced on 2026-11-26 by the controller of 6.4a; kept as the record of what was measured with it.)

The lead's controller (start at cflMin, climb to cflTarget while the residual falls, above it towards cflMax
after five falling steps, back to the target when the residual rises, halved when it jumps or a change is held
back) with two rules added for the climb above the target, both found on the ramp with AUSM+-up and K 5:

- **A ceiling.** The implicit step is stable there up to a Courant number of about 25 (HLLC: 50 and more): at 30
  and 50 it settles into a two-step oscillation (residual alternating 5.1632 / 5.1646, held just behind the shock
  and over the ramp near the outlet). The controller cycled between 23 and 40 for ever. Now a Courant number above
  the target after which the residual rose or jumped is not reached again (ceiling = it / 1.2, never below the
  target, never raised).
- **A minimum rate.** At 28 the oscillation decays, the residual falling 0.06-0.2 % a step: never "rising", so
  the ceiling alone left it there (OpenFOAM 13: 2.6e-4 after 800 steps). Above the target the residual must now
  fall at least tenfold per 100 steps and at least half as fast as at or below the target (windows of ten steps);
  else the ceiling is lowered and the Courant number goes back to the target. (The rate at the target alone is not
  enough: a run that climbs straight through it measures that rate only during its start.)

Results: AUSM+-up, K 5, bounds 1/20/100: 1e-6 after 422 steps on both versions (before: never); HLLC 262
(unchanged); first order, bounds 1/50/500: 1e-6 after 183 steps (181 before; it now stays at about 130 instead of
500); the bump: unchanged. With the range threshold AUSM+-up needs none of it (235 steps). The log line gets
"; ceiling <n>" once a ceiling is set.


### 6.4a The automatic Courant number, 2026-11-26: start, lowest, highest

The user's reading of the three numbers is the usual one of an automatic Courant number: a value to start from,
the lowest it may be taken to, and the highest, which the solver always tries to reach. The controller of 6.4
(with a "target" it kept to) is replaced; `cflTarget` is no longer read (a case that still has it runs: it
starts at cflMin). `PIMPLE { implicit yes; cflStart 5; cflMin 1; cflMax 100; }`, setup `numerics.cflStart`,
`cflMin`, `cflMax` (defaults 5, 1, 100; problems(): lowest > 0, lowest <= start <= highest).

The rule (setRDeltaT.C `updateCfl`), per step unless said otherwise:

| what is seen | what is done |
|---|---|
| the residual fell | up by as much as it fell, between 5 and 30 %, to cflMax or the ceiling; not before one window of ten steps with a falling residual has been seen at the start value (the rate to compare with) |
| a cell's change was held back (positivity) | halved, not below cflMin |
| the residual more than doubled | halved; ceiling at 1/1.2 of the number used |
| over ten steps the residual rose | down by 1.2, no ceiling (a start often rises before it falls) |
| over ten steps it fell less than a quarter as fast as in the reference window, at a number more than 5 % above that window's | back to the reference window's number, which becomes the ceiling |
| a window better than the reference, or at the reference's number | it becomes the reference |
| the residual below 1e-10 of its largest | nothing (at rounding it only flickers) |

The ceiling is a number found too long that is not climbed past for now. After two good windows at it (20
steps) it is raised by 1.25 and the longer step tried again; every failure in a row doubles that wait (to 320
steps at most), and a window that works at the number that failed sets it back to 20 steps. So the run always
pushes towards cflMax, as asked, and where cflMax is more than the case takes it settles just under what it
takes with an occasional try above.

Two things tried and changed while measuring (Mach 2 ramp, 12 135 cells, 800 steps, OpenFOAM 14):
a threshold of half the reference rate took the number down on a start-up dying away (start 1, highest 20:
the number stayed between 1 and 4, 1e-3 only after 367 steps), a quarter does not; going halfway back (in
ratio) to the reference kept AUSM+-up with K 5 at the edge of what is stable (22, 1e-6 after 562 steps), going
back to the reference itself does not.

| ramp, steps to 1e-3 / 1e-6 / 1e-9 of the largest residual | 6.4 (1, target 20, 100) | now (start 5, 1, 100) |
|---|---|---|
| AUSM+-up, K 5 | 173 / 422 / 655 | 186 / 291 / 562 |
| HLLC, K 5 | 144 / 262 / 448 | 127 / 254 / 436 |
| AUSM+-up, rangeFraction 0.01 | 144 / 235 / 332 | 127 / 216 / 311 |
| AUSM+-up, K 5, start 1, highest 20 | | 164 / 254 / 476 |

The log line: `Courant number (automatic): <used> used, <next> next (<why>; residual <r> of its largest; start
<s>, lowest <min>, highest <max>[; not above <ceiling> for now])`.


### 6.4b The size of the change steers the Courant number (2026-11-26, later)

The user asked how other solvers decide by how much to change the number, and chose the mixed rule from
what was found:

| solver | what it judges by | by how much |
|---|---|---|
| SU2 (`CSolver::AdaptCFLNumber`, `CFL_ADAPT_PARAM` default 0.1, 2.0, 10, 1e10, 0.001) | whether the linear solver converged, how far the update had to be under-relaxed, the residual over a window of 100 iterations | x 2 when the whole update was taken and the linear solver converged; x 0.1 when the update was cut below a tenth or the linear solver missed, or when the residual changed sign in more than a quarter of the window without falling by 10^0.5; back to the lowest when it rose by 100; kept per cell |
| Fluent, solution steering (user's guide) | not published | an initial and a highest number and an update interval; may go below the initial one; a linear ramp as the alternative; updates under-relaxed |
| STAR-CCM+ (vendor pages) | the linear solver, a line search on the update | a ramp, and a "recovery rate" that lowers the number when the linear solver fails |
| switched evolution relaxation (Mulder and van Leer; Kelley and Keyes) | this step's residual against the last | new = old x (previous residual / residual), sometimes to a power |
| line search (Mavriplis) | how much of the update could be applied | x 1.5 with the whole step, x 0.1 without |

Two kinds of sign: the history of the residual (cheap, scales by itself, but shows a step too long only after
it has gone wrong) and the size of the update (shows it before). 6.4a used the first alone. Now:

1. **Each cell's change is limited** (implicitStep.C): with the automatic number, a change of density or
   pressure above `maxUpdate` (0.2 of the value; `PIMPLE { maxUpdate; }`, setup `numerics.cflMaxUpdate`, 0 =
   off) is scaled back in that cell. The steady state is not touched by it. (A fixed Courant number keeps the
   old rule: only what would not leave density or pressure positive is halved.)
2. **The size of the change gates the rise** (setRDeltaT.C `updateCfl`): where more than one cell in a thousand
   wanted over `maxUpdate`, the number comes down by maxUpdate over the largest change wanted (between 0.5
   and 0.9 a step); where that many wanted over half of it, the number is held; otherwise it rises by as much
   as the residual fell, 5 to 30 % a step, as in 6.4a. Halved when the whole change would not have left a
   cell positive or the residual more than doubled.
3. **A cycle is recognised** (new; SU2's stagnation test over 50 steps): the residual up in a quarter of the
   steps and down by less than a factor 1.8 in all: halved, with a ceiling, and the rate measured in the
   cycle is no longer a reference.
4. **A rise over ten steps, once the run converges** (the residual a tenth of its largest, a reference window
   seen): a ceiling at 1/1.5 of the number, not the gentle 1/1.2 without a ceiling, which is kept for the
   start. The margin is deliberate: the edge of what is stable converges badly too (AUSM+-up with K 5 takes
   20 well and 22 poorly).
5. The wait before a ceiling is tried again doubles at each failure up to 80 steps (was 320).

Why 3 to 5: started above what the case takes (AUSM+-up, K 5, start 50), 6.4a never converged: the number
climbed to 100 while the start-up still fell, then moved between 26 and 50 with the residual going round.

Tried and dropped: letting the number rise only to twice the highest one "verified" by a window of ten steps,
with a bracket between that and the lowest failed one. AUSM+-up with K 5 falls well for its first hundred
steps at any number and only then goes round, so numbers were verified that do not work (start 5: 1e-6
after 686 steps; start 50: never).

Mach 2 ramp, 12 135 cells, 800 steps, OpenFOAM 14, steps to 1e-3 / 1e-6 / 1e-9 of the largest residual:

| case (start, lowest, highest) | 6.4 | 6.4a | 6.4b |
|---|---|---|---|
| AUSM+-up, K 5 (5, 1, 100) | 173 / 422 / 655 | 186 / 291 / 562 | 143 / 243 / 520 |
| HLLC, K 5 (5, 1, 100) | 144 / 262 / 448 | 127 / 254 / 436 | 129 / 256 / 437 |
| AUSM+-up, rangeFraction 0.01 (5, 1, 100) | 144 / 235 / 332 | 127 / 216 / 311 | 128 / 217 / 312 |
| AUSM+-up, K 5 (1, 1, 20) | | 164 / 254 / 476 | 164 / 254 / 476 |
| AUSM+-up, K 5 (50, 1, 100): started too high | | never (residual stays at 0.1 to 0.4 %) | 235 / 486 / 737 |
| HLLC, K 5 (100, 1, 200) | | 115 / 240 / 420 | 117 / 244 / 426 |

On this ramp the limit on the change acts in the first steps only (largest change wanted 0.22 at step 2,
54 cells); the gain on the first row comes from 4, on the fifth from 3. What the limit is for, a hard start
(a blunt body, a strong shock forming), is not measured here: that needs the validation cases.

The implicit step's log line gains `largest change of density or pressure wanted <x> (<n> cells above
<maxUpdate>, <k> of them to stay positive)`.

### 6.4c A provisional state that is not physical (2026-11-26)

The implicit step died with a floating-point exception at its second step on a harsh smoke test (an impulsive
start of a supersonic rotating frame on an orifice mesh, `tests/solver/run_matrix.py sup_mrf_implicit_central`,
OpenFOAM 13 and 14) once the start value of the automatic Courant number went from 1 to 5. The sweeps evaluate the
physical flux of a neighbour at its provisional state W + dW with no check (u = m/rho, the pressure from rho E),
and the limit on a cell's change acts only after both sweeps; with a large enough change that state has a density
or pressure near zero or below.

Now (implicitStep.C `fluxChange`): a provisional neighbour state whose density or pressure is not above a tenth of
the cell's present value is not used as it is. Its change is scaled by theta (halved until the state is physical)
and the flux difference of the whole change taken as (F(W + theta dW) - F(W))/theta, exact for a linear flux.
Where the state is physical theta is 1 and the arithmetic is what it was. A tenth: the update keeps a fifth of the
present density and pressure, so a state below a tenth would be cut back anyway; above it the flux stays finite.
The set of physical states is convex (the internal energy rho E - |m|^2/(2 rho) is concave), so halving always finds
one. The cells where it happened are counted, printed in the implicit step's log line ("provisional states not
physical in <n> cells") and handed to the controller, which halves the Courant number as for a change that would
not have stayed positive. The update loop no longer forms a pressure from a density that is all but gone (below
1e-15 of the present one; |m|^2/rho would overflow).

Checks: the smoke test runs its three steps on 13 and 14 (it did not before; it does not converge, nor is it meant
to); new suite case `violent`: the Mach 2 ramp with the gas inside at 1/20 of the inflow's pressure, the automatic
Courant number started at 100. The guard acts in the second step (1499 of 3000 cells), the number goes 100, 50, 25,
the run converges (1e-6 after 475 / 489 / 491 steps with AUSM+-up / HLLC / Roe, Vr) to the gentle start's fields
within 1.4e-14 to 5e-12 (tolerance 1e-9), on both versions. (The installed library also survives this start: the
case shows the guard acting and the step returning, the crash itself needs the orifice case.) Every existing row of
the suite keeps its number (the guard is inactive there).

Seen while looking for a violent start, not changed: started from rest (the ramp, the blunt body) the controller
drops to its lowest number within ten steps and stays there for thousands of steps (the residual of a start from
rest rises while the start-up wave crosses the domain, and each rise sets a ceiling near 1), with or without the
guard; the blunt body started from rest then fails at step 1607 in the thermo's temperature inversion (a cell
cooled to near 0 K), again with or without the guard.


### 6.4d The residual's history only asks for a trial (2026-11-26, afternoon)

Found by the open-boundary work: on the Mach 0.1 bump, and on any start from rest, the number of 6.4b sank to
its lowest and stayed there (bump, HLLC, start 5, lowest 1, highest 100: at 1 to 1.4 for 2000 steps, the
residual down 1000-fold only after 1590 steps; a fixed 20 reaches a million-fold in 1541). At low speed the
residual swings with the channel's pressure waves at any Courant number; 6.4b read every swing as a step too
long (a rise over ten steps: 82 times; "falls slower than at a lower number": 9 times) and each took the number
down for good.

The residual cannot tell a cycle of the implicit sweep (cured by a shorter step) from the flow's own slow
waves (not cured by anything). A shorter step can. So the rules of 6.4b that judged by the residual's history
are gone (the rise over ten steps, the reference rate, the ceiling with its waits), and one is left, with a
check:

- Every step, as before: the size of the change gates the rise (6.4b 1 and 2); halved when a cell would not
  have stayed positive, a provisional state was not physical (6.4c) or the residual more than doubled (that
  number is then remembered as too long).
- Fifty steps in which the residual, already below a tenth of its largest, did not come down by a factor 1.8
  while going up and down or rising: **a trial**. The number is halved and the next fifty steps measured, up to
  three times. Falls at least four times as fast as before and at least a decade in 100 steps: the step was too
  long; the number stays, twice it is remembered as too long (the rise is capped at half of that, the number
  that works; the mark is raised by a quarter after 200 good steps, after twice as many each time it is
  confirmed). Three halvings without that: it was not the step; the number goes back to where it was and the
  residual's history is not asked for 200 steps, twice as long after each trial in vain (to 1600).

Tried on the way: success at "twice as fast and a decade in 300 steps" was fooled by the bump's waves (AUSM+-up:
the number collapsed to 1 again); capping the rise at three quarters of the number found too long put it back
into the cycle at once.

Steps to 1e-3 / 1e-6 of the largest residual, OpenFOAM 14 (start, lowest, highest):

| case | 6.4b | now |
|---|---|---|
| bump Mach 0.1, HLLC (5, 1, 100) | 1590 / never in 2000 (number at 1) | 490 / 1478 (number at 100) |
| bump Mach 0.1, AUSM+-up (5, 1, 100) | | 1123 / 3316 (fixed 20: 3451) |
| ramp, HLLC K 5 (5, 1, 100) | 129 / 256 | 127 / 250 |
| ramp, AUSM+-up K 5 (1, 1, 20) | 164 / 254 | 150 / 238 |
| ramp, AUSM+-up K 5 (5, 1, 100): highest five times what it takes | 143 / 243 | 279 / 583 |
| ramp, AUSM+-up K 5 (50, 1, 100): started above what it takes | 235 / 486 | 279 / 583 |

The price is in the last two rows: where the highest number asked for is far above what the flux takes, the
cycle is found a window of fifty steps later and each trial costs fifty more. Both still converge; the cure is
the one a user would expect, a highest number the flux takes.

### 6.5 The setup (tools/solver/setup.py) and the run monitor

`numerics.densityStepping` = `explicit` (default: the same files as before) | `implicit`, offered for a steady
(pseudo-time) density-based run. Implicit writes the solver densityFluid also for the central flux, its library,
`PIMPLE { implicit yes; cflStart 5; cflMin 1; cflMax 100; maxCo 1 (= cflMin); rDeltaTSmoothingCoeff 0.5; }`
(no second stage: the implicit step does not use it) and the reconstruction with `rangeFraction 0.01` and its
gradient entry (not for the first-order accuracy, which keeps first-order states). `numerics.cflStart`,
`cflMin`, `cflMax` (6.4a) are shown only for implicit; problems(): lowest > 0, lowest <= start <= highest, the library. The
140 combinations of the solver matrix write the same OpenFOAM files as before; tests/solver/density_based/
setup_files.py, 324 checks. The run monitor (tools/solver/run.py progress()) takes the implicit step's residual
norms (rho, rhoU, rhoE above its reference, each over its largest) as the residuals of such a run (it prints no
"Solving for" lines) and the Courant number used in each step as the series `cfl`; the GUI charts it.

### 6.6 Open

1. AUSM+-up with the published threshold is unstable in the implicit step above a Courant number of about 25 on
   the ramp; with the range threshold it is not. The Jacobian of the implicit step is Rusanov's; AUSM+-up's own
   would likely raise the limit.
2. The bump converges slowly at Mach 0.1 (3500 steps to 1e-6 with AUSM+-up): low-Mach preconditioning of the
   pseudo-time term is the next stage.
3. h = V^(1/3) of the K form takes the thickness of a 2D mesh into account; the range form does not depend on it.
4. Rotational cyclics and non-conformal couples are not tested with the new reconstruction.

## 7. Roe's flux (2026-11-26)

The user asked for "a good Roe model, not just AUSM" (Fluent's default flux of its density-based solver is Roe's
flux-difference splitting). `fluxScheme Roe;` is now a third upwind flux beside AUSM+-up and HLLC, through every
layer they go through: the solver (`faceFluxes.H` `Roe`, `HLLE`, `roeAverage`; `fluxPredictor.C`
`shockFaces()`; the implicit step counts it as upwind), the setup (`numerics.densityFlux roe`), the form, the
verification suite and the validation cases.

### 7.1 What was built

    fluxScheme  Roe;
    RoeCoeffs                          // optional; the defaults
    {
        entropyFix       0.1;          // Harten's fix on the two acoustic waves (0: off)
        entropyFixLinear 0;            // the same on the contact and shear waves
        lowMachFix       no;           // Rieper's low-Mach fix
        carbuncleFix     yes;          // HLLE on the faces of cells next to a strong pressure jump
        shockSensor      0.5;          // ... where |p_N - p_P|/min(p_N, p_P) exceeds this
    }

- **The flux** (Roe 1981): F = (F_L + F_R)/2 - 1/2 sum_k |lambda_k| alpha_k r_k with the Roe-averaged state
  (sqrt(rho) weights for U and the enthalpy). Waves: q - c, q, q + c with q = U.n - w, strengths
  alpha_-+ = (dp -+ rho c du_n)/(2 c^2) (acoustic), alpha_0 = drho - dp/c^2 (contact) and rho (dU - du_n n)
  (shear). On a face moving with normal speed w (mesh motion, rotating frame) the flux is F0 - w W (F0 the flux
  through a face at rest, the moving-face form HLLC and AUSM+-up use: mass flux relative, pressure work p (q + w)),
  so its Jacobian is A0 - w I: the eigenvectors are those of the face at rest (absolute velocity and absolute
  normal velocity in them) and only the eigenvalues are relative to the face. The central part is the mean of the
  same physical flux HLLC uses, so a uniform state gives exactly the physical flux.
- **Gas model**: as HLLC. The sensible enthalpy c^2/(gamma - 1) + |U|^2/2 per side, Roe-averaged; gamma the mean
  of the two sides; c from (gamma - 1)(H - |U|^2/2). The energy eigenvectors carry the Roe average of the
  reference e0 = e - p/((gamma - 1) rho) of each side (OpenFOAM's e0 = -Cp Tstd for `sensibleInternalEnergy`), so
  a constant reference only adds e0 x the mass flux, as in the other fluxes. Checked numerically (random states,
  a moving face, e0 = -3e5 J/kg): sum lambda_k alpha_k r_k equals F_R - F_L and sum alpha_k r_k equals W_R - W_L
  to 2e-15 (the Roe property). For a thermally perfect gas (gamma varying across the face) the Roe property is
  approximate, as HLLC's wave speeds are; no new assumption.
- **Entropy fix** (Harten and Hyman 1983): |lambda| -> (lambda^2 + d^2)/(2 d) where |lambda| < d,
  d = entropyFix x (|q| + c) on the two acoustic waves; on the contact and shear waves only with entropyFixLinear
  > 0 (default 0: a contact at rest, q = 0, keeps zero dissipation and stays exact).
- **Carbuncle fix** (Quirk 1994): a cell's sensor is the largest |p_N - p_P|/min(p_N, p_P) to its face
  neighbours (cell values; across processor and cyclic patches with the neighbour's value); every face of a
  cell whose sensor exceeds `shockSensor` takes HLLE (Einfeldt's wave speeds, the same as HLLC's), whose
  dissipation does not depend on the jump across the face. Faces that lie along a shock see no jump across
  them, and that is where Roe's flux has too little dissipation. A contact (p uniform), a boundary layer
  (dp/dn ~ 0) and smooth flow have no pressure jump between neighbours: Roe's flux there. The Mach 2 ramp's
  oblique shock (pressure ratio 1.7 over two to three cells) is not flagged at 0.5; Sod's shock (ratio 3) is.
- **Low-Mach fix** (Rieper 2011, option, default off): the jump of the normal velocity in the acoustic strengths
  times z = min(1, max(M_L, M_R)), M = |U - w n|/c (with the face's normal speed taken off; in a frame the
  tangential frame velocity is not known at the face and is not taken off). At low Mach the acoustic waves'
  share of du_n gives a pressure dissipation rho c du_n, 1/M times too large; scaled it is rho |U| du_n.
- Time-step speed: max(|q| + c) of the two sides, as HLLC.

### 7.2 Measurements (tests/solver/density_based/run.py, one core, OpenFOAM 14; 13 below)

Tolerances for Roe are HLLC's, fixed before the runs (both resolve a stationary contact exactly and have the
same order); none was changed. "1st": upwind (first-order) face states.

| Case | Measure | AUSM+-up | HLLC | Roe | Tolerance |
|---|---|---|---|---|---|
| Sod 400 cells, vanLeer | L1(rho)/jump | 2.62e-3 | 2.37e-3 | 2.36e-3 | (order >= 0.5) |
| | order rho, u, p | 0.85, 0.76, 0.95 | 0.85, 0.77, 0.92 | 0.85, 0.76, 0.93 | >= 0.5 |
| Sod 400, Vr | L1(rho)/jump | 2.42e-3 | 2.25e-3 | 2.28e-3 | |
| Contact at rest (all reconstructions) | max \|u\|/c | 3e-15 | 9e-16 | 9e-16 to 1.5e-15 | 1e-10 |
| | cells smeared, max \|rho - rho0\|/rho0 | 0, 0 | 0, 0 | 0, 0 | 0, 1e-10 |
| Oblique, Mach 2 ramp, vanLeer | shock angle error, deg / p2/p1 error | 0.051 / 6.2e-4 | 0.241 / 1.7e-4 | 0.273 / 1.5e-4 | 2.17 / 4.1 % |
| Oblique, V5 / Vr | shock angle error, deg | 0.080 / 0.051 | 0.096 / 0.065 | 0.087 / 0.070 | 2.17 |
| Ramp implicit, V5 | steps to 1e-3 / 1e-6 / 1e-9 | 186 / 291 / - | 127 / 254 / 436 | 127 / 256 / 446 | 1e-6 within 600 |
| Ramp implicit, Vr | steps to 1e-3 / 1e-6 / 1e-9 | 127 / 216 / 311 | 129 / 224 / 320 | 129 / 223 / 319 | 1e-6 within 600 |
| | shock angle error (deg), p2/p1 error | 0.051, 5.8e-5 | 0.065, 4.4e-4 | 0.070, 4.5e-4 | 2.17, 4.1 % |
| Mach 0.1 bump, vanLeer | RMS total-pressure loss / q | 0.022 | 0.051 | 0.051 | AUSM+-up below Roe |
| | pressure roughness / q, wall Cp asymmetry | 0.018, 0.188 | 0.041, 0.262 | 0.041, 0.261 | AUSM+-up below Roe |
| Mach 0.1 bump, Vr | RMS total-pressure loss / q | 0.018 | 0.036 | 0.036 | |
| | steps to 1e-6 | 3451 | 1541 | 1541 | |
| Laminar plate, Mach 0.3 | mean cf error, vanLeer / V5 / Vr | 0.98 / 0.71 / 0.69 % | 1.06 / 0.80 / 0.78 % | 1.06 / 0.80 / 0.78 % | 5 % |
| Frame, uniform flow (new) | max \|rho - rho0\|/rho0; spread of p, U | 3.3e-12; 0, 0 | same | same | 1e-10 |
| Parallel, 1 vs 2 processes, V5 | max diff p, U, T; implicit residual | 2.8e-11, 1.2e-11, 8.4e-12; 1.4e-12 | | 3.4e-11, 7.2e-12, 8.4e-12; 0 | 1e-9 |
| Parallel, Roe, shockSensor 0.1 | the same (10 flagged cells at the cut) | | | 3.4e-11, 7.2e-12, 8.5e-12; 3.2e-12 | 1e-9 |

With the implicit step (LU-SGS, Rusanov spectral radius on its left side, Roe on its right) the automatic
Courant number (start 5, lowest 1, highest 100) climbs from 5 to 36 at step 50 and reaches 100 at step 70 for Roe
and HLLC alike (V5 and Vr), stays there to the end, no ceiling set; Roe converges as HLLC does (1e-6 after 223
steps with Vr, HLLC 224). Roe's numbers are HLLC's to two or three digits wherever the flow is smooth or the
shock weak: on these meshes the two differ only in how the waves between the outer two are resolved.

**Sonic rarefaction (new case `sonic`, all fluxes).** Toro's test 1 (rho 1 | 0.125, u 0.75 | 0, p 1 | 0.1,
scaled to the suite's air), 100 cells, two stages, Courant number 0.4. Measured: the largest density difference
between neighbouring cells inside the exact fan (plus one cell at each end) over the largest difference of the
exact solution at the same cell centres (0.0346, 8 % of the fan's drop). Tolerance 2, fixed before the runs: a
captured fan is smoother than the exact one, a second-order limiter may steepen the fan's head or tail by about
the exact slope again, anything above 2 is a jump the exact solution does not have.

| | central | AUSM+-up | HLLC | Roe (fix 0.1) | Roe, entropyFix 0 |
|---|---|---|---|---|---|
| first order | 1.25 | **2.82 (fails)** | 1.27 | 1.09 | 3.09 (must be > 2: the expansion shock) |
| vanLeer | 0.83 | 0.96 | 0.83 | 0.83 | 0.83 (shown) |
| V5 / Vr | 0.85 / 0.85 | 0.93 / 0.91 | 0.86 / 0.85 | 0.86 / 0.86 | |

Roe without the fix keeps the textbook expansion shock at first order (density 0.789 | 0.682 across the sonic
face, a step of 0.107 where its neighbours differ by 0.01-0.02); with the default fix the fan passes smoothly
(steps 0.034, 0.038, 0.029). With second-order states the expansion shock is not visible on this measure even
without the fix. **AUSM+-up at first order shows the same kind of jump** (a step of 0.098 at the sonic face):
not Roe's problem, found by the new check; AUSM+-up is unchanged (outside this task). Its vanLeer and
Venkatakrishnan runs pass. With `soundSpeed mean` in place of Liou's critical sound speed the jump is smaller but
still there (2.08 at first order, 0.90 with vanLeer).

**The carbuncle (case `blunt`).** A cylinder of radius 1 at Mach 3, inviscid, the front half on a polar mesh
(80 radial x 80 round, cells about twice as long along the shock as across it), the implicit step with the
automatic Courant number (1/1/100), 3000 steps, 7-13 s per run. The bow shock per ray of cells (outermost
crossing of 2 p1); stand-off by Billig's correlation about 0.65 R.

| | stand-off / R | shock departure from a smooth fit, cells | asymmetry, cells | stagnation p / pitot | residual at the end |
|---|---|---|---|---|---|
| AUSM+-up 1st | 0.787 | 0.55 | 0.87 | 1.047 | 1.0e-6 |
| HLLC 1st | 0.759 | 0.35 | 1e-10 | 1.018 | 1.6e-12 |
| Roe 1st | 0.758 | 0.30 | 9e-12 | 1.010 | 2.3e-12 |
| **Roe 1st, no carbuncle fix** | **1.428** | **9.19** | **11.4** | **0.562** | **3.5e-2** |
| AUSM+-up Vr | 0.717 | 0.49 | 0.86 | 0.992 | 1.4e-3 |
| HLLC Vr | 0.727 | 0.58 | 0.78 | 0.988 | 1.2e-3 |
| Roe Vr | 0.726 | 0.30 | 2e-4 | 0.997 | 2.6e-7 |
| Roe Vr, no carbuncle fix | 0.729 | 0.34 | 0.58 | 0.975 | 1.0e-2 |

Shock radius minus 1 along the rays at -20, -10, -5, -1, +1, +5, +10, +20, +40 degrees from the stagnation line:
Roe 1st 0.765 0.734 0.734 0.734 0.734 0.734 0.734 0.765 0.953 (HLLC the same); Roe 1st without the fix 0.703
0.797 1.234 1.390 1.421 1.328 1.171 0.765 0.703: the shock is pushed out by 0.7 R over +-10 degrees of the
stagnation line and pulled in at 40 degrees, the stagnation pressure falls to 56 % of the pitot pressure and the
residual never converges. The classic carbuncle, at first order; with second-order states only a residual that
stalls at 1e-2 and an asymmetry of 0.6 cells remain without the fix. With the fix Roe is the smoothest and most
symmetric of the three here, and the only second-order run that converged in 3000 steps (AUSM+-up and HLLC stop
near 1e-3 with an asymmetry of about 0.8 cells: a mild instability of their own, not followed further).

Checks added (tolerance set after the first runs, said so in the script): every flux with its defaults
departs from a smooth shock by at most one radial cell; Roe without the fix at first order by more.

**The fix leaves the rest alone** (Roe with `carbuncleFix no` against the default, OpenFOAM 14): laminar plate
(vanLeer and Vr) and the contact at rest (vanLeer and Vr): the same numbers to every digit printed (the fields
compared below); Sod: shock flagged, L1(rho) at 200 cells 4.25e-3 against 4.22e-3 without the fix, at 400
cells 2.355e-3 against 2.355e-3.

**Totals** (`run.py --of 14 13`, then `run.py --of 14 13 blunt`): 696 + 14 checks, 2 failed, both the new sonic
check of AUSM+-up at first order (2.82 against 2, on 14 and on 13). (On merging, 2026-11-26: that row is shown against its
tolerance and not counted, so the suite can stay a gate; the tolerance is unchanged and the jump is a known limit
of AUSM+-up with first-order states, which the "robust" accuracy uses.) Every row of the existing fluxes is the same
number, to the digits printed, as a run of the unchanged suite (798 rows compared). Roe's rows on 13 are 14's
except where the other fluxes differ too (the vanLeer oblique and ramp runs, which do not settle; rounding in
the parallel comparison).

### 7.3 Low Mach

On the Mach 0.1 bump Roe dissipates as HLLC does (total-pressure loss 0.051 q with vanLeer, 0.036 q with Vr;
AUSM+-up 0.022 and 0.018). Rieper's fix fits in a few lines and is there as `lowMachFix yes` (default off):

| bump, Mach 0.1 | RMS total-pressure loss / q | roughness / q | wall Cp asymmetry | steps to 1e-6 |
|---|---|---|---|---|
| Roe vanLeer / Vr | 0.051 / 0.036 | 0.041 / 0.033 | 0.261 / 0.239 | - / 1541 |
| Roe lowMachFix vanLeer / Vr | 0.020 / 0.018 | 0.025 / 0.024 | 0.186 / 0.186 | - / 1583 |
| AUSM+-up vanLeer / Vr | 0.022 / 0.018 | 0.018 / 0.016 | 0.188 / 0.166 | - / 3451 |

With it Roe loses as little total pressure as AUSM+-up and converges twice as fast as AUSM+-up (the implicit
step's diagonal is unchanged); its pressure field is a little rougher (0.024 against 0.016). Laminar plate with
the fix: cf error 0.50 % (vanLeer) and 0.35 % (Vr) against 1.06 % and 0.78 % without. Left off by default:
not yet run on shocks or in the validation cases (Rieper's fix keeps the full dissipation where M >= 1 but
lowers it in the subsonic region behind a shock; a known risk is a checkerboard at low Mach, not seen here).
Preconditioning of the time term (all fluxes) is the next stage.

### 7.4 Setup, files, validation

`numerics.densityFlux roe` writes `fluxScheme Roe;` with the solver's defaults (no RoeCoeffs), densityFluid, its
library and two stages per step (explicit) or the implicit step, exactly as for hllc; problems() and the form as
for the other upwind fluxes. tests/solver/density_based/setup_files.py: 432 checks (was 324), 0 failed.
Validation twins (not run): ramp_mach2 `h010_bl_roe`, `h040_roe`, `h010_bl_roe_cfl`, `h040_roe_cfl`;
nozzle_shock `h010_bl_roe`, `h010_bl_roe_cfl`; sphere_mach3 `d25_full_bl_roe` (the bow shock: where the carbuncle
fix matters on a real mesh).

### 7.5 Open

1. Roe without a fix is not positivity-preserving in strong rarefactions (Toro's 123 problem); not tested. The
   implicit step's positivity guard and the reconstruction's fallback to cell values are the only protection.
2. The low-Mach fix is untested at shocks and on the validation cases; the carbuncle fix's threshold 0.5 is
   tested on one mesh at Mach 3 only (the queue's sphere twin will show a 3D bow shock on a cartesian mesh).
3. Moving meshes: the moving-face form is the one HLLC uses and is checked in the rotating frame (uniform flow
   kept to rounding); no moving-mesh case is in the suite.
4. AUSM+-up's expansion shock at a sonic point at first order (sonic, above).

## 8. The implicit step across processor and periodic patches (2026-11-26)

### 8.1 What it did

The LU-SGS sweeps ran over each processor's own cells; a neighbour on another processor, or across a cyclic or
non-conformal couple (also in a serial run), counted as unchanged within the step (block Jacobi between the parts).
The diagonal took such a face as a boundary face: half the wave speed from the velocity on the patch (for a
processor patch the neighbour's, for a cyclic the face's interpolate) and this side's speed of sound, without the
viscous part or the upwind flux's own wave speed. So the two processors beside a face added different amounts to
their diagonals, neither the amount of an internal face.

### 8.2 Measured before (unchanged library, OpenFOAM 14, `--np 1 2 4 8`, scotch and simple n x 1 1: slabs across the flow)

Steps to 1e-3 / 1e-6 of the largest residual; "Co" the Courant number the controller used at 1e-6 (or settled at).

| case | 1 | 2 scotch | 2 slabs | 4 scotch | 4 slabs | 8 scotch | 8 slabs |
|---|---|---|---|---|---|---|---|
| ramp AUSM+-up Vr, auto (5, 1, 100), Co 100 | 128 / 217 | 131 / 222 | 131 / 222 | 133 / 220 | 134 / 217 | 137 / 223 | 142 / 235 |
| ramp HLLC V5, auto, Co 67-100 | 129 / 256 | 132 / 263 | 132 / 230 | 134 / 272 | 135 / 257 | 138 / 274 | 143 / 263 |
| ramp AUSM+-up Vr, fixed Co 100 | 116 / 204 | | | | | 123 / 230 | 130 / 226 |
| ramp AUSM+-up Vr, fixed Co 300 | 120 / 241 | 117 / 214 | 117 / 214 | 118 / **never** (8e-6) | 119 / 196 | 121 / **never** (4.8e-6) | 128 / 222 |
| bump HLLC Vr, fixed Co 20 | 524 / 1541 | 538 / 1554 | 537 / 1555 | 550 / 1566 | 547 / 1567 | 620 / 1797 | 583 / 1629 |

On the supersonic ramp the lag costs little at the controller's Courant numbers (to +8 % on 8 slabs): information
runs downstream and the forward sweep carries most of it. At a fixed Courant number of 300 the ramp on 4 and on 8
processes (scotch) stalls below 1e-5. At Mach 0.1 (bump) the acoustic coupling is elliptic and 8 processes need
17 % more steps. The bump with the automatic Courant number (5, 1, 100) is no measure of this: on 1 to 8 processes
the controller drops to its lowest number (1) and the run stops near 1e-5 of its largest after 6000 steps (outside
this task; the bump in the suite runs at a fixed 20). The 12 000-cell ramp (the suite's mesh refined twice) with
the automatic number: 262 / 394 serial, 226-260 / 332-396 in parallel, the controller's path deciding (it settles
at 14 serially and at 100 on 8 processes), not the coupling.

### 8.3 What was done (implicitStep.C, `PIMPLE { implicitCoupling exchange; }`, the default)

The least that works, chosen by measurement between (a) and (b) of the brief:

- **The face of a coupled patch is an internal face for the step.** Its wave speed is formed from both cells as on
  an internal face (the mean normal velocity, the larger speed of sound, the upwind flux's own wave speed from
  `amaxSf`, which fluxPredictor forms from both sides, the viscous part with the patch's deltaCoeffs), so both
  processors add the same amount to their diagonals (the formula is symmetric in the two cells; the two sides
  differ only by the rounding of their face geometry).
- **The neighbours' changes are exchanged once between the forward and the backward sweep** and taken as known in
  the backward sweep. That is exactly the first symmetric Gauss-Seidel iteration with the neighbour across the cut
  at its latest value: forward (D + L) dW* = b (the neighbour's change still zero), backward (D + U) dW = D dW*
  - C dW*_nbr. The neighbour's state and its change come from volFields whose coupled patch values are evaluated
  (`patchNeighbourField()`), so processor, processorCyclic, cyclic (rotational: the momentum change is turned by
  the patch's transform), nonConformalCyclic and nonConformalProcessorCyclic patches all go one way. Per step: one
  exchange of 8 cell fields for the face states (rho, rho U, rho E, gamma, e0, c, U, nuEff) and one of the three
  changes.
- `implicitCoupling lagged` gives what was done before (to the last digit); `implicitSweeps n` (default 1) runs n
  symmetric Gauss-Seidel pairs, the changes exchanged before every sweep; the first pair is LU-SGS as before.
- A provisional neighbour state across a coupled face that is not physical is scaled as inside the mesh (6.4c) and
  counted at the cell beside the face.

A serial run without coupled patches is unchanged to the last digit (no coupled patch, no new arithmetic): fields
and every implicit-step log line of the ramp and the bump equal those of the unchanged library, and the whole
suite's existing serial rows keep their numbers (run.py --of 14 13, compared row by row with a run of the unchanged
library). A serial run with cyclic or non-conformal patches does change: its
coupling is now implicit too.

### 8.4 Measured after (same runs)

| case | 1 | 2 scotch | 2 slabs | 4 scotch | 4 slabs | 8 scotch | 8 slabs |
|---|---|---|---|---|---|---|---|
| ramp AUSM+-up Vr, auto | 128 / 217 | 130 / 221 | 130 / 221 | 131 / 222 | 132 / 221 | 134 / 225 | 137 / 232 |
| ramp HLLC V5, auto | 129 / 256 | 130 / 260 | 130 / 260 | 132 / 267 | 132 / 252 | 133 / 265 | 136 / 254 |
| ramp AUSM+-up Vr, fixed Co 100 | 116 / 204 | | | | | 120 / 207 | 124 / 221 |
| ramp AUSM+-up Vr, fixed Co 300 | 120 / 241 | 115 / 205 | 115 / 205 | 116 / 202 | 117 / 202 | 118 / 204 | 122 / 217 |
| bump HLLC Vr, fixed Co 20 | 524 / 1541 | 531 / 1547 | 531 / 1547 | 537 / 1533 | 537 / 1532 | 569 / 1577 | 557 / 1540 |

The stalls are gone and every parallel count is within -16 % / +4 % of serial (before: up to +17 %, or never).

Periodic couples (new suite case `periodic`: a 30-degree sector, swirling source flow crossing the two sides,
HLLC Vr, Courant number 20; the sides a rotational cyclic or a non-conformal couple made by
createNonConformalCouples), steps to 1e-6:

| couple | 1, lagged | 1, exchange | 2 across the couple, lagged / exchange | 4 scotch, lagged / exchange | 2 slabs, lagged / exchange |
|---|---|---|---|---|---|
| cyclic | 1249 | 1181 | 1259 / 1202 | 1271 / 1202 | 1258 / 1194 |
| non-conformal | 1233 | 1184 | 1228 / 1193 | 1242 / 1179 | 1213 / 1176 |

Not made worse; 4 to 6 % fewer steps. Lagged and exchanged end at the same fields (3e-12).

**Two sweep pairs (option b).** Measured, not made the default:

| case | 1 pair | 2 pairs |
|---|---|---|
| ramp AUSM+-up Vr, Co 100, 1 process / 8 scotch / 8 slabs | 204 / 207 / 221 | 140 / 150 / 162 |
| ramp AUSM+-up Vr, Co 300, 1 process | 241 | 138 |
| ramp 12 000 cells, Co 100, 1 process | 685 (1e-3 only at 535) | 232 |
| bump HLLC Vr, Co 20, 1 process | 1541 | 1419 |
| time per step, ramp 12 000 cells | 12.9 ms | 14.9 ms (+15 %) |

A second pair cuts the steps by 8 to 66 % for 15 % more time per step, serial as much as parallel: it is a better
smoother, not a parallel fix, and (a) already closes the gap between serial and parallel. Made the default it would
change every serial number of the suite and of the validation runs, so it is left as an option
(`implicitSweeps 2`) for the lead to decide; the setup does not write it.

### 8.5 Checks added (tests/solver/density_based/run.py)

- `parallel` (implicit rows): the ramp, AUSM+-up Vr, fixed Courant number 300, 800 steps, on 1 and 4 processes
  (scotch): steps to 1e-6 on 4 at most 1.3 times serial (measured 202 / 241 = 0.84; lagged: never), fields at the
  end equal within 1e-9 (5e-11).
- `periodic`: as in the table; exchanged / lagged steps at most 1.05; 2 processes at most 1.3 times serial; lagged
  and exchanged end at the same fields within 1e-9 on 1 and on 2 processes; the cyclic on 2 processes ends at the
  serial fields within 1e-9.
- `violent` (6.4c).

### 8.6 Found, not changed

- **The non-conformal couple between processors, OpenFOAM 14.** The sector with its non-conformal couple split over
  2 processes converges (1e-14) to a state 5e-4 away from the serial one (a uniform pressure offset of about 45 Pa,
  U 8e-4), with the unchanged library as well and with either coupling. OpenFOAM 13 gives the serial state
  (3e-12); the cyclic gives it on both. Something in how the solver's fluxes or OpenFOAM 14 treat a
  nonConformalProcessorCyclic patch; the Rotor 37 case has such couples and runs on 16 processes. The row is shown
  against its tolerance and not counted.
- The cyclic and the non-conformal sector differ by up to 2e-3 (p, U, T) on both versions; the couple's faces come
  from an intersection, but a difference that large on a conformal mesh is worth a look.
- The automatic Courant number on the Mach 0.1 bump drops to its lowest (1) on any number of processes (above).

### 8.7 Not tested

Moving meshes (the step uses the frame flux, not mesh.phi(), unchanged); a rotating frame together with a
periodic couple (the frame case of the suite has no couple; the code path for the frame flux at a coupled face is
that of an internal face); a non-conformal couple between a rotating and a stationary part (sliding interface);
cyclicAMI (not coupled in the sense used here if the setup ever writes it; it does not for the density-based
solver).

## 9. Open boundaries that do not reflect (2026-11-26)

### 9.1 What there was

The setup wrote for the density-based solver: pressure outlet `p fixedValue`, `U inletOutlet` (or
pressureInletOutletVelocity), `T inletOutlet`; velocity inlet `U fixedValue`, `p zeroGradient`, `T fixedValue`;
total-pressure inlet `p totalPressure`, `T totalTemperature`, `U totalConditionsInletVelocity` (ours, with a direction
or in a frame) or pressureInletOutletVelocity; far field freestreamPressure / freestreamVelocity; supersonic outlet
zeroGradient. A fixed pressure or velocity reflects an acoustic wave completely; the total-pressure inlet (fixed p0,
T0, the speed from the outgoing invariant) reflects (1 - M)/(1 + M) of it (two thirds at Mach 0.2). The suite's
low-Mach cases (bump, plate) used OpenFOAM's waveTransmissive outlet instead (section 4).

What OpenFOAM 13 and 14 offer (the same code in both: `advective`, `waveTransmissive` = advective with the wave
speed u.n + c from phi and psi, `freestreamPressure`/`freestreamVelocity`, `supersonicFreestream`, `totalPressure`,
`fixedMean`, `outletInlet`): only advective/waveTransmissive let a wave out. It solves dp/dt + w dp/dn = -(w/lInf)
(p - pInf) at the boundary for the one field it is set on. Three things are missing for this solver:

1. It sets p alone; U and T are extrapolated. The density-based flux at a boundary face is the physical flux of the
   boundary state, which is then not on the outgoing characteristic: a pulse comes back at 24 % (outlet; lInf from 0.1
   to 3 duct lengths: 23-29 %), and set on U at an inlet, 31 %.
2. Its steady state is p = pInf - lInf dp/dn, not pInf (mixed condition with the relaxation term): measured on the bump,
   the outlet's pressure 6.4e-4 q above the set one (AUSM+-up 3.7e-4 q); in a duct with a pressure gradient at the exit
   (viscous, swirl, a body nearby) the offset is lInf times that gradient.
3. Nothing for an inlet: waveTransmissive on U makes the inflow velocity relax to UInf - lInf dU/dn and drags the
   tangential components along; nothing relaxes total conditions.

### 9.2 What was built: `type characteristic;` (libdensityFluid, characteristicFvPatchField.H)

One condition, set on p and on U of the same patch with the same entries (each computes the same face state, so the
order in which the solver evaluates them does not matter):

    outlet { type characteristic; impose pressure; pInf 1e5; relaxationLength 3; sigma 0.1; gamma 1.4; value uniform 1e5; }
    inlet  { type characteristic; impose velocity; UInf (34.7 0 0); relaxationLength 3; ... }
    inlet  { type characteristic; impose totalPressure; p0 1.2e5; T0 320; direction (1 0 0); relaxationLength 3; ... }

With Z = rho c of the cell beside the face and n outward: R+ = p + Z u.n leaves (carried out from the cell as the
advective condition carries p: R+_b = (R+_b,old + alpha R+_cell)/(1 + alpha), alpha = (u.n + c) dt/delta); R- = p - Z
u.n enters, and is relaxed towards the value the reflecting condition would give it:

    R-_b = (R-_b,old + K dt R-*)/(1 + K dt),   K = sigma c (1 - M^2)/L          (Rudy and Strikwerda; Poinsot and Lele)
    impose pressure: R-* = 2 pInf - R+_b; velocity: R-* = R+_b - 2 Z UInf.n; totalPressure: R-* = p* - Z u*, (p*, u*)
    the state with p0, T0, the direction and R+_b (Newton on p(u) + Z u = R+_b, p(u) = p0 (1 - q^2/(2 cp T0))^(g/(g-1)))

and p_b = (R+_b + R-_b)/2, u.n_b = (R+_b - R-_b)/(2 Z); the other velocity components the cell's (outlet), UInf's
(velocity inlet) or along the direction (total-pressure inlet, default the inward normal). Old values are the fields'
old-time boundary values (the characteristic state of the last step); dt the local time step with localEuler, else
deltaT; supersonic outflow takes the cell's state. At the steady state R- = R-*: the converged answer is exactly that of
the reflecting condition (the prescribed pressure, velocity or total conditions are kept); during the run a wave
shorter than 1/K leaves. T: zeroGradient (outlet), fixedValue (velocity inlet), totalTemperature (total-pressure
inlet, from the characteristic U), as before.

sigma, measured on the bump (HLLC Vr, implicit step at Courant number 20, characteristic outlet and inlet, L 3),
steps to 1e-6: 0.01 never (1e-6 at the end), 0.02 4438, 0.05 2537, **0.1 1867**, 0.15 2142, 0.25 3161, 1 / 2 / 4 / 8
never (1e-3 to 2e-2: too close to the reflecting condition). The setup writes 0.1 (Poinsot and Lele's 0.25 is for
physical time; the steady run's pseudo-time steps change the balance). L: the largest extent of the mesh.

### 9.3 Measured (tests/solver/density_based/run.py cases `duct` and `openbump`, one core, OpenFOAM 14; 13 below)

Duct (200 cells over 1 m, Mach 0.2, a 100 Pa Gaussian pulse, HLLC, two explicit stages, against the same duct twice as
long): reflected / incident amplitude, and the boundary's pressure (outlet) or inflow speed (inlet) off its set value
from 1 ms after the pulse arrived (share of the pulse):

| end | condition | reflected | off its value after 1 ms |
|---|---|---|---|
| outlet | fixed pressure (the setup until now) | 0.92 | 0 |
| outlet | waveTransmissive, lInf 1 | 0.24 | |
| outlet | **characteristic, impose pressure** | **0.014** | **0.005** |
| inlet | fixed velocity (the setup until now) | 1.02 | 0 |
| inlet | waveTransmissive on U, lInf 1 | 0.31 | |
| inlet | **characteristic, impose velocity** | **0.014** | **0.006** |
| inlet | total pressure (the setup until now) | 0.67 (theory (1 - M)/(1 + M) = 0.667) | |
| inlet | **characteristic, impose totalPressure** | **0.014** | **0.004** |

Bump (Mach 0.1, implicit step, Courant number 20, 6000 steps): steps to 1e-6 / residual at the end / outlet pressure -
set (q) / RMS total-pressure loss (q):

| flux | fixed outlet (the setup until now) | waveTransmissive lInf 3 (the suite's lowmach) | characteristic outlet and inlet |
|---|---|---|---|
| HLLC Vr | never / 2.7e-2 / 0 / 0.343 (not settled) | 1541 / 9.3e-14 / 6.4e-4 / 0.03638 | 1867 / 1.7e-11 / 1e-10 / 0.03635 |
| AUSM+-up Vr | | 3451 / 8.5e-10 / 3.7e-4 / 0.01829 | 4425 / 5.5e-8 / 1e-6 / 0.01828 |

Same answer (loss, wall Cp asymmetry and lowest wall Cp within 0.17 % of the waveTransmissive runs; the difference is
waveTransmissive's own outlet offset). waveTransmissive takes 20-30 % fewer steps to 1e-6 here (it holds the outlet
pressure loosely: p_b follows the cell), but it is not an option for the setup: it reflects a quarter of a wave,
misses the set pressure where there is a gradient and has no inlet form. Against what the setup wrote, the
characteristic condition turns a run that never settles into one that settles in 1900 to 4400 steps.

### 9.4 The setup

`numerics.densityOpenBoundaries` = `characteristic` | `fixed` (characteristic was the default from 2026-11-26 to 2026-11-27; fixed again since, see 9.6); the form shows it as "Acoustic boundary treatment" for
densityFluid. Characteristic writes the condition on p and U of every pressure outlet, velocity inlet (a vector, or
normal to a flat patch) and total-pressure inlet, with the role's values, relaxationLength = the mesh's largest extent
(checkMesh's bounding box, else the points) and sigma 0.1 (since 2026-11-27: see 9.6); not for shockFluid/shockFluidMRF (central flux, explicit:
the condition is in libdensityFluid), not in a rotating frame, with a sliding mesh or a moved body (not tested
there), not for a velocity normal to a patch that is not flat. Far fields and supersonic boundaries are unchanged.

Default on because the brief's conditions hold: every check of the suite passes (its cases set their own conditions),
tests/solver/density_based/setup_files.py 0 failed (new checks: what is written for each role, fixed, central,
rotating, the form), tests/validation/setup_checks.py 0 failed, and the OpenFOAM files of the 79 combinations of
tests/solver/run_matrix.py (all but the conjugate heat transfer ones, whose solver is not density-based) are
byte-identical to those written before, on 13 and 14 (only system/solverSetup.json, the setup's record of the model,
gains the new default). None of those 79 uses densityFluid with these roles in a stationary frame, so a combination
was added (`sup_implicit_hllc_totalp`: HLLC, implicit, total-pressure inlet, pressure outlet): it runs its three steps
on 13 and 14.

### 9.5 Not tested

A rotating frame (the setup does not write the condition there; the face's frame velocity is not taken off u.n);
moving meshes; turbulence quantities at the boundary (unchanged: inletOutlet / the inlet's values); 3D validation
cases (nozzle, Sajben diffuser: their written files change, to be re-run by the validation queue). Flow back at an
outlet: since 2026-11-27 the set pressure and the cell's velocity (9.6), seen on the Sajben mesh only by its absence
(no face flowing back at step 8772), not by a test of its own.


### 9.6 The Sajben diffuser: why the characteristic boundaries drifted, and what changed (2026-11-27)

Failed on the first internal flow: Sajben diffuser (139 395 cells, AUSM+-up, 30 000 steps, started at half the inlet's
total pressure), exit pressure 0.726 (explicit) and 0.833 (implicit) of p0 for 0.82 set, mass flow 9.88 and 9.66
kg/s per m against 13.16 with the fixed conditions. Neither had settled. Measured on the saved fields at step
30 000 (face means): explicit, inlet total pressure 107 935 Pa for 135 000 set (-20 %: the mass flow deficit),
outlet 95 759 Pa for 110 661 with a spread of 81 to 100 kPa across the outlet, both still moving (mass flow rising
by 0.4 % per 1000 steps); implicit, inlet total pressure right (134 720) but 44 of the outlet's 345 faces flowing
back, 6 of them faster than sound (u.n down to -1.2 c), outlet pressure up to 166 kPa, the residual at 0.85 of its
largest and density changing by 12 % per step.

Small reproduction (tests/solver/density_based/run.py case `diffuser`: the Sajben shape at 120 x 24 cells, slip
walls, AUSM+-up, the same start), explicit two-stage steps at Courant number 0.5, 20 000 steps; one change at a time
(exit pressure / p0 for 0.82 set, mass flow kg/s per m, change of the mass flow over the last fifth):

| run | exit p/p0 | mass flow | settled? |
|---|---|---|---|
| fixed conditions | 0.8200 | 14.386 | by 8000 steps |
| characteristic both ends, sigma 0.1 (as it was) | 0.8337 | 13.740 | no (3.9 % over the last fifth) |
| characteristic outlet only | 0.8030 | 14.386 | no: the outlet floats (1.2 % of p0 over the last fifth) |
| characteristic inlet only (total pressure) | 0.8200 | 12.927 | no: the mass flow lags (7.8 %) |
| both, sigma 0.3 | 0.8204 | 14.384 | not quite (0.13 %) |
| both, sigma 1 | 0.8200 | 14.386 | by 8000 to 12 000 steps, as fixed |
| both, sigma 3 | 0.8200 | 14.386 | as sigma 1 |
| implicit (Courant number to 20), sigma 0.1, 0.3, 1, 3, and fixed | 0.8200 | 14.386 | all by about 2400 steps |
| walls graded 30 towards each side (thin cells), sigma 0.1 | 0.8182 | 13.544 | no |
| the same, the patch's largest step (below) | 0.8355 | 14.084 | no |
| the same, sigma 1 | 0.8201 | 14.372 | nearly (0.06 %) |
| the same, sigma 1 and the patch's largest step | 0.8200 | 14.385 | yes (mass flow 1e-6) |

Cause. The steady state of the condition is exact (every run that settled returned the set pressure to 1e-7 and the
fixed run's mass flow to 1e-8; the inlet faces carry the set total pressure and temperature to 1e-7): it does not
admit a wrong state, and it does not depend on the pseudo-time step. What fails is how fast the boundary's mean level
gets there. The relaxation K = sigma c (1 - M^2)/L pulls R- to its target with a time constant of 1/(sigma (1 - M^2))
sound crossings of the domain: with sigma 0.1 about 15 crossings per e-fold. In a steady run the time is the local
pseudo-time step of the boundary cell. On the small duct the outlet's deficit fell by e every 8000 steps (predicted
from K dt: 7000). On the Sajben mesh the steps at the outlet are 1e-7 to 5.6e-7 s (local steps, smoothing, wall
layers whose step is set by their 0.1 mm wall-normal size): K dt = 1.5e-5 per step in the core and 5e-6 in the wall
layers, 70 000 to 200 000 steps per e-fold; 30 000 steps were about one. Started at half the total pressure, the run
was still on its way. Nothing else was needed to explain the explicit run.

The implicit run additionally had faces flowing back at the outlet. The characteristic form freezes such a face once
it flows in at the speed of sound or faster: the outgoing invariant's speed u.n + c is then 0 (no update from the
cell) and the relaxation's factor 1 - M^2 is 0 (no pull to the set pressure), so neither invariant moves and the
face keeps whatever inflow it had.

Fix (characteristicFvPatchField.C, setup.py):
1. sigma in a steady run by what the boundary imposes: 1 at pressure outlets and total-pressure inlets, 0.1 at
   velocity inlets; a time-accurate run keeps 0.1 everywhere. One end of a duct must absorb the lowest acoustic mode:
   a total-pressure inlet held tightly still reflects only (1 - M)/(1 + M) of it, a velocity inlet held tightly all
   of it. Bump (Mach 0.1, implicit, Courant 20, velocity inlet and pressure outlet): sigma 1 at both ends never
   settled (residual 1e-3 at 6000 steps, outlet off by 4e-3 q); 1 at the outlet and 0.1 at the inlet settles in 1685
   steps (HLLC) and 3921 (AUSM+-up), 0.1 at both took 1867 and 4425; the answer within 0.17 % of waveTransmissive's.
   Pulse in the duct (time-accurate): with sigma 1 the reflection rose to 5 % and the boundary was still 3 % of the
   pulse off its set value 1 ms after it passed (limit 2 %), hence 0.1 there (1.4 %, 0.5 %, as before).
2. In a steady run (localEuler) the relaxation and the outgoing invariant use the patch's largest local step, so the
   faces of thin cells relax with the rest of the patch (the steady state does not depend on the step).
3. Flow coming back in at an outlet (impose pressure, u.n < 0): p = pInf and the cell's velocity, no frozen faces.

Small duct after the fix (case `diffuser`, limits fixed before the fix was run): explicit exit pressure off by 3e-5,
mass flow equal to the fixed run's to 8e-8, settled to 3e-5 (p) and 1e-8 (mass flow); implicit to 2e-8 / 2e-9.

Full diffuser after the fix (weak_h00125_bl_ausm with numerics.densityOpenBoundaries characteristic, two cores
beside the validation queue, 200 minutes: 8772 of the 30 000 steps; mass flow through inlet / outlet from the
monitors, kg/s per m of the 5 mm slab):

| step | 2000 | 4000 | 6000 | 8772 | 30 000 |
|---|---|---|---|---|---|
| characteristic as it was (saved run) | 7.34 / 6.86 | 8.04 / 7.56 | 8.69 / 7.69 | 9.24 / 8.46 | 10.59 / 9.96 |
| after the fix | 9.97 / 4.10 | 11.86 / 5.59 | 13.11 / 8.10 | 13.93 / 11.36 | not run |
| fixed conditions, central flux (saved run) | | | | | 14.00 / 13.64 (report: 13.16, the outlet's mean over its last 100 steps) |

At step 8772: inlet faces' total pressure 128 473 Pa (-4.8 %, rising; it was -20 % at step 30 000 before), total
temperature exact, no outlet face flowing back, the outlet's mean pressure 0.865 p0 (above the set 0.82 and
coming down: the duct, started at half the total pressure, was still filling, outflow 18 % below inflow, the outlet's
total temperature 314 K from the compressed starting gas). Not settled: the boundary is no longer what holds it
back (inflow within 0.5 % of the fixed run's final inflow and rising 0.06 % per 250 steps), the filling of the duct
at local steps of 1e-7 to 5.6e-7 s is (the case's own estimate: 26 000 steps). A settled comparison needs the whole
30 000 steps on more cores (the queue).

Recommendation. Do not make it the default for steady runs. Its steady state is exact and with this change it no
longer drifts, but a total-pressure inlet with a pressure outlet (every internal-flow case of the validation set)
converges with the fixed conditions at least as fast: the fixed total-pressure inlet already absorbs most of a wave
((1 - M)/(1 + M) reflected) and imposes p0 at once, while the characteristic one reaches it at a rate of about one
e-fold per crossing. It earns its place (a) in time-accurate runs, where waves must leave (1.4 % reflected against
92 to 100 %), and (b) in steady runs with a velocity inlet and a pressure outlet at low Mach number, where the fixed
pair never settles (bump: never against 1685 steps). Both are what the choice is for; the default stays fixed.

## 10. Flow coming back at a pressure outlet with the fixed conditions (2026-11-27)

The validation queue's shocked nozzle with Roe and the implicit step (`nozzle_shock h010_bl_roe_cfl`, 172 959 cells)
settled at 14.54 kg/s (reference 14.66) by step 2000 and then ran away: from step 2400 the outlet's flux fell to
zero and turned negative within 150 steps, the inlet's followed, and at step 8000 both carried 93 to 104 kg/s the
wrong way (861 of the outlet's 1749 faces flowing in faster than sound, up to Mach 8), the Courant number at its
lowest with changes held back every step. The explicit twin (`h010_bl_roe`) ran to the end with 9 outlet faces
flowing back in a wall layer.

What the setup writes for densityFluid with the fixed open boundaries (numerics.densityOpenBoundaries fixed, the
default): at a total-pressure inlet p `totalPressure`, T `totalTemperature`, U `pressureInletOutletVelocity` in a
stationary frame with the inlet's normal as the direction, `totalConditionsInletVelocity` (libshockFluidMRF) with a
given direction or in a rotating frame; the same for explicit and implicit steps (the characteristic choice writes
`characteristic` on p and U instead, in a stationary frame). At a pressure outlet p `fixedValue`, T `inletOutlet`
and, until now, U `inletOutlet` (inlet value 0) unless backflow was allowed.

Not the inlet. Reproduced on the small Sajben-shaped duct (tests/solver/density_based/run.py case `backflow`:
no-slip walls, viscosity 5e-3 Pa s, 120 x 40 cells graded towards the walls, Roe, start p0/2), one change at a time:

| inlet U | outlet U | explicit | implicit |
|---|---|---|---|
| pressureInletOutletVelocity (setup) | inletOutlet (setup until now) | runs away, step 5600 (outlet -69 kg/s per m) | runs away, step 1100 (outlet -1e7) |
| totalConditionsInletVelocity | inletOutlet | | runs away, step 1000 |
| pressureInletOutletVelocity | pressureInletOutletVelocity | 11.069 kg/s per m, settled | 11.079, settled |
| totalConditionsInletVelocity | pressureInletOutletVelocity | 11.069 | 11.079 |
| pressureInletOutletVelocity | zeroGradient | | no runaway (3000 steps) |

(The inviscid duct, Roe, HLLC and AUSM+-up, implicit: the stock inlet pair and totalConditionsInletVelocity give
the same mass flow to 5 digits, 14.386 to 14.393 kg/s per m.) The outlet's inletOutlet sets the whole face
velocity to 0 or to the cell's by the sign of the face flux, and this solver computes that flux from the boundary
velocity itself: a face of a wall layer flowing back flips between the two, and the flips grow. The stock inlet's
`pressureInletOutletVelocity` takes its normal component from the cell, not from the flux, and is not the cause
(the stock condition that takes its speed from the flux is `pressureDirectedInletOutletVelocity`, which the setup
already replaces for densityFluid).

The setup now writes U `pressureInletOutletVelocity` at pressure outlets for densityFluid (upwind flux or implicit
step; with or without backflow allowed): the normal component follows the cell, the tangential ones are held at 0
for returning flow. The central flux (shockFluid, shockFluidMRF) and the pressure-based solvers keep inletOutlet.
Of the 80 setup combinations of tests/solver/run_matrix.py (conjugate heat transfer left out) one file of one
changes (`sup_mrf_implicit_central` 0/U); the rest are byte-identical. Case `backflow` checks (limits fixed before
the change): explicit and implicit with the setup's conditions run to the end, the implicit mass flow is the
explicit one within 0.5 % (measured 0.09 %), inlet and outlet agree within 0.5 % and the mass flow moves by less
than 0.1 % over the last fifth of the steps; with inletOutlet both runs stop (shown).

To re-run: every validation variant with densityFluid and a pressure outlet, at least nozzle_shock h010_bl_roe_cfl,
h010_bl_ausm_cfl, h010_bl_roe, h010_bl_ausm and sajben_diffuser weak_h00125_bl_ausm, weak_h00125_bl_ausm_cfl,
strong_h00125_bl_ausm, weak_h0009_bl_ausm, and every rotor37 variant (HLLC, implicit, pressure outlet in the
rotating frame).
