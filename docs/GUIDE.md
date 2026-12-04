# Guide: what the mesher does and how to choose

Plain-language notes for the person using the GUI and for the assistant inside it. Every number
here was measured on this code; the last section says where the evidence is. Last updated
2026-12-01.

## The mesher in one page

The mesher fills the space around (or inside) your geometry with cells, mostly cubes.

1. **Grid.** It starts from a box of cubes of the largest size you allow (`maxCellSize`) and
   halves them, level by level, wherever you ask for smaller cells: near a surface, inside a
   box or cylinder you draw, along an edge.
2. **Walls.** The cubes do not fit the geometry yet. There are two ways to make them fit:
   move the grid points onto the surface (**snapping**) or slice the cubes with the surface
   (**cutting**). See "Three ways to mesh a wall".
3. **Boundary layers.** Thin cells are stacked on the walls where you ask for them, because the
   flow changes fastest right at a wall.
4. **Quality loop.** The mesh is checked with the same formulas as OpenFOAM's `checkMesh`, bad
   cells are repaired, and the best version is kept.

The mesh must pass `checkMesh`. Beyond that, a mesh is only as good as the answer the solver
gets on it, which is why the validation cases exist.

## Three ways to mesh a wall

| | Snapped (default) | Cut cells | Offset layers |
|---|---|---|---|
| How | grid points are moved onto the surface | cubes are sliced by the surface | sliced at the outer edge of the requested layer stack |
| Setting | nothing to set | Cut cells tab: Enabled | Boundary layers: method "Offset layers" |
| Cells at the wall | regular, follow the surface | irregular pieces | regular layer cells, irregular behind them |
| Cell count | lowest | 1.7 to 2.3 times the snapped mesh | between the two |
| Sharp or thin features | snapping can invert cells | cutting can leave pits at a tip | local thinning can keep the stack usable |
| Conventional layers without an explicit total-height target | tied to the wall cell: the whole stack is about 0.75 of it | about 0.25 to 0.5 of the wall cell | requested first cell, ratio and count, subject to corner thinning and repair |
| Use it for | pipes, ducts, bluff bodies, rotors: anything without knife-thin edges | geometry the snapped mesher cannot follow; compressible flow without layers | external flow where the first cell height matters (airfoils, plates) |

Things that are easy to miss:

- **Offset layers use the cut-cell machinery even with "Cut cells" switched off.** A mesh with
  offset layers is a cut-cell mesh at the outer edge of the layers.
- **Legacy Enhanced and Constraint Planner accept a physical total thickness** in 3D for
  both snapped and cut cores. When that field is empty, the sheet normally follows the wall
  cell size. The first-height field caps the first cell. Quality repair may reduce the final
  thickness or count, especially near tips.
- **Snapped layers fail at a sharp trailing edge with many layers.** On a NACA 0012 turned
  8 degrees, three layers mesh cleanly and eight leave cells turned inside out at the trailing
  edge. Cut cells with eight layers, and offset layers, mesh it cleanly.

## Recipes: settings by goal

Each recipe lists the settings that were actually used to get the result named. Sizes are
examples: scale them to your geometry.

**A wing or airfoil with a boundary layer you can size** (NACA 0012, lift within 2.3 % from 0 to
8 degrees):

- Boundary layers: method **Offset layers**; per wall patch `nLayers 8`, `thicknessRatio 1.3`,
  `maxFirstLayerThickness` = the first cell you want (0.4 mm of a 1 m chord for wall functions
  at Re 6 million; about 0.01 mm with 22 layers to resolve the wall).
- Refinement: the wall patches at about chord/80 to chord/160 with a refinement thickness of
  3 % of the chord; a box around the nose one level finer; a box over the wake.
- Leave **Grid shift** (0.333) and **Recover sharp edges** on. Give the upper and lower sides
  different patch names so the leading and trailing edges are edges between patches.
- Why not the default (snapped) layers: their height cannot be set, and with more than about
  three layers they turn cells inside out at a sharp trailing edge. If you want cut cells with
  the default layers instead, eight layers do mesh; the first cell is then about 0.15 mm.

**Flat, clean symmetry planes, inlets and outlets:**

- With cut cells or offset layers this is now the default behaviour: Grid shift 0.333, Recover
  sharp edges on. Nothing to set. Check with `tools/summary/planarity.py <case>`: every flat
  boundary should show 0 tilted faces.
- With the snapped mesher a few faces along the edges of a flat boundary stay tilted. The
  solver setup compensates for a velocity inlet. If a symmetry plane must be exact, use cut
  cells or offset layers, or the 2D mesher for a 2D case.
- Make the domain a box with its faces as separate patches (inlet, outlet, sides): edges are
  only recovered between different patches.

**A pipe, duct or other internal flow:** the snapped mesher with its defaults; `maxCellSize` so
that 16 to 24 cells cross the diameter; 3 to 5 layers at ratio 1.2 for wall functions. For a
wall-resolved layer use Offset layers (20 layers from a first cell at y+ 1).

**A bluff body in a stream (sphere, cylinder):** snapped or offset layers; refine the body to
diameter/40 or finer and put a box over the wake at twice that size; the inlet at least 10
diameters upstream.

**Compressible flow with shocks, no boundary layer:** snapped, or cut cells with their defaults
(tiny cut cells are merged, "Smallest cut cell" 0.2). In the solver: density-based, second
order.

**A rotor or stator passage with periodic sides (Rotor 37):** start from the tested settings
file of the regression case (`tests/regression/cases/rotor37_coarse/system/meshDict`) and change
sizes only. It uses the method **Constraint planner**, with `patchRoles` naming the blade, hub,
shroud, periodic and inlet/outlet patches so that layers end properly where walls meet and at
the periodic planes. That file carries many experimental switches that were tuned together;
changing them one at a time is not recommended.
That recipe was made for a passage **without a tip gap**. On the Rotor 37 sector with its 0.36 mm
tip gap it also works when the gap gets enough cells: with `gapFill` asking for 5 or 6 cells across
(6 is the default) the mesh passes `checkMesh` and keeps the blade tip (2.2 to 2.3 million cells,
14 layers, stack 0.13 to 0.6 mm of the 1 mm asked; the thin leading and trailing edge strips lose
a tenth of their area to rounding). With 3 or 4 it passes `checkMesh` too (1.42 million cells), but
90 % of the blade-tip surface is missing from the mesh; the log now says so ("the gap is closed").
Without `patchRoles` the two sheet methods (Legacy enhanced, Constraint planner) fail the mesh
check on a snapped periodic passage outright. **With a tip gap** the first choice stays cut cells
with `exactFlatBoundaries` and **Offset layers** (the solved Rotor 37 validation mesh below; with
`targetLayerThickness` also 14 layers in a 1 mm stack, 30 to 34 cells across the gap). Cut cells
with the Constraint planner or Legacy enhanced pass the mesh check on it as well (one and two
quality passes, 5 and 16 minutes), with a stack of 0.2 to 0.3 mm on blades and casing and a
trailing edge that comes out in pieces where it is thinner than the cells. With `cutThinParts`
and `recoverSharpEdges` on, the trailing edge stays whole and the wall area is within 0.5 % on
every patch (Constraint planner: three passes, 18 minutes). The layer preview warns
when a sheet method is chosen on a case with periodic sides and no patch roles, and when a snapped
case asks for under 5 cells across a gap.

**A truly 2D case:** the 2D mesher (`cartesian2DMesh`) with the outline as a ribbon. One cell
thick, no side planes to keep flat, and far fewer cells than a slab. In the GUI choose **2D
(experimental)** next to Run mesher; the case keeps the choice (its `system/controlDict` names
the mesher). The surface must be the outline in the x-y plane extruded along z, with no end
faces: every point at the smallest or the largest z, every triangle upright. A surface that is
not is refused before the run (the 2D mesher itself only warns and makes a mesh without cells).

## Boundary layers in plain words

Right at a wall the flow speed drops to zero across a very thin layer. Two ways to handle it:

- **Resolve it:** make the first cell so thin that its centre sits at y+ about 1. Needs many
  layers (20 or more) and thin cells. Accurate, expensive.
- **Wall functions:** let the solver assume the standard shape of the layer, with the first
  cell centre at y+ of roughly 30 to 100. Cheap, good for attached flow, weaker near
  separation.

y+ is the first cell's distance from the wall measured in the flow's own wall units. Avoid a
first cell centre between about 5 and 30 (the "buffer layer"): neither approach works well
there. Measured on the turbulent pipe: wall functions gave friction -2.9 %, a first cell at
y+ 5 gave -9.6 %, wall-resolved gave -3.0 %.

For a resolved wall with a k-based model (k-omega SST, k-epsilon) set the wall's **Near-wall
cells** to **Resolved** in the Simulation tab. The wall y+ shown with the results then comes from
the wall shear. With the default (wall functions) OpenFOAM reports the wall function's own,
k-based y+, which is far too small in cells inside the viscous sublayer: 0.024 on the
wall-resolved pipe, where the friction gives 0.5.

**Thin layers round a blunt corner** (fixed 2026-11-26). A wall-resolved 2D NACA 0012 with
the standard blunt trailing edge (layers on both sides and on the base, first cell 7e-6 of the
chord) made the steady solver diverge within 100 iterations, with a floating-point exception
in the pressure solve. The mesh was sound (no inverted, concave or self-crossing cells). The
cause was the least-squares gradient of the pressure: where the layers wrap round the base's
corners a cell is 5 to 7 um thick and 3 to 6 mm long, and its gradient along the wall comes
from two neighbours 3 to 5 mm away, one of them round the corner. The pressure equation's non-orthogonal
correction takes that gradient, and there it was unstable. Laminar flow, first-order
convection, wall functions, other pressure solvers, lower relaxation and pseudo-time marching
all diverged the same way. The pressure gradient is now always Gauss linear, as in OpenFOAM's
own tutorials; velocity and turbulence keep least squares, which is where their accuracy gain
comes from. With wall-function layers on the same airfoil, least squares for the pressure did
not diverge, but it settled on a wrong answer: a 370 m/s jet through the base cells and lift
28 % too high.

**The 2D mesher's wall layers under refinement** (measured 2026-11-27, open). The 2D mesher's
layer stack is the wall cell divided into layers, so it is exactly one surface cell thick, its
top steps wherever the cartesian cells step along a curved wall (neighbouring columns differ by 2
to 3 times in height), and the cell above it is 4 to 5 times its last layer. On the wall-resolved
NACA 0012 at 10 degrees this shows as a saw tooth in cp and cf from face to face (in the first 5 %
of the chord cp scatters by 0.19 rms, peaks 0.4, with surface cells of c/160), and it does not get
better with smaller cells: with the surface cells halved twice (stack 4.3, 2.2 and 1.1 mm of a 1 m
chord) the friction drag falls by 4.5 % and then 9 %, the upper boundary layer near the trailing
edge thickens until it separates, the nose's scatter stays (0.22 rms, peaks 0.5 and 0.8), and lift
goes from +5.9 % to -4.2 % of the reference. The middle size
(c/320) comes closest (lift -0.5 %, drag +5.4 %), but with the friction 7 % low: errors that
cancel. Until the stack can be given its own thickness (covering the inner boundary layer) and a
smooth top, take the 2D wall-resolved airfoil's forces as uncertain by about 5 % in lift and 10 %
in drag, and do not expect a grid study of it to converge.

For a **3D** Legacy Enhanced or Constraint Planner mesh, **Setup → Boundary layers** also
accepts a total stack thickness in metres. This target can grow or contract the wall sheet.
Measure the result on the skins and tips separately. Clearance, sharp corners and subdivision
rollback can limit coverage. See [measured results on Foundation 13 and 14](BOUNDARY_LAYER_HEIGHT_STUDY.md).

The **layer preview** in the Boundary layers tab shows the requested stack before you run,
and the **layer report** after a run shows what was made: the share of the wall that has
layers, the first cell, the ratio and the jump in size to the cell above the stack.

## How cell sizes are decided

- `maxCellSize` is the largest cell. Every other size is that divided by 2, 4, 8 ... so a size
  you type is rounded **down** to the next of those. (Asking for 1/128 of a chord with a
  largest cell of 0.1 gives 0.00625.)
- Sizes come from: the patch (`localRefinement`, with a thickness the fine cells reach out
  to), shapes you place (`objectRefinements`: box, sphere, cylinder, cone), surfaces and edges.
- Cells are cubes, so a thin "2D" slab of cells costs as much as its smallest cell demands in
  every direction. (`anisotropicSources` can stretch regions; untested here.)
- Neighbouring cells differ by at most a factor of two in size.

## Domain and boundaries

- **Make the domain big enough.** A flat plate in a domain only 0.2 m high read 6 to 9 % high
  on friction because the growing layer squeezed the flow above it; at 0.6 m it read +1.5 and
  +2.6 %.
- **Thin slab ("2D") cases** need at least 4 cells across the slab. For a truly 2D case the 2D
  mesher (`cartesian2DMesh`) is cheaper and has no side planes at all.
- **Flat boundaries must be flat.** Until 2026-11-21, with cut cells or offset layers, a
  quarter of a slab's inlet area was tilted faces along its edges, and the symmetry planes were
  dented next to the wall. Every viscous slab case gave wrong answers (flat plate +30 to +47 %
  friction, an airfoil that stalled before 12 degrees). Three defaults now prevent it: the grid
  is shifted so it never lies exactly in a flat boundary ("Grid shift"), edges between
  boundaries are recovered ("Recover sharp edges"), and corners where three surfaces meet are
  recovered. Check any mesh with `tools/summary/planarity.py <case>`: it lists flat boundaries
  with points or faces off their plane.
- **The grid shift makes the mesh slightly unsymmetric** about the geometry's centre planes.
  Set Grid shift to 0 if exact symmetry matters more than flat boundaries.

## Reading the results

- **checkMesh passes or fails.** The gate is the regular `checkMesh`. Target skewness 3.5,
  limit 3.8 (OpenFOAM's own limit is 4); non-orthogonality must stay under 90 degrees and is
  best under 70. The Quality tab shows the exact number of affected cells or faces for each reported check.
- **Skewness** is how far a face's centre is from the line joining the two cell centres;
  **non-orthogonality** is the angle between that line and the face's normal. Both cost
  accuracy as they grow; above the limits the solver may fail.
- **Layer report:** look at "wall with layers" (should be near 100 %), the first cell, and
  "jump out" (the size ratio between the last layer and the cell above it; under about 2 is
  good, 5 or more is a step the solver will feel).
- **"The mesher warns"** in the run panel lists what the mesher itself saw and checkMesh cannot:
  a part that is missing from the mesh (a patch with under half of its surface's area), a
  region removed because nothing connected it, walls with offset layers that carry over 3 % more
  area than their surface (layer faces left without a matching column), cells too coarse for
  the layers. Each line says what to change. A mesh with a warning still passes checkMesh.
- A result computed on a mesh that fails checkMesh is marked BADMESH in the validation tables
  and never counts as a pass.

## Exporting the mesh for other solvers

`tools/export/export_mesh.py <case> <format>` writes the mesh for Fluent (also read by
STAR-CCM+ and CFX), STAR-CCM+ / pro-STAR, VTK, EnSight or SU2 (`--list` shows them). All but SU2
keep the polyhedral cells as they are.

- **SU2** knows only tetrahedra, pyramids, prisms and hexahedra, so every other cell (a cut cell,
  a merged cell, a cell with a split face) is divided into pyramids and tetrahedra, and the
  element count rises (about 3 elements per cell on an offset-layer mesh). A face shared by two
  cells is divided the same way on both sides and on its boundary marker. A cell that no single
  point inside can see whole (not star-shaped) is divided in parts.
- A few cells on a strongly bent wall can be **tangled**: two of the cell's own faces cross each
  other (checkMesh does not see this). No division of such a cell alone has all elements the
  right way round, so it is divided together with the cells beside it, as one region (the
  region's volume is kept). On the 2026-11-25 exports this removed every inverted element on
  seven of the eight meshes; the offset-layer propeller kept 8 inverted elements of 2.38 million
  (from 226), in 9 tangled cells the writer could not resolve. The export prints a warning
  with the count when that happens.
- Check an SU2 file with `tests/export/check_su2.py <case> <file.su2>`: elements the right way
  round, volume and marker areas against the OpenFOAM mesh, and every element face matched
  (twice inside, once on a marker).

## Solver setup: things that matter for the answer

- **Drag on a cut-cell or snapped mesh: choose "Accurate" and refine outside the layers
  round the leading edge.** Measured on a NACA 0012 section at 10 degrees (drag 0.0117 in
  the wind tunnel): the default "Balanced" accuracy gave 0.0183, 57 % too high, all of it
  pressure drag. The loss is made outside the boundary layer round the nose, where the
  coarse cells meet the layer stack under the suction peak. Three steps remove most of it,
  in order of benefit for cost:
  1. *Accuracy "Accurate"* (Simulation tab, Numerics). It solves the velocity with the LUST
     scheme. No more cells, 1.3 to 2 times the iterations; drag 0.0140.
  2. *`refinementThickness` of 0.05 to 0.1 chord on the wing's patches*, which keeps the wall
     cell size out to that distance (12 to 29 % more cells); with step 1, drag 0.0128.
  3. *A refinement box of 0.2 chord round the leading edge* at the nose cell size; with steps
     1 and 2, drag 0.0122 (+4 %). On a 3D wing this is the expensive step, because the box
     refines along the span too.

  Layers resolved to y+ 1, trailing-edge and wake boxes and finer wall cells changed the
  drag by 1 % or less. Lift was within 2 % with any of these. **Limits:** near stall the
  drag stays too high (+28 % at 15 degrees, about half of it the SST model itself), and
  the stall angle and the forces after stall are not predicted reliably by a steady run:
  they need an unsteady run and probably a transition or scale-resolving model. A wing
  with free tips cannot be judged against section data: most of its drag is induced drag.
  [The study](https://github.com/Ultravis66/tessera-validation/tree/main/naca0012/drag_study).
- **Velocity inlet "normal to the face".** If the inlet is flat but a few of its faces are
  tilted, the setup now uses one direction for the whole inlet. Before, those faces blew
  sideways.
- **Rotating frame (propellers, rotors).** The rotating zone must be a shape of revolution
  about the rotation axis (a cylinder along the axis), and blades and hub are set to "turns
  with the rotating frame".
- **Sliding mesh (a region that really turns).** For the unsteady flow of a rotor - blades
  passing a strut, a mixer - instead of the frozen picture a rotating frame gives. The region
  that turns and the rest are meshed as two cases and joined:

  1. *Rotor case*: a body of revolution about the axis (a cylinder, say) as a patch whose name
     contains `interface`, with the rotating parts inside it as walls.
  2. *Stator case*: everything else, with the same body of revolution as a patch (name with
     `interface`) around a hole. The Pre-processor's cylinder with type patch makes both.
  3. Open the stator case, Simulation tab, Rotation, **Sliding mesh from two cases...**: choose the
     rotor case, the axis and the speed. (Or `tools/solver/sliding.py assemble --stator A
     --rotor B --out C --axis "1 0 0" --rpm 600`.) This merges the meshes into a new case C,
     makes the rotor's cells the cell zone `rotating` and joins the two interface patches
     (OpenFOAM's non-conformal couple). The two cases stay as they are; C cannot be re-meshed
     itself, only assembled again.
  4. C opens in the Simulation tab: Rotation is on with method "Sliding mesh"; set the walls inside
     the turning region to "turns with the rotating region", choose a time step and run
     (transient, incompressible; serial or parallel). The region turns at a constant speed, or
     with Motion "Rocks to and fro" by amplitude x sin(2 pi frequency x time) about an axis
     along x, y or z (a valve, a rudder, a pitching foil), or with "Turns freely, driven by the
     flow" as a rigid body on the fixed axis that the fluid's torque on its walls speeds up or
     slows down (a turbine wheel, a windmill, a flow meter): give its moment of inertia about
     the axis, the speed it starts with and, if it drives something, a load (a braking torque
     in proportion to the speed). Use 2 or more outer correctors then. The run monitor draws
     the body's speed. Checked on a wheel of two blades tilted 45 degrees in a stream of 5 m/s,
     from rest (OpenFOAM 13 and 14 alike): 17.2 rad/s after 0.2 s and still gaining, towards
     the 36 rad/s at which flat blades would feel no torque; the angular momentum it gains
     after the start is the monitored torque summed over that time within 1.0 %.
  5. `tools/solver/sliding.py coverage C` says, from the run's log, whether the two sides of
     the interface cover each other (1 is a perfect fit; what is not covered acts as a
     frictionless wall).

  Which mesher for which region (duct with a turning cylinder, uniform stream, the exact answer
  being the stream itself; 2026-11-24):

  | Stator | Rotor | Interface covered | Stream |
  |---|---|---|---|
  | snapped | snapped | 1 everywhere | within 0.05 % (pressure within 0.3 % of the dynamic pressure) |
  | snapped | cut cells with offset layers on its walls | 0.92 at worst, 0.999995 on average | (paddle test: ran to the end) |
  | snapped | cut cells, no layers | 0.37 on a few faces | 7 % off at worst, 8 cells of 39 000 over 1 %, all at the interface's rim (2026-11-25, since the rim's points lie on the surface's own edge; it was 24 % off in 47 cells) |
  | snapped | cut cells, no layers, `cutCell { uniteSmallFacesOn (rotorInterface); }` | 0.96 at worst | 7 % off in one cell, 15 cells over 0.5 % (30 without the setting); pressure 5 % (2026-11-26) |
  | snapped | the same, with the interface's cells half the size | 0.95 at worst | 0.77 % off at worst, one cell over 0.5 %; pressure 3.1 % |
  | cut cells with the sharp-edge switches | cut cells | 0.66 at worst | 18 % off in 28 cells |
  | cut cells | cut cells | down to 0 | wrong (92 % off) |

  So: the stator **snapped**; the rotor snapped, or cut cells with offset layers. A cut stator
  rounds the rim of the hole. A cut rotor's interface has two faults at its rim. Small faces: a
  cell's boundary is divided along the surface's facet edges into narrow strips, and at the rim
  into pieces tilted against each other; the other side's faces cover such a face badly (0.37).
  `cutCell { uniteSmallFacesOn (<the interface patch>); }` unites them with a larger face of
  their cell (no interface face under a tenth of a cell face is left at the rim, coverage 0.96).
  Long rim edges: the cut cells' edges along the rim are straight chords up to a cell's diagonal
  long that skip the surface's own vertices (sag 0.34 mm on this cylinder, 0.15 mm on the snapped
  side), which leaves slivers of the rim cells' faces without a partner; that is the 7 % in one
  thin cell. Halving the interface's cells brings it to 0.77 %; still above the test's limits
  (0.5 % and 1 % of the dynamic pressure), so a cut rotor without layers is not recommended yet.
  (Tried and not kept, 2026-11-26: putting the surface's own vertices into those rim edges. It
  brings the 25 mm mesh from 7 % to 1.8 % but the 12.5 mm mesh from 0.77 % to 2.2 %: the rim
  cells' barrel faces then have one edge on the surface's polygon and the opposite edge still a
  chord, are slightly conical, and pass a flux the stream does not have. The error of a cut
  rotor's interface goes down with the sagitta of its rim chords, so with smaller cells at the
  interface; a snapped rotor has none of it.) Offset layers on a body
  need cells no larger than about the layers' whole thickness there (the mesher warns
  otherwise): round a paddle 2.4 cells thick the layers were left with gaps.

  A part that passes through the interface (a shaft) has to be cut at it in the geometry of both
  regions; that is not automated. The Results tab shows the turning region where it has turned
  to at each saved time.

  The validation propeller on a sliding mesh (436 000 cells, the coarse sizes, one snapped
  layer, 400 rpm; 87 minutes for 6.7 turns on 16 cores): thrust 3887 N and torque 583 N m,
  steady from the second turn on, against 4506 N and 735 N m (-13.7 % and -20.7 %). The
  frozen-rotor runs on like meshes land between -16 % and +14 % in thrust and -5 % and +25 % in
  torque, depending on the rotating zone and the wall treatment; the frozen rotor at the medium
  sizes (2.1 million cells, 2 snapped layers) gives -6.1 % and +7.6 %, flat from iteration 1000.
  The sliding mesh at the medium sizes (2.0 million cells) was started and runs (interface
  covered, 11 s per step, 2.6 hours per turn on 16 cores); its three turns are queued with the
  two remaining medium frozen-rotor runs.
- **Conjugate heat transfer (heat conduction in a solid wall).** The solid is built on the
  fluid's own wall faces, so the two meshes meet **face to face** (a conformal interface: one
  solid face on every fluid wall face, nothing interpolated):

  1. Mesh the fluid as usual, with boundary layers on the walls where the flow needs them.
  2. Simulation tab, Fluid, **Solid wall for heat transfer...**: tick the walls the solid lies
     behind, give its thickness, the number of cells across it and the material. (Or
     `tools/solver/cht.py add-solid --case A --out B --patches "wall" --thickness 0.01`.) A
     new case is made; the fluid case stays as it is.
  3. The new case has a section "Solid" (material, starting temperature, and for each outer
     surface of the solid: adiabatic, a temperature, convection to surroundings, or a heat
     flux). The shared wall is a wall whose heat goes to the solid. The flow type is the one
     with energy; for a liquid choose Density "constant" (set for water automatically).
  4. Run as usual (steady or transient, serial or parallel). The run monitor draws the mean
     temperature of the solid and of the shared wall against time, and the heat through the
     wall. In Results, temperature runs on through the solid in plane cuts and line plots, and
     the solid's surfaces are listed as `solid:<name>`.

  Boundary layers belong on the fluid side only, and that is what you get: the fluid keeps the
  layers the mesher gave the wall, the solid's cells are all of the same thickness. Heat
  conduction has no boundary layer to resolve; thin cells in the solid at the interface only
  cost time steps.

  What this covers: a solid that is a wall of given thickness over part of the fluid's
  boundary (a plate, a pipe or duct wall, a shell, a slab under a channel). A solid body of
  another shape, standing in the flow with sides of its own, is not made this way yet.

  Checked against the textbook case of two bodies in sudden contact (Carslaw and Jaeger,
  section 2.15): water at 300 K against stainless steel at 350 K. The contact temperature
  must jump to 341.79 K and stay, and both temperature profiles are error functions. Computed
  (20 s, OpenFOAM 13 and 14 alike): contact 341.87 to 342.02 K (within 0.22 K, 0.4 % of the
  50 K step), profiles within 1.5 % in the water and 0.4 % in the steel, the heat through the
  wall within 2.9 % of k (Ti - Tf) / sqrt(pi alpha t).
  `tests/solver/cht/run.py` repeats it.

  And with flow, against the textbook result for laminar pipe flow heated by a uniform flux
  (Nu = 48/11 = 4.364 once developed; Shah and London): a pipe at Re = 100 with a 1 mm wall
  and a heat flux on its outer surface, 132 000 fluid cells and 67 000 in the wall, steady.
  Nusselt number at 15, 17.5 and 20 diameters 4.365, 4.391, 4.362 on OpenFOAM 14 (4.377 at all
  three on 13); the bulk temperature rises at 121.1 K/m against 120.9; the heat through the
  shared wall is the heat put on the outside within 0.1 %. Converged in 2255 iterations, 75 s
  on 16 cores. `tests/solver/cht/pipe.py` repeats it.

  A liquid with energy (Density "constant") takes its pressures as gauge values, like the
  incompressible flow type: at 1e5 Pa the pressure differences of a slow liquid flow are lost
  in rounding (the pipe above at 7 cm/s: the pressure solver stalled at 1000 cycles per
  solve, 1.1 s per iteration instead of 0.03).
- **Compressible flow with shocks (density-based solver).** Tiny cells stall it. With cut cells
  and no layers, cut cells under a fifth of their grid cell are merged by default ("Smallest
  cut cell"). Second order needs limited gradients; the setup does that.
- **The density-based solver's face flux** (Numerics: "Face flux", shown for the supersonic flow
  type). It decides how the flow through each face is formed from the states on its two sides.
  *Central* is OpenFOAM's own `shockFluid` flux (Kurganov): robust for strong shocks, but its
  dissipation scales with the speed of sound, so it smears contacts and boundary layers. *AUSM+-up*,
  *HLLC* and *Roe* are upwind fluxes from our add-on `densityFluid` (build it with
  `tools/solver/openfoam/build.sh`; the setup says so when it is missing). Measured on small cases
  with exact answers (`tests/solver/density_based/run.py`, OpenFOAM 13 and 14): shocks equally
  good with all four (Mach 2 ramp: shock angle within 0.3 degrees, pressure ratio within 0.07 %);
  a contact at rest kept exactly by the three upwind fluxes and spread over 31 cells by the central one;
  laminar flat plate at Mach 0.3, skin friction 1 % from Blasius with any upwind flux (0.7-0.8 % with
  the implicit step's reconstruction), 51 % high with central; at Mach 0.1 AUSM+-up loses less than
  half the total pressure HLLC and Roe lose. AUSM+-up scales its low-speed dissipation with a
  reference Mach number ("Reference Mach number"; 0 takes the free stream, at least 0.1). The upwind
  fluxes run with two stages per step, so a step costs about twice as much. The central choice writes
  exactly the files it wrote before.

  Which upwind flux: on these tests Roe and HLLC give the same numbers to two or three digits wherever
  the flow is smooth or the shock weak, and both converge faster with the implicit step than AUSM+-up
  at low speed (Mach 0.1 bump: a millionfold drop in 1540 iterations against 3450). Roe (Fluent's
  default) has two well-known faults, both cured by default: an expansion shock at a sonic point
  (Harten's entropy fix) and the carbuncle, a strong bow shock breaking up on a mesh aligned with it
  (Mach 3 cylinder, first order: without the cure the shock stood 1.43 radii off the body instead of
  0.76 and the stagnation pressure was 56 % of the right value; the cure switches to a more
  dissipative flux only in cells next to a strong pressure jump). With the cure Roe gave the smoothest,
  most symmetric bow shock of the three on that cylinder and the only second-order run that converged.
  AUSM+-up is the one to choose below about Mach 0.3 (least dissipation); at first order it showed a
  small jump at a sonic point in a rarefaction that the others do not. For transonic and supersonic
  work any of the three; Roe or HLLC where the implicit step's convergence matters.

  Steady density-based runs at low Mach (below about 0.3) converge slowly or not at all with
  explicit steps: a fixed-velocity inlet and a fixed-pressure outlet reflect sound waves, and the
  slowest of them never dies out (Mach 0.1 channel: the mean pressure swung by 0.7 dynamic
  pressures for 12 000 steps). Use the implicit stepping below for those, or the pressure-based
  solver (compressible flow type).

  With an upwind flux or implicit stepping (the add-on `densityFluid`), pressure outlets, velocity
  inlets and total-pressure inlets let sound waves out (Numerics: "Open boundaries", default "Let
  waves out"): a pressure pulse in a duct comes back at 1.4 % of its height, against 92 % from a
  fixed outlet pressure, 100 % from a fixed inlet velocity and 67 % from a total-pressure inlet at
  Mach 0.2. Once the flow has settled the set pressure, velocity or total conditions hold exactly,
  so the answer is the one the fixed values give; the Mach 0.1 channel then settles in 1900
  implicit iterations (HLLC) where with fixed values it never does. Not in a rotating frame (the
  fixed values are written there); "Fixed values" gives the usual conditions.
- **Implicit stepping of the density-based solver** (Numerics: "Stepping", shown for a steady
  supersonic case). *Explicit* (the default) is OpenFOAM's step, Courant number below 1, and writes
  exactly the files it wrote before. *Implicit* solves all cells together each iteration (our add-on
  `densityFluid`, with any of the three fluxes) and takes steps 20 to 100 times larger. The solver
  sets the Courant number itself from three numbers: "Courant number at the start" (default 5),
  "Lowest Courant number" (1) and "Highest Courant number" (100). It starts at the first and
  pushes the number towards the highest all the time. Two things tell it how far to go each
  iteration. The size of the change: no cell's density or pressure changes by more than a fifth
  in one iteration ("Largest change in one iteration", 0.2; a larger change is scaled back in
  that cell). When more than one cell in a thousand wanted more, the number comes down in
  proportion; when that many wanted more than half of it, the number is held; otherwise it rises,
  by as much as the residual fell (5 to 30 % an iteration). It is halved when a cell would not
  have stayed positive or the residual more than doubles. And one test with a check: when the
  residual has stopped coming down for fifty iterations, the solver tries shorter steps (halved,
  up to three times). If the residual then falls again at once, the step was too long and the
  number stays down, not approached again for a while; if nothing changes, it was not the step
  (at low speed the residual swings with the flow's own slow pressure waves) and the number goes
  back up. So where the highest number is more than the case can take, the run settles under
  what it can take (the Mach 2 ramp with AUSM+-up, asked for 100: it works at 12 to 25), and a
  low-speed case is not held at the lowest number for no reason (the Mach 0.1 bump runs at the
  highest). Asking for far more than the flux takes costs iterations while the solver finds
  that out: a sensible highest number is still worth setting. The run monitor charts the Courant
  number it used beside the residuals (each residual over its largest).

  Implicit stepping also forms the face states with a smooth limiter (Venkatakrishnan's), not
  the usual face limiters: with those the residual of a steady run stops falling at a few per
  cent of its start wherever there is a shock (the limiters keep switching there) and at 0.2 % at
  low speed. Measured (`tests/solver/density_based/run.py`, OpenFOAM 13 and 14, one core): Mach 2
  ramp, residual down a million-fold in 235 iterations with AUSM+-up and 242 with HLLC, where the
  face limiters stop at 5 %, and the same on the ramp made 100 times smaller; Mach 0.1 bump with
  AUSM+-up, down to 8e-10 of its largest in 6000 iterations where they stop at 2e-3 (it gets there
  slowly, 3500 iterations to a millionth: low speed is stiff for a density-based solver); laminar
  plate, skin friction 0.7 % from Blasius (0.98 % with the face limiters). Shocks are as sharp
  (2.5 cells across against 2.7 to 2.9); the pressure ahead of a shock may dip by 0.4 %; a contact
  at rest stays exact. "Robust" accuracy keeps first-order states.

  In parallel, and across periodic (cyclic or non-conformal) boundaries, the implicit step passes
  each cell's change across the cut between its two sweeps, so a run on many cores converges in
  about as many iterations as on one (Mach 2 ramp at Courant number 300: 241 iterations to a
  millionth on one core, 202 on four; before, the run on four cores never got there; Mach 0.1 bump
  on eight cores: 1577 iterations against 1541 on one, 1797 before). A step too long for a cell no
  longer stops the run: the step returns, says so in its log line, and the Courant number comes
  down.
- **A steady run ends when its answer is in.** With a force, an average pressure, a temperature
  or a heat flow monitored, the run stops, with its results saved, once every monitored value
  has changed by less than 0.05 % of its size over the last 300 iterations (Run control: "Stop
  when the monitored values are steady"; the status then says so and names the value that
  moved most). Residuals often stop falling before they reach their target: with
  least-squares gradients the airfoil's pressure residual stays at 8e-5 while its forces are
  constant to five digits from iteration 500, and the run went on to its 3 000 iterations.
  Without such a monitor nothing is watched and the run ends on residuals or iterations as
  before.
- **Pseudo-time marching: a larger step after the start.** A compressible steady run that
  marches in pseudo time starts with a Courant number of 0.5, which the start from rest needs,
  and by default keeps it. "Courant number after the start" (Numerics) raises it once the
  start is over. How far it can go depends on the case, and too far does not always break the
  run off: it can settle on a wrong state, so watch the mass flow and the forces after the
  rise. Measured on the validation venturi: with wall layers and turbulence, 5 converged in
  1 600 iterations (7 minutes) where 6 000 iterations at 0.5 (24 minutes) ended 1 % short and
  still rising; the same venturi inviscid converged with 1.5, and with 2 reached its state and
  then left it. Where pressures drive the flow (a total pressure at the inlet, a pressure at
  the outlet) the mass flow counts as a monitored value and ends the run when it has settled.
- **A steady run that does not converge** is a warning about the mesh or the setup, not only
  about the solver. After the flat-boundary fixes the airfoil converged in 300 to 500
  iterations where it had run 3 000 without converging.
- **Non-orthogonal correctors** (Numerics; -1 chooses from the mesh, the line "From the mesh"
  says what was chosen and why). From the largest non-orthogonality in the case's mesh check:
  none below 60 degrees, one from 60 to 75, two above. A run marched in time (transient, and
  steady by pseudo-time marching) gets at least one (2026-11-26): it solves the pressure once
  per step without iterating the step out, and on a mesh under 60 degrees the explicit
  non-orthogonal part of the pressure equation can then feed a spurious pressure spot in fine
  wall layers (the 2D cylinder at Re 40 settled at a drag coefficient of 31 instead of about
  1.5; with one corrector the spot does not form). A steady run keeps the mesh's choice; a
  number you give is used as given; the density-based solver has no pressure equation and is
  not affected.
- **Two fluids with a free surface (VOF).** Flow "Two fluids with a free surface (VOF)": water
  and air, or any two fluids that do not mix, each with constant density, with gravity and
  surface tension (OpenFOAM's incompressibleVoF, 13 and 14 alike). A tank that sloshes, a dam
  that breaks, a channel with a free surface, a jet into air.
  - *What you give.* Fluids: fluid 1 is the one the phase fraction counts (alpha 1: all fluid 1,
    usually the liquid), fluid 2 the other; each a name (it names the files, e.g. alpha.water), a
    fluid from the list or your own density and viscosity; the surface tension between them
    (0.07 N/m for water and air; 0 leaves it out). Physics: gravity (0 0 -9.81 by default); its
    direction says what is up. Starting values: fluid 1 below a fill level (a height against
    gravity), and up to four boxes, spheres or cylinders of fluid 1 or fluid 2 placed after it
    (a water column, a drop, a bubble), each over the ones before. Choosing the flow type sets
    the run transient and laminar and 3 pressure correctors; a far field becomes "open to the
    atmosphere".
  - *Boundaries.* Wall (with a contact angle, measured through fluid 1, or none: the default);
    velocity inlet bringing fluid 1, fluid 2, or fluid 1 below a height and fluid 2 above it;
    pressure outlet (the pressure at the reference height, hydrostatic below and above it: the
    level downstream is held at the reference height); open to the atmosphere (a total pressure,
    outflow free, what flows back in is the lighter fluid: the top of a tank); symmetry and the
    mesh's own types as for one fluid.
  - *Pressure.* The solver's pressure is p_rgh = p - rho g h; p (in Pa, gauge) is computed from
    it. The reference height (OpenFOAM's hRef) is the fill level, so p_rgh starts at about 0
    everywhere. In a closed box the pressure is pinned to the starting pressure at the centre of
    the highest cell (a point, so it holds in a parallel run).
  - *Defaults and why.* As OpenFOAM's damBreak tutorials (13 and 14 write the same): the phase
    fraction by MULES with interface compression (vanLeer, coefficient 1), 2 corrections per
    step, no sub-cycles, the semi-implicit MULES correction; no momentum predictor (with
    densities 800 times apart the predicted velocity is of no use); Euler in time (OpenFOAM's VoF
    solver takes only Euler or Crank-Nicolson). The time step is held below the Courant number
    (1) and below the Courant number at the interface (1, "Largest Courant number at the
    interface"; lower it to 0.2 to 0.5 where surface tension leads).
  - *Where the fluids start* is written as system/setFieldsDict and put into the fields of time
    0 by setFields when a run starts from the beginning, before the mesh is split for a parallel
    run; a run that goes on from saved results keeps what it has (writing the case again does
    not reset it).
  - *Monitors and results.* The run monitor draws the volume of fluid 1 in the domain every step
    (constant in a closed box: the check that nothing is lost) and the interface Courant number
    beside the Courant number. Forces on walls take the density of the mixture in each cell; the
    mass flow through the boundaries is that of both fluids. The Results tab lists the phase
    fraction and p_rgh, and "Free surface" adds the iso-surface of the phase fraction at 0.5.
  - *What the checks show* (tests/solver/vof/run.py, 13 and 14 alike, 2026-11-26). A closed box
    half full of water stays at rest (largest velocity 6e-13 m/s), the pressure at the bottom is
    the weight of the two columns to 0.01 Pa, the force on the bottom the same, the volume of
    water constant to rounding. The collapsing water column of Martin and Moyce (1952; 57 mm wide,
    114 mm high) on cells of a tenth of its width: the front's mean speed after t* = 1 is 1.505
    sqrt(gH) against the measured 1.69 (-11 %; the experiments of this kind lie between 1.30 and
    1.74), below the shallow-water limit of 2 sqrt(gH); with the 2D mesher at a/10 and a/20
    (validation case dam_break) -12.2 % and -9.2 %, closing in with the cells. The water's volume
    changes by 2e-7 of itself. On 2 processes the same volume history (to 1e-7) and the same front.
    A run stopped and continued does not go on bit for bit (neither does OpenFOAM's own
    damBreakLaminar tutorial): the water as a whole stays within a fifth of a cell of the run in
    one go, the thin tip of the front along the bed can run a few cells ahead for a while.
  - *Not in this version* (problems() says so): compressible fluids, phase change and
    cavitation, more than two fluids, a rotating frame, sliding or moving meshes and bodies moved
    by the flow together with two fluids, wave making, heat (conjugate heat transfer), steady or
    pseudo-time runs (the solver is transient only), mass-flow and total-pressure inlets (use a
    velocity inlet, or "open to the atmosphere"). With a turbulence model OpenFOAM's damping of
    turbulence at the free surface (VoFTurbulenceDamping) is not written: the model sees the
    surface as a shear layer and makes too much turbulence there.

## Rotor 37: the compressor validation case

NASA Rotor 37 is a transonic axial compressor rotor (36 blades, 17188.7 rpm, design pressure ratio
2.106) measured in detail at NASA in the 1990s and used for a blind test of CFD codes in 1994. The
case `tests/validation/cases/rotor37.py` runs a 20 degree sector (two blades, tip clearance
0.356 mm) through a speed line at design speed and compares it with the measured speed line of the
isolated rotor (NASA's data file, from Suder, NASA TM-107310). Sources and checksums of every number
and file: `tests/validation/data/rotor37/SOURCES.txt`. The tip-layer run met the choking-flow, near-choke pressure-ratio and efficiency criteria. [Design-speed results and flow fields](https://github.com/Ultravis66/NASA-Rotor37-turbomachinery-tessera/tree/main/tessera).

**The patch names of the surface are the other way round from the flow.** The gas enters through
the patch named `outlet` (z = -0.08 m) and leaves through `inlet` (z = +0.13 m). The case gives
`outlet` the total-pressure inflow and `inlet` the back pressure. Taken literally, the rotor runs
backwards (pressure ratio 1.3 in the first runs of 2026-11-21). The rotor turns about -z.

What the case does, and why:

- **Mesh:** cut cells or offset layers (5 layers, ratio 1.3, first 0.05 mm on blades, hub and
  casing), the tip gap filled with 3 cells from blade tip to casing (`gapFill`; fewer are not
  enough, 4 doubles the mesh), blade edges refined from an edge file the case writes from the
  surface, and `cutCell { exactFlatBoundaries yes; }`, without which the periodic planes are not
  covered by their partner. The gap cells set a floor of about 250 000 cells whatever the passage
  cell size, so the coarse variants are only somewhat smaller.
- **A check against the surface after meshing:** the mesh's volume within 0.2 %, the open ends and
  periodic sides within 0.5 % of their area on the surface, and no wall faces lying in a periodic
  plane. checkMesh does not see these. The cut-cell meshes made on 2026-11-26 fail it: 3.4 % (4 mm
  cells) to 6.9 % (8 mm) of each periodic side is labelled as hub, casing or blade (the meshes of
  2026-11-22 had none), so the case stops before the setup. The offset-layer meshes pass.
- **Periodic sides:** joined by a rotational non-conformal couple,
  `tools/solver/sliding.py periodic <case> --patches periodic_1 periodic_2 --angle 20`
  (periodic_2 turned +20 degrees about +z lands on periodic_1; -20 finds nothing). Every face on
  both sides must have coverage within 0.0001% of one. Failed coverage leaves the original mesh
  in place and stops validation before solver setup. For a different case with a deliberately
  uncovered part, use `--allow-partial`. That part stays on the original patch and becomes a wall
  that turns with the frame in a rotating-frame setup.
- **Solver:** density-based (`densityFluid`), HLLC face flux, implicit stepping with the
  automatic Courant number (start 2, lowest 1, highest 20: chosen, not yet tried on this case),
  k-omega SST with wall functions, rotating frame over the whole mesh. Inflow: total pressure
  101325 Pa and total temperature 288.15 K through the total-conditions inlet velocity (the stock
  directed total-pressure inlet freezes an arbitrary flux with this solver). Casing:
  MRFstationaryWall (a faceted casing standing still in a rotating frame leaked 3 % as a plain
  wall).
- **Stages:** a start at full speed crashed the earlier runs, so the speed is raised 20 / 50 / 76 /
  100 %; then the back pressure goes up point by point from 100 kPa (deep choke) to 140 kPa. Each
  point continues from the one before and ends when the flow through the boundaries has settled
  (the steady stop: 0.05 % over 300 iterations, judged on that point's own iterations). The
  validation runner's stages write the new speed into MRFProperties and the new back pressure into
  the field files the run continues from.
- **What is compared:** results are taken at the measuring stations 4.19 cm upstream and 10.67 cm
  downstream of the hub leading edge (mass-flow-weighted totals in slabs 8 mm thick), not at the
  boundaries. The choking mass flow against 20.93 kg/s (tolerance 1.5 %: the measurement's
  +-0.3 kg/s), and the total pressure ratio and adiabatic efficiency at 98 % of the choking flow,
  each side at 98 % of its own choking flow, against 2.084 and 0.879 from the measured line
  (tolerances 5 % and 3 points: half the spread of the 16 codes of the blind test, wider than the
  measurement's 0.2 % and 1.1 points). A point counts when it settled and both stations carry the
  same mass flow to 1 %; a line that stalls before 98 % of its choking flow gives no value and so
  misses. Each point's numbers, and its pressure ratio and efficiency against the measured line at
  the same share of choking flow, are in result.json.

Reproduce the design-speed comparison with `python3 tools/validation/runner.py rotor37 layers_edges --cores 16 --jobs 1`. Use `layers_edges_choke` for the shorter tip-layer viewing case. Both use the OpenFOAM 14 solver add-ons.

## Movies

A movie of a transient run - a dam breaking, sloshing, a wake shedding vortices, a part
heating up - is a sequence of pictures of one view with the solution time on each. There are
two ways to get the pictures:

- **From the saved results** (the full fields of every quantity, written every "Save results
  every" seconds). Any picture can be made afterwards, but each saved time costs the whole
  flow: on the 18 000-cell channel of the test below 1 MB per saved time in binary, on a mesh of
  a few million cells hundreds of MB. A smooth movie needs hundreds of frames: saving the full
  fields that often is rarely affordable.
- **A recorded view.** Set the picture up first, and the run writes only its surfaces (plane
  cuts, iso-surfaces, walls coloured by a quantity, arrows on a plane) with only the quantities
  they show, every N time steps or every given interval of solution time. Measured
  (tests/solver/movies/run.py, OpenFOAM 13 and 14 alike): the channel with an obstacle, a plane
  cut coloured by speed and the iso-surface of the Q criterion, 119 kB per frame against 1009 kB
  per saved time (12 %); its wall coloured by pressure 7 kB per frame. On a 3D mesh a plane cut
  grows with the cells of one cross-section, not with all of them, so the saving grows with the
  mesh. In a 2D case (one cell deep) a cut through the middle is as large as the mesh: the dam
  break's frame of the phase fraction and the free surface is 105 kB against 262 kB per saved
  time.

**A movie of a dam break, with the time on every frame:**

1. Set the case up in the Simulation tab (two fluids, transient) and write the case files, or run it
   briefly: the Results tab can set the picture up on the start fields (time 0).
2. Results tab: add what the movie shows - a plane cut coloured by the phase fraction, the
   "Free surface" (in a 3D case), walls coloured by pressure - and set the colours, a fixed
   range (Colour scale) and the camera.
3. Open **Record this view during the run**: give it a name, choose *every N time steps* or
   *every interval of solution time* (evenly spaced frames: the time step is shortened a little
   to land on them), and press **Save for the run**. The size of one frame (measured on the view
   you see), the number of frames of the whole run and their total, beside the size of one saved
   time, are shown there and in the Simulation tab under **Recorded views**, where the interval can
   be changed too, the view switched off or taken out. Hidden layers are not recorded, nor are
   streamlines (they need the whole volume).
4. Run the solver (from the start, or go on: the view is recorded from the next start). While it
   runs, **Show** at the top of the Results tab offers "Recorded view <name>" with its own list
   of times, which grows as the run goes on (looked at every few seconds); the frames are read
   from the small files, so stepping through them is quick.
5. **Pictures and video**: where the time goes on the picture (a corner, in large figures with
   its unit and a fixed number of decimals so that it does not jump about; or the small line
   under the colour scale), a title, and PNG or JPEG. **Record** steps through all recorded times
   and saves each picture as `images/<name>_<date>/frame_0001.jpg`, `frame_0002.jpg`, ... in the
   case folder. **Snapshot** saves the view as it is now as the next numbered picture in
   `images/snapshots/`.
6. **Make video** stitches the last recording on the server: an animated GIF and an animated
   WebP beside the frames folder, and an MP4 when the program ffmpeg is installed (otherwise it
   says so in one line and leaves the frames). The browser also makes a WebM video of a recording
   of up to 150 frames into your downloads.

**The video by hand.** The frames stay on disk, numbered, so any tool can stitch them:

- `tools/post/stitch.py <case>/images/<folder> --fps 24` writes `<folder>.gif` and
  `<folder>.webp` beside the folder (`--formats gif,webp,apng,mp4`). A GIF counts frame times in
  hundredths of a second: 24 per second becomes 25.
- With ffmpeg (an MP4 for slides and any player):
  `ffmpeg -framerate 24 -i frame_%04d.jpg -c:v libx264 -pix_fmt yuv420p -vf "pad=ceil(iw/2)*2:ceil(ih/2)*2" movie.mp4`
  (yuv420p for the players that need it; the pad makes width and height even, which it needs).
- Python: `imageio.mimsave('movie.gif', [imageio.imread(f) for f in sorted(glob.glob('frame_*.jpg'))], duration=1/24)`,
  or OpenCV's `VideoWriter`. MATLAB: `v = VideoWriter('movie.mp4', 'MPEG-4'); v.FrameRate = 24; open(v);`,
  then `writeVideo(v, imread(f))` for each file in order, and `close(v)`.

**Without a browser** (a cluster, a script, the assistant):
`tools/post/scene_frames.py <case> <name> [--format jpg] [--video]` draws every recorded time
with VTK off-screen, with the colours, ranges, camera, title and time label the view was saved
with, into `images/<name>_frames_<date>/`. The VTK on this machine draws through the X display
(it has no EGL or OSMesa build): it works where DISPLAY is set (here, the WSL desktop's display)
and refuses in one line where it is not. `--2d` draws with matplotlib instead and needs no
display, but only plane cuts that lie in one plane, seen face-on; a view with an iso-surface or a
wall is a 3D picture and is refused rather than flattened.

**The files.** Each layer of a view is an OpenFOAM `surfaces` function object of its own (so that
each writes only the quantities it shows): `postProcessing/scene_<name>_<layer>/<time>/layer<layer>.vtk`,
legacy VTK, binary, values at the points, one merged file per time also in a parallel run (the dam
break split in two and sampled on two processes gives the serial run's surfaces, points and values
equal). ParaView opens them directly. The
quantities the picture needs are computed just before by function objects of their own, at the
same interval, and not written into the time folders: Q, Lambda2, vorticity, wall shear stress,
and the magnitude of a vector whose iso-surface is shown. OpenFOAM 13 and 14 take the same files
(13 needs the plane's `planeType pointAndNormal`, which 14 accepts). Moving meshes are followed: on
a body moved by the 6-DoF mover the recorded wall is where the moved mesh's wall is. Recorded views
work for every flow type (incompressible, compressible, density-based, two fluids) and, every N
iterations, for steady runs.

**Limits.** An iso-surface must be of one field (p, a phase fraction, Q, speed, ...), not of a
component or of a derived quantity such as total pressure or Mach number; those can colour a
surface. A recorded view is not changed afterwards: to record a different picture save it again,
and note that under the same name the old frames stay in postProcessing and mix with the new
ones (clear the results, or use a new name). A run whose mesh is made anew on the way (a body
moved far) keeps writing into the same folders (each frame carries its own surface); that has
not been tried in a test.

## What has been validated

"Passes" means within the tolerance set for that case, on the path named. The rows dated
2026-11-24/25 are the validation run of those days (OpenFOAM 14 build, every variant of a case
on the same code; tables per case in the run's RESULTS.md, made by
`tools/validation/runner.py --report --root <results folder>`). Rows marked *(2026-11-20/21)*
are older and are re-run by the same queue. A variant shown as INFO (since 2026-11-26) is run and
reported with all its numbers but has no verdict, because there is no independent reference for
it; the tables give the reason, and RESULTS.md counts INFO apart from pass, miss and error.

| Case | Path | Result |
|---|---|---|
| Laminar pipe, Re 100 | snapped, 3 default layers (also constraint planner, legacy), D/12 and D/16 | pressure gradient -0.6 to -1.0 %, centre-line velocity -1.4 to -2.3 %, bulk velocity -0.3 to -0.5 % (2026-11-24) |
| Laminar pipe, Re 100 | snapped, offset layers (8 and 10 layers), D/20 and D/24 | pressure gradient -0.2 and -0.1 %, centre-line velocity -1.2 and -0.9 % (2026-11-24) |
| Laminar pipe, Re 100 | cut cells (3 layers, no layers, small cells merged), D/16 | pressure gradient -0.6 to -0.7 %, centre-line velocity -2.0 to -2.2 % (2026-11-24) |
| Venturi, subsonic compressible | snapped, 10 mm cells, slip walls | mass flow -0.8 %, throat Mach -0.7 %, throat pressure +0.1 % (2026-11-24) |
| Venturi, subsonic compressible | cut cells, 10 mm cells, slip walls | mass flow -0.5 %, throat Mach -0.3 %, throat pressure 0.0 % (2026-11-24) |
| Turbulent pipe, Re 1e5 | offset layers, wall functions | friction -2.9 %; wall-resolved -3.0 % *(2026-11-20/21)* |
| Sphere, Re 100 | snapped, 3 default layers (also constraint planner), D/32 and D/64 | drag -0.7 and -2.1 %, wake length -9.1 and -0.3 %; D/32 without layers +2.4 / -7.3 % (2026-11-24) |
| Sphere, Re 100 | snapped, offset layers, D/64 or D/40 with a finer wake | drag +3.9, +2.1 and +1.5 %, wake length -1.2, -1.8 and -2.5 % (163 000, 645 000 and 1.94 million cells; 2026-11-24/25) |
| Cylinder, Re 40 (slab) | snapped, 3 default layers, D/20 and D/40, four domain sizes (blockage 1 to 3.3 %) | drag -4.4 to +1.3 %, eddy length +2.3 to +4.7 % (2026-11-25) |
| Cylinder, Re 40 (slab) | snapped, no layers; offset layers (5 layers); cut cells (3 layers), D/40 | drag +3.9, +3.6 and +3.4 %, eddy length +4.6, -0.4 and +2.9 % (2026-11-25) |
| Dam break (VOF, 2D), Martin and Moyce column | 2D mesher (snapped), cells a/10 and a/20, laminar | mean front speed after t* = 1 -12.2 and -9.2 % (tolerance 15 %), water volume constant to 1e-6 (2026-11-26, single runs; a/40 not run yet) |
| Lid-driven cavity, Re 100, 400, 1000 (case `lid_cavity`; the lid a wall with wall motion "moving") | 2D mesher, L/64 and L/128 (Re 1000 also L/256), L/64 with 4 wall layers; snapped slab L/64 | centrelines against Ghia et al. (1982, Tables I and II from two reproductions; tolerance RMS 0.01 U, largest 0.02 U): 11 of 13 pass, largest difference 0.004 to 0.013 U at Re 100 and 400, 0.009 (L/128), 0.013 (L/256) and 0.019 (L/64 with layers) at Re 1000; misses at Re 1000 on L/64 without layers (0.046 U, 2D mesher; 0.032 U, slab). Steady, converged, 11 s to 9 min on 2 cores (2026-11-26). Vortex centre not compared (Ghia's Table V not fetched) |
| Flat plate, laminar | offset layers, tall domain | friction +0.5 and +2.0 % of Blasius (coarse), +1.1 and +2.9 % (fine) (2026-11-24) |
| Flat plate, laminar | offset layers, 3 layers on 5 mm cells | +0.3 and +3.4 % (2026-11-24) |
| Flat plate, laminar | snapped, default layers (legacy, legacy enhanced, constraint planner) | -2.1 to -3.4 % and +3.0 to +4.3 % (2026-11-24; on the meshes of 20 November these missed by 20 to 50 %) |
| Flat plate, laminar | 2D mesher, tall domain | +3.6 and +3.6 % (12 000 cells, 50 s on 2 cores), +2.7 and +3.6 % (32 400 cells) (2026-11-25, the first flow runs of the 2D mesher here; it continues the plate's layers onto the run-in patch by itself) |
| Turbulent flat plate, Re 5 million per m (NASA TMR, `tmr_flat_plate`) | 2D mesher, wall functions (first cell centre at y+ 45), plate cells 2 mm | against the TMR's CFL3D SST results: Cf at x = 0.97 +1.1 % (tolerance 12 %), Cf RMS over 0.1 to 1.9 4.6 %, u+ RMS 2.1 % (36 000 cells, 1 200 iterations, 63 s on 2 cores; 2026-11-26) |
| Turbulent flat plate, Re 5 million per m (NASA TMR) | 2D mesher, wall-resolved with the first cell centre at y+ 0.18, plate cells 1 mm | Cf at x = 0.97 +0.5 % (tolerance 3 %), Cf RMS 2.4 % (3 %), u+ RMS 1.6 % (2 %) (169 000 cells, 8000 iterations, 49 min on 2 cores; 2026-11-26). With the centre at y+ 0.85 the friction is 4.5 to 7 % low: see below |
| Mach 2 ramp, inviscid | snapped | pressure ratio exact, shock angle +0.5 % *(2026-11-20/21)* |
| Nozzle with a shock | snapped; cut cells | mass flow within 0.5 %, shock position within 0.7 % *(2026-11-20/21)* |
| Mach 3 sphere | snapped, second order | stand-off +5.4 %, stagnation pressure -0.9 % *(2026-11-20/21)* |
| NACA 0012, Re 6e6, 0, 4 and 8 degrees | offset layers | lift within 3.1 %, drag +2.9, +6.8 and +6.9 % (2026-11-24, least-squares gradients; it was +9.6, +10.9 and +27 % with Gauss gradients) |
| NACA 0012, Re 6e6, 8 and 10 degrees, blunt trailing edge, wall-resolved (y+ 0.7 to 0.8) | 2D mesher, 20 layers | 8 degrees: lift +4.4 %, drag +18.0 % in the slab's domain (8 chords upstream); +4.9 % and +10.5 % in a domain of 60 chords. 10 degrees, the TMR angle, 60 chords: lift +5.7 %, drag +11.7 % (2026-11-26). The study of 2026-11-27 (one core per run, against CFL3D SST; cp and cf against the TMR curves with `tools/validation/naca0012_surface.py`): the lift is too high along the whole chord (cp 0.03 off on both sides, suction peak -5.94 against -5.60) and the trailing edge does not close (cp 0.19 upper, 0.35 lower). A domain of 500 chords takes 5 % off the drag (lift +5.9 %, drag +5.9 %); cells of c/1280 round the trailing edge take 2 % off the lift and 5 % off the drag; halving the cells along the surface gives lift +5.9, -0.5 and -4.2 %, drag +5.9, +5.4 and +14.2 %, friction 0.00606, 0.00579 and 0.00525 (surface c/160, c/320, c/640): this does not converge, see "The 2D mesher's wall layers under refinement". All of it together (c/320, the outer boundary layer in surface-sized cells, c/1280 at the trailing edge, 500 chords) gives lift -2.8 % and drag +1.8 %, but with the pressure drag 13 % high and the friction 7 % low. Free-stream conditions on all four sides at 100 chords add 7.6 % to the drag (no point-vortex correction): keep the inlet, symmetry planes and outlet. The case's notes have the tables and the budget |

Not passing, or not yet shown:

| Case | Path | State |
|---|---|---|
| Laminar pipe | snapped, D/8 with 3 layers; D/12 without layers; D/12 with 3 offset layers | centre-line velocity -4.5, -3.9 and -3.8 % (limit 3 %); D/8 also misses the bulk velocity (-1.2 %, limit 1 %); the pressure gradient is within 2.6 %. Too few cells across the pipe (2026-11-24) |
| Venturi | snapped, 20 mm cells (10 across the throat) | mass flow -2.1 % (limit 1.5 %): too coarse (2026-11-24) |
| Venturi | snapped, offset layers, no-slip walls, k-omega SST (10 and 7.5 mm cells) | mass flow -13.8 and -14.5 %, throat Mach -15 and -16 % against the inviscid flow, on a converged flow (2026-11-24). That is the boundary layer: the diffuser's layer blocks 13 % of the exit area (displacement thickness 9 mm, from the saved fields), and the exit sets the flow of this subsonic venturi. Against a viscous estimate (quasi-1D core with a turbulent momentum integral: -13.1 % mass flow, uncertain by about 1.2 %) the runs are at -0.8 and -1.6 % in mass flow. Since 2026-11-26 the layered variants are shown with both comparisons but without a verdict (status INFO): the estimate was built after seeing the results and is no independent reference; viscous internal flow is validated against measured data by the Sajben transonic diffuser case (see the case's notes) |
| Sphere, Re 100 | snapped, D/16 | drag +1.5 %, wake length -39 %: too coarse (2026-11-24) |
| Sphere, Re 100 | cut cells (3 layers or none); offset layers (5 layers), D/32 | drag within 1.7 %, wake length -15, -18 and -20 % (limit 10 %; the snapped D/32 mesh gives -9.1 %) (2026-11-24) |
| Sphere, Re 100 | offset layers, D/40 with wake cells D/16 | drag +15.5 %, wake length +10.0 %; with wake cells D/32 it passes (above) (2026-11-24) |
| Sphere, Re 100 | cut cells, 3 layers, small cells merged (0.2) | the mesher crashed (2026-11-25); fixed the same day (a merged cut cell was taken for a hexahedron in the layer split), the flow run is queued |
| Cylinder, Re 40 (slab) | offset layers, 10 layers, D/40 | drag +5.2 % (limit 5 %), eddy length -0.7 % (2026-11-25) |
| Cylinder, Re 40 | 2D mesher, D/64, marched in time | drag +1 900 % (2026-11-25): with one outer corrector and no non-orthogonal corrector a spurious pressure spot formed in the wall layers within 100 steps and stayed (Cd 31, Cl 22, steady; the swings at the very end are the last few steps). Reproduced on a small mesh of the same cell sizes; one non-orthogonal corrector removes it (the force then falls smoothly), now set in the case (and since 2026-11-26 the default for every run marched in time), to be run again. The same mesh with the steady solver gives drag +1.0 % but eddy length -24 % without converging (its lift swings slowly) |
| Flat plate | no layers (snapped or cut cells), 5 mm cells | friction +44 and +56 % (snapped); -2.8 and +63 % (cut cells): the boundary layer is 1.4 cells thick. The +5.0 and -1.9 % reported until 2026-11-24 came from a mesh whose inlet patch was 9 % too small (the flat-boundary defect, fixed since): its free stream ran at 1.25 m/s instead of 1.5, and the two errors cancelled |
| Flat plate | offset layers, standard domain | +5.3 and +9.1 % (fine), +4.5 and +8.1 % (coarse): the domain is too low; the tall-domain variants pass |
| Flat plate | 2D mesher, standard domain | +7.3 and +9.7 % (10 700 cells): the domain is too low, as for the offset layers; the tall-domain variants pass |
| NACA 0012 at 12 degrees | offset layers | runs of 2026-11-21 with Gauss gradients, against the SST reference (Cl 1.249, Cd 0.0150): lift -4.9 % (-2.7 % on a finer mesh), drag +59 % (settled: the last 100 iterations moved it 0.07 %) and +40 % on the finer mesh, which the residual target stopped while its drag still fell 0.65 % per 100 iterations (about +36 % when carried on). Not run since with least-squares gradients, which took 4 to 20 points off the drag at 0 to 8 degrees |
| NACA 0012 at 16 degrees | offset layers | stalled too early; at stall steady RANS is not reliable anyway |
| NACA 0012 at 8 degrees | snapped, 3 layers | lift +3 %, drag +42 %, did not converge |
| NACA 0012 at 8 degrees | cut cells, 8 layers | lift -5 %, drag +37 % |
| Turbulent flat plate, Re 5 million per m (NASA TMR) | 2D mesher, wall-resolved, plate cells 4, 2 and 1 mm | with the first cell centre at y+ 0.85 to 0.9 Cf at x = 0.97 is -6.7, -4.7 and -4.5 % (tolerance 3 %, from the TMR's own scatter, grid convergence and the incompressible codes' offset) and u+ 0.7 to 1.2 too high from y+ 10 out; with the centre at y+ 0.37 (2 mm cells) -0.8 %, but Cf RMS 3.8 % and u+ RMS 3.0 % (tolerances 3 and 2 %). At y+ 0.18 on 1 mm cells every measure passes (row above). OpenFOAM's k-omega SST with a resolved wall wants the first cell centre at y+ 0.2 to 0.3, not about 1. Converged (Cf constant to 5 digits from 8000 to 12000 iterations); not the layers' growth, the gradient or turbulence schemes, nor k = 0 at the wall (2026-11-26) |
| Turbulent flat plate, Re 5 million per m (NASA TMR) | 2D mesher, wall functions, plate cells 4 mm (first cell centre y+ 60) | Cf at x = 0.97 -0.8 %, but the layer turns turbulent only at x = 0.13 (0.08 with 2 mm cells; wall-resolved: at once): Cf RMS from x = 0.1 18.5 % (tolerance 12 %) (2026-11-26) |
| Bump in a channel, Re 3 million per m (NASA TMR, `tmr_bump`) | 2D mesher, wall-resolved and wall functions, wall cells 4 and 2 mm | no variant passes. Cp at the crest -0.7 and +4.5 % (resolved), Cp RMS 0.008 (tolerance 0.01); Cf at the TMR's three stations -21 to +3 % resolved (tolerance 6 %), -77 to -9 % with wall functions (15 %). Over the slopes the wall values ripple face to face (period: cell size over slope) where the 2D mesher's layer stack, one cell thick, steps through the grid; under the ripple resolved Cf is 9 to 14 % low and the finer mesh is further off, and a first cell at y+ 0.35 (which fixes the flat plate) leaves it 10 to 21 % low. Wall functions: k lags in the acceleration ahead of the crest and the friction follows it (under the ripple 10 to 40 % low on 4 mm cells, 50 to 70 % on 2 mm) (2026-11-26) |
| Viscous Mach 2 ramp | offset layers | pressure ratio -7 % against inviscid theory *(2026-11-20/21)*; a variant with the upwind face flux (AUSM+-up) is prepared for when the present run of this case is in |
| Backward-facing step, Re_H 36 000 (case `backward_step`, NASA TMR, Driver and Seegmiller) | 2D mesher, k-omega SST with wall functions (37 000 and 106 000 cells) and resolved to the wall (16 layers, first cell 7e-4 H; 150 000 and 237 000 cells); Spalart-Allmaras resolved | against CFL3D on the TMR (tolerances 0.35 H, RMS Cf 2.5e-4, RMS Cp 0.02): reattachment passes on all five (SST 6.41 to 6.67 H against 6.54; SA 6.40 against 6.07; measured 6.26); Cf passes on the two SST wall-resolved meshes (2.1e-4, 2.3e-4), misses with wall functions (2.7e-4, 3.0e-4) and SA (3.2e-4); Cp misses on all (0.027 to 0.029): Cf ahead of the step 7 to 18 % above CFL3D's and a stronger suction under the shear layer (Cp -0.25 to -0.27 at 1 to 2 H against -0.20). Steady, converged (residuals 1e-6, wf_coarse to the steady stop), 3 to 24 min on 2 cores (2026-11-27). Must start from potential flow: from the uniform stream the wall-resolved mesh fell into a spurious circulation |
| Marine propeller | snapped, 1 layer | thrust -5 %, torque +2 % against the owner's own runs, but y+ about 900; with y+ about 100 (5 layers) thrust is -17 %. The answer moves more with the rotating zone than with the mesh - see the case report |
| Rotor 37 | 1.297M cells, offset tip layers | Design-speed choking flow −0.04%, pressure ratio −1.01% and efficiency −2.97 percentage points at 98% of choke. [Results and limits](https://github.com/Ultravis66/NASA-Rotor37-turbomachinery-tessera/tree/main/tessera). |

## Motion: prescribed, or by the flow

The Simulation tab's **Motion** section has two tick boxes; each shows its fields only when ticked.

- **Prescribed motion (RBM).** A motion that is given, by one of three methods:
  - *Rotating frame* (steady, frozen rotor) or *sliding mesh* (a region that really turns behind
    a sliding interface, at a constant speed or rocking to and fro): for rotors.
  - *A body given by its walls*: the body turns about an axis and travels, steadily or to and
    fro, **any distance**. Pick its walls, give the axis, the speed (or amplitude and frequency),
    the velocity of travel, and how often the mesh is replaced. The mesh round the body moves
    with it and stretches; at each of those times the solver replaces it by a mesh made
    beforehand with the body where it is then and maps the flow onto it (OpenFOAM's mesh-to-mesh
    mapping). `tools/solver/remesh.py meshes <case>` makes those meshes (the body's walls are
    moved in the case's surface and the mesher runs once per time); the setup refuses to write
    the case until they exist. This is how OpenFOAM 13 and 14 take a body further than a
    stretched mesh allows: **they have no overset (chimera) meshes**, and this tool does not add
    them. Transient, incompressible. Checked without a flow: the flap of
    tests/solver/remesh/run.py turns 36 degrees and travels 0.15 m through two mesh replacements,
    its wall points within rounding of the rigid motion. With a flow (the same flap in a stream of
    1 m/s, tests/solver/remesh/flow.py, OpenFOAM 13 and 14, one process and several): the
    continuity error and the force on the flap go on across both replacements.
- **Body moved by the flow (DFBI).** A rigid body that the fluid's force on its walls moves, with
  up to six degrees of freedom. Transient, incompressible.
  - *A body given by its walls*: pick its walls (nothing else is set on them), give the mass, the
    centre of mass, and the inertia matrix about it in six boxes (Ixx, Iyy, Izz and Ixy, Ixz,
    Iyz; they are turned into principal moments and axes for OpenFOAM). For a body of one
    material, give its density instead: mass, centre of mass and inertia matrix are worked out
    from the shape its walls enclose in the mesh and filled in (a 0.4 m aluminium cube: 172.8 kg,
    4.608 kg m2 about each axis); change any of them by hand afterwards. Tick the directions it is
    free in: travel along x, y, z and turning about x, y, z (one turning axis, all three or none).
    The mesh moves with the body within the first distance and stands still beyond the second;
    between them it stretches, so the motion can be moderate, not unlimited. The band must end
    before any other boundary: where one that the body does not touch is nearer (a channel's
    side wall; a plane the body passes through does not count), the setup draws the band in to
    0.9 of that boundary's distance from the body (the first distance to at most half of that),
    measured on the mesh at every write and at every new mesh on the way, and says so under the
    two distances; a band left thinner than two cells there is warned of. Otherwise OpenFOAM 13
    holds that boundary's points while the cells beside them move (the cells fold) and OpenFOAM
    14 moves them with the band (the wall bulges). A flap pulled towards a side wall 0.23 m away,
    through a new mesh: the wall's points stay put on both versions (with the band as given
    OpenFOAM 14 moved the wall by 0.02 m, and OpenFOAM 13 reached 59 degrees of non-orthogonality
    where it now stays at 36)
    (tests/solver/remesh/body.py --wall, a dry run). Near a wall the mesh is renewed more often:
    with the band drawn in, the turning allowed before a new mesh is scaled with the band left
    against the band as given (25 degrees become 16.9 for a band drawn in from 0.27 to 0.183 m)
    and the travel is at most half the band left, so that the thinner band keeps the margin a
    band as given has beyond its limits. Measured on the flap, dry runs along the path of the
    free flap in a stream: at 1, 1.2 and 1.4 times the limits no cell turned inside out, largest
    non-orthogonality 57, 70 and 84 degrees (80 at 1.36 times with the band as given); with the
    angle limit left at 25 degrees, 132 cells turned inside out at 1.36 times
    (tests/solver/body_motion/mover13.py). An acceleration on
    the body can be given (gravity); the flow carries no weight here and gives no buoyancy.
    *Springs and dampers* (tick box, each off at 0): a spring between a point fixed in space and
    a point of the body (stiffness, rest length, damping along it), a damper on the body's
    velocity, a spring that turns the body back to its starting attitude (with damping) and a
    damper on its rate of turning. They are OpenFOAM's restraints (linearSpring, linearDamper,
    linearAxialAngularSpring about the one free axis or sphericalAngularSpring, whose moment goes
    with the sine of the angle, and sphericalAngularDamper) and carry on across a new mesh made on
    the way. Checked on OpenFOAM's rigid body by itself against the exact motions, within 0.1 %
    (tests/solver/body_motion/restraints.py), and in the mesh mover of a real case, a dry run of a
    flap on a spring: the exact swing within 0.5 %, the mesh moving with it, OpenFOAM 13 and 14
    (tests/solver/body_motion/restraints_mesh.py). With a flow: the flap in a steady stream
    (Reynolds number 30), free to travel along the stream on a spring and damper, or to turn
    about its span on a turning spring and damper, comes to rest within 2 s and the spring then
    carries the stream's force (0.525 N) and the turning spring its moment (0.0291 N m) as the
    forces function object reports them, within 0.01 %, OpenFOAM 13 and 14
    (tests/solver/body_motion/restraints_flow.py, about 6 minutes on 16 cores).
    *Results along the body's own axes*: the run monitor adds two charts for a moving body (moved
    by the flow, or a prescribed motion of a body given by its walls or of a sliding region): the
    force on the chosen walls along the axes that turn with the body (the model's axes as they
    stood at the start, or the body's own system if it was given in one), and the moment about
    its centre of mass (prescribed motion: about the moving axis point). Choose the body's walls as
    the walls whose force is recorded (Monitors). They run on across the new meshes made on the
    way (tests/solver/body_motion/axes_results.py).
  - *A part behind a sliding interface*: turns without limit about a fixed axis (inertia about
    the axis, starting speed, a load). This is the sliding mesh driven by the flow.
  - *Further than the stretched mesh allows*: by itself. The stretched mesh gives out at about
    55 degrees of turning (measured on a flap in a stream: the run fails there). With "Make the
    mesh anew as the body moves" (on by default) the run stops when the body has turned by 25
    degrees, or travelled half the band between the two distances, since its mesh was made
    (both stricter where the band is drawn in near another boundary, see above);
    a mesh is made for the body's new place, the flow is mapped onto it, and the run goes on.
    The same flap: 109 degrees in 0.5 s through five new meshes (four before its band was drawn
    in by the channel's side walls 0.3 m from its tips), its rate of turning smooth
    across each (tests/solver/remesh/body_flow.py, 140 s on 8 cores). By hand the step is
    `tools/solver/remesh.py continue <case>`. It reads the body's place and attitude from what
    the mover saved, moves the body's walls there in the case's surface, makes a mesh for it,
    maps the saved fields onto it (OpenFOAM's mapFields) and sets the case to go on from that
    time with the body's velocities and accelerations as they were. The old mesh and the earlier
    saved times move to `<case>/before_<time>`; the Results view still lists those times and shows
    each on the mesh it was computed on (time 0 on the first mesh). (This is the re-meshing of the prescribed
    motion above for a body whose later places are not known beforehand; OpenFOAM has no overset
    meshes.)
  - *Dry run*: "moved by the acceleration alone" leaves the fluid's force out. With OpenFOAM's
    mesh-motion-only solver this shows the motion and the mesh round the body in seconds, and
    it is how the motion is tested here: the mesh against the body's state, and a run with a new
    mesh in the middle against one without (tests/solver/remesh/body.py).
  - Two faults of OpenFOAM's own movers were found that way and are worked round. OpenFOAM 14
    puts a body that turns and travels elsewhere in the mesh than its state says; the setup
    uses a corrected mover from the add-ons (`placedSixDoFRigidBodyMotion`, built by
    `tools/solver/openfoam/build.sh`). OpenFOAM 13 folds the mesh round a turning body whose
    start frame is not the model's axes (it turns the mesh between the body and the rest about
    another axis than the body), and with its weights it folds the band round a body that turns
    and travels before the re-mesh limits are reached. Under OpenFOAM 13 the setup uses the
    add-on's corrected mover of the same name for every body moved by the flow: it turns that
    mesh as the body turns and spreads the motion over it as OpenFOAM 14 does
    (tests/solver/body_motion/mover13.py: 35 degrees of turning without a folded cell, where
    OpenFOAM's own mover folds 203 cells by 7 degrees; the motions of the flow runs up to the
    re-mesh limits). Bodies not free about all three axes still start in the model's axes.
- **Axes: global or body-fixed**, for both. The motion's numbers are given along x, y, z of the
  model, or in a coordinate system fixed to the body: where its origin lies in the model, its x
  axis, and a second direction that fixes its y axis (z completes them). The body's system shows
  only when chosen.
  - Prescribed rotation: the axis point and direction are then in the body's system (a shaft that
    stands at an angle is simply an axis of it).
  - Body moved by the flow: the centre of mass, the inertia matrix, the free directions and the
    starting velocities are in the body's system, as a CAD system reports a part's mass
    properties; gravity stays along the model's axes. With a density, the values are filled in in
    the body's system.
  - Free directions given in the body's system turn with the body: a body free along its own x
    keeps travelling along its own x as it turns (a hull that may surge but not sway). OpenFOAM's
    own constraints hold in space, so this is done by a compiled add-on solver
    (`bodyFixedNewmark`, built with the other add-ons by `tools/solver/openfoam/build.sh`); the
    setup uses it only where the turning changes the free directions, and asks for the build if
    it is missing. Given along the model's axes, the directions hold in space.
  - One free axis of turning that is not a principal axis of the body (products of inertia about
    it): the body turns about that axis with its moment of inertia about that axis; what else the
    inertia matrix holds is taken up by the bearing. (OpenFOAM takes the axis in the body's frame
    and as a principal axis; the setup writes the frame accordingly.)
  - A starting velocity along a held direction, or a starting rate of turning about a held axis,
    is left out with a warning.
  - Results (forces, the body's motion) are reported along the model's axes, not the body's.
  - What is written was checked (tests/solver/body_motion/run.py: the mover for OpenFOAM 13 and
    14, the constraints for each choice of free directions, the inertia matrix, parsed by
    OpenFOAM), and the written mover was run through OpenFOAM's rigid body by itself, with given
    forces and no flow, against exact motions (tests/solver/body_motion/travel.py). With a flow:
    the flap free to turn in a stream (tests/solver/body_motion/solve.py: the stream turns it
    towards broadside, about its span only) on OpenFOAM 14; other bodies, travel together with
    turning, and OpenFOAM 13 are still to be run with a flow.

## Meshing part by part

A geometry can be meshed one part at a time: a region that turns, a solid body, the rest. **Parts…**
in the top bar (or `tools/parts/parts.py`, or the assistant's `parts` tool) works on the open case,
whose surface holds all patches.

- **A part** is a name, fluid or solid, and the patches that close its volume. A patch named by two
  parts is the interface between them; nothing else is declared. In the dialog the patches are
  ticked against the parts in a grid (a patch ticked for two parts is marked as an interface, one
  ticked for none as in no part); the same is kept as one line of text per part. Between two fluid parts it becomes
  a couple across which the meshes need not match (so one part can be fine and the other coarse,
  and one can turn: a sliding mesh); between a fluid and a solid part a wall that conducts heat,
  the solid being a region of its own with its own mesh inside the body.
- **Open** shows a part as a case of its own (`<case>/parts/<name>`): its surface is the part's
  patches, its settings start from the project's without the entries of other parts' patches, and
  from then on are the part's own. Mesh it with Run mesher like any case. Re-meshing one part does
  not touch the others; the list shows which parts are meshed, which are out of date (surface or
  settings newer than the mesh) and which fail their mesh check.
- **Join the parts** makes `<case>/assembled`: the fluid parts as one mesh with a cell zone per
  part, the solid parts as regions, the couples made (OpenFOAM's `mergeMeshes` and
  `createNonConformalCouples`). It refuses while a part is not meshed, out of date or failing.
  The joined case is set up in the Simulation tab: a part that turns is the rotating zone of a
  sliding mesh; the walls shared with a solid conduct heat.
- Checked on meshes (tests/parts/run.py, OpenFOAM 13 and 14): a channel, a cylindrical region
  round a paddle, and a solid block, meshed one by one and joined; all regions pass the mesh
  check. With a flow (tests/parts/solve.py, OpenFOAM 13 and 14, one core): heat passes from the
  fluid part into the solid part through the wall they share. Overset (chimera) is
  not in OpenFOAM 13/14.

**A solid part coupled to the fluid: the fluid runs as the region "fluid".** The wall that
conducts heat between a fluid part and a solid part works (tests/parts/solve.py: hot air past a
solid block, the block warms, 69 W into it). OpenFOAM 13 and 14 cannot split such a case for a
parallel run while the fluid is the unnamed region ("region0 not found in table" from
decomposePar), so the solver setup runs the fluid of such a case as the region `fluid`: its
files are in `0/fluid`, `constant/fluid` and `system/fluid`, and `constant/fluid/polyMesh` is a
link to the case's own mesh (which the mesher and the GUI keep using). The run monitor and the
Results view read it from there. A solid part cannot be named `fluid`. Couples between fluid
parts are not affected (tests/parts/parallel.py).
## The assistant

The chat on the right works through the same tools as the GUI. With read access it looks and
explains: cases, mesh settings and results, the input geometry, the solver setup of a case
(`solver_get`, `solver_explain`, `solver_problems`) and its run (`solver_status`: residuals,
last forces and flows, whether the steady stop has been reached), and it can preview
pre-processing operations on a geometry file (`prep_inspect`). With write access, and only after
you agree in the conversation, it can also:

- make a new case from a geometry file (`new_case`, as the New case dialog does), or apply the
  Pre-processor's operations (scale, rename and merge patches, add a far field, cut, unite, ...)
  and write the result where the tab's export puts it, `.preprocess/<name>.fms` in the default
  case folder, optionally with a new case made from it (`prep_apply`). Your geometry files are
  only read; the surface open in the Pre-processor tab is not touched; an existing file or case
  is never replaced.
- change the solver setup of a case (`solver_set`). This changes the setup in place, as the
  Solve tab does: it is a settings file, not a mesh. What changed, fields that appeared or went
  away and the problems afterwards come back to the assistant; the Solve tab reloads.
- write the case files (`solver_write`, refused while the setup has errors) and start or stop the
  run (`solver_start`, `solver_stop`). A run uses the number of cores set under Run control and
  goes on from the latest saved results; clearing results (Start fresh) is left to you.

It never overwrites a mesh: changes to mesh settings still go to a new case folder.
