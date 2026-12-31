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

The mesh must pass `checkMesh` and the final geometry and wall checks.
A mesh that did not pass can be run all the same: the Run dialog says what is
wrong with it and leaves the choice to you. Use the validation cases to check
the accuracy and stability of the flow solution.

## Choose the 3D mesh, then the layers

At the top of the Mesher choose **Snapped** to move the grid onto the
surface or **Cut cell** to clip it at the wall. Then choose the boundary-layer
method at the top of **Setup**. Offset layers, the third column below, go with Cut cell.

| | Snapped (default) | Cut cell | Offset layers |
|---|---|---|---|
| How | grid points are moved onto the surface | cubes are sliced by the surface | sliced at the outer edge of the requested layer stack |
| In the GUI | Snapped | Cut cell | Cut cell, then Offset layers |
| Cells at the wall | regular, follow the surface | irregular pieces | regular layer cells. Behind them irregular pieces |
| Cell count | lowest | 1.7 to 2.3 times the snapped mesh | between the two |
| Sharp or thin features | snapping can invert cells | cutting can leave pits at a tip | local thinning can keep the stack usable |
| Conventional layers without an explicit total-height target | tied to the wall cell: the whole stack is about 0.75 of it | about 0.25 to 0.5 of the wall cell | requested first cell, ratio and count, subject to corner thinning and repair |
| Use it for | pipes, ducts, bluff bodies, rotors: anything without knife-thin edges | geometry the snapped mesher cannot follow; compressible flow without layers | external flow where the first cell height matters (airfoils, plates) |

Things that are easy to miss:

- **Offset layers require Cut cell.** The GUI offers them there only. For layers of a set thickness on a
  snapped mesh use the **Constraint planner** (or Legacy enhanced) and fill in **Target total thickness**.
  With a first cell h, growth r and n layers that is h (r^n - 1) / (r - 1). Setup shows the number
  under the growth ratio.
- **Offset layers written by hand on a snapped mesh are the Constraint planner.** A dictionary with
  `offsetLayers` and no `cutCell/enabled` means Cut cell. With `enabled no` the mesher works out that total
  thickness and makes the layers as the Constraint planner does: the same mesh. In a gap, in a corner
  or beside a sharp edge the stack gets thinner, or has fewer layers, where there is no room for all of it. The
  layer report shows what each wall got.
- **Layers go on the walls you ask for, and nowhere else.** Where such a wall meets one without layers, a
  blade on a hub, the stack ends at the edge between them. Before 2026-12-28 a snapped mesh could miss that edge
  and give the hub the layers of the blades. If you want layers there, ask for them on the hub too.
- **The original Legacy method requires Snapped.** Changing to Cut cell with it proposes
  **Legacy enhanced**. Review or discard the edits in Setup. Opening a case leaves its dictionary unchanged.
- **Legacy Enhanced and Constraint Planner accept a physical total thickness** in 3D for
  both snapped and cut cores. When that field is empty, the sheet normally follows the wall
  cell size. The first-height field caps the first cell. Quality repair may reduce the final
  thickness or count, especially near tips.
- **The original Legacy layers fail at a sharp trailing edge with many layers.** On a NACA 0012
  turned 8 degrees, three layers mesh cleanly and eight leave cells turned inside out at the
  trailing edge. The three other methods mesh it cleanly on a snapped mesh, tried with up to
  20 layers.

### Geometry, wall offsets and solver startup

Use **Check geometry and layer fit** before meshing. Inspect **Quality → Repair
history** to see which locations and checks caused a rebuild. The
[wall and startup guide](MESH_READINESS.md) describes the optional cut-cell
wall allowance and how to compare flow starts on a small extracted piece.

### When a face fails decomposition

Both 3D paths try local repairs automatically with the quality loop enabled.
The mesher can divide faces, combine neighbouring cells or collapse an
interior edge. Interior smoothing fixes the wall points. A separate repair
can open a small gap where disconnected fluid regions share a boundary
edge. Check the affected wall against the input surface near a thin tip.
Use **Quality → Local reconstruction** and **Neighbouring columns** to
see the changes made on the retained pass. Compare the layer
report with the requested first height and count. Where the written mesh
still has failing faces, use the Quality overlay and local refinement preview.
If the solver logged a location, paste the three coordinates in metres into
**Find nearest** and check the distance. This searches the listed groups
touching a boundary. Check whether the sphere covers the location before
trying a new case. Face numbers can change on the next mesh.
An unresolved result remains under review and blocks a managed solver run.

**Collapsed layers** appears when a coarse wall cell has enough side panels
to reconstruct missing layers. The mesher follows the existing edges and
checks each new cell before keeping it. Review the measured first height
after restoration. A split can bring the nearest cell centre much closer
to the wall even when the boundary polygons stay exactly the same.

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
- Why not the default method, Legacy Enhanced: unless you give a total thickness, its layers
  follow the wall cell size, and the first height is only a limit. On cut cells, eight such
  layers came out with a first cell of about 0.15 mm. Offset layers take the first cell you
  want. They need Cut cell.

**A wing section polar from the GUI alone** (NACA 0012, Re 6 million, walked through on
2026-12-10 with smoke runs only; the production numbers are in the validation case
`tests/validation/cases/naca0012_disk.py`):

- Pre-processor: *Or start from a NACA airfoil...* (code 0012, chord 1, the span -0.6 to 0.6 as
  suggested), then Far field shape **disk**, radius 50 to 500 chords, side centres
  `0.25 0 -0.015625` and `0.25 0 0.015625` (a slab 1/32 chord thick centred on the quarter
  chord), cut off: the sides become symmetry planes, the round side `farfield`. The large far-field cells cost little: cut by the
  side planes they stay 1 chord wide, so a radius of 500 chords adds few cells.
- Mesher: clear the template's sizes (they come from the slab thickness and would ask for
  ~100 million cells), `maxCellSize` 1, the walls refined to chord/256 with refinement thickness
  0.02, a box around the section and wake at chord/32. **Offset layers**: 30 layers, ratio 1.2,
  `maxFirstLayerThickness` 5e-6 of the chord (y+ about 0.5 to 1.5 at this Reynolds number).
  Keep the wall cell under about 1000 first cells: with chord/128 (7.8 mm) and a first cell of
  5 um the final repair merged the first two layers to stay under the aspect-ratio limit of
  1000 (first cell 11 um, the Constraint planner and Legacy enhanced the same); with chord/256
  every layer stays (first cell 5 um, 30 layers, 100 % of the wall, aspect ratio 775). The
  snapped mesher refuses this slab ("Inconsistent intersecting symmetry planes"): use cut cells
  or offset layers.
- Simulation: far field given as **speed and angle of attack**, intensity 0.001, viscosity ratio
  1; walls **Resolved**; Monitors: force on both walls, moment point at the quarter chord,
  coefficients with reference area chord x slab thickness and length 1 chord; y+ on. Starting
  values: the far-field velocity and turbulence (they are not taken from the far field).
- Polar on one mesh: Run control, **Sweep a boundary value**, *farfield: Angle of attack*,
  values `0 4 8 10 12`, *Saved results* automatic (last point only). Each point is a row of
  `.solver/stages.json` with Cl, Cd (pressure and friction), Cm and y+ statistics.
- Polar with the geometry turned: Run control, *Study...* (a mesh per angle, the stream along x;
  *Solver cores* at most what the machine can spare; *Start each angle from* the last settled
  angle's result, mapped: started from potential flow, the section at 8 degrees and above did not
  converge, on the turned meshes nor on the unturned one). A mesh that fails checkMesh is not
  solved, and a diverged angle is never the one kept.
- Steady test for a polar: *Steady-state tolerance* 0.005 % with the coefficient tolerances (lift 1e-4,
  drag 1e-5 over 500 iterations); the residual stop is then left out by itself.
- Results, **External aerodynamics**: the polar against Ladson's data with the differences, Cp and y+
  along the chord, PNG and CSV into `<case>/pictures/`.

**An open-water propeller from the GUI alone, rotating frame and rigid-body motion** (the
published marine propeller: D 0.72 m, 401.07 rpm, 2 m/s, water, J 0.4155. Walked through on
2026-12-10 with smoke runs on coarse meshes only, which are not converged; the click-by-click
production recipe is kept with the propeller validation repository):

- Two meshed cases. The **rotor** is the propeller inside a closed cylinder whose outside is the
  interface patch, with cut cells and boundary layers on the propeller walls (constraint planner
  or offset layers; give both methods the same wall cell size to compare them). The **stator**
  is a box from 2 diameters upstream to 7.5 downstream and ±1.7 D across, with a hole of the same
  cylinder (an interface wall) and a wake box. For offset layers the wall cell must be no larger
  than the layer stack; the check before the run says so.
- Stator, Simulation, Rotation: *Sliding mesh from two cases...*, axis `1 0 0`, rpm 401.07, and
  *Set up as* "rotating frame (MRF, steady)" or "sliding mesh (transient)". This makes the joined
  case with the cell zone `rotating`, set up for the chosen method.
- On a rotor joined to the stator, Numerics, *Gradient scheme* **Automatic** is Gauss linear
  (it shows "Automatic (now: Gauss linear)"): least squares stopped the cut-cell propeller at the
  first iteration with a floating-point error in `leastSquaresVectors`. If you choose least
  squares by hand and the run stops that way, the monitor says so and names the remedy. On a 16-core machine with two threads per core,
  give Run control at most as many processor cores as there are real cores: 2.5 million cells ran
  at 3.3 s per iteration on 16 ranks and 8.4 s on 32.
- **Rotating frame (MRF)**: in the joined case, Rotation method *Rotating frame*, zone
  `rotating`; Time *Steady*; water with density 1000; inlet *Velocity inlet*, normal speed 2;
  outlet *Pressure outlet*; sides *Symmetry*; propeller wall *Moves with the rotating frame*.
  Monitors: force on the propeller walls, y+ on. Positive rpm about +x gives thrust along -x
  (against the stream).
- Results, **Propeller and rotor performance**: give Diameter 0.72 (the walls measure 0.713 to 0.724 m depending on the
  mesh) and *Save settings*; then *Compute*, *Thrust and torque history* and the
  *Open-water curve* against "marine". For a J sweep, use Run control, *Sweep a boundary value*
  on the inlet speed. Each point records J, KT, 10KQ and eta0 in `.solver/stages.json`, and the
  curve shows them all.
- **Rigid-body motion (sliding mesh)**: *Copy this case...* (Initial conditions) gives a copy set to
  start from the rotating-frame result. In it: Rotation method *Sliding mesh*, Time *Transient*,
  Run control *Rotation per time step* 1 to 2° and *Number of revolutions* (the mean is over the last one, so
  run at least 2 to 3). Add Snapshots *every 2°* (walls by pressure, a wake cut by speed), then
  make the video in Results, *Images and video*.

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
wall-resolved layer use Cut cell with Offset layers (20 layers from a first cell at y+ 1).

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

For a resolved wall with a k-based model (k-omega SST, k-epsilon) set the wall's **Near-wall treatment** to **Resolved** in the Simulation tab. The wall y+ shown with the results then comes from
the wall shear. With the default (wall functions) OpenFOAM reports the wall function's own,
k-based y+, which is far too small in cells inside the viscous sublayer: 0.024 on the
wall-resolved pipe, where the friction gives 0.5.

**Laminar flow over part of the surface.** A plain turbulence model (k-omega SST and the others) makes the boundary
layer turbulent from the leading edge on. On a full-size wing that is nearly right; on a model propeller, a small wing or a
turbine blade (chord Reynolds number below about a million) a good part of the surface is laminar, and
such a model then gives too much friction and too little lift or thrust. *Physics, Turbulence* has two models that
let the layer turn turbulent by itself:

- **k-omega SST with transition (gamma-Re-theta)**: take this one first. First cell centre at y+ 4 or below.
- **k-kL-omega (transition)**: also wants thin layers, growth 1.1 at y+ 3 or a first cell at y+ 1 and below.

Both need the real **turbulence intensity** of the stream (a towing tank 0.2 to 1 %, a good wind tunnel below 0.5 %): the
place where the layer turns turbulent depends on it. *Sustain ambient turbulence* keeps it at the value of the inlet up to
the body. Start from a settled k-omega SST result: *Copy this case* with "Take the latest result along", change the model
in the copy, *Run solver, Continue*. Or stay in the case and change the model there: the run goes on from the saved flow.
Onset on the flat plate T3A, by mesh: `tools/solver/openfoam/README.md`.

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
  every direction. `anisotropicSources` stretches regions, with snapped and with cut cells. It
  does not go with offset layers: the mesher stops and says so.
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
- **Two liquids that rest on each other want Grid shift 0 (cut cells).** With the shift, a flat boundary
  between them runs through the middle of a row of cells, and the solver treats that worse than one on
  the faces of the cells: a drop of a third liquid on such a boundary came out 15.5 % too short with the
  shift and 5.5 % without it, as on the snapped mesh. It matters where surface tension leads.

## Reading the results

- **Mesh status.** A managed PASS requires the regular OpenFOAM check,
  wall checks and a written mesh free of face-tet failures, defective
  boundary edges and pinched boundary points. The usual skewness target is 3.5 and the usual limit is 3.8. The stricter of the
  configured limit and 4 applies. Non-orthogonality must stay below 90
  degrees and is best below 70. REVIEW means worth a look before you use it.
  FAIL identifies a hard error. Open Quality for details.
- **Fewer wall layers than asked for.** Under the verdict Quality names every wall that got
  no layers, fewer than asked for, or layers on less than 90 % of its area. It is a note: the
  mesh is valid without them, but the flow near that wall is not resolved as you planned. The
  usual cause with Offset layers is a wall without a first layer height
  (`maxFirstLayerThickness`): no layers are made there. *Before you run* warns of it too.
- **Running a mesh that did not pass.** No verdict holds a run back. *Run solver*
  shows what is wrong in one sentence and the button reads *Run anyway*; the log
  of the run and its record say so too. Expect the result to be less reliable
  there, and with a FAIL expect that the solver may stop or diverge. The same
  holds for the stability test on a piece, an angle study, the meshes of a
  moving body and joining parts. Only what the solver cannot start with is
  refused: no mesh, a mesh still being made, a patch without a condition,
  periodic sides not joined yet, a value that is missing.
- **Pinched boundary points.** One continuous ring of boundary faces must
  meet at each point, across all patches. If Quality reports multiple rings,
  select **View first point** to inspect the contact. Spacing, thin geometry
  and intentional point contacts are worth checking before another run.
  The checker reports endpoints of defective edges under the edge check.
- **Layer stack repair.** Both 3D paths can split a damaged column through
  multiple layers, including columns with subdivided sides. Quality shows
  how many stacks the mesher rebuilt on the retained pass. It can keep sound
  levels at either end. Check the first height, area with the requested layer
  count and the remaining failed faces. A repaired stack can contain more
  cells across its width while keeping the same number through its depth.
- **Face-tet failures.** A warped polygon can have a positive total volume
  contribution while individual triangles point the wrong way. Select
  tesseraFaceTets to find the remaining faces. For some groups on walls
  you can try local refinement in a new case. Check the neighbouring
  region, the entire mesh and the first layer height as well as the site.
  More cells can create new defects or move them elsewhere.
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

## Mesh steps, 2D meshes and OpenFOAM's own programs

On the Mesh tab, group *Mesh steps*. Every step works on a copy of the mesh and is followed by
checkMesh and the mesher's own verdict; a step that fails leaves the case as it was.

### A 2D mesh from start to end

1. **Pre-processor, "a slab from an outline..."**: choose a ready-made outline (ball in a tube, pipe,
   cylinder in a channel, annulus, NACA section, ramp or cone, nozzle from a table, orifice, flat
   plate, step) and fill in its dimensions, or make your own table of lines, arcs, smooth curves and
   circles, or read a file of x y columns. The drawing follows what you type. Each part of the outline
   carries the name of its patch. The first loop is the outside, a loop inside it is a hole. For a
   round body draw the half above the axis and name the edge on the axis `axis`.
   The slab needs at least four of the largest cells across its thickness.
2. **Mesh the slab** as any other case: cut cells or snapped, with layers and refinement boxes.
3. **"Extract 2D mesh..."**: *flat* (the two sides become `empty` planes) or *round* (a wedge of a few degrees
   stands for the whole circle; proposed by itself when there is a patch `axis`). The result is a new
   case beside the slab. Change a setting there and press *Re-run mesher*: the slab is meshed again and
   flattened again in one go.
4. **Simulation**: under Monitors the page says what the numbers are for, and offers the reference area.

| Mesh | Forces, mass flow, heat are for | Reference area |
|---|---|---|
| flat, thickness t | a depth of t | height seen by the stream x t; for a wing section chord x t |
| wedge of angle a | the slice; the whole circle has 360/a times as much | frontal area x a/360 |

Checked on the slab meshes the page makes (2026-12-29), OpenFOAM 14; with 13 the snapped ones give the same:

| Case | Reference | Cut cells | Snapped |
|---|---|---|---|
| Ball, Reynolds number 100, drag coefficient | 1.087 (Clift, Grace & Weber) | 1.083 | 1.085 |
| Pipe, laminar, pressure drop of 1 m | 0.3200 Pa (exact) | 0.3190 Pa | 0.3194 Pa |
| Cylinder in a channel, Reynolds number 20, drag | 5.5795 (Schäfer & Turek) | 5.565 | 5.550 |
| the same, lift | 0.0106 | 0.0083 | 0.0112 |

The lift of the last one is 0.2 % of the drag: it needs finer cells round the cylinder (0.0025 m here,
40 on a diameter).

**A developed inlet**: a velocity or mass-flow inlet can have a *Inlet profile*: even, a laminar
parabola, or the turbulent 1/7 power law. The speed given is the mean.

### Other steps

- *Scale, rotate, translate*; *Mirror*; *Refine a region*; *Split wall-adjacent cells*; *Renumber the cells*;
  *Convert to polyhedra*; *Extrude a patch*; *Rename and merge patches*; *Split patches at edges*; *Make a
  zone*; *Baffle or fan*; *Add another mesh* (joined by a couple or face by face); *Keep only a region*;
  *Split into regions*. Refining a finished cut-cell mesh
  often ends in a skewness FAIL: a smaller cell size in the settings is the better way.
- **Fan or porous sheet**: the step makes a pair of patches; the pressure rise, the fan curve or the
  resistance is given on the Simulation page, under the first patch of the pair.
- **New mesh from a file or blocks**: Fluent, Gmsh (version 2, ASCII), STAR, ANSYS, Salome and others that
  OpenFOAM converts, or blocks typed in as a table or as a blockMeshDict.

### Run a program

*Run a program...* starts any program of the installed OpenFOAM. Search by name or by what it does. The
form is made from the program's own help text. If it reads a dictionary, start from OpenFOAM's template
or from an example, change it, and press *Test*: OpenFOAM reads it and says in which line a mistake is.
A copy of the case is kept first; afterwards only the files that were changed stay in the copy, and *Put back*
restores them (the last five programs). When the mesh changed, it is checked.

The stand-alone solvers (dsmcFoam, mdFoam, mhdFoam, electrostaticFoam, financialFoam, ...) have no set-up
page. Use *New case from an example...*, then run the example's script `Allrun`, or its programs one by one.
OpenFOAM refuses dictionaries with code in them (`#calc`, `codeStream`) when it runs as root; the page says so, with the
way out (see *Any OpenFOAM case*, *Limits*).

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
     rotor case, the axis and the speed, and *Set up as* sliding mesh (transient) or rotating frame
     (MRF, steady; `--method frame` on the command line). (Or `tools/solver/sliding.py assemble --stator A
     --rotor B --out C --axis "1 0 0" --rpm 600`.) This merges the meshes into a new case C,
     makes the rotor's cells the cell zone `rotating` and joins the two interface patches
     (OpenFOAM's non-conformal couple). The two cases stay as they are; C cannot be re-meshed
     itself, only assembled again.
  4. C opens in the Simulation tab: Rotation is on with method "Sliding mesh"; set the walls inside
     the turning region to "turns with the rotating region", choose a time step and run
     (transient, incompressible; serial or parallel). The region turns at a constant speed, or
     with Motion "Rocks to and fro" by amplitude x sin(2 pi frequency x time) about an axis
     along x, y or z (a valve, a rudder, a pitching foil), or with "Flow-driven rotation (1 DoF)" as a rigid body on the fixed axis that the fluid's torque on its walls speeds up or
     slows down (a turbine wheel, a windmill, a flow meter): give its moment of inertia about
     the axis, the speed it starts with and, if it drives something, a load (a braking torque
     in proportion to the speed). Use 2 or more outer correctors then. The run monitor draws
     the body's speed. Checked on a wheel of two blades tilted 45 degrees in a stream of 5 m/s,
     from rest (OpenFOAM 13 and 14 alike): 17.2 rad/s after 0.2 s and still gaining, towards
     the 36 rad/s at which flat blades would feel no torque; the angular momentum it gains
     after the start is the monitored torque summed over that time within 1.0 %.
     Pictures and probe lines take the values on the sliding interface from the cells on both
     sides of it (what OpenFOAM stores there is the value of a slipping wall).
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
  2. Simulation tab, Fluid, **Conjugate heat transfer: add a solid wall...**: tick the walls the solid lies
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

  A liquid with energy (Density "constant"; its density is on the Fluid page) takes its pressures as gauge values, like the
  incompressible flow type: at 1e5 Pa the pressure differences of a slow liquid flow are lost
  in rounding (the pipe above at 7 cm/s: the pressure solver stalled at 1000 cycles per
  solve, 1.1 s per iteration instead of 0.03).
- **Compressible flow with shocks (density-based solver).** Tiny cells stall it. With cut cells
  and no layers, cut cells under a fifth of their grid cell are merged by default ("Smallest
  cut cell"). Second order needs limited gradients; the setup does that.
- **The density-based solver's face flux** (Numerics: "Convective flux scheme", shown for the supersonic flow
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
  inlets and total-pressure inlets let sound waves out (Numerics: "Acoustic boundary treatment", default "Let
  waves out"): a pressure pulse in a duct comes back at 1.4 % of its height, against 92 % from a
  fixed outlet pressure, 100 % from a fixed inlet velocity and 67 % from a total-pressure inlet at
  Mach 0.2. Once the flow has settled the set pressure, velocity or total conditions hold exactly,
  so the answer is the one the fixed values give; the Mach 0.1 channel then settles in 1900
  implicit iterations (HLLC) where with fixed values it never does. Not in a rotating frame (the
  fixed values are written there); "Fixed values" gives the usual conditions.
- **Implicit stepping of the density-based solver** (Numerics: "Time integration", shown for a steady
  supersonic case). *Explicit* (the default) is OpenFOAM's step, Courant number below 1, and writes
  exactly the files it wrote before. *Implicit* solves all cells together each iteration (our add-on
  `densityFluid`, with any of the three fluxes) and takes steps 20 to 100 times larger. The solver
  sets the Courant number itself from three numbers: "Initial Courant number" (default 5),
  "Minimum Courant number" (1) and "Maximum Courant number" (100). It starts at the first and
  pushes the number towards the highest all the time. Two things tell it how far to go each
  iteration. The size of the change: no cell's density or pressure changes by more than a fifth
  in one iteration ("Maximum change per iteration", 0.2; a larger change is scaled back in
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
  before. Where every cell steps in its own time (supersonic flow, pseudo-time marching) a
  shock moves by a fraction of a cell per iteration, and 300 iterations are too short a look:
  a Mach 5 wedge ended as converged with the shock at 19.4 degrees on its way to 24.3. There
  the span grows with the mesh, 1.5 x (cells across) / (Courant number), and in supersonic flow
  the limit is 0.03 %. Both are 0 (automatic) in the form, which shows what is taken; a number
  of your own is used as given.
- **Pseudo-time marching: a larger step after the start.** A compressible steady run that
  marches in pseudo time starts with a Courant number of 0.5, which the start from rest needs,
  and by default keeps it. "Pseudo-time Courant number after startup" (Numerics) raises it once the
  start is over. How far it can go depends on the case, and too far does not always break the
  run off: it can settle on a wrong state, so watch the mass flow and the forces after the
  rise. Measured on the validation venturi: with wall layers and turbulence, 5 converged in
  1 600 iterations (7 minutes) where 6 000 iterations at 0.5 (24 minutes) ended 1 % short and
  still rising; the same venturi inviscid converged with 1.5, and with 2 reached its state and
  then left it. Where pressures drive the flow (a total pressure at the inlet, a pressure at
  the outlet) the mass flow counts as a monitored value and ends the run when it has settled.
- **Startup ramping** (Numerics, steady runs; off by default). For a run that blows up in its
  first tens of iterations, typically rotating machinery in water: a propeller at y+ 1 in a
  rotating frame with k-omega SST diverged at the hub and blade root within about 20 iterations
  with the usual factors. On, the relaxation is velocity 0.3, pressure 0.1 and turbulence 0.4
  (with a gas also the energy) for the whole run, and a rotating frame of incompressible flow
  comes up to its speed over the first 200 iterations ("Rotational speed ramp", from a tenth of the
  speed; 0 switches it off). The factors are not raised again later: the propeller's STAR-CCM+
  reference converged only with low factors held to the end, and raising them again blew it up
  (OpenFOAM 13 and 14 also read a relaxation factor as a fixed number). It converges more
  slowly: as a rule of thumb two to three times the iterations. The steady stop does not judge
  the iterations of the ramp. With a gas the frame turns at full speed from the start (the
  add-on that puts the frame's work into the energy takes a fixed speed).
- **A steady run that does not converge** is a warning about the mesh or the setup, not only
  about the solver. After the flat-boundary fixes the airfoil converged in 300 to 500
  iterations where it had run 3 000 without converging.
- **Non-orthogonal correctors** (Numerics; -1 chooses from the mesh, the line "Automatic (mesh-based)"
  says what was chosen and why). From the largest non-orthogonality in the case's mesh check:
  none below 60 degrees, one from 60 to 75, two above. A run marched in time (transient, and
  steady by pseudo-time marching) gets at least one (2026-11-26): it solves the pressure once
  per step without iterating the step out, and on a mesh under 60 degrees the explicit
  non-orthogonal part of the pressure equation can then feed a spurious pressure spot in fine
  wall layers (the 2D cylinder at Re 40 settled at a drag coefficient of 31 instead of about
  1.5; with one corrector the spot does not form). A steady run keeps the mesh's choice; a
  number you give is used as given; the density-based solver has no pressure equation and is
  not affected.
- **A time-dependent run that blows up in a few steep cells.** With more than one outer
  corrector the Numerics section shows a relaxation inside the time step, for the velocity, the
  pressure and the other equations; 1 takes each new solution whole (the default, nothing
  changes). On a flat cut mesh with cells that meet in one point at the wall (non-orthogonality
  78 degrees) a run with 2 correctors ran away within 40 steps whatever the time step; with 0.7
  for the velocity and 5 correctors, or 0.5 for the pressure, 0.8 for the velocity and 6, it is
  as smooth as on a good mesh. Above 75 degrees the review says so.
- **Two-phase flow with a free surface (VOF).** Flow type "Two-phase flow with a free surface (VOF)": water
  and air, or any two fluids that do not mix, each with constant density, with gravity and
  surface tension (OpenFOAM's incompressibleVoF, 13 and 14 alike). A tank that sloshes, a dam
  that breaks, a channel with a free surface, a jet into air.
  - *What you give.* Fluids: fluid 1 is the one the phase fraction counts (alpha 1: all fluid 1,
    usually the liquid), fluid 2 the other; each a name (it names the files, e.g. alpha.water), a
    fluid from the list or your own density and viscosity; the surface tension between them
    (0.07 N/m for water and air; 0 leaves it out). Physics: gravity (0 0 -9.81 by default); its
    direction says what is up. Initial conditions: fluid 1 below a fill level (a height against
    gravity), and up to four boxes, spheres or cylinders of fluid 1 or fluid 2 placed after it
    (a water column, a drop, a bubble), each over the ones before. The velocity follows a velocity
    inlet; without one two fluids start at rest. Choosing the flow type sets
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
    (1) and below the Courant number at the interface (1, "Maximum interface Courant number"; lower it to 0.2 to 0.5 where surface tension leads). With surface tension it is
    also held to half of what the small cells of the mesh allow, sqrt((rho1 + rho2) h^3 / (4 pi
    sigma)): where the flow is slow the Courant numbers alone let it grow past that, and a
    rising bubble (benchmark, 20 cells across the radius) reached 0.217 m/s instead of 0.242;
    held to the limit 0.230, to half of it 0.236. It does not mend the pressure in a small drop
    at rest, 59 Pa instead of 70 with 8 cells across the radius whatever the step: that comes
    from the curvature on the mesh. Run control, "Maximum time step", takes a number of your own or no limit instead; a step above
    the limit gives a warning.
  - *Where the fluids start* is written as system/setFieldsDict and put into the fields of time
    0 by setFields when a run starts from the beginning, before the mesh is split for a parallel
    run; a run that goes on from saved results keeps what it has (writing the case again does
    not reset it). setFields fills whole cells; the cells that a level, box, sphere or cylinder cuts
    then get their share of the fluid, and so do the faces of an inlet that lets it in up to a height
    (log.fillshare). A start surface from a file fills whole cells.
  - *Monitors and results.* The run monitor draws the volume of fluid 1 in the domain every step
    (constant in a closed box: the check that nothing is lost) and the interface Courant number
    beside the Courant number. Forces on walls take the density of the mixture in each cell; the
    mass flow through the boundaries is that of both fluids. The Results tab lists the phase
    fraction (of either fluid) and p_rgh, and "Free surface" adds the iso-surface of the phase fraction at 0.5.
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
  - *Not available with a free surface* (problems() says so): a rotating frame, sliding or moving
    meshes and bodies moved by the flow, heat conduction in a solid, steady or pseudo-time runs
    (the solvers are transient only).
- **The free surface: how it is kept, and small time steps.** These choices stand in the form of
  every flow with a free surface; left as they are, the files are those of the plain two-fluid flow.
  - *Surface scheme* (Numerics). Interface compression with van Leer is the usual one: robust on any
    mesh, the surface 2 to 3 cells thick. PLIC and MPLIC cut each cell by planes and keep it to
    about one cell, at more cost per step. "No sharpening" is for cavitation and mist. Sub-steps
    move only the surface in smaller steps than the flow.
  - *Interface compression coefficient.* 1 is usual. Where surface tension leads, 0.25 came closer in three cases with a
    known answer: speed of a rising bubble -1.7 % instead of -3.8 %, water in a narrow tube -4.7 % instead of -8.0 %,
    pressure in a drop -11 % instead of -16 %. The surface is then a little thicker.
  - *Maximum time step* (Run control) is the same setting for every flow with a free surface: by
    itself half of what surface tension allows on the small cells (see "Two fluids" above); with
    three or more fluids the pair that allows least counts. "No limit" saves steps where surface
    tension does not lead (waves, large tanks).
  - *What to expect.* With 5 to 6 cells across the radius surface tension comes out weak: water in a
    2 mm tube settled 9 % below the formula on cut cells and swung about a height 6 % below it on a
    snapped mesh; a liquid lens was 4 % (cut) and 6.5 % (snapped) too short. Let such a case come to
    rest before reading it: both swing for a long time.
  - *Small cut cells.* The Courant number is that of the worst cell, and a cut cell can be a tenth
    of its neighbours: the same case needs shorter steps on cut cells than on a snapped mesh. If
    the step falls far below what the flow needs, a snapped mesh is the cheaper one. The same goes
    for the step surface tension allows: "Capillary time-step limit" (Run control) also names the
    finest whole cells and the step those allow. A longer step can be given ("Maximum time step",
    Given); watch then that the surface stays calm where it crosses the small cells.
  - *Contact angle* (a wall's "Wetting"): fixed; or by the speed of the contact line (an
    angle at rest, one advancing, one receding); or, with temperature, by a table.
  - *Start regions* (Initial conditions): boxes, spheres, cylinders, all below a level, or the inside of
    a closed STL surface, as many as wanted, each over the ones before, also with a speed of their
    own and (with heat) a pressure and temperature.
  - *Open channels.* "Channel inlet" brings a flow rate at a given or a free level; "Channel
    outlet" lets the water fall out freely, holds a level, or holds a mean speed. Mass-flow and total-pressure
    inlets also go with two fluids.
  - *Turbulence at the surface* (damping, with a k-omega model): without it the model takes the
    surface for a shear layer and makes far too much turbulence there.
  - *Monitors.* "Record free surface height" puts a gauge at a point; its height against time is drawn
    in the run monitor beside the volume of the fluids.
- **Cavitation** (tick it under Physics; two fluids, incompressible or compressible). The liquid
  boils where the pressure falls below the vapour pressure, which follows from the liquid and its
  temperature or is given. Pressures count from vacuum then: 1 atm is 101325 Pa. Schnerr-Sauer is
  the usual model, Kunz and Merkle need a speed and a length of the flow, Saito goes with
  compressible fluids only. OpenFOAM has no model of Zwart. The review says when an outlet lies below the vapour pressure.
  Start from liquid everywhere, with a short first step (1e-7 s in an orifice of a few mm).
- **Waves** (tick it under Physics; "Wave inlet" becomes a boundary type). Regular waves (Airy up to
  about 1 % of steepness, Stokes 2nd order to 4 %, 5th order above), a solitary wave, or an
  irregular sea (Pierson-Moskowitz, JONSWAP by wind and fetch, or by height and period); several of
  them together, with a current. The form shows length, period and speed while you type. At the
  far end a beach takes the waves out over a zone of about one length, or the surface is held to
  the given waves. For a wave that keeps its height: 10 cells over the height and 80 along the
  length; fewer and it dies away along the channel (the review counts them).
- **Two compressible fluids with a free surface.** As two fluids, each with a law for its density
  (perfect gas, a liquid with a speed of sound, water by pressure and temperature, constant, or a
  liquid of OpenFOAM's library) and with heat. For a squeezed gas pocket or heating the time step
  follows the flow. To see sound, a shock or a ringing bubble, set "Maximum acoustic Courant number" to 0.5 to 3. The liquid can also freeze and melt. An outlet can let sound out ("through")
  instead of throwing it back. The pressure is absolute.
- **Three or more fluids.** A list of fluids, a surface tension for each pair, contact angles for
  each pair, and start regions for each. A fluid spreads into a film between two others when their
  tension is above the sum of its own two; the review says so, for no mesh holds such a film. The
  surfaces are kept less sharp than with two fluids: use this flow only for three and more. The
  Results page has a button for the surface of each fluid, and the monitor the volume of each.

### Solids, several regions, stress

- **Heat conduction in a solid (no flow).** Flow list: *Heat in a solid*. Material from the library (metals,
  plastics, insulation) or your own numbers; the conductivity can depend on the temperature (a
  table) or on the direction (along x, y, z or round an axis). Every surface is held at a
  temperature, takes a heat flux (also over time), is cooled by the air round it (coefficient and
  temperature) or radiates; heat sources in W or W/m3; an electric current that heats the part
  (OpenFOAM 14 only: 13 has no such source). Steady or in time. Force monitors and the rotating
  frame are not offered: nothing flows.
- **A solid on a wall**: "Add a solid behind walls" as before, now also a second one on the first (a
  pipe wall and its insulation). Between two solids, or a solid and the fluid: perfect contact, a
  contact resistance (m2 K/W), or a thin layer given by its thickness and conductivity, without a
  mesh of its own.
- **Several regions from one mesh**: *Split the mesh into regions…* takes a mesh apart by its
  cell zones or by boxes, balls and cylinders. Each region is then a solid, a fluid of its own (a
  heat exchanger: the two fluids do not mix) or a porous body, with its own boundaries. All of them
  run together (`foamMultiRun`). The new case stands beside the old one, which stays as it is.
- **Structural stress in a solid (linear elastic, no flow)**: elastic parts under pressure, traction, a force, their own weight
  or uneven temperature. Give Young's modulus, Poisson's ratio, density and, for thermal stress,
  expansion, conductivity and the temperature without stress. A flat mesh is taken as plane strain
  (long part) or plane stress (thin sheet). Something has to hold the part: a fixed surface, or two
  or three planes of symmetry. **Mesh a quarter of a round part and set the two cuts to Symmetry**:
  a whole ring that nothing holds drifts away or stops the run. The results page has the
  displacement, the six stresses and the von Mises stress, and shows the deformed shape (enlarged as
  given in the form). The stress in the surface itself is the last thing to come out right: with 30
  cells round a quarter hole expect 1 to 3 % low, and halve the cells to see what is left. In a thin
  sheet OpenFOAM writes a stress across the sheet that is not there; the results page leaves it out,
  the files do not.

Checked against formulas, OpenFOAM 14 and 13 (cut cells / snapped where both are given): ring
between two temperatures 0.2 % / 0.1 % off; steel with a plastic lining, with and without contact
resistance 0.05 % / 0.03 %; a ball that cools 0.4 % / 1 %; plate with a hole 2.98 / 3.01 instead of
3.03; thick cylinder under pressure, widening 0.1 % / 0.03 %, stress at the bore 1.6 % / 0.1 %, with
a hot inside 2.3 % / 0.6 %.

### Several bodies, prescribed motions, a mesh refined on the way

- **Multiple flow-driven bodies (rigid body dynamics)** (a switch in the Physics section): each body is a set of
  walls with a mass, a centre, moments of inertia (or a density: the rest follows from its shape)
  and a joint: hinge, slide, slide and turn, in a plane, ball joint, free. A body hangs on the world
  or on another body (a double pendulum). Springs, dampers, torsional springs, forces over time and
  soft stops act between a body and the world. OpenFOAM has no hard limits for a joint and no spring
  between two bodies. Give the mesh a wide band to stretch in, twice the way to the next wall or
  body or more: a pendulum of two cylinders 0.1 m apart that swing 0.04 m tangled the mesh on
  OpenFOAM 13 with a band of 0.1 m, and left it sound with 0.25 m. The single body under **Motion**
  stays as it was, and it alone gets new meshes on the way.
- **Prescribed motions**: walls (the mesh stretches), a cell zone (slides in the rest) or the whole
  mesh (a shaken tank); steady or to and fro, travel or turning, a table or file of travel and
  angles, a ship in waves; several together.
- **Only move the mesh**: both have a tick for it. No flow is solved, the motion takes seconds: look
  at it, and at what the mesh does, before the real run.
- **Cut cells and moving walls need relaxation between the rounds of a time step.** Without it a
  cylinder swung in water ran to the end with forces 100,000 times too large. The setup sets it by
  itself on meshes with slanted faces (more than 70 degrees) and asks for 5 or more outer
  correctors. A light body in a dense fluid needs a small relaxation of its acceleration as well.
- **Adaptive mesh refinement**: cells are split in eight where a value lies between two limits
  (the share of water: the surface; the steepness of the density: a shock) and joined again behind
  it. Switch it on under Physics, "Additional physics"; the settings are in the section "Adaptive
  mesh refinement (AMR)" below Numerics. The maximum refinement level counts from the largest cells
  of the mesh, and the form says how large the cells of the finest level are. OpenFOAM splits
  **hexahedra only**: snapped meshes have them up to the wall, cut-cell meshes everywhere but along
  a curved or slanted body, and those cells stay as they are. Cells the mesher has already refined
  keep their level (OpenFOAM 14 with the add-ons), so neighbours stay within a factor of 2. A **2D
  mesh** works as well: its flat sides become symmetry planes for the run, and because OpenFOAM
  splits across the thickness too, a refined region is 2 cells thick at level 1, 4 at level 2. The
  time-step limit for surface tension follows the refined cells. Sharing the cells out again between
  processes works on a mesh of nothing but hexahedra; on others OpenFOAM stops after some steps, so
  it is left out there. Refinement itself runs in parallel on every mesh.
- **Frozen flow field**: the flow comes from a finished run and is not solved; only what it
  carries and the monitors go on in time.
- **With several phases or settling**: prescribed motions and adaptive mesh refinement go with
  both, bodies moved by the flow with settling only (OpenFOAM's force on a body needs one velocity
  for all). Grains slide freely along a wall that moves: OpenFOAM's law for their friction is one for
  walls that stand still. These were tried for 10 to 60 time steps on small meshes, with 14 and 13;
  nothing was compared with a measurement.

Checked (OpenFOAM 14 unless said): a double pendulum against its equations of motion over 2 s, 0.1
mm off in 42 mm (cut cells and snapped, 14 and 13, no flow); a cylinder on a spring in a ring of
liquid, frequency 0.3 % (snapped) and 0.5 % (cut cells) off and decay 2.3 % and 0.3 %; the same
cylinder swung to and fro, added mass 0.5 % and 1.7 %, damping 2.5 % and 0.7 %; a dam that breaks
past a post, the mesh growing from 1,800 to 6,900 cells (snapped) and from 3,400 to 13,800 (cut
cells), on one process and two; in a closed box the water is kept to 0.0001 %.

### Particles, drops and beds of particles

Simulation, section Particles: switch them on in any incompressible, compressible or buoyant flow. They are
OpenFOAM's parcel clouds (the older of its two families: the newer one of OpenFOAM 14, `Lagrangian`, has no
break-up of drops and no packing yet), the same in versions 13 and 14.

| What they do | Use it for |
|---|---|
| Solid | dust, sand, tracers: carried, pulled by gravity, bouncing or sticking |
| Colliding | few grains that touch (tried with 96): the collision step is short, so many of them take long |
| Heated | solid particles that warm up or cool down in a gas |
| Drops | drops of a liquid that evaporate; a single gas gets the vapour as a second species by itself |
| Spray | drops that also break up and may merge |

They come from a boundary, a nozzle, points, a filled box, a cell zone, or a table (one source per line). Each wall
says what happens there: bounce, stick or let through. *Two-way coupling* off means one-way: right below about
1 g of particles in 10 g of fluid.

- **Count them.** The Monitor shows how many came in, are under way, left and stuck, and their mass. The sum must
  match what came in; in a steady run the counts are those of each release.
- **Drops need the right viscosity.** The heat and vapour film round a drop follows the gas there: with a constant
  viscosity our drop shrank 9 % too slowly, with Sutherland's law 3 %.
- **Pictures.** Results, Particles: dots coloured by speed, size, temperature or age; a steady run shows their
  paths. *Record this view during the run* takes them too (in runs in time). Streamlines can be coloured by the time
  the flow has been under way; the shortest and mean time from start to end are given. Near walls the paths are slow
  and long: a coarse mesh gives a rough mean.
- **Dense bed** is a flow of its own (Flow: Dense bed of particles): the particles take room and hold each other up.
  The pressure at the inlet is recorded: in a fluidised bed it carries the weight of the particles over the area, which
  is the first thing to check. The speed at the inlet is that over the whole section, as if it were empty. Keep the
  explicit packing; in our test bed the implicit one blew up at a step of 0.5 ms and ran at 0.2 ms.
- Not for: walls that turn (MRF, sliding meshes), where the particles see the walls standing still.

### A liquid film on a wall

Simulation, Flow, "Thin liquid film": a thin film that gravity pulls over a wall. It is computed on a mesh of its
own, one layer of cells deep; the cells know the film's thickness, they do not resolve it.

1. Mesh the body or the room first, cut cells or snapped. Choose this flow, then in section Film the wall, the side the
   film lies on (outside of a meshed rod: "Outside the mesh (opposite side of the wall)") and the depth of the layer.
2. "Create film mesh" makes a new case beside this one, `<name>_film`. Open it.
   On cut cells single cells of it can be more skewed than 3.8, which shows as FAIL: a run is still possible (ours gave
   the right thickness with one such cell at 4.13); a finer or snapped mesh of the wall avoids it.
3. Say at which edge the liquid comes in (mass flow over one metre of edge; the thickness of a smooth laminar film is
   filled in by itself) and where it runs off, then run. Results shows "Film thickness" on the patch wetWall, the
   Monitor its mean, least and largest value.

OpenFOAM's wall friction for a film is 2 mu U / thickness, that of a laminar film with a free top 3. As it stands a
film that runs down a wall comes out 12.6 % too thin on any mesh. The setup puts this right ("Wall friction") by a
viscosity written 1.5 times as large; this holds for laminar films only, below about 4 x flow / viscosity = 1600.
Water down a rod of 40 mm, 0.02 kg/(s m): 0.1832 mm as Nusselt's formula, within 0.02 % on cut cells and snapped, in
OpenFOAM 14 and 13.

A dry wall at the start is wetted in fingers and may keep dry strips; with a thin film at the start (0.1 mm, the
default) it does not. The film is computed alone: no gas flow that drags it, no drops that land on it.
- **Several phases: bubbles, drops, particles.** Flow "Several phases: bubbles, drops, particles":
  each phase has a share of every cell and a velocity of its own (OpenFOAM's multiphaseEuler, 13
  and 14). For bubble columns, fluidised and packed beds, slurries and boiling, where the pieces
  are smaller than the cells. A surface that you want to see sharp is a case for the two fluids
  above. Transient only.
  - *Preset case.* Physics has four buttons: bubble column, fluidised bed, settling
    suspension, boiling pipe. Each sets the phases, the forces between them, the turbulence and the
    time step close to OpenFOAM's tutorial of that kind. Then give the level or the shares the
    vessel starts with (Initial conditions), the inlets and the outlet, and run.
  - *Phases.* A list of any length: gas, liquid or solid particles, each with a name, a material
    (or your own values) and a size. One size is enough for a first run; bubbles can also grow as
    the pressure falls, follow one mean size that merges and breaks (IATE), or have many sizes with
    models for merging and breaking (population balance). "Stationary (fixed bed)" makes a packed bed or a
    catalyst of the particles.
  - *Forces.* One block for each pair: drag, virtual mass, lift, wall force, spreading by eddies,
    surface tension, heat. Each fluid carries the other where there is much of it (below a share of
    0.3 it is carried, above 0.7 it carries), or one phase always carries. Bubbles of more than
    about 1 mm in water are not round: Ishii-Zuber or Tomiyama then hold better than
    Schiller-Naumann.
  - *Turbulence and grains.* A model for each phase. Bubbly flow: the k-epsilon of the mixture (two
    fluids, no third phase), or Lahey for the liquid. Particles that move: granular flow (kinetic
    theory), with its sub-models under "Granular stress models". Particles that only settle
    or rest: packing pressure.
  - *Boundaries.* An inlet takes a share and a speed or flow for each phase. A sparger lets one gas
    in by its superficial speed, volume flow or mass flow; with particles in the vessel it is a
    plate that holds them. An open top or outlet says what comes back in. A degassing surface lets
    only the gas out; leave gas above the liquid, for in a vessel filled to the top the solver loses
    as much liquid as bubbles come in (the form warns). On a wall the particles slip, stick or
    lose a part of their speed.
  - *Boiling.* Evaporation and condensation at the bubbles, and boiling at hot walls with the wall
    heat divided between the liquid, the quenching and the vapour. The boiling temperature is
    given, follows Antoine's equation, or comes from the table of refrigerant R12 (1 to 5 MPa), the
    fluid of the DEBORA tests.
  - *What the run shows.* The share of each phase in the vessel (the hold-up) every step, the mass
    flow of each phase through every opening, the mean size where sizes change. The Results page and
    the snapshots list share, velocity, temperature and diameter of each phase by name; arrows and
    streamlines take the phase that is coloured. In a column whose water can not leave, the mean
    over the vessel does not change with the gas flow: compare the share below the surface
    ("Time averaging" in Monitors keeps the mean).
  - *What the checks show* (2026-12-29, the set-ups made through this page; meshes of 2500 to 10 000
    cells, cut cells and snapped; OpenFOAM 14 unless said).
    - Bubble column of 0.1 m, air at 0.01 m/s, all of it bubbles of 3 mm: the share of air is 2 % above
      the value worked out from drag and buoyancy (0.0350).
    - The mesh and the values of OpenFOAM's tutorial bubbleColumn with everything set in this form: the
      mean share of air below 0.6 m is 0.9 % below that of the tutorial's own files (13: 3.4 % above).
    - Packed bed of 0.5 mm beads: pressure drop 1.7 % (cut cells) and 4.3 % (snapped) below Ergun.
    - Fluidised bed of 0.3 mm beads at 0.25 m/s: it grows from 0.20 to 0.25 m and its pressure drop is
      2.0 % (cut cells) and 3.5 % (snapped) below its weight (13: 4.1 %).
    - Bubbles of one size that merge at a given rate: when half should be left, 0.1 % more are.
    - Particles settling in water: the front moves 2.8 % faster than Richardson and Zaki's formula.
    - Boiling pipe with the values of the tutorial wallBoilingIATE: 2.5 % less vapour
      than its own files give, compared up to 0.6 s, a tenth of a second after the wall begins to heat.
    - The memory of the solver stayed level in each of them.
  - *Not in this version*: gas that dissolves or several species in a phase, forces between two kinds of
    particles, rotating parts together with several phases, steady runs.

- **Drift-flux mixture (settling, sludge).** Flow "Drift-flux mixture (settling, sludge)": fine solids in a
  liquid, solved with one velocity for the mixture and a settling speed that follows from the share
  of solids (OpenFOAM's incompressibleDriftFlux, 13 and 14). Settling tanks, thickeners, dredged
  silt. Far quicker than several phases, and right as long as the solids follow the liquid but for
  their sinking (a settling speed of centimetres per second at most).
  - *What you give.* Liquid and solids: densities, viscosity of the liquid. How the solids settle:
    the speed of one grain by itself, or its diameter, and how it falls as they crowd: Dahl and
    Takacs for sludge, Michaels-Bolger for grains (with the power 4.65 it is Richardson-Zaki). How
    thick the mixture gets: Thomas for slurries, with or without a yield stress for sludge, Quemada
    up to the densest packing. Two buttons fill all this in for a settling tank (Dahl's sludge) and a
    settling column.
  - *The layer on the floor.* Without a pressure of the packed layer the cells on the floor can fill
    with solids alone, and the run ends when they do; the form warns. Keep "Solids pressure model (compression settling)" on (Green, gel point 0.55, for grains) unless the settling speed goes to nothing by
    itself, as for Dahl's sludge.
  - *What the checks show* (2026-12-29). A closed cylinder of 0.1 m by 0.2 m, a tenth solids: the clear
    layer grows with 5.73e-4 m/s (exact 5.736e-4 m/s, Kynch).
  - *Not in this version*: solids that float up, solids of several sizes, heat.

### Heat, radiation, mixtures and flames

**Heat with gravity.** *Buoyant flow* (Flow list) solves one gas or liquid with energy and gravity. The density law decides
what is allowed: *perfect gas* for any temperature difference; *Boussinesq* for small ones (below about 10 % of the absolute
temperature); an incompressible gas; or a material of the library whose density follows the temperature (water, oils, a
table of your own). A closed box needs no inlet and no outlet. A steady run holds the velocity back (relaxation 0.3) and
lets the pressure go (0.7). Hot air under a cold lid in a large room never becomes steady: use a transient run there.

*Openings to still air* (total-pressure inlet, pressure outlet): the pressure you give is the one at the height of the origin.
*Outside: still fluid*, the default, lets it fall with height by the weight of the air outside, at the temperature you give
there (and with its mixture); the values are worked out for each face when the run starts (`log.formulas`). *Uniform (independent of height)* leaves that weight out: between two openings of different height, or through one tall one, the
air then falls through the domain, 12 Pa for each metre. Check: a heated shaft of 1 m, open at both ends, draws 1.208 m/s,
by hand 1.207; with the same pressure at both ends unheated air fell through it at 3 m/s.

**A wall in an energy flow** has a fixed temperature, no heat, a *given heat flux* (W/m2), a *given heat flow* over the whole
wall (W), or an *exchange with the surroundings*: a heat transfer coefficient, the outside temperature and layers of
material (thickness and conductivity). Positive heat goes into the fluid. *Record wall heat flux* draws the heat of
each wall in the run monitor, with the mean wall temperature and, if you give a length and a temperature, the Nusselt
number. In a closed box that is steady the sum of the walls is zero: the best check that it has converged.

**Temperature-dependent fluid properties** replaces constant properties by those of a library (common gases with JANAF heat capacity and
Sutherland viscosity, liquids of OpenFOAM's own library), by polynomials, a table, or a real gas (Peng-Robinson). *Heat of
friction* adds what shear turns into heat: it counts in thick oils and narrow gaps.

**Radiation** counts above some 200 C, in flames, in vacuum, and next to natural convection.
- *P1*: fast, right for gas that absorbs over the size of the domain (smoke, flames, furnaces). Wrong in clear gas.
- *Discrete ordinates (fvDOM)*: any gas. 32 directions or more; few directions give streaks on the walls. Slow, and the
  memory grows with the number of directions.
- *View factors*: clear gas between walls only. One core, and no symmetry or periodic sides.

Each wall has an emissivity: 0.9 for paint, brick and oxidised metal, 0.05 to 0.2 for polished metal. A clear gas has absorption
0; hot flue gas some 0.1 to 0.5 per metre. Neither OpenFOAM 13 nor 14 has a model of the sun: give sunlight as a heat flux
on the walls it falls on.

**Mixtures of gases or liquids.** Add the species from the list (heat capacities up to 6000 K, viscosity and conductivity come with
them) or one of your own. A mixture is written as text, `CH4 0.1, air 0.9`, by mass or by moles; the main species fills
up to 1. Inlets have their own mixture; *Zones* puts another mixture or temperature into part of the domain at the start.
The mixture of an inlet is that of the whole stream that comes in; for an exact amount of fuel give the inlet a mass
flow. Diffusion: *unity Lewis* (every species spreads like heat, usual with turbulence) or *Fickian* with a coefficient for each.

**Reactions** are taken from the list (one step for CH4, H2, C3H8, C2H6, C2H4, C2H2), typed, or read from CHEMKIN files. The
form adds the species a listed reaction needs, says whether the masses of a typed one balance, and when nothing would light the mixture: a
flame needs a hot zone or hot start. The default solver of the reactions survives ignition; *seulex* is faster in a flame that
burns already. *Laminar* takes the chemistry as it is: right when the mesh resolves the
flame (0.1 mm) or the flow is laminar. *EDC* is for turbulent flames; *PaSR* too, but only with a mechanism of
several steps (with one step it hardly burns). *Infinitely fast* burns whatever mixes: no
ignition needed, no chemistry solved, cheap. One-step reactions burn 100 to 200 K too hot, as nothing breaks up. A closed box
without flow is the 0-D reactor at constant volume. Species, heat release and temperature are in the Results list.

**A premixed flame** (*Premixed flame* in the Flow list) follows the front of a flame through fuel and air mixed beforehand:
gas explosions, engines, ducts. Give the fuel and the equivalence ratio (1 = just enough air), the laminar burning speed (methane
about 0.4 m/s, propane 0.45, hydrogen 2 to 3) and a spark or a part that is burnt at the start. The front is thicker
than in nature, by some cells: use at least 20 cells across the space it runs through. Always a transient run.

**Passive scalars** (dye, smoke, a trace of gas) are carried by any flow and do not change it. Each has a value at the inlets and at the
start, a diffusion coefficient or Schmidt number, and a mean over the domain in the run monitor.

**Porous regions, sources and fans** act in a part of the domain you place by a shape or a cell zone: a porous block (Darcy d in
1/m2 and Forchheimer f in 1/m: pressure loss per metre = mu d U + rho f U^2 / 2; the same in all directions, with one open direction
like a honeycomb, or with one blocked direction like straight fins), heat in W or W/m3, a force, a fan
(pressure rise), a turbine disk by its power and thrust coefficients, limits on the temperature. The part should be at least two cells thick.

**A porous block whose solid conducts heat** (the fins of a cold plate, metal foam, a packed bed): "Solid conducts heat" at the
porous region, with a conductivity along x, y and z for the block as a whole (that of the metal times its share of the volume;
about zero across the gaps between fins). It carries heat into the walls and solid regions the block touches. Solid and fluid have one
temperature in it, which holds for fine fins and slow flow; the heat stored in the solid is left out, so use it for the steady state.
Needs the solver add-ons. Fins on a heated plate, OpenFOAM 14: the temperature steps of fins, paste and plate within 0.7 % of exact.

*What the checks show.* The first four were meshed with cut cells and with snapped cells and run through the page (one cell
thick, 1800 to 16600 cells); the others are small cases of tests/solver/physics/heat.py. OpenFOAM 13 and 14 agree unless given.

| Case | Computed | Reference |
|---|---|---|
| Square cavity, Ra 1e5, Nusselt number | cut 4.540, snapped 4.558 | 4.519 (de Vahl Davis) |
| Gas between two cylinders, Ra 1e4, heat over pure conduction | cut 1.994, snapped 1.970 | 2.010 (Kuehn, Goldstein) |
| Pipe with a given heat flux, Nusselt number | cut 4.384, snapped 4.403 | 4.364 |
| Radiation between two cylinders, 400 and 800 K (32 rays) | cut 6196, snapped 6203 W/m | 6219 |
| Radiation in a box, one hot wall: rays, view factors | 34.45, 34.42 W | 34.45 |
| Porous block, pressure loss | 22.42 Pa | 22.52 |
| Straight fins, pressure loss along and through them | 8.46, 25.0 Pa | 8.52, 25.6 (ten cells thick) |
| Heater, fan, turbine disk | 8.462 K, 30.00 Pa, 11.08 Pa | 8.458, 30, 11.08 |
| Heat of friction, temperature rise | 3.340 K | 3.331 |
| Two gases spreading in a closed tube | 0.6950 | 0.6948 |
| Reactor with one reaction: ignition, end temperature | 0.04515 s, 2100.0 K | 0.04501, 2100 |
| Methane against air, highest temperature | 2164 K | 2135 to 2148 (OpenFOAM's tutorial) |
| Flat premixed flame in a duct, speed | 2.85 (14), 2.71 (13) m/s | 2.80 |

### Any OpenFOAM case: its files, and a test of them

**A case that was not made here.** Open the folder of any case with a `system/controlDict`; no `system/meshDict` is
needed. The Simulation tab says what its files are: the solver, phases, regions, turbulence models and start fields. Such
a case is *kept as it is*: the form writes nothing, and *Run* starts it with its own files. For that the program may change
`stopAt`, `startFrom` and, for another number of cores, `system/decomposeParDict`. *Set it up with the form instead* goes over to
the form, which starts from its own usual values and does not take over what the files say.

**Start from a tutorial.** *Start from an OpenFOAM tutorial* (Simulation tab without a case, or Browse) copies one of the
examples of the installation into a new case and makes its mesh with the commands of its own script. Where that script
does more before the run, the tab lists those steps: they are not done for you.

**Case files** (last section of the Simulation tab) lists everything in `0`, `constant` and `system` except the mesh.
Click a file to edit it. The editor has line numbers, find and go to line, and says when a bracket or a `;` seems to be
missing. In a case of the form an edited file is yours: the setup leaves it alone until you press *Reset to setup*. A
file that is a link to one outside the case becomes a copy of your own when you save it.

**Nothing you made is lost.** Before a write, an edit or a run replaces or removes a file, a copy goes into
`.solver/before` of the case. *Backups…* lists them, compares each with the file of now, and puts one file or a whole step
back (what is there now is kept as well). *Write files* takes away only files the setup wrote itself; others that it does
not use are listed and stay. OpenFOAM may still read them: a leftover `system/fvConstraints`, for example, acts on the
run. The mesh is not copied, nor are fields over 5 MB that the run itself made.

**Validate files** does one time step in a copy (`.solver/test`; the mesh is linked, not copied) and changes nothing in
the case. With the form it tests what the setup *would* write. When OpenFOAM stops, you see the file, the line, the cause
and the names it knows; a click puts one of them in the place of the wrong word. OpenFOAM stops at the first fault, so
test again after mending it. A test that passes says that the files can be read and one step can be computed. It does not say
that the results will be right or the run stable. It ends after 10 minutes at the latest.

**Limits.** OpenFOAM refuses to compile code in a case (`#calc`, `#codeStream`, coded conditions and functions) for the
administrator (root), so tutorials that use it cannot be meshed or run while this program runs as root. The way out: start
the GUI as an ordinary Linux user, with case folders that this user may write, or write the value itself in place of the code. Results of a case
kept as it is show the pressure as the file has it, divided by the density for an incompressible solver, and no
coefficients: the program does not know the reference values. Residuals of several regions carry the region's name.

### Additional models and settings: anything OpenFOAM has

The Simulation tab shows the settings most flows need. Everything else in OpenFOAM can be added to the same case, and the
form goes on looking after the rest. Group **Additional models and settings**, below Numerics:

- **Add...** searches the catalogue: every boundary condition, source, limit, turbulence model, function object, scheme,
  linear solver, zone and function of time of the OpenFOAM version in use, about 1,650 of them. Search for a name, for what
  it does ("porous", "heat source", "mean velocity") or for one of its keywords. *Fits this set-up* hides what is made for
  other solvers. The form shows the keywords it needs first (*), the rest folded, with the unit, the usual value and the
  meaning under the pointer. *Show text* gives the dictionary itself, to be changed by hand.
- **A setting or text...** puts one entry, or a piece of dictionary text, into any file: `system/fvSolution`,
  `solvers > p > relTol`, `0.001`.
- **Initial values...** gives values inside a box, sphere, cylinder or cell zone, or by an expression at every cell.
- **Any OpenFOAM condition...** is the last entry of the type list of each boundary. It holds for one field; the other fields
  keep what the form gives them.

Each thing added stands in the list with what it writes and where. The tick switches it off without losing it, *Edit*
opens it again, the cross takes it away. **Where an addition meets an input of the form, the
addition wins**, and the page says so below that input ("Replaced: ..."). The files of the form keep their text otherwise.
Wrong or missing keywords are named in the list and in the review before a run ("perhaps relTol?"); they are warnings,
the run can start all the same, and OpenFOAM has the last word.

**Direct choices.** Numerics has four folds with the numbers of now: *Schemes* (time, convection of each field, gradient,
diffusion), *Linear solvers* (solver, preconditioner or smoother, tolerances of each field), *Relaxation* and *Algorithm*.
Run control has *Files and cores* (how the mesh is split, write format, precision, compression, settings read again
during a run). A choice made there shows in colour; the arrow beside it goes back to what the form chooses.

**A value that varies.** The button with the wave beside a number of a boundary (speed, mass flow, pressure, temperature,
wall speed) opens its course. In time: a table, a sine, a ramp, a square wave, a file with two columns, or any function of
OpenFOAM as text; a picture shows it. In space: a parabolic profile (laminar), a power-law profile (turbulent, 1/7 is
usual), a table along a line, or a formula in x, y, z, r (distance from the middle of the patch), R (its radius) and t.
The number of the form is the mean over the patch, or the peak, as chosen. Both together work for profiles that pulse.
The profile is worked out at the face centres when a fresh run starts (`log.formulas`); its mean is matched to the
number of the form on the faces of the mesh. Continuing a run keeps the profile it began with.

**Formulas** know `sin cos tan exp log sqrt abs min max tanh where pi`, `+ - * / ^` and comparisons, and nothing else: no
code is compiled or run. OpenFOAM's own `coded` conditions need a compiler and are refused when it runs as the
administrator (root); a formula does the same job in nearly every case.

**Results.** Numbers over time that an added function object writes (probes, averages, flow rates, residuals) appear among
the curves of the monitor; fields that it writes (mean values, a dye, age of the fluid, Q) appear in the list of fields of
the Results tab. Values along lines and on planes of a function object are written to `postProcessing`.

*What the catalogue cannot do.* It was read from OpenFOAM's sources and then tried: conditions, sources, schemes and
function objects were started in a small box, others in the tutorial of OpenFOAM that uses them, and what OpenFOAM asked for
went back into the list. An entry opens as a form only if it ran that way or was read by hand in the source; the page says
which ("Tried in OpenFOAM 14"). Of the 693 entries for version 14 that can be added directly, 386 open as a form, 104 schemes as
a line with an example, and 203 as text: they carry the note "Settings read from the source, not tried", or the names of settings
that nobody has explained yet, and start with OpenFOAM's own example where there is one (version 13: 363, 102 and 176 of 641).
It is a help, not a proof. Samples of 40 forms, drawn at random and compared with the source, gave on 2026-12-29: before the
mends 20 right, 7 with a small fault (a missing unit, an unclear help) and 13 wrong; then, each time with other entries and
after mending what had been found, 30, 9 and 1; 32, 4 and 4; 33, 5 and 2; 35, 5 and none (version 13); 37, 3 and none; 38, 2
and none (version 13). So a few forms in a hundred may still ask for the wrong thing. Models that are part of other models
(chemistry, sprays, phase systems) are listed too, but the file and the dictionary they go into are yours to give, and most
of them open as text. So look at the example of OpenFOAM that is shown with an entry, and use "Validate files" before a long
run.
A named fluid region (heat through solids) takes additions, but no profiles or formulas. Free surfaces and the
supersonic solver take any added condition, but not the wave button. A changed profile takes effect in a fresh run only.

*What the checks show* (2026-12-29, cut cells and snapped, OpenFOAM 13 and 14): a parabola at the inlet of a pipe
stays one (pressure gradient within 1 % of 8 mu U / R2); a pulsating inlet gives Womersley's pressure gradient, amplitude
within 1 % and phase within 0.1 degrees; a table over time is followed by the flow to 1e-6 m/s; 200 W in a zone heat the air
by the amount they must to 0.02 %; a force that holds the mean speed is that of the pipe's wall friction to 1 %; a changed
Cmu stands in the solution; the speed of the Taylor-Green vortex from a formula is right within 1 % after 2 s at a time step
of 0.0025 s, but its rate of decay is 2.5 % too low there and 9 % too low at 0.01 s, although the Courant number is only 0.1
(the error falls with the step).

### Going back, and starting from another result

**Back to an earlier saved state.** A run that went wrong (a relaxation set too high, a scheme changed too early) need not
start over. *Run solver* has the list *Continue from* with every saved state. Choose one from before the trouble, change
the setting and press *Continue*. The later states are deleted, which the dialog says, and the monitors go on from the
state chosen. *Number of saved results to keep* (Run control) sets how many states there are to go back to: 3 or more is
safer on a long run.

**From a result on another mesh.** *Initial conditions, Initialise from the result of* also lists cases with a different mesh of
the same domain. Each cell takes the values of the nearest one there, which is the first step of the run (about two
minutes for 14 million cells). The flow then needs some iterations to settle on the new mesh: start with the gentle
values of the relaxation and watch the continuity error in the log.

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
  that turns with the frame in a rotating-frame setup. In the Simulation tab: give both sides
  the type "Periodic (rotational)" and press *Rotational periodicity of a sector...* (Rotation
  section). The angle and which side lands on which are measured on the mesh (20 degrees, 18
  sectors in a turn, for Rotor 37), and the join accepts a side covered on average to 99.9 %,
  since a cut-cell mesh does not match face for face (the Rotor 37 sides: 99.9986 %). Without
  `--angle`, `sliding.py periodic` measures too. Until the sides are joined the setup is not
  written: as they stand they would be walls.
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
  the field files the run continues from. The Simulation tab does the same (Run control, steady
  runs): *Staged start* with stages of 20, 50, 76 and 100 % speed, *Staged boundary value*
  `inlet: Static pressure` (the gas leaves through `inlet`), then *Sweep a boundary value* over
  100000 110000 120000 ... . Run solver goes through them; one row per stage and point (rpm,
  back pressure, iterations, result time, settled, mass flow, and the pressure ratio and
  efficiency of `tools/post/turbo.py performance` where it is there) goes into
  `.solver/stages.json`. Keep *Number of saved results to keep* at 0 so each point's result
  stays.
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

## Turbomachinery pictures

For a solved rotor or stator sector the Results tab has an **Axial turbomachinery** group (open it; the
first reading of a large mesh takes a few seconds):

1. **The machine.** Check the guess: the rotation (from the Simulation tab's setup), the sector
   angle, the blade count and the hub, casing, blade, inflow and outflow patches. The inflow and
   outflow come from the boundary conditions, not the names (Rotor 37 takes its gas in through
   `outlet`). *Correct...* to change them; they are kept in `system/turboPost.json`.
2. **Performance.** *Compute*: mass flow of the full annulus, total-pressure ratio,
   total-temperature ratio and adiabatic efficiency, mass-averaged in slabs of cells just inside
   the inflow and outflow. For measuring stations elsewhere give their axial positions (m)
   (`inflowStation`, `outflowStation`, `slab` in `turboPost.json`, or ask the assistant). For
   Rotor 37's stations, -0.0414 m and 0.1072 m with 8 mm slabs.
3. **Pictures.** *Blade-to-blade* at span fractions (`10 50 90`), coloured by a quantity such as
   the relative Mach number, over 2 or 3 passages, with contour lines (`step 0.1`) and the mesh
   edges if wanted, or the mesh alone; *Meridional* (circumferential averages); *Profiles* at an
   axial station against a measured CSV; *Performance map* from the points of a staged run (Simulation
   tab, *Sweep a boundary value*) against a measured CSV. *Save to case* writes the PNG and its
   numbers (CSV) to `<case>/pictures/`.
4. **3D.** *Repeat sector* shows the full annulus. For a figure press **Picture** above the view
   (light-grey shading, thin dark edges), then **Views...**: the size (2x or 4x, or a width in
   pixels), the background, an exact direction (+x ... -z) or a saved view, and *Save into the
   case*. The same works in the Mesh tab, where a slice can be placed at a typed position and
   with any normal; in picture style its cells are light grey with dark edges (a cutaway of the
   volume mesh: hide the casing, *Clip surfaces* off keeps the blades whole). *Fill the picture*
   frames what is shown tightly; untick it for a close-up at the camera as it is. *Flat colours*
   draws coloured surfaces unlit, exactly in the colours of the scale; *time on the picture*
   adds the solution time. Under *Colour scale*, *Its colours* gives the selected layer its own
   colour map (blades by pressure in blue to red, path lines in plasma): each gets its own scale.
5. **Tip clearance.** *Blade section* cuts a plane across the blade at the tip (or hub, mid
   span): the gap's mesh, or the speed across the blade with arrows (the leakage jet). *Tip
   leakage* follows the gas that crosses the tip and gives the angle of its path from the blade
   (compare with the measured vortex angle). *Axial planes* shows the total-pressure loss behind
   the blades. In 3D: a *Lines that follow the velocity* layer seeded in *the gap over a blade
   tip*, over grey blades (*plain grey*), and *A plane through the flow* coloured by *Total-pressure
   loss (turbomachinery)*.
6. **Measured data from a workbook.** Profiles and the speed line read a table of an `.xlsx`
   file directly: `rotor37_exp_data.xlsx#exit data#peak efficiency` (file, sheet, the text
   above the table).

The assistant can do all of this (`results_*` tools, and the `viewer` tool's `layers`,
`picture` and `slice` actions for the 3D view); the pictures land in `<case>/pictures/`.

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
   range (Colour scale) and the camera. **Mesh lines** on a plane cut draws the edges of the cells it
   goes through: with adaptive mesh refinement the fine cells are seen to follow the surface. It is
   saved with the view, so the recorded view and its video show the lines too.
3. Open **Record this view during the run**: give it a name, choose *every N time steps* or
   *every interval of solution time* (evenly spaced frames: the time step is shortened a little
   to land on them), and press **Save for the run**. The size of one frame (measured on the view
   you see), the number of frames of the whole run and their total, beside the size of one saved
   time, are shown there and in the Simulation tab under **Recorded views**, where the interval can
   be changed too, the view switched off or taken out. Hidden layers are not recorded, nor are
   streamlines (they need the whole volume).
4. Run the solver (from the start, or go on: the view is recorded from the next start). While it
   runs, **Content** at the top of the Results tab offers "Recorded view <name>" with its own list
   of times, which grows as the run goes on (looked at every few seconds); the frames are read
   from the small files, so stepping through them is quick.
5. **Images and video**: where the time goes on the picture (a corner, in large figures with
   its unit and a fixed number of decimals so that it does not jump about; or the small line
   under the colour scale), a title, and PNG or JPEG. **Record** steps through all recorded times
   and saves each picture as `images/<name>_<date>/frame_0001.jpg`, `frame_0002.jpg`, ... in the
   case folder. **Snapshot** saves the view as it is now as the next numbered picture in
   `images/snapshots/`.
6. **Make video** stitches the last recording on the server: an animated GIF and an animated
   WebP beside the frames folder, and an MP4 when the program ffmpeg is installed (otherwise it
   says so in one line and leaves the frames). The browser also makes a WebM video of a recording
   of up to 150 frames into your downloads.

**A video drawn by the server, without stepping through the views in the browser.** The
Simulation tab's **Snapshots** section sets a view up before the run, with no saved result
needed. It offers walls by a quantity, walls and a plane cut, walls and a Q iso-surface, or a cut
alone; a fixed colour range (both 0: the range over the run without the extreme 1 %); a fitted
camera (at an angle, along the rotation axis, from the side) or a named view; and every N steps,
every interval of time, or **every so many degrees** of a rotor that turns. After the run (or
while it runs), Results, *Images and video*, **Video (rendered on the server)**: choose the view,
frames per second and every Nth frame, then *Make video*. The frames go to
`<case>/pictures/<name>/frame_0001.png`, ... and the video to `<case>/pictures/<name>.mp4` with
ffmpeg, otherwise `<case>/pictures/<name>.avi` (Motion-JPEG written by Python, which most players
open), and always `<case>/pictures/<name>.gif`. Ticking *from the saved results* draws every
saved time instead (a view set up after the run). On the coarse propeller (160 000 cells),
46 frames of the walls every 2° made 2.5 MB of AVI and 2.2 MB of GIF in about 20 s. The same is
available as the assistant's `solver_snapshot_add` and `results_video` tools, and from a shell as
`tools/post/scene_frames.py <case> <name> --out <case>/pictures/<name> --clear --video --fps 12 --formats video,gif [--from-results --bashrc <OpenFOAM bashrc>]`.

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
wall is a 3D picture and is refused rather than flattened. `--mesh-lines` draws the mesh lines on
every plane cut of a view that was saved without them (the box *Mesh lines* beside *Make video* does
the same).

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
- **Flow-driven body (6-DoF, DFBI).** A rigid body that the fluid's force on its walls moves, with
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
    *A light body in a liquid*: the liquid that moves along weighs as much as the body or more,
    and a correction inside the time step that takes the whole new force overshoots. "Relaxation
    of the body's acceleration" says how much is taken; 0 (automatic) works it out from the mass
    and the shape, 1 / (1 + 0.5 x added mass / mass) and at most 0.9, and the line under it shows the
    number and the ratio. Too large a number of your own gives a warning.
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
    about its span on a torsional spring and damper, comes to rest within 2 s and the spring then
    carries the stream's force (0.525 N) and the torsional spring its moment (0.0291 N m) as the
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
    55 degrees of turning (measured on a flap in a stream: the run fails there). With "Remeshing during motion" (on by default) the run stops when the body has turned by 25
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
  ticked for none as in no part); the same is kept as one line of text per part. **Find the parts**
  fills the lines in by itself, a part for every closed volume of the surface: the bodies of a STEP file come out as
  one part each, and where two of them touch the shared face becomes a patch of its own. What has an inlet or an outlet is
  taken as fluid, the rest as solid; look the list over, for a file does not say which body is metal. Between two fluid parts it becomes
  a couple across which the meshes need not match (so one part can be fine and the other coarse,
  and one can turn: a sliding mesh); between a fluid and a solid part a wall that conducts heat,
  the solid being a region of its own with its own mesh inside the body. Two solid parts may touch as well: heat
  passes from one into the other, and their meshes need not match. What lies between them is set in the Simulation tab, at
  the region: perfect contact, a contact resistance (m2 K/W), or a thin layer (thickness and conductivity: paste, solder,
  scale), also between a solid and the fluid.
- **Open** shows a part as a case of its own (`<case>/parts/<name>`): its surface is the part's
  patches, its settings start from the project's without the entries of other parts' patches, and
  from then on are the part's own. Mesh it with Run mesher like any case. Re-meshing one part does
  not touch the others; the list shows which parts are meshed, which are out of date (surface or
  settings newer than the mesh) and which fail their mesh check. **Mesh all parts** meshes, one after the other, those
  that have no mesh or an old one.
- **Join the parts** makes `<case>/assembled`: the fluid parts as one mesh with a cell zone per
  part, the solid parts as regions, the couples made (OpenFOAM's `mergeMeshes` and
  `createNonConformalCouples`). It refuses while a part has no mesh. A part whose mesh is out of date or did not
  pass its checks is joined as it is, and the message says which. It also says where the meshes of two parts do not meet closely:
  on a curved edge, or where a part runs out into a thin wedge, a coarse and a fine mesh lie apart by more than the smallest
  cells, and the flow can blow up there. Give both parts the same, finer cell size along the patch it names, or use cut cells.
  The joined case is set up in the Simulation tab: a part that turns is the rotating zone of a
  sliding mesh; the walls shared with a solid conduct heat.
- Checked on meshes (tests/parts/run.py, OpenFOAM 13 and 14): a channel, a cylindrical region
  round a paddle, and a solid block, meshed one by one and joined; all regions pass the mesh
  check. With a flow (tests/parts/solve.py, OpenFOAM 13 and 14, one core): heat passes from the
  fluid part into the solid part through the wall they share. Overset (chimera) is
  not in OpenFOAM 13/14.
- Checked against exact temperatures (tests/parts/solids.py, OpenFOAM 13 and 14): water in a pipe of two sleeves that touch,
  heat made in the outer one, a layer of scale and a contact resistance. All five steps of temperature within 1.4 % with
  snapped cells and 0.7 % with cut cells, 0.5 mm cells (10 to the radius of the water).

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
- find and join the periodic sides of a sector (`solver_periodic_check` measures and changes
  nothing; `solver_periodic_join` changes the mesh, so it asks first), and set up a staged start
  or a sweep with `solver_set` (`run.stageList`, `run.stageTarget`, `run.sweep`,
  `run.sweepValues`); `solver_status` then names the stage running and the rows recorded.

- add and remove the entries of a setup's lists (`solver_rows`): porous regions, also conducting fins, heat sources, fans,
  species, injectors, monitors.

It looks at pictures too (`look_at_picture`): those of a case, and the 3D view as you see it. That needs a model that takes
pictures; the page says so when it does not.

It never overwrites a mesh: changes to mesh settings still go to a new case folder.

**Full access** (choose it in the assistant's settings) is for letting it work on its own: "mesh this three times, twice as fine
each time, run all three and tell me whether the drag has settled". It says its plan, you agree, and it carries the plan out to
the end: it waits for meshes and runs, checks the numbers with scripts of its own, looks at the pictures, looks things up in the
web, keeps notes for the next conversation and publishes to your GitHub when you ask for it (a box on the page shows what and
where; nothing goes out before you press **Allow**). You see every step in the chat, can write in between, and can stop it.

What it cannot do, at any level: change Tessera itself. Its scripts run locked in and can write only into the folder `.assistant` of
your case folder. If it finds something in Tessera that should be different, it tells you.

A long task uses many tokens; the number is shown below the chat. A model that is not good at planning will not get better by
having more tools: check its results as you would check a new colleague's.
