# Changelog

## Unreleased

### Mesher

- Offset layers: the slivers the cut leaves at the layers' outer edge are merged. Where that
  edge crosses a grid cell near one of its corners, the cut leaves a tetrahedron or a wedge a
  hundredth to a thousandth of the cells beside it. checkMesh counts such faces only with
  `-allGeometry` (volume ratio under 0.01), and a flow solution can fail on them: a propeller
  at 4 million cells blew up at a blade root after 400 to 650 iterations. Once the layer
  columns stand, each cell outside the layers under `boundaryLayers/minOuterCellFraction`
  (new, default 0.05, 0 switches it off) of its largest neighbour outside the layers is
  merged with the neighbouring cell that gives the best merged cell. A cell under a fifth of
  that share merges whenever the result is valid and within the repair's targets, its face
  angles up to 85 degrees; a larger one only where the result is no worse than the two cells
  are, or within half the targets. No layer cell and no wall face is changed. Measured with
  and without: Rotor 37 (840 000 cells), faces with a volume ratio under 0.01 from 12 846 to
  901, largest non-orthogonality 82.6 to 80.0 degrees; the propeller above from 25 048 to
  385, and its flow now runs to a steady state (1 000 iterations, thrust and torque flat over the last 250); a small propeller from 1 553 to
  498, its faces over 70 degrees from 753 to 256; a sphere at 32 cells per diameter, faces
  over 70 degrees from 236 to none; a pipe along the grid, no merge at all. 31 cases with and
  without (9 regression cases, 12 variants of the propeller's layers, cell size and cut
  settings, 10 validation cases) all pass the mesh check; the wall is not moved (boundary
  audit unchanged). It adds a tenth to a fifth to the meshing time where there are thousands
  of such cells. Not mended: slivers in a crease between two walls, where no merge with a
  cell outside the layers is valid (26 cells on that propeller), and a layer stack far
  thinner than the grid (0.18 mm on 6 mm cells), which the mesher already warns about.
  The goldens of the nine offset-layer regression cases changed with it (volume and patch
  areas unchanged); with the setting at 0 they are as before.
- Final repair: a cell with one neighbour and one wall face has that face divided into
  triangles round its centre. The pyramid split off behind a small wall face is such a cell:
  all its sides border the cell it was split from, so a least-squares gradient has two
  directions there and its matrix is singular. Its determinant is rounding error, for about
  one such cell in five exactly zero, and OpenFOAM then stops with a floating-point exception
  before the first iteration (the Simulation tab uses least squares for incompressible flow).
  The propeller above had one such cell, a finer one 28, Rotor 37 with offset layers 10;
  checkMesh does not look for it. The triangles' centres give the missing directions
  (smallest over largest eigenvalue of the matrix 3e-17 before, 0.015 after); the cell and
  the wall keep their shape. The log line "Final repair: N cells with one neighbour and one
  wall face had that face divided" gives the count. Of the 29 regression cases only
  `propeller_offset_layers` has such a cell.
- Offset layers: lumps of wall as high as the layers (seen as the wall coming through the
  boundary layer) are mended, with no setting to choose. Such a lump is left where a column of
  layer cells is removed by the final repair ("absorbed into the wall"), or where a face of
  the layers' outer edge gets no column; a stack thicker than the cells, and layers that roll
  over an edge onto a wall without layers, make them. Three changes. The final repair counts
  a whole column as a large cell and removes it only when nothing else mends it; a cell
  that reaches as far from its wall faces as the layers are thick is such a column whatever
  the direction (the cell of a fan wrapped round a blade's leading edge stands on a small
  wall face at one end and is flat along that face's normal: removed, it left a lump 0.45 mm
  high across the edge). The rule
  that puts the feet of a face in one point is repeated for the faces it leaves with their
  feet in a line. And where a column still could not be built or kept, the place is noted
  and the mesh is made once more with the layers a tenth as thick there, growing back with
  the distance (`boundaryLayers/retreatFromFailedColumns`, new, up to 2 extra rounds by
  default, 0 switches it off; a round is made only while such a place is left). A place at
  a knife edge keeps half a cell of layers: thinner than that the cut cannot take the
  layers' outer edge round the knife and clips it (with a tenth there, a propeller tip came
  out 3 mm short beside a lump of 1.35 mm). The second round is for a place that appears
  where the thinned layers come back to full thickness, a millimetre along the same edge
  (Rotor 37, one place, 45 s). Measured with and without: a propeller with a stack of 4.8 mm
  on 3.1 mm cells, 8 lumps up to 4.87 mm to none (wall points more than 1 mm off the surface
  142 to 0, the largest offset 0.21 mm), 60 to 102 s. Near such a place the layers, the
  first cell included, are thinner than asked. Of the regression cases only
  `box_fans_in_blocks` changes (two columns were removed there: largest wall offset 51 to
  6.3 mm, area error +0.69 to +0.03 %).
- Offset layers: where a layered wall ends at a sharp convex edge with a wall that has no
  layers (the sides of a blade at a tip without layers), the layers thin to nothing and stop
  short of that edge (`boundaryLayers/rimClearCells`, new, default 1.75 cells; from there
  they grow by `knifeEdgeSlope` times the distance). Layers cannot end at such an edge at a
  height: their outer edge would have to turn the corner within less than a cell. Before,
  they rolled over the rim onto the bare wall and the cells beside the roll were removed by
  the final repair, about 1 100 of them along the tip rim of Rotor 37 (tip 15.8 % too
  large); thinned to a tenth at the rim instead, the last faces of the outer edge reached
  across the rim, were taken for wall where they stood, 45 micrometres off, and the sides of
  the last columns stood open: a band of steps along the whole rim. Now, where the layers
  have thinned to nothing the wall is cut like a wall without layers; a face with some
  points on the layers' outer edge and the rest on a wall is the end of the layers, and its
  column a wedge that closes on the wall; and no patch-junction points are made on cut lines
  that start or end on such a wall, so the rim is cut straight across (a bevel of up to a
  cell, as at every edge between walls without layers in a mesh with offset layers).
  Rotor 37 with a tip that has no layers, boundary faces with a point farther from the
  surface than a twentieth of their own size: 12 830 to 293 of 169 000 (coarse), 13 015 to
  274 of 205 000 (published sizes); cells removed by the cut repair 21 to none. Layers on
  the tip as well (`"blade_.*"`) remain the better recipe for the tip gap: they turn the
  rim, and the rim stays sharp.
- The mesher measures its own wall (`cutCell/wallCheck`, new, on). When the mesh is
  finished, every point of every boundary face is measured against the input surface, and
  the log says how many faces have a point farther off than a twentieth of the face's own
  size, the farthest point with its place, and the count by patch; faces that lie on the
  surface but reach across the junction of two walls are counted apart. checkMesh passes a
  mesh whose wall stands off the surface, and every cause so far was found by eye. With
  offset layers, each place where the wall stands off by more than 0.15 of the layer
  thickness is handed to the retreat, whatever put it there (`cutCell/wallCheckRetreat`,
  new, on). About a second on a mesh of 1.8 million cells.
- Offset layers at the corners of the domain (a wall, an inlet or outlet and a periodic
  side meeting): three causes of wall faces as high as the layers there are gone. Beyond a
  flat boundary that is cut exactly the layers are measured from the wall continued
  straight on, not round the edge where the wall stops, so their outer edge no longer
  slopes down to nothing in the cells astride the plane. A face of the outer edge is told
  by the wall nearest each of its points, not by a flat boundary the point happens to lie
  in. And a hair in two flat boundaries at once (inlet and periodic side over a hub) stays
  on the line where they meet; kept in the nearer one only, the corner column leaned 10 to
  20 micrometres out of the other plane and its side became wall. Rotor 37, places more
  than 0.1 mm off the walls: 21 to 2 on the coarse mesh, 8 to 1 with layers on the tip,
  4 to 1 at the published sizes (with the two entries above and the one below).
- Cut cells: where a sharp edge of the walls ends on a flat boundary that is cut exactly (a
  trailing edge that runs out through a side plane), the surface is continued past the plane
  as the two walls of that edge, each in its own plane, and the edge along its own line. It
  was continued as one plane, square to the normal at the edge's last vertex, which is a mean
  of the two walls: a flat wall across the wake. For the wall's own cut that did no harm
  as long as the normal lay between the two walls; with the layers continued past the plane
  (above) a swept wing between two side planes had the wall 20 mm off at its trailing edge
  after the first pass and 6 mm off in the final mesh, where 2.0.0 has 1.5 mm. That case
  now needs one pass and has no boundary face off the surface in the wall check (boundary
  audit: lower side 1.5 mm at most, as in 2.0.0; upper side 1.0 mm, 1.4 in 2.0.0). The log
  line "N flat boundaries are cut exactly" says how many such edge ends there are. Rotor 37
  has 12; its meshes do not change.
- Offset layers: where thinning cannot help, the retreat refines the cells instead
  (`boundaryLayers/retreatRefinement`, new, on). At a sharp convex edge the layers keep half
  a cell; a place that fails there with the layers that thin already gets its cells refined
  one level within three cells of it, in the same round. Rotor 37 with layers on every
  wall: two places on a leading edge 0.14 mm thick in 0.25 mm cells went from 0.125 mm off
  the wall to 0.063 mm, for 1.0 % more cells and no extra round. What is left on Rotor 37
  is one place (two on the coarse mesh), where a blade 0.27 mm thick runs out through a
  periodic side at 18 degrees, a millimetre above the hub, in cells of 1 mm: 0.27 mm off
  (0.40 mm coarse). The mesher warns of that part ("on a part thinner than the cells
  there"); refining it spot by spot moves the failure along the edge, so it is left to the
  settings (a refinement sphere of 1.5 mm with 0.25 mm cells there ends it).
- Cut cells: the refinement of thin parts (`cutCell/thinPartCells`) now acts on a surface
  read from an STL. It measured only patches of type wall; an STL carries no types, so
  nothing was refined, and a part thinner than the cells came out with holes on a mesh that
  passes every check. A patch that gets offset layers now counts as a wall, and a layered
  wall is refined where the part with its layers is under 1.5 times the asked number of
  cells (near edges, gaps and flat boundaries the layers are thinner than asked), and under
  2 times where its layers end, that is within that reach of a wall or flat boundary
  without layers. There a part of 1.6 cells still failed: a blade 0.72 mm thick in 1 mm
  cells left two pockets in the wall beside the periodic plane it passes through (the face
  of the layers' outer edge in the cell at the plane got no column), now none, for 1.4 to
  3.2 % more cells on Rotor 37. Asking 2 times everywhere made a propeller 67 % larger for
  no gain. Measured
  with and without on Rotor 37 from an STL with 2 mm cells on blades 0.7 to 1.5 mm thick:
  holes through the blades 6 to none, faces of the two periodic planes tilted at the blades
  0.14 and 0.21 % of their area to 0.003 and 0.015 %, blade faces tilted 5.0 and 2.4 % to
  0.18 and 0.14 %, 840 000 to 987 000 cells; at half those sizes (no holes before) 6 % more
  cells. A plate 0.03 thick in cells of 0.1 with three layers: area 29.6 % short to 0.45 %
  (new regression case `thin_plate_offset_layers_stl`). The robustness suite's layered paths
  go from 54 to 56 of 56 good. Not covered: walls of an STL that get no layers; the mesher
  still warns there, and the warning now says that with offset layers only smaller cells
  keep such a part (`cutCell/cutThinParts` does not act together with them).
- Final repair: a cell with one or two neighbours and no wall face is merged into the
  neighbour it has most faces with, if it is under a tenth of that neighbour and the faces
  it hands over stay within the angle limit. Like the cell with one neighbour and one wall
  face above, it gives a least-squares gradient two directions where it needs three. One
  such cell came up, a tetrahedron 0.02 mm across at the tip rim of Rotor 37 where the
  layers had been thinned (three faces on one cell, the fourth on another); no regression
  case has one. A line "cells with one or two neighbours and no wall face were merged"
  gives the count, and says so if one could not be merged.

## 2.0.0 (first release of Tessera), 2026-12-04

The first release of this repository. It continues cfMesh-OpenFOAM13 1.0.0 (a port of cfMesh to
OpenFOAM Foundation 13) under a new name, with a new history. What changed since that port, by
part. Items marked *experimental* are new in this release and may change; the guide
(docs/GUIDE.md) gives the measurements and the limits of everything listed.

### Last changes before the release

- Simulation tab, "Accurate" accuracy: the velocity is now solved with the LUST scheme
  (`bounded Gauss LUST limited`) in place of linearUpwind. On a cut-cell mesh linearUpwind
  made total-pressure loss outside the boundary layer where the cell size steps; on a NACA
  0012 section at 10 degrees the drag fell from 0.0183 to 0.0140 (measured 0.0117), and
  with more cells outside the layers round the leading edge to 0.0122. On a body-fitted grid
  the two schemes give the same drag. "Balanced", the default, is unchanged. The guide's
  solver section says how to set up a drag calculation and where it stops being reliable
  (near and after stall).
- Simulation tab, monitors: the force (Fx, Fy, Fz) and moment (Mx, My, Mz) on the chosen
  walls are plotted in newtons, with a moment chart; drag, lift and their coefficients are
  now optional (a setup that already monitored forces keeps them). **Add a monitor** adds
  any number of further ones: the force and moment on a part of its own with its own moment
  point, a value on patches or in a region (average, smallest, largest or integral of
  pressure, temperature or speed; in the fluid or in a solid of a conjugate heat transfer
  case), and a value at a point. Wall y+ is plotted for each wall at every saved result.
  The charts fit their axis to the settled part of the run, and **Export CSV** saves every
  history at full length. See [the GUI guide](gui/README.md).
- Cut cells: a grid point whose nearest surface point lies on an open seam (an edge
  that one triangle uses, where two patches meet without sharing their points) takes
  its side from the winding number of the whole surface. It used to go by the seam
  triangle's own normal, which does not tell the sides apart there. On Rotor 37 a
  grid point inside the blade root counted as flow: the cut left a pocket of cells
  inside the blade, sheet layers grew into it and the mesh check failed there.
  Rotor 37 with cut cells and the Constraint planner now passes in one quality pass
  (5 minutes; before: failed after two, 13 minutes), with Legacy enhanced in two.
  See [Cut cells](docs/MESHDICT.md#cut-cells-experimental).

- Cut cells with sheet layers on a flat boundary: a sharp edge of a wall that ends on
  that boundary (the corners of a blade standing on a floor) is recovered down to
  the boundary. The flat boundary is cut exactly by its plane; in the cell where the
  edge ends, the wall face had the edge's point above and none in the plane, and came
  out as one face folded round the edge, overhanging the floor. With sheet layers
  (Legacy enhanced, Constraint planner) on both wall and floor the layer sheet stood
  on that face: 28 cells stayed inside out and the mesh failed 4 checks. The edge's
  foot is now put into the wall face and the floor's face, and the wall face is
  divided along the edge; that case passes in one pass. Flat boundaries without
  layers (periodic sides, symmetry planes, inlets) are cut as before.

- Quality loop: a last resort before it gives up. When no face above the target can be
  refined at its own size, a face that checkMesh rejects (a validity error, or
  skewness above 4) and that is much smaller than the cells around it (a piece of a
  layer stack or of a cut cell) is refined at the size of the octree cell it lies in. The loop sizes a refinement by the face's own
  longest edge; where half of that was under the smallest allowed cell for every
  face, it stopped with "remaining faces are at the minimum refinement cell size" and
  kept a failing mesh at cells it could still refine (Rotor 37, cut cells with Legacy
  enhanced: 5 validity errors at the trailing edge; passes on the second pass now).
  A pass in which the loop can refine anything goes as before, and so does a mesh
  that checkMesh accepts. See [the quality loop](docs/MESHDICT.md).

- Gap fill on a snapped mesh: the log warns when the gap came out closed ("gapFill
  ...: WARNING: the mesh has ... % of the area of ... that faces the gap"). With 3 or
  4 cells asked across the Rotor 37 tip gap the snapped mesh passed `checkMesh` with
  90 % of the blade tip missing, and nothing said so; with 5 or 6 it keeps the tip.
  The layer preview warns when a snapped case asks for under 5 cells across a gap.
  See [Gap fill](docs/MESHDICT.md#gap-fill-a-set-number-of-cells-across-a-narrow-gap).

- Offset layers accept `targetLayerThickness`: the stack of `nLayers` is built that
  thick. With a first cell height the growth ratio is found; all layered patches
  share the largest such ratio. See [Offset layers](docs/MESHDICT.md#offset-layers).

- GUI, Setup, Boundary layers: a wall that takes its layers from a pattern entry
  such as `"blade_.*"` is shown as ticked, names the entry, and follows "Number of
  layers". Walls with another number of layers are listed with a button that gives
  all the same number. The layer preview warns when Legacy enhanced or Constraint
  planner is chosen on a passage with periodic sides and no patch roles.

- The gap cell count (`gap_clearance.py --cells`) selects only the faces near the
  gap lines: 0.75 GB instead of 8.7 GB on a 1.3 million cell rotor mesh, same result.

- Set `cutCell/maxWallRepairDistance` in metres to limit how far wall faces
  exposed by cut-cell repair may sit from the source wall. Zero keeps the
  existing behaviour. Large merge searches under this limit share the OpenMP
  team. A case can also require boundary connectivity and tip-clearance
  checks. The Quality tab shows the measurements behind a rejection.
  See [boundary fidelity and acceptance](docs/BOUNDARY_AUDIT.md#limit-wall-displacement-during-cut-cell-repair).

- At a change in octree resolution, cut-cell repair now considers a wall
  cell's parent cube as well as its neighbours before sacrificing the wall
  face. This prevents a fine cell from leaving a cell-sized protrusion when
  a split can repair it.

- Ordinary cut cells now recover sharp edges by default, including before
  Constraint Planner and Legacy Enhanced layers. Set `recoverSharpEdges false;`
  in `cutCell` to reproduce the previous behaviour. Offset layers retain their
  own cutting method.

- Use the process's CPU allocation for the GUI thread selector and the
  single-node scaling runner, including allocations larger than 64 cores.

- Add opt-in cut-cell refinement for a named closed wall. It can recover missing
  bodies and pinched vertices, checks the rebuilt wall against the input in
  both directions, and preserves the polygons of unrelated boundaries.
  See the [qualification notes](docs/MESHER_QUALIFICATION.md#automatic-recovery-for-a-named-closed-wall).

- Keep the thin-cut edge origin valid when adding the first intersection grows the
  point array. A cut mesh that loses every face of a declared wall now names the
  missing input wall and refuses the run, or retains a previous complete pass.
  Intentional omissions can be listed in `cutCell/optionalWallPatches`.

- Recover excessive skewness on eligible snapped meshes through interior changes while
  preserving the ordered boundary polygons. Face and point selections must survive
  remapping. The reader supports polyhedral cells with more than 255 faces.
- Restore the best relaxed layer-untangling state only after a repeatable quality
  comparison when the stored and recomputed counts differ. Untyped imported STL
  and OBJ regions start as generic patches. Native boundary types are retained.
- Reuse the boundary-point map while evaluating folded layer columns. This removes
  repeated whole-boundary scans during a read-only stage.
- Compare source and written whole-boundary component counts in the fidelity audit.
  The optional component-count check detects extra disconnected shells in a completed
  mesh. See [the boundary audit guide](docs/BOUNDARY_AUDIT.md#detached-boundary-components).
- Clear previous quality reports on a rerun, record failed check processes, and show
  total meshing time including final repair. Reused validation-archive scratch
  folders preserve previous files and an archive must contain a result to pass.

### Platform

- Builds against OpenFOAM Foundation 13 and 14 from one source tree (`OPENFOAM_VERSION=14
  ./build.sh`); each build records the OpenFOAM it was made with and the run scripts use that one.
- Nothing is built into the OpenFOAM installation or the OpenFOAM user directory; builds, cases
  and add-on libraries live in the repository folder.
- Threaded stages and coloured repair batches for large meshes (meshes are not bit-identical
  across thread counts: the regression meshes are made single-threaded).

### Mesher

- Restore explicit symmetry planes from the input surface before evaluating mesh quality, including
  intersecting and renamed patches. The opening fidelity tool measures planar inlet and outlet
  outlines, area and displacement against the input.
- Rotational periodic setup verifies coverage on each face on both sides before installing the
  OpenFOAM couple. A designed residual wall requires an explicit partial-coverage request.

- Quality loop, on by default: the mesh is measured with checkMesh's formulas, repaired locally
  (skewness smoothing, face splits at sharp edges, face-tet repair, folded-column splits) and
  refined where faces stay above the skewness target; the best pass is kept, a pass that repeats
  the same mesh ends the loop.
- Gap fill: a set number of cells across a narrow gap between two patches.
- Layers of Legacy enhanced and Constraint planner from more than one row of wall cells
  (`boundaryLayers/layerCellRows`, 1 by default): the finished layer sheet is made thicker before
  it is split, up to half of that many rows, with every touched cell checked. *experimental*
- The layer split of those two methods leaves a layer cell whole where a cell cut from it would be
  turned inside out, and is made again, in place of failing or leaving the layers unsplit.
- Layer requests that cannot be met (far too many layers, a growth ratio of 3, a stack larger than
  the domain, layers on every patch with cut cells) are cut back before meshing, with a message
  that says what was asked and what is made; `tests/whatif` measures that they cost about the time
  of a sensible request.
- Cut cells (`cutCell { enabled true; }`): the cells crossed by the surface are clipped instead of
  snapped, with a repair stage that removes the faces checkMesh would reject; tiny cut cells are
  merged; wall parts thinner than a cell are refined by themselves; flat boundaries can be cut
  exactly by their own plane (on by default); optional cutting against the triangles for thin
  parts and sharp edges (`cutThinParts`, `recoverSharpEdges`, off by default); small faces on a
  sliding interface can be united (`uniteSmallFacesOn`).
- Flat boundaries stay flat with cut cells and offset layers: the grid is shifted off flat
  boundaries, edges between patches and corners where three surfaces meet are recovered.
- Cell size per patch, with a minimum for automatic refinement.
- The mesher warns, in its log and in the GUI's run panel, about parts missing from the mesh,
  regions removed, layer faces without a column and cells too coarse for the layers.
- The 2D mesher (`cartesian2DMesh`) is a choice in the GUI (*experimental*); it continues layers
  onto a patch in the same plane.
- No diagnostic files are written into the case folder; per-item diagnostics only with
  `verboseLog true`. Research switches that no case used were removed with their code.

### Boundary layers

- Methods: `legacyEnhanced`, `constraintPlanner` (layers end properly where walls meet and at
  periodic planes, with `patchRoles` naming blade, hub, shroud, periodic and inlet/outlet patches),
  `offsetLayers` (layers of the asked first cell, ratio and number between the cut and the wall)
  and `legacy` (the layer code of the original cfMesh, unchanged).
- Optional `boundaryLayers.localLayerRepair` preserves eligible columns when the ordinary
  3D sheet split fails. Whole cells and split neighbours share conforming side faces.
  The run summary identifies the selection kept on the written mesh.
- Layer refinement that rolls back instead of aborting; a layer preview before the run and a
  layer report (share of wall with layers, first cell, ratio, jump to the cell above) after it.
- Offset layers: gap-limited columns, fans round sharp edges along the grid, layers thinned
  towards sharp convex edges, the wall follows sharp concave corners.

### GUI

- A local web app (localhost only, no requests to outside sites) with a 3D view: open or create
  cases from a geometry file, browse folders of cases, a settings editor generated from the
  settings schema with help for every setting, refinement shapes edited in 3D, runs with a live
  log, a Stop button and an out-of-memory stop, failed-check inspection.
- Pre-processor tab: name faces and patches by picking, rename and merge patches, units, far
  field, repair, plane cut, bodies (split, copies along a line or round an axis, unite, subtract,
  intersect), another geometry file.
- Solver and Results tabs (below); meshing part by part (Parts...).
- Browser self-tests of the tabs (`tests/gui/run_selftest.py`).

### Solver setup and runs

- An OpenFOAM case from the mesh in physical units: flow types incompressible, compressible,
  with energy, supersonic (density-based) and two fluids with a free surface; turbulence models;
  a boundary type per patch; numerics chosen from the mesh quality (non-orthogonal correctors,
  gradient scheme and limiter); monitors of forces, pressures, temperatures and mass flow.
- Runs with live residuals, forces and mass balance, serial or parallel; a steady run ends when
  its monitored values are steady; optional larger pseudo-time step after the start.
- Rotating frame (with the energy term OpenFOAM's frame leaves out and a wall that stands still
  in the frame); sliding mesh from two meshed cases (constant speed, rocking to and fro, or turned
  by the flow); conjugate heat transfer with a solid wall built face to face on the fluid's walls.
- Motion: prescribed motion of a body given by its walls, any distance, with meshes made anew
  along the way; a rigid body moved by the flow with up to six degrees of freedom, mass properties
  from the shape and a density, global or body-fixed axes, springs and dampers, and a new mesh made
  by itself before the stretched mesh gives out.
- *Experimental:* two fluids with a free surface (VOF) on OpenFOAM's incompressibleVoF, with fill
  level and placed regions of either fluid, contact angle, the volume of fluid 1 and the
  interface Courant number in the run monitor, and the free surface in the Results tab.
- Results: coloured surfaces, plane cuts, iso-surfaces (Q and lambda-2 vortices), streamlines,
  vector arrows, line plots, surface reports, saved times played through and recorded as a video.

### Solver add-ons (compiled OpenFOAM libraries, `tools/solver/openfoam`)

- `rotatingFrameWork` and `MRFstationaryWall` for the pressure-based solver in a rotating frame.
- `shockFluidMRF`: OpenFOAM's density-based solver with a rotating frame, a total-conditions inlet
  and a two-stage time step.
- *Experimental:* `densityFluid`, a density-based solver with upwind face fluxes (AUSM+-up, HLLC,
  Roe with an entropy fix and a cure for the carbuncle) beside the central one, and implicit steps
  with a smooth (Venkatakrishnan) reconstruction and an automatic Courant number between a lowest
  and a highest value.
- Corrected rigid-body movers for OpenFOAM 14 and 13 (`placedSixDoFRigidBodyMotion`), a
  rigid-body solver whose free directions turn with the body (`bodyFixedNewmark`) and the mesh
  velocity on the walls of a body with a prescribed motion (`prescribedBodyVelocity`).

### Assistant

- An optional chat in the GUI that works through the same tools as the GUI (also an MCP server
  for Claude Code or Codex): read-only by default; with write access, after you agree, it makes
  cases, applies pre-processor operations, changes and writes solver setups and starts or stops
  runs. Nothing about it is saved.

### Tools

- Mesh export for Fluent, STAR-CCM+ / pro-STAR, VTK, EnSight and SU2, with an SU2 checker.
- Reports on a finished mesh: layer coverage by wall area, surface fidelity, planarity of flat
  boundaries, checkMesh problems by region, wall stand-off.
- `tip_gap.py`: a tip clearance for a periodic turbomachinery passage.

### Tests and validation

- Regression suite with golden mesh hashes per OpenFOAM version (22 cases, including the eight
  cfMesh tutorials), which also guards each mesh's volume and patch areas.
- Edge-case suite: 28 generated geometries on six mesher paths, judged by checkMesh and by volume
  and wetted area.
- Settings schema check, settings measurements, solver setup matrix, and file-level and solver
  tests for sliding mesh, conjugate heat transfer, motion, parts, the density-based solver and VOF.
- Validation cases with references (`tests/validation/cases`) and a runner; results are published
  separately. The guide lists what passes and what does not.

### Known limitations

See the README's "Known limitations" and the guide. In short: snapped layers cannot be sized for
the flow; a cut-cell rotor without layers under a sliding mesh is not recommended; AUSM+-up with
first-order states has a small jump at sonic points in expansions; VOF is transient only and
leaves out the cases listed in the guide; OpenFOAM 13 and 14 have no overset meshes; Rotor 37 has
not been compared with flow data.
