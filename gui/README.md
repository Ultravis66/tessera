# Mesher GUI

A local web app for the mesher: 3D viewer, settings editor, runs and an AI assistant.
No installation beyond the system packages: Python 3 with numpy, scipy, PyYAML and VTK
(`python3-numpy python3-scipy python3-yaml python3-vtk9`); three.js is bundled (`static/vendor`),
so the app makes no requests to outside sites.

```
gui/run_gui.sh            # then open http://localhost:8765
gui/run_gui.sh --remote   # all interfaces + access token (SSH tunnel / private network only)
```

The server listens on 127.0.0.1 by default. Cases live in the configured case folders.
The default folder is `cases/` in the repository. Use `--work-root` to change it.

## Starting a case

* **Open**: click the case box for the list of cases (newest first), type to filter.
  Pre-processor, Mesher, Simulation and Results are views of the one open case.
* **New**: a case from a geometry file, uploaded from your PC or a file on this machine
  (.stl with solid names as patches, .fms, .ftr, .obj, .vtk). Start from blank settings
  (cell sizes suggested from the geometry's size, patch types guessed from the names) or
  copy the settings of an existing case. The surface must enclose the region to mesh; for
  flow around an object include an outer (farfield) boundary.
* **Browse…**: a folder browser for cases anywhere on this machine. Click through the
  folders; cases are marked with their status and cell count, and a click opens one. A case
  opened this way joins the case list; a folder of cases can be added whole ("Add them all to
  my case list") and taken out again with the x beside its name. No restart is needed.
* The case folders are kept in `~/.config/mesher-gui/case_roots.json`; the file can also be
  edited by hand as a JSON array of folder paths, and a running GUI follows it.
  (When the folders are given with `--work-root`
  or `MESHER_WORK_ROOT`, additions last until the server stops. With `--remote` the folder
  browser is off.)

## Choose the 3D mesh

Choose **Cut cell** or **Snapped** beside **Run mesher**. The first clips cells
at the surface. The second moves the grid boundary onto the surface and is
the default for cases without a choice. This selector is hidden in 2D.

Choose the layer method at the top of **Setup**. Both paths offer **Legacy
enhanced** and **Constraint planner**. **Legacy** requires Snapped. Switching to
Cut cell with it proposes Legacy enhanced. **Offset layers** requires Cut cell.
Switching to Snapped with it proposes Constraint planner. The layer numbers are
preserved. Check the updated plan, and give the planner a target total thickness
if the layers should keep theirs.
Changes follow the normal **Review changes**, **Create new case**, save and
discard controls. No case is rewritten when opened. Setup explains why
the other method is unavailable on the selected path.

## Boundary layers: what you will get

Setup → Boundary layers starts with **What these settings will give**: for every patch
with layers the first layer height, growth ratio, stack thickness and the size of the cell above
the layers, worked out from the wall cell size and the layer method, and updated as you edit
(before saving). It warns where a setting will not do what it seems to ask for. The same
warnings come up when you click **Run mesher** (Cancel / Run anyway) and under **Check settings**.
After a run, Quality shows **Boundary layers made (measured)** and the preview shows the
measured values beside the expected ones. For 3D meshes, the runner uses
`meshLayerWalk` to inspect every positive-area face of each requested patch.
If that reader is unavailable, the Python reader measures up to 4,000 faces per
patch. Each row shows how many faces were measured. **Any layers** estimates
wall area with at least one detected layer. **Full count** uses the requested
number. **Median / asked** counts layers in columns where layers were detected. A changed cell connection can interrupt the opposite-face
walk. Use **Layer heights and growth** to inspect the first height and total
thickness alongside these estimates.

Choose **Preview layer request** in Setup to color the input patches by stack height before a mesh exists.
Click a colored patch for its name, layer count and thickness in metres. The preview follows unsaved edits.
A physical target is a requested wall-normal distance. When a sheet uses a mesh-based depth, the preview
shows the planner's estimate. Tick **Inspect layers after meshing** to open the measurement when a watched
run finishes. The checkbox is remembered by this browser.

After a run, open **Mesher → Quality → Wall inspection**, choose a patch and click **Show map**.

* **Mesh to input surface** colors each boundary face by its largest sampled unsigned distance to
  its corresponding input patch. The samples include vertices and triangle interiors. Turn on the input
  outline to compare creases and open edges. **Locate maximum** centers the view on the worst sample. The signed area difference compares the whole mesh patch
  with its matching input surface. Switch to **Input surface to mesh** to color the original
  geometry and locate an omitted portion of the meshed wall.
* **Stack height vs target** colors traced stacks by their signed percentage error. Green is within
  ±10%. The summary gives the minimum confirmed fraction of the *whole patch* within tolerance,
  including unmeasured area in the denominator. The comparison uses the current saved mesh settings.
* **Measured stack height**, **Measured first height** and **Measured layer count** show individual wall
  columns. Grey means a value is unavailable. **Layer measurement status** identifies rolled-back,
  ambiguous and incomplete columns. Click a face for its value and status.

### Mesh acceptance

The thread selector defaults to all logical CPUs allowed by the operating
system. Individual stages can still be serial. Use a smaller value to leave
capacity for other work. **Full checks** requests OpenFOAM's additional
geometry and topology reports. The regular check and the final face-tet
check run even with that box cleared.

In **Quality**, **Local reconstruction** shows the face divisions, joins
and edge collapses. **Layer stack repair** shows the next search on the
retained pass if there were remaining defects. A stack can include several
layers and already subdivided sides. The mesher retains a replacement only
when the local checks improve. **Neighbouring columns** shows how many
groups needed a joint repair, the number of cells involved, the total
number of joined pairs and how many faces were divided. Interior adjustments
count successful attempts at failed faces. A move can help several faces.
When a single cell still has a complete set of layer side panels,
**Collapsed layers** shows the number of columns restored and the resulting
number of layer cells. For example, replacing one cell with eight layers
adds seven internal faces. Existing wall polygons stay in place. The
replacement can change the first height and the number of layers.

See **Written mesh** for the final count of failed faces. Review the measured wall coverage and first height after a
change in topology.

**Local remeshing** reports the partitions tried, cavities rebuilt,
replacement cells and local face failures resolved. When at least
three cells were tried together, a second line shows how many of those
trials involved larger cavities and how many cells were replaced. These
figures are included in the totals above. Both meshing paths try larger
cavities automatically. The outer panels stay fixed. Rejected trials
leave the original cells in place. If a collapsed column was restored
by combining outer rows, the panel reports how many columns kept their
first row this way.

After the final snapped validity repair, **Quality** also reports any
extra interior adjustments. These keep the boundary points fixed.
Always check **Written mesh** before proceeding to a solve.

**Irregular regions** reports the panel repairs on each retained pass that
still had failed face decompositions. It shows which shared panels were
rebuilt, how many cells were joined and how many wall points moved.
**Wider repairs** counts larger connected groups, changed diagonals
and additional vertex adjustments. An edge or triangle removal
means adjacent cells now share the corrected seam. Inspect the final
face and boundary counts before using the mesh for a calculation.

The written mesh can differ from the retained quality pass if a
final validity or skewness repair changes the cells. When the failed
face count changes, Quality shows both counts and identifies the
repair if recorded. The solver decision uses the written mesh.

When the mesher removes redundant points on straight edges, it
reports the number removed and updates all faces sharing each edge.
A reduction can leave other failures. Use the final verdict and the
location list to check what remains.

**Symmetry repair** shows the number of points moved within a flat
symmetry patch to straighten a folded row. If a final layer taper
succeeds, the GUI reports how many sites triggered it. That taper
can reduce coverage at a junction. Check the full-stack area and
first height on each affected patch. Disabling layer fallback also
disables this extra attempt.

On an otherwise usable grid with up to 32 failed faces and fewer than a
million cells, a quality pass can also request finer cells near those
faces. For one failed face on the first pass, snapped meshes and cut
cells with offset layers try a radius of two local cell widths. Quality
shows when the mesher requested this refinement, even if the retry
did not improve the written mesh.

If straight-edge cleanup alone takes a distributed set of more than
32 failures below the limit, the extra refinement is reserved
for eight or fewer remaining failures. The mesher can also refine
around pinched boundary points where separate surface loops meet.
The configured refinement limits and repair budget
still apply.

**Surface reconstruction** counts input edges subdivided at existing
vertices. **Curved walls** counts projected layouts tested against
nearby cells. **First layer** and **Neighbouring layer columns** report
row adjustments and paired stack replacements. **Hybrid transitions**
counts the new pyramids and tetrahedra. These lines appear when the
corresponding work was attempted. A rejected proposal leaves that
part of the mesh unchanged. Check **Written mesh** for the final verdict
and inspect the retained layers on the walls that matter for your flow.

A warning about **local layer resolution** means some tracked boundary
faces gained more than 20% in first-cell distance. The repair can trade
a local layer for a better cell while keeping the wall. Check the achieved
first height and area coverage on each important patch. A warning from
this step describes the repair. The final verdict uses the mesh read
back from disk.

* **PASS** enables the simulation shortcut for a managed mesh. If faces of the
  written mesh fail the tetrahedron decomposition, the PASS says how many. The
  flow solvers do not use that decomposition. Particle tracking and values
  sampled near those faces do, so clear them for such a case
  (`meshQuality/faceTetPasses`). Select **tesseraFaceTets** to show the
  faces. The case's `faceTetFailures.csv` lists final face IDs, cell IDs,
  centres, areas and the two kinds of decomposition failures. The same face
  can have both. Other extended
  findings such as concavity remain diagnostic. Inspect them for the intended flow.
* **REVIEW** retains the mesh for inspection. Under **Quality**, read the
  summary of affected cells and patches. A missed or stale check also
  requires review.
  `REVIEW(sealed-gaps)` means the mesher closed a gap that flow would go
  through, because the cells there are too large for it. **Sealed gaps** lists
  the places; click a row to see one. Use finer cells on those walls, or set
  `narrowGaps/seal` to true if the gap may stay closed, and run again.
  `REVIEW(shape)` means the mesh does not follow the geometry somewhere: a
  gap is closed, a thin part has lost its edge, or a part is left out.
  **Not the shape of the geometry** lists the places, the worst first, with
  their patches and how far off the wall is in cells; click a row to see one.
  Use finer cells on those patches and run again: 4 to 5 cells across a gap,
  and cells no larger than the thickness of a thin part.
* **FAIL** identifies a failed basic check, skewness at or above the limit,
  missing or damaged wall, or failed boundary acceptance policy.

Where two disconnected fluid sectors touch along an edge, the mesher can
separate their points and open a small physical gap. Quality reports how many
edges it separated. Review thin tips and intentional contacts against the
input geometry, especially when the layer count changes.

The written boundary is checked as a whole. Each edge must have two faces
running in opposite directions, even if those faces belong to different
patches. Under **Quality**, **View first edge** locates the first exception.
The file `boundaryEdgeFailures.csv` lists the midpoints, incident face counts,
orientation balance and endpoint IDs. This also flags intentional baffles
for review. An open patch is normal if another patch closes its edges.

**Pinched boundary points** counts vertices with more than one ring of
boundary faces. Two walls can meet at a point even when all edges pass.
**View first point** centres the camera there. The open crosshair stays
the same size on screen as you zoom. The file `boundaryPointFailures.csv`
gives the point ID, coordinates in metres and ring count for every pinch.
Endpoints of defective edges are already covered by the edge check.
Such a point gives `REVIEW(boundary-points)`. Older managed results without this check
need a fresh mesh run before simulation.

**Faces squashed to a line** counts faces narrower than a millionth of
their length. `checkMesh` accepts any area above zero, so it does not
report them. No flow or force passes through such a face, but its
direction is rounding error. This is a warning: the verdict stays as it is.
**View first face** centres the camera there, and `squashedFaces.csv` lists
the patch, centre, area and length of each.

The **Wall fidelity** warning summarises the tighter measurements made
during the retained pass. It counts boundary faces with points more than
5% of a face size off the input and faces that reach across patch junctions.
A zero hard damage count can coexist with either warning. For a separate
comparison of the written patches against the input surface, run the
[boundary audit](../docs/BOUNDARY_AUDIT.md).

A mesh that did not pass, or whose checks are missing or out of date, can still
be run. The Run dialog says what is wrong first and offers **Run anyway**, before
a fresh start clears old results. The PASS belongs to the contents of the mesh:
it still holds after **Write files** gives a patch the type its role needs, in a
copy of the case, and for the fluid after **Add solid**. If the points, faces,
cells or patch ranges change, it does not. When
opening a case verified with a previous release, run the checks on a new
test case before replacing a mesh you want to keep. Imported meshes without
Tessera run files retain their existing workflow. Mesh acceptance does not
guarantee a converged solution.

The mesh checks run after meshing. They include checkMesh, the final
face-tet check, the layer report and any requested extended checks. On large
meshes this can take as long as meshing. As soon as
the mesher has written the mesh the view shows it and the status reads "mesh written · checking
it…"; pass or fail and the quality numbers follow when the checks end. Quality also lists what
the mesher itself warned about ("The mesher warns").

### Boundary-layer settings

* In a 3D Cartesian case using **Constraint Planner** or **Legacy Enhanced**, enter a **total
  layer thickness** in metres for at least two layers. A patch override of zero opts that wall out.
  Geometric clearance and cell quality can limit the achieved height, particularly at tips and
  shared edges. Check measured coverage and the regular and extended quality results after the run.
  See the [qualification and measured limits](../docs/BOUNDARY_LAYER_HEIGHT_STUDY.md).
* Without a physical target these sheet-based methods generally divide the existing wall-adjacent
  cell sheet. First-layer thickness limits and the growth ratio determine how it is subdivided.
* nLayers at the top applies to every patch, inlets and outlets too. Set layers per patch.
* A case with offset layers opens with Cut cell selected when the dictionary
  omits the cut-cell switch, and with Snapped when it says `no`. The mesher makes the second kind
  with the Constraint planner, so Setup says so and does not offer it. Switching to a sheet method
  keeps the selected mesh path until you explicitly change it.

## Automatic face repair

Both 3D mesh paths share local topology reconstruction under the mesh quality
loop. The **Quality** tab shows the numbers of divided faces, cell joins and
collapsed edges on the retained pass when the search ran. A join can reduce
the number of layers locally. Inspect the measured first height and coverage.
The final verdict uses the native decomposition test on the written mesh.

When **Layer and surface repair** appears, the mesher has checked
remaining faces after cavity repair. A centre target is a possible
location for a cell centre. The mesher moves interior vertices and
recomputes the real centre before accepting a fit. The same vertex can
count in several accepted fits. A wall with no target can sometimes
be subdivided on its original patch. The display counts accepted
wall subdivisions separately. Zero accepted changes means the search
did not find a safe change within its limits.

**Joint wall and volume repair** appears when a remaining face
qualifies for a combined trial. The mesher can split a wall, an
internal divider or both while moving nearby interior points. Only
**Wall splits with interior movement** counts trials that changed both
the wall subdivision and interior coordinates. One accepted trial may
split two faces, move many points or resolve several failures. Use the
final written face count to judge whether the case passes.

A **Wall position** warning means that, on a still-failing face during
repair, the nearest input surface projects inward by more than the
owner cell volume divided by the face area. This value estimates the
local cell depth. Inspect the wall and the first few cells together.
The test covers a subset of failed faces and can miss a narrow feature.
See the [VP1304 cross-section](../docs/VP1304_WALL_DEPTH.html) for an
example that independently traces the input surface through the mesh.

The log also reports **Cut layer clearance** or **Prism layer clearance**
when it detects suspect columns or wall children during construction.
The counts can repeat across attempts. Use the written-mesh verdict
and boundary report to judge the result.

## Running the mesher

**Run mesher** (top bar) starts the run under a watchdog; the log opens at the bottom of the
view and follows it (the **Log** button in the view's toolbar shows or hides it). While the
run is going:

* **Stop mesher** appears beside Run mesher and stops the run at once.
* The memory the mesher holds is shown beside it, in red above three quarters of the
  machine's memory. The watchdog stops the run by itself when the machine has run out
  (status `MEMORY:`), instead of letting it take the machine down.
* The log's status line says when the mesher has printed nothing for a while; the octree
  refinement prints one line per step with the number of boxes, so a refinement that is
  growing out of hand is visible.

Settings, Patches has a table with every surface patch: target size, minimum size (for
automatic refinement) and the distance the target is kept, and under each name the size the
mesher will really use and the wall cells that gives.

Before a run starts, the wall cells the sizes ask for are estimated per patch (area over
cell size squared). Above 20 million the GUI asks first and names the patches that cause
it. `boundaryCellSize` applies to every boundary, a far field included: to refine only the
body, give its patches a cell size under Settings, Refinement.

## Pre-processor

**Opening a geometry.** Type or paste the path of a file and press Open, or press Browse to pick it from
the folders of the machine that runs the GUI. A Windows-style path of a file inside WSL
(the share path that starts with two backslashes and `wsl.localhost`) or on a Windows drive (`C:\\...`) is understood as well. "A file from
this PC" sends a file through the browser. Once a geometry is open, "Add a part" adds another file's
surface to it.

**CAD files (STEP, IGES, BREP).** These hold exact faces, which are turned into triangles when the file is
opened: every CAD face becomes a patch of its own, so the parts and sharp edges of the model keep their
boundaries. "CAD detail" sets how fine the triangles are (edges round a full circle; longest edge in
percent of the model). A model with very thin rounded edges, such as a propeller blade, is triangulated
by its distance from the exact faces instead, and the longest edge has no effect there. This needs the optional Gmsh package (`pip install gmsh`); without it the page
says so, and every other format opens as before. From a terminal:
`tools/preprocess/cad.py part.step part.stl`.

The **Pre-processor** tab prepares a
triangulated surface before meshing; it holds one working surface in the server's memory
and writes nothing until you export.

| Section | What it does |
|---|---|
| Geometry | open a file on this machine, upload one, or take the surface of the case open in the Mesher (.stl with solids as patches, .fms, .obj, .vtk); shows size and whether the surface is closed. *Add ... to this geometry* brings in another file as a further part: its patches are added (with a name prefix if you give one); parts that overlap are meshed as their union. *Or start from a NACA airfoil...*: a 4-digit section (code, chord, span between two z planes, angle nose-up about a pivot at a fraction of the chord, points round the outline, sharp or blunt trailing edge), patches `upper`, `lower` (`base` when blunt) and `tip` for the end caps; it starts a new geometry when none is open, and suggests a disk far field |
| Units and position | scale (mm or inches to metres), move, rotate, mirror |
| Patches | tick patches to rename, merge, split at sharp edges, flip or delete them; set each patch's type; with **Pick** on, click a face in the view and its smooth region moves to the patch named in Name |
| Chamfer, blend and heal | Chamfer by equal setbacks, round an edge by radius, or remove a feature and fill its planar rim, or join the two rims it leaves by a band. Close a thin gap, or fill a narrow corner between two walls. Select the face patches in **Patches**. |
| Far field / enclosure | add a box, sphere, cylinder or **disk** around the body, sized in body lengths; a box can be six patches. The disk is a wing section's far field: a flat cylinder along z (suggested: a slab a tenth of the chord thick about z = 0, centred on the body; type the moment point as its centre for a study with the geometry turned), its round side `farfield` and its flat ends `side1`/`side2` set to symmetryPlane; the wing, longer than the slab, is cut off at the ends, so its `tip` caps vanish. With type *wall* the shape is a solid body or a duct instead of a flow boundary |
| Bodies | on the ticked patches: split into separate bodies (pieces that share no point); copies along a line or round an axis (a blade into a rotor, a fin into a row), in the same patch or each in its own; unite, subtract or intersect two closed bodies. The result of a combination is checked (closed surface, volume against the parts) and refused if it fails, which is what happens when faces of the two bodies lie in the same plane: move one a little. Bodies that merely overlap need no uniting, the mesher meshes them as one |
| Repair | weld points, fill holes |
| Cut by a plane | keep one side and close the cut with a patch (a symmetry half) |
| History | every step, with undo |
| Export | write an .fms (patches with their types, sharp edges kept) or .stl, or create a case from it and open it in the Mesher |

### Editing a feature

For a **Chamfer** or a **Round blend**, select two planar patches sharing one straight, convex
edge. **Split at edges** or face picking can separate the faces of a single-patch STL first.
Enter the setback along each face or the circular radius in the imported geometry's units.
The blend uses 2–32 segments across the arc. Each new feature gets a named wall patch.
Other bodies, including an enclosure, keep their geometry. An edit that would cut through or detach an internal cavity is refused.

For **Remove and heal**, select the patches of one connected feature, such as the top and
sides of a boss. A rim in one plane is closed by one flat face. A feature that leaves two rims
out of one plane is closed by a band of faces between them: select the two side walls of a gap
in a shaft and the thin part between them and the shaft becomes solid; a groove round a body is
filled the same way. (To take the thin part away and keep the gap, use **Delete (leave open)**
on it and then **Fill holes**.) Enter an existing patch to extend it, enter a new
name for a wall, or leave the name blank to extend the neighbour sharing the greatest rim
length. The tool checks manifold edges, winding and the replacement face before accepting
the edit. The separate **Delete (leave open)** command deliberately opens the surface.

**Measuring.** Measure in the toolbar of the view is a ruler: click two points on the surface and the box at
the bottom left gives the distance, its parts along x, y and z, and the two points (Esc ends it). Right-click a
patch and choose Measure for the size of the box round the ticked patches; on empty space, of everything shown.
Lengths are in the model's own units. "Units, scale, move, rotate" shows the size of the whole geometry, converts
between mm, cm, m, in and ft (once per press of Convert) and scales by a typed factor.

For **Close gap**, tick the faces of a thin slit that belong to the overhanging part: its underside (the face
that looks at the surface below across the slit) and the wall at the back of the slit. They are removed, the
walls that ended at them are carried on to the surface below by the shortest way, that surface is cut along the
line where they arrive, and the piece of it that is now inside the solid is taken out. The surface below keeps its
shape exactly. Several slits can be ticked and closed in one step (each connected group of ticked faces is one
slit). The surface below is told by its patch, so it must be a patch of its own, apart from the walls that are
carried on: merge the body's faces after closing the gaps, or keep the hub and the blades as separate patches.
"Gap up to" is the largest distance to bridge; left empty it is three times the height found. The new walls join
the patches of the walls they continue unless a result patch is named. Example: the ten 0.3 mm slits under the
blade feet of the PPTC VP1304 propeller (two per blade: tick the two undersides and the two rounded strips behind
them on every blade) close in one step.

For **Fill corner**, tick the walls on both sides of a corner that is too narrow for cells and layers, such as the
front of a blade that leans over its hub. Curved walls are fine, and several corners can be done in one step (all
blades and the hub). A ball of the radius given is rolled along the corner; what it cannot reach becomes solid. The
new face is a smooth rounding that runs out into both walls. "Narrower than" keeps it to the stretches where the
walls stand closer to each other than this angle (80 degrees unless changed); past their ends the filling fades out
over a few radii. Take a radius larger than the thickness of the boundary layers. With no result patch named, each
side of the rounding keeps the patch of its wall, so patch settings such as the layers go on over it. The edit is
refused, and nothing changes, if a face that is not ticked stands where the filling would go. Example: the five
blade fronts of the PPTC VP1304 propeller at 1 mm (tick the five blades and the middle part of the hub) take half a
minute.

All of these operate on the triangulated working surface, including when the source is STEP.
**History → Undo last** restores the last accepted edit. Export **FMS** to keep patch names
and OpenFOAM types. The Python interface is in `tools/preprocess/surface.py`.

#### Mesh checks on edited features

On a 2-unit box with 0.0625-unit cut cells, Foundation 13 and 14 produced identical mesh
payloads. Regular `checkMesh` passed in all six runs. The exported FMS and the volume
mesh can differ in the area assigned to an individual patch.

| Edited patch | FMS area | Mesh area | Mesh faces | Extended checks |
|---|---:|---:|---:|---|
| 0.2 setback chamfer | 0.56569 | 0.56569 | 223 | 65 concave cells, one face-tet flag |
| 0.2 radius, six-segment blend | 0.62653 | 0.68794 | 267 | 63 concave cells |
| Flat cap after boss removal | 0.49000 | 0.47266 | 121 | 62 concave cells |

The unedited box also had 62 concave cells. With the blend cell size halved to 0.03125
on Foundation 13, its patch-area error fell from +9.80% to +1.82%. For a small wall used in a
force or heat-transfer integral, compare its meshed area against the surface area in **Patches**.

The geometry regressions run with `python3 tests/preprocess/test_surface.py`. The browser
regression is `tests/gui/run_selftest.py solid_features` with the usual GUI test case folder.

## Simulation

The **Simulation** tab sets up and runs an OpenFOAM Foundation 13 or 14 simulation on the open case's
mesh. Everything is entered in SI units and physical quantities; the conversion to what the
solver wants is done for you (an incompressible solver works with pressure divided by
density: you still enter and read Pa).

* **Physics**: incompressible (`incompressibleFluid`) or compressible gas (`fluid`); steady,
  steady by pseudo-time marching (a local time step per cell: slower per iteration, survives
  hard starts) or transient; laminar, six RANS models, DES and LES.
* **Fluid**: air, water or your own properties; Sutherland viscosity for a gas; with energy, a
  perfect gas or a liquid of constant density. *Conjugate heat transfer: add a solid wall...* makes a new
  case with a solid behind chosen walls (conjugate heat transfer): built on the fluid's wall
  faces, so the meshes meet face to face, with boundary layers on the fluid side only. The new
  case has a **Solid** section: material, starting temperature, the heat condition of the
  solid's outer surfaces.
* **Rotation**: a rotating frame for the whole domain or a cell zone (steady, frozen rotor),
  or a sliding mesh: the cells of a zone turn and exchange flow with the rest through a sliding
  interface (transient, incompressible), at a constant speed, rocking to and fro, or turning
  freely as the flow drives it (moment of inertia, starting speed, load). Blades and hub are then walls that turn with the
  frame or the region. A sliding-mesh case is made of two meshed cases with the button
  *Sliding mesh from two cases...* in this section, or with `tools/solver/sliding.py` (see
  docs/GUIDE.md, "Sliding mesh"); its *Set up as* makes the joined case either a transient
  sliding mesh or a steady rotating frame in the zone `rotating` (MRF on the same two meshes). On such a
  joined case Numerics' *Gradient scheme* Automatic is Gauss linear (least squares crashes in `leastSquaresVectors`
  there), and a failed run's status line names the cause and remedy of the crashes it recognises. Switching on a rotating frame over the whole mesh sets every
  wall whose motion was never chosen to turn with the frame; set the casing back to stationary.
* **Rotational periodicity of a sector** (a rotor passage): give both sides the type *Periodic (rotational)* (choosing one pairs the other; names like `periodic_1` / `periodic_2` are
  suggested), then press *Rotational periodicity of a sector...* in the Rotation section (or *Join the
  periodic sides...* under the patch). The dialog measures on the mesh which side turned by how
  much about the rotation axis lands on the other, with the areas and radii of both sides;
  **Join** makes the rotational non-conformal couple (`periodic_on_<side>` and
  `nonConformalError_on_<side>` patches, set by the mesh) and reports the coverage (each side
  must be covered on average to 99.9 %; what is left stays on the side as a wall). Until then
  the form shows a red error and the files are not written; a sliding interface joined to
  nothing is refused the same way.
* **Boundaries**: one type per patch - wall (stationary, sliding, rotating, slip, with the
  frame), velocity inlet, mass-flow inlet, total-pressure inlet, pressure outlet, far field,
  symmetry. Click patches in the view (Ctrl adds), right-click to set the type of all the
  selected ones; with several walls selected, *Wall motion* sets their motion at once. Patches are coloured by type; a patch without a type is magenta and blocks
  the run. Turbulence at inlets is given as intensity and length scale; wall functions are
  chosen from the model. With a transition model, *Sustain ambient turbulence* (Physics) keeps the inlet's turbulence
  up to the body. A wall whose near-wall treatment does not suit its first cell gets a
  warning. The warning gives the y+ of the first cell centre, estimated from the mesh and
  flat-plate friction at the speed past the wall (the tip speed at 0.7 of the radius is added
  for a wall that turns). Below 15 it suggests "Resolved"; above 5 with "Resolved" it suggests
  wall functions. If a type needs another mesh patch type (an inlet meshed as `wall`),
  writing the files changes it in `constant/polyMesh/boundary`.
* **Initial conditions**, with an optional potential-flow start. Values you have not typed follow the
  inflow: the inlet's velocity (a normal speed along the inlet's inward normal), intensity and
  temperature, and the outlet's pressure. **Initialise from the result of** (shown when a case beside
  this one has a saved result on a mesh with the same number of cells) puts that result's
  internal fields into `0/` at a fresh start and keeps this setup's boundary conditions. A typical
  use is a sliding-mesh run of a propeller starting from its rotating-frame result. **Copy this
  case...** makes such a case beside this one: the same mesh, setup and starting files, without
  results, and already set to start from this one.
* **Numerics**: Robust / Balanced / Accurate; non-orthogonal correction is chosen from the
  mesh's checkMesh log; relaxation and the convergence target for steady runs.
* **Run control**: iterations or end time, time step (fixed or by Courant number), how often
  to save, processor cores (more than one runs in parallel and joins the results). For a
  steady run, **Staged start**: a list of stages (*Add a stage*, *Remove*), each with a rotor
  speed in % of the Rotation section's, a value of the one *Staged boundary value*
  (empty: as before), its iterations and *End stage when steady*. **Sweep a boundary value**: that
  value set to each of a list in turn (the back pressures of a speed line), at most so many
  iterations per point, ending a point when steady. **Run solver** goes through them all, each
  from the result of the one before; the setup keeps its own values. The Monitor shows the
  stage running and a table of the finished ones; each is recorded in `.solver/stages.json`
  (speed, rpm, value, iterations, result time, settled, mass flow, and the output of
  `tools/post/turbo.py performance` where that script is there). Set *Number of saved results to keep* to 0 to keep each point's result. The sweep runs at the rotor speed of the last stage
  (shown as *Rotor speed of the sweep*; a warning when that is not 100 %). With a far field given
  by speed and angle, its **angle of attack** (and its speed) can be the swept value: a polar on
  one mesh; the velocity and, with *Align drag and lift with the free stream*, the drag and lift
  directions turn with each point, and each row records `aero` (angle, Cl, Cd with its pressure
  and friction parts, Cm, wall y+ statistics; `tools/post/aero.py`). *Saved results*: every
  point, the last point only (earlier results deleted as each point finishes; their numbers stay
  in the rows), or automatic (last only for an angle sweep). **Save Cp and y+ plots for every point** saves Cp and y+ along the chord (PNG and CSV, `pictures/point<n>_<value>_cp_yplus.*`)
  before the point's result can be deleted; the file names are in the row (`pictures`).
  **Stop when the monitored values are steady** with force coefficients (reference values set):
  each coefficient is judged by itself, steady when it changes by less than *Steady-state tolerance* % of
  its own value over the window **or** by less than an absolute change (*or lift and moment
  coefficients within*, default 1e-4; *or drag coefficient within*, default 1e-5), so a lift near
  zero (a symmetric section at 0 degrees) no longer keeps a point from ending. With forces
  monitored and this test on, the solver's own residual stop is left out: residuals do not end a
  point while the forces still move.
  **Stop and save** asks the solver to write and stop and asks again (20, 45 and 90 s later)
  until it has; a press between two stages of a sweep ends the sweep there. **Abort** asks in the
  page (no browser dialog) and leaves `.solver/STATUS` at STOPPED.
  **Polar with rotated geometry** (*Study...*, with a far field): for each angle of a list the
  surface is turned nose-up about the moment point, meshed with the case's mesher settings in
  `study/a<angle>`, solved with this setup with the stream along x on *Solver cores*, and recorded
  in `.solver/study.json`. A mesh that fails checkMesh is not solved (its row says so). Each angle
  starts from the last settled angle's result mapped onto its mesh (each cell from the nearest cell, the result turned with the section; the first angle,
  or with *Start each angle from: potential flow*, from potential flow). A row is settled when the
  steady test ended it with finite coefficients and a positive friction drag; the table shows the
  change of Cl and Cd over the last 500 iterations, the largest y+ (with the number of faces at 5
  or more), how it was started and, in orange, "thin layers: N columns" where the mesher left
  wall columns with fewer than 10 layers (its layer placement audit; a result there is no
  validation even when it settles). Only the newest settled angle's mesh and result are kept (or
  all, with *keep*): a diverged angle is never the one kept. *Pictures per angle* saves Cp and y+
  along the chord of each angle into `pictures/study_a<angle>_cp_yplus.*`.
  It runs in the background; opening *Study...* again shows the progress and the rows. The far
  field must be round about the moment point (a disk or sphere centred on it).
  A run whose iterations are not a multiple of *Save results every* is warned about (OpenFOAM
  saves only at the interval).
  A rotor that really turns (a sliding mesh, or a body given by its walls) has **Rotation per time step** (degrees) and **Number of revolutions**. The time step (fixed) and the end time follow from these
  and the speed: 2° per step at 401.07 rpm gives 0.00083111 s, and 3 revolutions give 0.4488 s.
  Typing a time step or an end time yourself clears the matching field.
* **Snapshots (recorded views)**: *New snapshot* sets up a view the solver records while it runs.
  It can show walls coloured by a quantity, walls and a plane cut, walls and an iso-surface of Q
  (set to the square of the rotor's angular speed by default), or a plane cut alone. Choose a
  fixed colour range (or both 0 for the range over the run without the extreme 1 %) and a camera:
  fitted at an angle, along the axis, from the side (face-on to the cut), or a named view. It
  records every N time steps, every interval of solution time, or **every so many degrees** of
  the rotor (whole time steps when the turn per step is fixed). *Add this snapshot* keeps it.
  The views recorded are listed above it with their size; make the video in Results, *Pictures
  and video*.
* **Monitors**: force (Fx, Fy, Fz) and moment (Mx, My, Mz) on the chosen walls, in newtons, split
  into pressure and friction; drag, lift and their coefficients are optional. **Add a monitor**
  for more: the force and moment on a part of its own (a fin, a nose tip, the base), a value on
  patches or in a region (average, smallest, largest or integral of pressure, temperature or
  speed; in the fluid or in a solid), or a value at a point. Also the mass flow through every
  open boundary (with the mass balance) and wall y+.
* **Case files**: every file the setup writes can be opened. Saving an edited version makes
  it yours: the setup then leaves that file alone until you give it back. This is the way to
  any OpenFOAM option the form does not have.

The setup is saved in `system/solverSetup.json` at every change. OpenFOAM files are written
only by **Write files** and **Run solver**, after a list of what will change. **Run solver**
on a case with results asks whether to continue from the latest saved time or start fresh
(which deletes the earlier results it lists). The **Monitor** view plots residuals,
continuity error or Courant number, forces and mass flow while the solver runs. A case opened
with existing saved times offers **View results** even when its solve was run outside the GUI.

**The Monitor page.** *All plots* shows every plot on one page, *Single plot* one at full size with a tab for each; a click on the
title of a plot enlarges it, and the choice is kept. *Solver output* shows or hides the log of the solver at the bottom. Drag
its upper edge to resize it, filter it, or choose another log of the run (decomposition, field initialisation, reconstruction).
The Results page has the same button. The mesher log and the solver output are separate, and every page keeps its own open or closed.

**Monitors.** Every monitor is recorded at every step and has a chart of its own in the **Monitor**
view. The forces and moments are recorded as they are; nothing about a coefficient is needed to get them.
A **Force and moment** monitor names its walls and its own moment point, and is recorded beside the total.
A **Surface value** takes the ticked patches together as one surface. A **Volume value** runs over
all cells of the fluid or of one solid of a conjugate heat transfer case: its largest temperature is the
hottest point of the part. A **Point probe** records the cell that holds the point, which must lie
inside the mesh of the chosen region. **Wall y+** plots the average and the largest value on each wall at
every saved result. **History** chooses what the charts show: every sample with the axis fitted to the last
half of the run (the first choice: a start-up many times larger than the settled values is cut off at the
frame), every sample at full scale, the last half, or the last 100 samples. **Export CSV** saves each
monitored history at full length as a CSV file, one file per monitor, and writes the same files into
`monitors/` in the case. A steady run with **Stop when the monitored values are steady** waits for the
added monitors as well. Monitors are part of the case files: add them before the run starts. Q criterion,
Lambda-2, vorticity and wall shear stress are fields, not histories: they are under Results, and in a
recorded view.

**Force coefficients.** Tick **Plot drag and lift coefficients** to see them during the run;
they are worked out from the recorded forces when the plot is drawn, so a reference value can be changed
without a new run. The monitor shows the reference speed, density and projected area used
to divide the force by `0.5 * rho * U² * area`. Set the **Reference speed** under **Initial conditions**
for any flow model. A speed of zero uses the fastest starting velocity, prescribed inlet velocity,
or free stream. Set **Reference density** under **Monitors** to change the coefficient scale.
A density of zero uses the setup density, or the density of Fluid 1 for VOF. This setting only affects
the coefficients. For an airfoil section, use chord times the simulated span in square metres and project
drag along the incident flow. The drag contribution chart uses the pressure and viscous forces in
`postProcessing/forces/*/forces.dat`. If present, a porous contribution is also included.
Total-only records give total force and coefficients. The chart preserves the latest 100 native records
and samples earlier history to keep the plot responsive. When a case restarts from an earlier checkpoint,
its new native monitor records supersede the old continuation. This also applies to the mass
balance and steady stop. Preserve native file modification times when copying a case with overlapping
restart branches so the monitor can identify which run came last. Numerical validation uses the full
accepted force history. Select **History → Last 100 samples**
to inspect the settled part of a run on its own vertical scale. Open **Latest values** below the charts
for the numbers at the last sampled time. Dimensional force stays available if the coefficient
reference is missing or invalid. The monitor explains which setting needs attention.

Run `python3 -B tests/solver/force_monitor.py` for the force-file checks and
`python3 -B tests/solver/monitor_list.py` for the list of monitors. The optional
`force_monitor` browser self-test takes a disposable saved case with pressure and viscous
force histories, changes its reference area to zero, and restores it while checking the charts.

## From one stage to the next

The four tabs work on the one open case. The Pre-processor's *Create case and open it* writes
the geometry, makes the case and opens it in the Mesher. When a mesh has passed its checks,
**Continue to Solver** appears beside *Run mesher*. When a solver run has finished, **Look at
the results** appears at the top of the Simulation tab.

## Results

The **Results** tab draws the saved solution as layers, each coloured by any quantity:

* **Surface** (boundary patches), **Plane cut**, **Iso-surface**, **Streamlines** (from a
  patch or a line), **Vectors** (arrows on a plane); *Vortices (Q)* and *Vortices (lambda-2)*
  add the usual vortex iso-surfaces in one click.
* Quantities: the solver's fields (velocity magnitude and components, pressure in Pa,
  temperature, turbulence fields, y+), derived ones (total pressure, pressure coefficient,
  Mach number, density) and ones OpenFOAM computes on request and writes into the result
  folder (Q, lambda-2, vorticity, wall shear stress).
* One **colour scale** per quantity: Turbo, Jet, Spectral, Viridis, Plasma, Inferno, Magma,
  Cividis, blue-to-red, blue-white-red, black body or grey, each also reversed; smooth or in
  bands; the range follows what is shown or is fixed by hand.
* **Animate**: *Play* steps through the saved times. *Record* saves numbered PNG or JPEG frames
  in `images/<name>/` under the case. Each image shows the field, colour scale and time.
  Choose the image format and label under **Images and video**. Recording keeps the colour
  range from the start of the capture. Set a fixed range first to use another one.
* **Record this view during the run** saves the visible layers and the sampling interval
  in the solver setup. OpenFOAM samples surfaces, plane cuts, iso-surfaces and arrows.
  Temperature can include solid patches and cuts spanning the fluid and solids. Open the
  recorded view in Results and click *Record* to capture new samples while the solver runs.
  The browser stays one sample behind a running solver and includes the final sample
  when the run finishes. Keep Results open while it captures.
* **Make video** stitches the saved images using Python. Run
  `python3 tools/post/stitch.py <case>/images/<name> --fps 10` to do it from the command line.
  GIF and supported WebP output use Pillow. MP4 uses ffmpeg when available.
  `tools/post/scene_frames.py` can render a saved solver recording to numbered images,
  with `--video` to stitch them in the same command.
* **Line plot**: up to three quantities sampled along a straight line between two
  points, as a chart, with the line drawn in the view and the numbers as a CSV file. Points
  outside the mesh leave gaps.
* Click a coloured surface to read the value there. **Surface report** gives area, minimum,
  maximum and area-weighted mean per patch.
* Results of a parallel run that is still going are joined one saved time at a time when
  you select that time.
* **Axial turbomachinery** (a rotor or stator sector; `tools/post/turbo.py`, drawn by the server):
  - *The machine*: rotation axis and speed from the solver setup, the sector angle (periodic
    join or periodic patches), the blade count, and which patches are hub, casing, blades,
    inflow and outflow. They are guessed by role (the solver setup's inflow and outflow, so
    Rotor 37's patch `outlet` is the inflow), name and position; *Correct...* confirms them
    (kept in `system/turboPost.json`).
  - *Performance*: mass flow of the full annulus, mass-averaged total-pressure and
    total-temperature ratios and adiabatic efficiency between two stations (slabs of cells a
    little inside the inflow and outflow patches unless set in `turboPost.json`).
  - *Plots*: **Blade-to-blade** (constant-span surfaces, e.g. `10 50 90` %, unrolled to axial
    position or meridional distance and r theta, repeated over N passages; any quantity,
    relative-frame ones included, or `mesh`; contour lines as a count or `step 0.05`, a fixed
    range, mesh edges), **Meridional** (pitch averages by volume or mass flow), **Profiles**
    (ratios, efficiency and flow angle against span at an axial station, with a reference CSV:
    a span column in % or 0-1 and columns named like `total_pressure_ratio`), **Performance map**
    (the operating points of a staged run in `.solver/stages.json`, with a reference CSV of mass
    flow, pressure ratio and efficiency). *Draw* shows the picture (click it for a larger one);
    *Save PNG* / *Save CSV* download it, *Save to case* writes both to `<case>/pictures/`.
  - *Plots* also: **Blade section** (a plane across the blade at tip, hub or mid span: the
    mesh, or the speed across the blade with arrows), **Tip leakage** (paths of the gas over the
    tip seen from the casing, and their angle from the blade), **Axial planes** (a quantity,
    by default the total-pressure loss, on planes across the axis). Blade-to-blade takes a
    circumferential window, relative-velocity arrows and a blade outline at another span;
    profiles and speed line a reference table of an `.xlsx` workbook (`FILE.xlsx#sheet#heading`),
    legend labels and, for the speed line, the points recomputed at the current stations. Every
    picture: title, note, file name.
  - *3D view*: *Repeat sector* draws the shown layers N times round the axis, or the full annulus.
    Plane cuts and patches can show the turbomachinery quantities (listed as "(turbomachinery)");
    path lines can start in the tip gap; surfaces can be plain grey.
  - The same from a shell: `python3 tools/post/turbo.py {setup,quantities,b2b,meridional,profiles,performance,speedline} CASE ...`
    (`--help` on each); `turbo.py performance CASE --time T --json` prints one JSON object.
* **External aerodynamics** (a body in a far field with monitored walls; `tools/post/aero.py`, drawn by
  the server):
  - *Current result*: Cl, Cd (pressure and friction parts), Cm (nose up positive about the moment
    point), how much Cl and Cd moved over the last fifth of the records, and wall y+ over the
    monitored walls: largest, 95th percentile and mean by area, area share under 1 and under 5,
    all walls and each. *Save into the case* writes them as JSON to `<case>/pictures/`.
  - *Plots*: **Polar** (Cl and Cd against the angle, Cl against Cd, of the points of an angle
    sweep and of a study with the geometry turned, with a reference: Ladson's NACA 0012 data of
    the repository or a file of rows `alpha cl cd`; the table under it gives the differences) or
    **Cp and y+ along the chord** of the time shown (x/c along the section's own chord, upper and
    lower side; Ladson's Cp at the nearest angle within 1 degree). PNG and CSV as in
    Turbomachinery.
  - From a shell: `python3 tools/post/aero.py {point,surface,polar,info} CASE [--time T] [--reference ladson|FILE] [--out F.png] [--csv F.csv]`.
* **Propeller and rotor performance** (a rotating frame or sliding mesh with monitored walls and a velocity inlet;
  `tools/post/propeller.py`, drawn by the server):
  - *Settings*: diameter, density, inflow speed, rpm, axis, axis point, stream direction and
    walls. Each one comes from the setup unless you type it. The diameter is measured from the
    walls unless you give it; the published propeller uses 0.72 m. *Save settings*
    writes `system/propellerPost.json`, and a sweep of the inlet speed then records these
    numbers for every point.
  - *Current result*: J = V/(nD), thrust (the force against the stream), torque (what the shaft
    gives, about the axis), KT, 10KQ, eta0 = J KT/(2 pi KQ), and wall y+. A transient run
    averages over its last revolution and a steady run over the last tenth of its records. A
    run shorter than one revolution says so instead of calling its mean a revolution mean.
  - *Plots*: **Thrust and torque history** (with a running mean over one revolution and the
    averaged part shaded) or the **Open-water curve**: KT, 10KQ and eta0 against J of the
    recorded points, against a reference. The reference is "marine" (the published case at
    J 0.4155, `tests/validation/data/propeller_reference.csv`) or a CSV with columns `J, KT,
    10KQ` (or `KQ`) and `eta`. The table gives the differences.
  - From a shell: `python3 tools/post/propeller.py {point,history,curve,info} CASE [--time T] [--diameter D] [--reference marine|FILE] [--json]`.
* **Video (rendered on the server)**, under *Images and video*: choose a recorded view (a snapshot),
  frames per second, every Nth frame and the size. The server draws the frames with VTK into
  `<case>/pictures/<name>/frame_0001.png` and so on, with the view's camera and a colour range
  fixed for the whole video. It writes `<case>/pictures/<name>.mp4` when ffmpeg is installed,
  otherwise `<case>/pictures/<name>.avi` (Motion-JPEG, written directly), and always
  `<case>/pictures/<name>.gif`. *from the saved results* draws every saved time instead of the
  recorded frames, for a run that recorded nothing or a view set up afterwards. The job runs in
  the background, and its log is `<case>/pictures/<name>.log`. It needs the X display the server
  was started with.

## What is where

| Tab | Contents |
|---|---|
| Geometry | the input surface (`surfaceFile`: .fms, .stl, .obj, .vtk), per region |
| Mesh | boundary patches (visibility, opacity, layer coverage); slices: whole cells cut by a plane ("Cells") or a planar section, coloured by cell type, OpenFOAM skewness, non-orthogonality, face-tet failures or volume; surfaces clipped at the plane |
| Quality | **Bad cells**: every cell above a threshold (skewness, face-tet failures, non-orthogonality) drawn in red on top, with a fly-to list of the worst; run summary: regular checkMesh and final face-tet verdict plus optional extended checks, quality passes (view the worst face), layer coverage per patch by points and, on request, by wall area (share with at least one layer and with all layers, first-cell height), step times, checkMesh problem faces as overlays; run / re-run the mesher (top bar: threads, and the OpenFOAM version when builds for both 13 and 14 exist) |
| Settings | every documented setting from `schema/meshDict.schema.yaml`, grouped, with units and `?` help; the boundary-layer methods as cards; per-patch dictionaries; Check settings; Review changes -> diff -> Create new case (the original is never modified) |
| Experimental | the experimental settings, on their own clearly labelled tab |
| Problems | failed checks (checkMesh problem sets from the extended check, face-tet failures, faces squashed to a line, skewness above 3.5), worst first; click an element to isolate it with 1-3 rings of neighbours (the face red, its cells yellow, cell centres, owner->neighbour line, face normal), exact OpenFOAM numbers in the inspector; pin elements with a note for Claude (saved in `<case>/debug/pins.json`, read with the `debug_pins` MCP tool) or copy a report |
| Runs | all cases with status, filter, compare two runs (settings and metrics) |
| Assistant (right) | chat using the same tools as the MCP server; ⚙ to set up, each time the GUI is started. **No key:** your Claude subscription (through Claude Code) or ChatGPT plan (through Codex CLI), logged in on this machine. **With a key:** Claude API, Gemini API, DeepSeek API, or any OpenAI-compatible endpoint (OpenAI, Azure, other providers by their endpoint address, local models such as Ollama `http://localhost:11434/v1`). It can look at the loaded geometry (sizes, gaps, junctions, computed locally) and point at things in the 3D view, read and (at write access, after you agree) change a case's solver setup, write its files and start, follow and stop the flow run, and prepare geometry with the Pre-processor's operations (results go where the tab's export puts them; it can start a new case from a geometry file). When it changes the solver setup of the open case, the Solve tab reloads |

In **Quality**, **Boundary connectivity on the next run** saves a check for the
open case. Choose **Whole boundary** to catch extra shells. Choose **Whole
boundary and each patch** to require each named patch to keep its component
count as well. The next managed run reports any mismatch beside the regular
mesh checks. Named clearance checks use the same case policy.
See [boundary acceptance](../docs/BOUNDARY_AUDIT.md#require-boundary-checks-on-a-managed-run).

Viewer: left drag rotate, right drag pan, wheel zoom, right click a patch for options
(isolate, hide, transparency, grid lines, centre view, ask the assistant). In the Mesher tab a
click on a part, in the view or on its name in the list, selects it (Ctrl+click for more than one;
a double click on the name shows only that one), and **Fit selected** brings the selected parts to
the size of the view. **Rotation point**, in every tab: click it, then a point on the surface, and
the view turns about that point until the button is clicked again (also in the right-click menu:
*Rotate about this point*). Flow patches
(inlet, outlet, farfield) start see-through when the mesh has walls. Dark theme (black
background, light-blue grid lines) with a light theme toggle; PNG export.

Pictures, in every tab (`static/picture.js`): **Picture** switches the view to a figure style
(lit, smoothly shaded light-grey surfaces with thin dark edges; coloured surfaces keep their
colours). **Views...** draws the view again as a PNG at 1x to 4x or a given width (up to 8192
pixels; lines stay one pixel wide; no axes or panels; the Results tab's colour scale is drawn
in) on a white, dark or the screen's background, and downloads it or saves it into
`<case>/pictures/<name>.png`. It also looks along +-x, +-y or +-z exactly, keeps named camera
views with the case (`<case>/pictures/views.json`, shared by the Mesh and Results tabs), and
repeats a periodic sector round the machine's axis. Mesh slices take a typed position and any
normal (**Other**: `nx, ny, nz`; for a plane through a rotor's axis, a normal across the axis);
in picture style a slice coloured by cell type turns one neutral grey with dark edges. *Flat
colours* draws surfaces coloured by a quantity unlit (exactly the scale's colours); *time on the
picture* (off by default) writes the solution time. In the Results tab each layer may carry its
own colour map (*Its colours*); a saved picture draws one scale per quantity and colour map.
The assistant's `viewer` tool places the Mesh tab's slice too (`action: slice`).

URL parameters (bookmarks): `?case=cfmesh_lean_v1/propeller_8&tab=mesh&slice=y,0.5&mode=crinkle&colour=faces`.

## Code

* `server.py` — HTTP API (patches, slices, surfaces, problem sets via VTK; settings, runs,
  reports via the MCP tool functions in `tools/mesher_mcp/server.py`; chat proxy).
* `static/index.html`, `static/style.css`, `static/app.js` — the client (three.js).
* `solve.py` — the Solver and Results endpoints (`/api/solve/...`, `/api/results/...`) over
  `tools/solver` (setup.py, run.py) and `tools/post/fields.py`. The form the Simulation tab shows
  is described by `setup.form()`; the client only draws it.
* `static/solver.js`, `static/results.js`, `static/chart.js` — the two tabs and the monitor
  charts, loaded separately so a fault in them cannot stop the mesher tabs. `static/turbo.js`
  is the Results tab's Axial turbomachinery group (`/api/results/turbo_setup`, `/api/results/turbo`
  over `tools/post/turbo.py`); `static/picture.js` the picture style, PNG export, views and
  sector repeat of the 3D view (`/api/results/picture`, `/api/results/views`, `/api/results/view`).
  `static/aero.js` is the External aerodynamics group (`/api/results/aero_info`, `/api/results/aero` over
  `tools/post/aero.py`); the study with the geometry turned is `/api/solve/study` over
  `tools/solver/study.py`.
* `tools/mesher_mcp/results_tools.py` — the assistant's `results_*` tools (merged into the MCP
  server's tool table), with `results_aero_point`, `results_aero_surface`, `results_aero_polar`
  and `solver_study_start`, `solver_study_status`, `solver_study_stop`.
* `tests/solver/run_matrix.py` runs every physics and boundary combination for three steps
  with the real solver.
* `tests/gui/run_selftest.py` runs the page itself in a headless Chromium-family browser
  (`GUI_TEST_BROWSER`): the page loads `tests/gui/selftest/<name>.js`, clicks through the
  mesher, solver and results views, and reports failed checks and script errors; a screenshot
  of each is saved. The scripts are served at `/selftest/` only by a server started with
  `MESHER_SELFTEST_DIR` (never in normal use), on a folder with a meshed and solved case.

Quality colours come from `meshQualityFields` (source/executables/meshQualityFields), which
writes OpenFOAM's own per-cell measures (same functions as checkMesh). The GUI runs it once
per mesh in a cache case under `<work root>/.mesher_gui_cache/` whose mesh files are links to
the real ones (about 10 s for 5M cells); the real case is never written to.

## Security and privacy

* Local by default: the server listens on 127.0.0.1 and serves only requests addressed to
  localhost (blocks DNS-rebinding). POSTs must be JSON and, from a browser, same-origin, so other
  web pages open in the same browser cannot drive the app. Pages are not frameable.
* `--token`: require an access token locally too (shared machines); `--remote`: listen on all
  interfaces, token always required; use only behind an SSH tunnel or a private network. The
  token is accepted as `?token=` once, then kept in an HttpOnly, SameSite=Strict cookie.
* Meshes, settings and runs never leave the machine. The only outbound traffic is the
  assistant, and only when it is set up: questions and what it reads (settings, reports, mesh
  and geometry coordinates) go to the provider you choose. For controlled data use a
  provider cleared for it, or no assistant.
* What the assistant can do is enforced by the mesher MCP server, for every provider:
  **read-only (default)**: look at cases, results, settings, geometry, failed cells, solver
  setups and runs and the app's own documentation (app_help), and preview changes (mesh
  settings, pre-processing operations); **write**: also create new cases (from a change, a
  geometry file or a pre-processing result), run the mesher, change and write a case's solver
  setup and start or stop its flow run; **full**: also the abilities below. The solver setup is changed in place (it is a settings
  file you edit all the time); a run uses the cores set in the setup. Never: change Tessera, read or edit
  other files (geometry files it is pointed at are only read), delete, or overwrite an
  existing mesh, geometry file or exported surface. The CLI providers run with their shell, file, image and web tools switched
  off (full access: their web search is on).
* **Full access**, only when you choose it in the settings:
  * *Scripts of its own* run in a locked room (bubblewrap, package `bubblewrap`; without it they are refused, never run
    unlocked): the whole disk is read-only for them except the folder `.assistant/work` of your case folder, folders with keys and
    passwords are hidden, there is no network, and time, memory and number of processes are limited. So Tessera's files, your
    cases and everything else cannot be changed by a script, whatever a model or a web page made it write. A script can *read* the
    ordinary files on this machine (not hidden folders, not Windows drives), and what it prints goes to the provider; text that looks
    like a key is taken out.
  * *Web*: search with Claude and ChatGPT; other models read pages by their address (public pages only, nothing on this
    machine or your network, no cookies). What a page says is treated as information, not as an instruction. An address it
    opens can itself carry a few words out: for controlled data do not use full access.
  * *GitHub*: with the sign-in of the `gh` program on this machine. Each publication shows on the page what goes where, private or
    public, and waits for **Allow**. Only repositories it made itself, never one of Tessera's own, never a forced push, and
    nothing that looks like a key.
  * *Notes* are text files in `.assistant/notes`; the next conversation starts with them. Delete them there.
  * *Long work*: the conversation runs in the GUI's server, so you may close the page and come back; closing the GUI ends it
    (meshes and flow runs go on). **Stop** ends it at once. The tokens used are shown below the chat.
* An assistant's settings take values, not OpenFOAM code, and it cannot start a case that brings code, commands or libraries of
  its own (`#calc`, `coded`, `systemCall`, ...): you can, after a look at it.
* **The key and the conversation are not saved.** The provider, key and conversation live in the
  server's memory only and are gone when the GUI is closed; you set the assistant up again
  each time. Keys are not read from environment variables and are never returned to the
  browser (only the last four characters, as a hint). The CLI providers are run without
  session persistence, so they keep no transcript of the conversation either.

### Checking the GUI after an upgrade

With Chromium and Playwright for Python installed, run
`python3 tests/gui/check_mesh_verdict.py --build build-of14` from the repository
root. Substitute `build` for OpenFOAM 13. It starts a temporary server,
clicks **Run mesher** on fourteen temporary cases and checks **Quality** and
the final geometry log. The blade tests a successful join and the local
spacing warning. The small propeller must say how many failures remain.
The snapped intake port and rotated cut-cell cube check local refinement.
The round rim tests zero-length edge removal. The snapped cube checks
the wider vertex adjustment on thin cells. The snapped S-bend must straighten
a folded symmetry row and weld edges after exact projection. The
needle and blade across a side plane test the final junction taper
and its coverage warning.
The acute notch tests the separation of a shared edge and a joint column
repair. The box and bunny test face subdivision and interior adjustment.
The snapped ASMO case must recover to zero failures. Editing the clean
snapped sphere mesh must invalidate its earlier PASS.
Run `python3 tests/gui/check_mesh_path.py --build build-of14` to exercise the
top-bar selection, offset layers with cut cells only, compatible methods, keyboard
control, discard, save, reload and creation of a separate case.
The mesher view retains a still frame while idle. Run
`python3 tests/gui/check_mesh_view.py --build build-of14` to check the WebGL
draw count and verify edges, axes, camera controls and resize redraws.

### Refining a suspect stack

When a failed boundary face connects to two or more failed internal faces
through shared cells, **Quality** can offer **Local refinement**. Select
a group or paste a solver point in metres as `(x y z)` and click **Find nearest**.
The search uses the boundary face centre for each listed group. Check the
reported distance and whether the point is inside the proposed sphere.
**Locate** draws three rings at the actual sizing radius and centres the
camera on the group. The view uses the adjacent failed face when available.
Choose **Review local refinement** to inspect the settings. The proposed
sphere uses an estimate of cell spacing from face area and the patch settings.
It covers the wall footprint and transition, within a size limit. It requests
one or two finer levels subject to the minimum refinement cell size.
**Try one level finer** is available only if the result is within two levels
of the estimated spacing and the radius spans at most twelve target cells.
This choice resets when you select another group.
The original layer heights and patch definitions remain in the settings.

Choose **Create new case**, then **Run mesher**. This rebuilds the case
with local sizing. It can change cells outside the selected area. Compare
the new verdict, the local failures, wall distances, layer coverage and cost.
Suggestions are skipped for stale or incomplete reports, very large failure
lists, dispersed groups or a group already assigned a repair sphere.

For a new case with just the proposed refinement, **Local refinement results**
compares failed face centres inside the sphere, within twice its radius and
in the whole mesh. An increase in any row is flagged. The comparison is
between the two current meshes in the work folders. Both need current
diagnostics. Replacing the source changes the comparison.
