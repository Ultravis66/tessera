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

## Boundary layers: what you will get

Setup → Boundary layers starts with **What these settings will give**: for every patch
with layers the first layer height, growth ratio, stack thickness and the size of the cell above
the layers, worked out from the wall cell size and the layer method, and updated as you edit
(before saving). It warns where a setting will not do what it seems to ask for. The same
warnings come up when you click **Run mesher** (Cancel / Run anyway) and under **Check settings**.
After a run, Quality shows **Boundary layers made (measured)** and the preview shows the
measured values beside the expected ones.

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

A run has two parts: the mesher, then the checks of its mesh (checkMesh, the extended check, the
layer report), which on a mesh of millions of cells take about as long as the meshing. As soon as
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
* Offset layers requires cut cells. Other settings shows the switch as on while that
  method is selected. With Legacy enhanced or Constraint planner it can be switched off
  to use the snapped core.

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
percent of the model). This needs the optional Gmsh package (`pip install gmsh`); without it the page
says so, and every other format opens as before. From a terminal:
`tools/preprocess/cad.py part.step part.stl`.

The **Pre-processor** tab prepares a
triangulated surface before meshing; it holds one working surface in the server's memory
and writes nothing until you export.

| Section | What it does |
|---|---|
| Geometry | open a file on this machine, upload one, or take the surface of the case open in the Mesher (.stl with solids as patches, .fms, .obj, .vtk); shows size and whether the surface is closed. *Add ... to this geometry* brings in another file as a further part: its patches are added (with a name prefix if you give one); parts that overlap are meshed as their union |
| Units and position | scale (mm or inches to metres), move, rotate, mirror |
| Patches | tick patches to rename, merge, split at sharp edges, flip or delete them; set each patch's type; with **Pick** on, click a face in the view and its smooth region moves to the patch named in Name |
| Chamfer, blend and heal | Chamfer by equal setbacks, round an edge by radius, or remove a feature and fill its planar rim. Select the face patches in **Patches**. |
| Far field / enclosure | add a box, sphere or cylinder around the body, sized in body lengths; a box can be six patches. With type *wall* the shape is a solid body or a duct instead of a flow boundary |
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
sides of a boss. Its rim must be planar. Enter an existing patch to extend it, enter a new
name for a wall, or leave the name blank to extend the neighbour sharing the greatest rim
length. The tool checks manifold edges, winding and the replacement face before accepting
the edit. The separate **Delete (leave open)** command deliberately opens the surface.

All three operate on the triangulated working surface, including when the source is STEP.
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
  perfect gas or a liquid of constant density. *Solid wall for heat transfer...* makes a new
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
  docs/GUIDE.md, "Sliding mesh").
* **Boundaries**: one type per patch - wall (stationary, sliding, rotating, slip, with the
  frame), velocity inlet, mass-flow inlet, total-pressure inlet, pressure outlet, far field,
  symmetry. Click patches in the view (Ctrl adds), right-click to set the type of all the
  selected ones. Patches are coloured by type; a patch without a type is magenta and blocks
  the run. Turbulence at inlets is given as intensity and length scale; wall functions are
  chosen from the model. If a type needs another mesh patch type (an inlet meshed as `wall`),
  writing the files changes it in `constant/polyMesh/boundary`.
* **Starting values**, with an optional potential-flow start.
* **Numerics**: Robust / Balanced / Accurate; non-orthogonal correction is chosen from the
  mesh's checkMesh log; relaxation and the convergence target for steady runs.
* **Run control**: iterations or end time, time step (fixed or by Courant number), how often
  to save, processor cores (more than one runs in parallel and joins the results).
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
with existing saved times offers **Look at the results** even when its solve was run outside the GUI.

**Monitors.** Every monitor is recorded at every step and has a chart of its own in the **Monitor**
view. The forces and moments are recorded as they are; nothing about a coefficient is needed to get them.
A **Force and moment** monitor names its walls and its own moment point, and is recorded beside the total.
A **Value on patches** takes the ticked patches together as one surface. A **Value in a region** runs over
all cells of the fluid or of one solid of a conjugate heat transfer case: its largest temperature is the
hottest point of the part. A **Value at a point** records the cell that holds the point, which must lie
inside the mesh of the chosen region. **Wall y+** plots the average and the largest value on each wall at
every saved result. **History** chooses what the charts show: every sample with the axis fitted to the last
half of the run (the first choice: a start-up many times larger than the settled values is cut off at the
frame), every sample at full scale, the last half, or the last 100 samples. **Export CSV** saves each
monitored history at full length as a CSV file, one file per monitor, and writes the same files into
`monitors/` in the case. A steady run with **Stop when the monitored values are steady** waits for the
added monitors as well. Monitors are part of the case files: add them before the run starts. Q criterion,
Lambda-2, vorticity and wall shear stress are fields, not histories: they are under Results, and in a
recorded view.

**Force coefficients.** Tick **Also plot drag, lift and their coefficients** to see them during the run;
they are worked out from the recorded forces when the plot is drawn, so a reference value can be changed
without a new run. The monitor shows the reference speed, density and projected area used
to divide the force by `0.5 * rho * U² * area`. Set the **Reference speed** under **Starting values**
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
  Choose the image format and label under **Pictures and video**. Recording keeps the colour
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
* **Plot along a line**: up to three quantities sampled along a straight line between two
  points, as a chart, with the line drawn in the view and the numbers as a CSV file. Points
  outside the mesh leave gaps.
* Click a coloured surface to read the value there. **Surface report** gives area, minimum,
  maximum and area-weighted mean per patch.
* Results of a parallel run that is still going are joined one saved time at a time when
  you select that time.

## What is where

| Tab | Contents |
|---|---|
| Geometry | the input surface (`surfaceFile`: .fms, .stl, .obj, .vtk), per region |
| Mesh | boundary patches (visibility, opacity, layer coverage); slices: whole cells cut by a plane ("Cells") or a planar section, coloured by cell type, OpenFOAM skewness, non-orthogonality, face-tet failures or volume; surfaces clipped at the plane |
| Quality | **Bad cells**: every cell above a threshold (skewness, face-tet failures, non-orthogonality) drawn in red on top, with a fly-to list of the worst; run summary: checkMesh regular (gate) and extended (tracked), quality passes (view the worst face), layer coverage per patch by points and, on request, by wall area (share with at least one layer and with all layers, first-cell height), step times, checkMesh problem faces as overlays; run / re-run the mesher (top bar: threads, and the OpenFOAM version when builds for both 13 and 14 exist) |
| Settings | every documented setting from `schema/meshDict.schema.yaml`, grouped, with units and `?` help; the boundary-layer methods as cards; per-patch dictionaries; Check settings; Review changes -> diff -> Create new case (the original is never modified) |
| Experimental | the experimental settings, on their own clearly labelled tab |
| Debug | failed checks (checkMesh problem sets from the extended check, face-tet failures, skewness above 3.5), worst first; click an element to isolate it with 1-3 rings of neighbours (the face red, its cells yellow, cell centres, owner->neighbour line, face normal), exact OpenFOAM numbers in the inspector; pin elements with a note for Claude (saved in `<case>/debug/pins.json`, read with the `debug_pins` MCP tool) or copy a report |
| Runs | all cases with status, filter, compare two runs (settings and metrics) |
| Assistant (right) | chat using the same tools as the MCP server; ⚙ to set up, each time the GUI is started. **No key:** your Claude subscription (through Claude Code) or ChatGPT plan (through Codex CLI), logged in on this machine. **With a key:** Claude API, or any OpenAI-compatible endpoint (OpenAI, Azure, local models such as Ollama `http://localhost:11434/v1`). It can look at the loaded geometry (sizes, gaps, junctions, computed locally) and point at things in the 3D view, read and (at write access, after you agree) change a case's solver setup, write its files and start, follow and stop the flow run, and prepare geometry with the Pre-processor's operations (results go where the tab's export puts them; it can start a new case from a geometry file). When it changes the solver setup of the open case, the Solve tab reloads |

In **Quality**, **Boundary connectivity on the next run** saves a check for the
open case. Choose **Whole boundary** to catch extra shells. Choose **Whole
boundary and each patch** to require each named patch to keep its component
count as well. The next managed run reports any mismatch beside the regular
mesh checks. Named clearance checks use the same case policy.
See [boundary acceptance](../docs/BOUNDARY_AUDIT.md#require-boundary-checks-on-a-managed-run).

Viewer: left drag rotate, right drag pan, wheel zoom, right click a patch for options
(isolate, hide, transparency, grid lines, centre view, ask the assistant). Flow patches
(inlet, outlet, farfield) start see-through when the mesh has walls. Dark theme (black
background, light-blue grid lines) with a light theme toggle; PNG export.

URL parameters (bookmarks): `?case=cfmesh_lean_v1/propeller_8&tab=mesh&slice=y,0.5&mode=crinkle&colour=faces`.

## Code

* `server.py` — HTTP API (patches, slices, surfaces, problem sets via VTK; settings, runs,
  reports via the MCP tool functions in `tools/mesher_mcp/server.py`; chat proxy).
* `static/index.html`, `static/style.css`, `static/app.js` — the client (three.js).
* `solve.py` — the Solver and Results endpoints (`/api/solve/...`, `/api/results/...`) over
  `tools/solver` (setup.py, run.py) and `tools/post/fields.py`. The form the Simulation tab shows
  is described by `setup.form()`; the client only draws it.
* `static/solver.js`, `static/results.js`, `static/chart.js` — the two tabs and the monitor
  charts, loaded separately so a fault in them cannot stop the mesher tabs.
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
  setup and start or stop its flow run. The solver setup is changed in place (it is a settings
  file you edit all the time); a run uses the cores set in the setup. Never: read or edit code
  or other files (geometry files it is pointed at are only read), delete, or overwrite an
  existing mesh, geometry file or exported surface. The CLI providers run with their shell, file, image and web tools switched
  off.
* **Nothing about the assistant is saved.** The provider, key and conversation live in the
  server's memory only and are gone when the GUI is closed; you set the assistant up again
  each time. Keys are not read from environment variables and are never returned to the
  browser (only the last four characters, as a hint). The CLI providers are run without
  session persistence, so they keep no transcript of the conversation either.
