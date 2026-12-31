# Tessera

Tessera is a cartesian mesher for OpenFOAM Foundation 13 and 14, based on cfMesh and extended
for difficult CFD geometry: turbomachinery passages, propellers, very thin near-wall layers,
periodic sectors, sharp patch junctions and narrow gaps. A browser GUI comes with it that
prepares the geometry, runs the mesher, sets up and runs the OpenFOAM simulation on the mesh,
and shows the results. Everything builds and runs inside the repository folder: nothing is
installed into OpenFOAM, and no root rights are needed.

This is Tessera 3.0.0. 2.0.0 was the first release under this name (it continues cfMesh-OpenFOAM13 1.0.0).
Changes are recorded in the [changelog](CHANGELOG.md). If you use it, please [cite it](#how-to-cite).
Licence GPL-3.0 ([COPYING](COPYING)); origins and credits below and in [NOTICE](NOTICE).

[![Rotor 37 relative Mach number at three blade spans, at 124 kPa back pressure](docs/images/rotor37-relative-mach.png)](https://github.com/Ultravis66/NASA-Rotor37-turbomachinery-tessera)

**NASA Rotor 37** · Three cuts through the computed passage shock at 124 kPa back pressure, on the 1.35-million-cell tip-layer mesh made in the Tessera GUI. The published 1.30-million-cell tip-layer mesh predicted choking flow within 0.04% of the NASA measurement. [Explore the Rotor 37 project](https://github.com/Ultravis66/NASA-Rotor37-turbomachinery-tessera) · [Download the mesh and solved flow](https://github.com/Ultravis66/NASA-Rotor37-turbomachinery-tessera/blob/main/tessera/README.md#open-the-mesh-and-solved-flow)

**New in 3.0.0**

* Sturdier meshes: squashed faces are repaired, gaps too narrow for the cells are closed and named, and a mesh that does not follow the geometry is reported.
* Most of OpenFOAM's physics in the GUI: gases with heat, mixtures and flames, several fluids and phases, boiling, particles, films, solids with stress, porous blocks, radiation.
* Several solids and fluids in one case, touching each other, with contact resistance.
* Adaptive mesh refinement on snapped, cut-cell and 2D meshes (OpenFOAM 14).
* Two turbulence models with laminar-turbulent transition.
* Three validation projects: the [Potsdam propeller](https://github.com/Ultravis66/tessera-Potsdam-Propeller-Validation), a [CPU water block](https://github.com/Ultravis66/tessera-LGA1700-Water-Block-Validation) and [71 small physics problems with a known answer](https://github.com/Ultravis66/tessera-physics-validation).

## From geometry to flow

Click a screenshot to read the controls at full size.

| Pre-processor | Mesher |
| --- | --- |
| [![Patch editing and feature preview on a solid](docs/images/preprocessor.png)](docs/images/preprocessor.png) | [![Elbow mesh and its setup controls](docs/images/mesher.png)](docs/images/mesher.png) |
| Form a rounded blend and inspect the new surface patch. | Set wall layers and mesh sizes, then inspect the generated cells. |

| Simulation | Results |
| --- | --- |
| [![Solver setup with residuals, continuity and wall forces](docs/images/solver.png)](docs/images/solver.png) | [![Elbow solution in the results viewer](docs/images/results.png)](docs/images/results.png) |
| Follow equation residuals, mass balance and wall forces during a solve. | Choose a saved time and inspect a field on the mesh. |

## Gallery

Meshes made with this build, as the GUI's Mesh tab shows them.

| Snapped | Cut cells |
| --- | --- |
| [![Surface mesh of the Potsdam propeller, snapped](docs/images/gallery-potsdam-propeller-snapped.png)](docs/images/gallery-potsdam-propeller-snapped.png) | [![Surface mesh of the Potsdam propeller, cut cells](docs/images/gallery-potsdam-propeller-cut-cells.png)](docs/images/gallery-potsdam-propeller-cut-cells.png) |

The surface mesh of the [Potsdam propeller VP1304](https://github.com/Ultravis66/tessera-Potsdam-Propeller-Validation), made both ways.

| | |
| --- | --- |
| [![Propeller standing through a slice of the volume mesh](docs/images/gallery-propeller-3d-slice.png)](docs/images/gallery-propeller-3d-slice.png) | [![Surface mesh of the propeller blades and hub](docs/images/gallery-propeller-blades.png)](docs/images/gallery-propeller-blades.png) |
| **Propeller** · The propeller through a slice of the volume mesh, cells coloured by type. | The surface mesh of the blades, hub and shaft. |
| [![Surface mesh of the NASA Rotor 37 blades on the hub](docs/images/gallery-rotor37-blades.png)](docs/images/gallery-rotor37-blades.png) | [![Rotor 37 blades through a slice of the passage mesh](docs/images/gallery-rotor37-3d-slice.png)](docs/images/gallery-rotor37-3d-slice.png) |
| **[NASA Rotor 37](https://github.com/Ultravis66/NASA-Rotor37-turbomachinery-tessera)** · Blades of the periodic sector standing on the hub. | The same blades through a slice of the passage mesh. |
| [![Leading edges of the Rotor 37 blades in the blade-to-blade section](docs/images/gallery-rotor37-leading-edges.png)](docs/images/gallery-rotor37-leading-edges.png) | [![NACA 0012 wing through a slice of the volume mesh](docs/images/gallery-wing-3d-slice.png)](docs/images/gallery-wing-3d-slice.png) |
| Wall layers round the leading edges in the blade-to-blade section. | **NACA 0012 wing** · The wing through a slice of the volume mesh, refined toward the wall. |
| [![Wall layers wrapped round the leading edge of a NACA 0012 wing](docs/images/gallery-wing-leading-edge-layers.png)](docs/images/gallery-wing-leading-edge-layers.png) | [![Section through the NACA 0012 wing mesh](docs/images/gallery-wing-section.png)](docs/images/gallery-wing-section.png) |
| Wall layers wrapped round the leading edge. | The wing in section: layers along the whole chord. |

## Quick start

Requirements: Ubuntu (tested on 22.04) with OpenFOAM Foundation 14 or 13 installed from the
openfoam.org packages (`/opt/openfoam14`, `/opt/openfoam13`), a C++17 compiler, rsync and
Python 3 with numpy, scipy, PyYAML and VTK.

```bash
sudo apt install build-essential rsync python3-numpy python3-scipy python3-yaml python3-vtk9
#   with ParaView from apt, python3-paraview already brings VTK: then leave python3-vtk9 out
#   (the two share files); python3-matplotlib is needed only for the validation pictures

OPENFOAM_VERSION=14 ./build.sh       # the mesher for OpenFOAM 14, into build-of14/
OPENFOAM_VERSION=13 ./build.sh       # the mesher for OpenFOAM 13, into build/

# mesh a small case (a sphere in a box) on 4 threads and check it
mkdir -p cases && cp -r tests/regression/cases/sphere_box_snapped cases/
tests/tools/run_mesher.sh cases/sphere_box_snapped build-of14 4
cat cases/sphere_box_snapped/STATUS  # PASS: the mesher finished and checkMesh passed

gui/run_gui.sh                       # the GUI, then open http://localhost:8765 (cases/ is its case folder)
```

Optional: `python3-pil` (pictures for the assistant), `bubblewrap` (the assistant's own scripts run only locked in by it),
`ffmpeg` (MP4 videos), `gh` (publishing to your GitHub).

`run_mesher.sh` runs `cartesianMesh` and `checkMesh` under a watchdog and writes a one-line
`STATUS` (PASS, FAIL(n), PASS-NO-LAYERS, -LAYERS-UNSPLIT, CRASH, TIMEOUT, STALLED) and
`run_summary.json` into the case. Use `build` instead of `build-of14` for the OpenFOAM 13
build. On a machine with one OpenFOAM only, `./build.sh` without a version builds for that one;
the GUI and the tools use the OpenFOAM 14 build when it exists, else the 13 one
(`MESHER_BUILD=<path>` chooses another). The mesher runs on the threads of one machine
(`OMP_NUM_THREADS`, or the thread count given to `run_mesher.sh`); it does not run under MPI.

The solver add-ons (compiled OpenFOAM libraries for rotating machinery, moving bodies and the
density-based solver with upwind fluxes, adaptive refinement, transition models, porous blocks that conduct heat; the solver
setup says when a case needs them). Build them again after an update:

```bash
OPENFOAM_VERSION=14 tools/solver/openfoam/build.sh   # into work/of_models/lib-of14
OPENFOAM_VERSION=13 tools/solver/openfoam/build.sh   # into work/of_models/lib-of13
```

Checks that need no flow solver:

```bash
tests/schema/check_schema.py                         # the settings schema against the mesher's sources
OPENFOAM_VERSION=14 tests/regression/run.py --build sphere_box_snapped box_sharp_edges
                                                     # meshes against the golden hashes (no names: all cases)
tests/solver/density_based/setup_files.py            # what the solver setup writes for the density-based solver
```

## What is in the box

**The mesher** (`source/`, `cartesianMesh`; [docs/GUIDE.md](docs/GUIDE.md) explains how to
choose). Three ways to mesh a wall:

| | Snapped (default) | Cut cells | Offset layers |
|---|---|---|---|
| How | grid points are moved onto the surface | cubes are sliced by the surface | the cubes are sliced at the outer edge of the layers, and the layers are built from there back to the wall |
| Use it for | pipes, ducts, bluff bodies, rotors: anything without knife-thin edges | geometry the snapped mesher cannot follow; compressible flow without layers | external flow where the first cell height matters (airfoils, plates) |

Around them:

* **Quality loop** (on by default): the mesh is measured with the formulas of OpenFOAM's
  `checkMesh`, repaired locally and refined where faces stay above the skewness target (3.5),
  and the best pass is kept.
* **Boundary-layer methods**: `legacyEnhanced` ("Legacy enhanced"), `constraintPlanner` (with
  `patchRoles` instead of patch names, for periodic passages), `offsetLayers`, and the layer code
  of the original cfMesh, unchanged, as `legacy`.
* **Gap fill**: a set number of cells across a narrow gap between two patches (a tip clearance,
  a seal).
* **Flat boundaries stay flat** with cut cells and offset layers (grid shift, recovery of the
  edges and corners between patches); `tools/summary/planarity.py` checks a mesh.
* **2D mesher** (`cartesian2DMesh`, shown as "2D (experimental)" in the GUI): one cell thick
  between two empty planes.
* **Mesh export** for other solvers (`tools/export/export_mesh.py`): Fluent, STAR-CCM+ /
  pro-STAR, VTK, EnSight, SU2.
* Every meshDict setting is in one schema (`schema/`), from which the GUI's settings editor and
  the [settings reference](docs/MESHDICT_REFERENCE.md) are generated; the
  [meshDict guide](docs/MESHDICT.md) explains the main ones.

**The GUI** (`gui/run_gui.sh`, [gui/README.md](gui/README.md)): a local web app with a 3D view,
listening on localhost only. Tabs for the **Pre-processor** (name patches by picking faces, set
units, add a far field, repair, cut a symmetry half, create the case), the **Mesher** (settings
editor with help for every setting, layer preview, runs with a live log, failed-check
inspection, a layer report after the run), the **Solver** and the **Results** (coloured
surfaces, plane cuts, iso-surfaces including Q and lambda-2 vortices, streamlines, vector arrows,
line plots, surface reports). A geometry can also be meshed **part by part** and the parts joined.

**Solver setup and runs** (`tools/solver/`, the Solver tab): an OpenFOAM case from the mesh in
physical units: flow type, turbulence, fluid, a boundary type per patch, numerics chosen from the
mesh quality, monitors, and runs with live residuals, forces and mass balance; a steady run stops
when its monitored values are steady. On top of that:

* rotating frame (frozen rotor), with the energy term that OpenFOAM's rotating frame leaves out;
* sliding mesh: a region that turns at a constant speed, rocks to and fro, or is turned by the
  flow;
* conjugate heat transfer: solids and fluids meshed part by part, touching each other, with contact resistance between them;
  or a solid wall built face to face on the fluid's wall;
* gases with heat and gravity, supersonic flow, mixtures of gases, flames, radiation;
* several fluids with a free surface, compressible fluids, cavitation, gas and solid phases, boiling, particles and drops,
  liquid films, stress in solids;
* adaptive mesh refinement that follows a surface, a shock or a plume (OpenFOAM 14);
* motion: a body with a prescribed motion (with meshes made anew along the way), or a rigid body
  moved by the flow with up to six degrees of freedom, springs and dampers;
* **experimental:** the **density-based solver add-on** `densityFluid` (upwind face fluxes AUSM+-up, HLLC and Roe; implicit
  steps with an automatic Courant number).

**The assistant** (optional, in the GUI): a chat that works through the same tools as the GUI.
With read access it explains cases, settings, geometry, solver setups and runs; with write access,
and only after you agree in the conversation, it can make new cases, apply pre-processor
operations, change and write solver setups and start or stop runs. With full access it carries out a whole
plan you agreed to, for hours if need be: it writes and runs its own check scripts (locked in: no network, and they can
write only into their own folder), looks at the pictures, reads the web, keeps notes and publishes to your GitHub, each time
after your yes. It never overwrites a mesh and never changes Tessera itself.
You bring the provider (Claude, Gemini, DeepSeek or any OpenAI-compatible endpoint by API key,
or the Claude Code / Codex command-line tools). The conversation and the key are not saved (its notes, with full access, are), but its tools send facts about your
case to the provider you choose: for controlled data use a provider cleared for it, or none.

## Validation

![Mesh layers across the 0.356 mm Rotor 37 blade-tip gap](docs/images/rotor37-tip-mesh.png)

| Case | What was checked |
| --- | --- |
| [Physics validation](https://github.com/Ultravis66/tessera-physics-validation) | 71 small flow and heat problems against experiments, published laws and exact solutions, on snapped and on cut cells (one 3D plume on snapped cells only). Most runs are inside their tolerance; the front page counts the ones that are not, and the page of each case says what is known about why. |
| [Potsdam propeller VP1304](https://github.com/Ultravis66/tessera-Potsdam-Propeller-Validation) | Open-water thrust and torque at J = 1.2 against the towing tank, transition model k-kL-omega. Snapped: thrust 3.1% low, torque 1.2% high. Cut cells: thrust 5.5% low, torque 1.6% low. |
| [CPU water block](https://github.com/Ultravis66/tessera-LGA1700-Water-Block-Validation) | Heat from a 250 W CPU through paste, copper and fins into water, against a 1D thermal model of the same block: mean CPU temperature within 0.6 °C at three operating points. |
| [NASA Rotor 37 compressor](https://github.com/Ultravis66/NASA-Rotor37-turbomachinery-tessera/tree/main/tessera) | Choking flow 20.922 vs 20.93 kg/s. At 98% choke, total pressure ratio was 1.01% low and adiabatic efficiency 2.97 percentage points low. Five points settled on the design-speed line. |
| [NACA 0012](https://github.com/Ultravis66/tessera-validation/tree/main/naca0012) | Section lift and drag against wind-tunnel data. The 8° rectangular case passed both quantities. The widely separated stall case remained unsettled. |
| [Inviscid normal-shock nozzle](https://github.com/Ultravis66/tessera-validation/tree/main/nozzle_shock) | Mass flow, shock location and exit pressure against a quasi-one-dimensional reference. |

The [validation case library](https://github.com/Ultravis66/tessera-validation/tree/main/benchmarks) includes the passing configurations, measured quantities, case inputs and reproduction commands. The [validation overview](https://github.com/Ultravis66/tessera-validation) also lists the benchmarks that missed their criteria.

## Documentation

* [Repair and prevention inventory](docs/MESH_REPAIR_INVENTORY.md), [gap sizing](docs/GAP_PRESERVATION.md)
  and [layer transitions](docs/LAYER_TRANSITIONS.md)
* [Wall fidelity tests and remaining failures](docs/WALL_FIDELITY.md)
* [Guide](docs/GUIDE.md): what the mesher does, how to choose, the solver setup, what has been
  validated and what not
* [meshDict guide](docs/MESHDICT.md) and the [settings reference](docs/MESHDICT_REFERENCE.md)
* [Architecture](docs/ARCHITECTURE.md): the meshing pipeline and where each stage lives
* [Mesher qualification on the wing, Rotor 37 and propeller](docs/MESHER_QUALIFICATION.md)
* [Development](docs/DEVELOPMENT.md): building, the regression rule, tests, conventions
* [GUI](gui/README.md), the [assistant design](docs/GUI_AI_SPEC.md), the
  [solver add-ons](tools/solver/openfoam/README.md) and the
  [density-based solver design](docs/design/density_based_solver.md)

## Known limitations

From the guide, which has the measurements behind each.

* **Mesh acceptance and accuracy.** In a managed run, PASS requires regular
  `checkMesh`, the configured hard limits, successful wall checks and zero
  defective boundary edges or pinched boundary points on the **written** mesh.
  Faces that fail the tetrahedron decomposition are counted and shown with
  the PASS. The flow solvers do not use that decomposition; particle tracking
  and sampling do. A mesh that did not pass can still be run: the
  Run dialog says what is wrong with it first. See [the GUI guide](gui/README.md#mesh-acceptance). Inspect layer
  coverage by wall area and verify convergence for your flow. The
  [surface and layer repair study](docs/REGIONAL_REPAIR.md) covers both mesh paths,
  62 regression cases and the VP1304 propeller.
* **Requested and achieved layer heights can differ.** On a 3D mesh with at least two
  layers, Legacy Enhanced and Constraint Planner accept a total wall-normal height in
  metres. Cell size, curvature and available clearance limit the achieved stack.
  Inspect coverage and achieved height separately on each wall. See the
  [layer-height measurements](docs/BOUNDARY_LAYER_HEIGHT_STUDY.md).
* **The original Legacy layers fail at a sharp trailing edge with many layers** (NACA 0012 at 8
  degrees: three layers mesh cleanly, eight leave inverted cells). The three other methods mesh
  it on a snapped mesh, tried with up to 20 layers.
* **Cut cells** give 1.7 to 2.3 times the cells of the snapped mesh and irregular cells at the
  wall; their default layers are a quarter to a half of the wall cell thick.
* **Offset layers** need cells no larger than about the layers' whole thickness on the body (the
  mesher warns otherwise).
* **The grid shift** that keeps flat boundaries flat makes the mesh slightly unsymmetric; with the
  snapped mesher a few faces along the edges of a flat boundary stay tilted.
* **Sliding mesh:** mesh the stator snapped, and the rotor snapped or with cut cells and offset
  layers. **A cut-cell rotor without layers under a sliding mesh is not recommended:** its
  interface rim leaves errors above the test's limits (0.77 % at best, with halved interface
  cells). A cut-cell stator rounds the rim of the hole. A part that passes through the interface
  (a shaft) has to be cut at it in the geometry by hand.
* **Density-based solver (experimental):** AUSM+-up with first-order states shows a small jump
  at a sonic point in an expansion (rarefaction) that HLLC and Roe do not. Steady runs below about
  Mach 0.3 with explicit steps converge slowly or not at all: use the implicit stepping or the
  pressure-based (compressible) flow type.
* **Free surfaces and surface tension:** where surface tension decides the answer (a drop at rest, water in a narrow tube)
  OpenFOAM's curvature is off by 8 to 15 % and finer cells do not cure it; see the
  [physics validation](https://github.com/Ultravis66/tessera-physics-validation).
* **Moving meshes:** there are no overset (chimera) meshes yet, neither in OpenFOAM 13 and 14 nor here. A stretched mesh gives out at about 55 degrees of turning unless it is made anew
  along the way. Bodies moved by the flow need a run in time; one that floats on a
  free surface is checked in the [physics validation](https://github.com/Ultravis66/tessera-physics-validation).
* **Validation limits.** The Potsdam propeller was run at one operating point. An earlier marine propeller missed the combined thrust and torque criteria. The Rotor 37 design-speed comparison covers choke and the near-choke operating region. Stall margin remains open. [Recorded results](https://github.com/Ultravis66/tessera-validation).

## Origins and credits

* **cfMesh**, the mesher this project is built on, was written by **Franjo Juretić** and
  published by **Creative Fields, Ltd.** under the GPL (version 3 or later). Its files keep their
  original copyright headers; many of them have been changed here.
* **cfMesh-OpenFOAM13** (https://github.com/Ultravis66/cfMesh-OpenFOAM13), version 1.0.0, was the
  first public port of cfMesh to OpenFOAM Foundation 13, by the author of this project. This
  repository continues it under a new name with a new history.
* Added since that port, in short: OpenFOAM 14 beside 13 from one source tree; the quality loop;
  the constraint-planner and offset-layer methods; cut cells; gap fill; flat-boundary recovery;
  the 2D mesher in the GUI; mesh export; the GUI with pre-processor, solver setup and results; the
  solver add-ons (rotating-frame energy term, density-based solver, corrected rigid-body movers);
  sliding meshes, conjugate heat transfer, motion, meshing part by part, several phases, adaptive refinement; the assistant; a
  regression suite with golden mesh hashes, an edge-case suite and validation cases. The
  [CHANGELOG](CHANGELOG.md) has the details.
* Some solver add-ons in `tools/solver/openfoam` are modified copies of OpenFOAM modules and keep
  the OpenFOAM Foundation's copyright headers. The GUI bundles three.js (MIT licence,
  `gui/static/vendor`). The Sajben diffuser data under `tests/validation/data` are unchanged
  files of the NASA Glenn NPARC Alliance Validation Archive (`SOURCES.txt` there).
* **Tools used:** AI coding tools
  **Claude Code** (Anthropic) and **Codex** (OpenAI), directed, reviewed and tested by the author.

## How to cite

If Tessera helps your work, please cite it, and cfMesh, which it is built on. GitHub's "Cite this
repository" button (from [CITATION.cff](CITATION.cff)) gives the entry in other formats.

```bibtex
@software{stolk_tessera_2026,
  author  = {Stolk, Mitchell},
  title   = {Tessera: a cartesian mesher, {GUI} and solver setup tools for {OpenFOAM}},
  year    = {2026},
  version = {3.0.0},
  url     = {https://github.com/Ultravis66/tessera}
}

@manual{juretic_cfmesh_2015,
  author       = {Juretić, Franjo},
  title        = {{cfMesh} User Guide},
  organization = {Creative Fields, Ltd.},
  address      = {Zagreb},
  year         = {2015}
}
```

## Licence

GPL-3.0: see [COPYING](COPYING). The files that come from cfMesh and from OpenFOAM carry their
"version 3 or (at your option) any later version" notices; [NOTICE](NOTICE) lists the parts and
where they come from.

## Disclaimer

This offering is not approved or endorsed by OpenCFD Limited, producer and distributor of the
OpenFOAM software via www.openfoam.com, and owner of the OPENFOAM® and OpenCFD® trade marks. It is
not affiliated with The OpenFOAM Foundation or with Creative Fields, Ltd. It is provided without
any warranty (see sections 15 and 16 of the GPL).
