# Development

## Build

OpenFOAM Foundation 13 or 14. `build.sh` copies the sources to its build folder, so the
source tree stays clean and an installed cfMesh is never overwritten:

```bash
./build.sh                                # OpenFOAM 13, into build/
OPENFOAM_VERSION=14 ./build.sh            # OpenFOAM 14, into build-of14/
BUILD_DIR=/some/where ./build.sh          # another folder (e.g. while a run uses build/)
OPENFOAM_BASHRC=/path/etc/bashrc ./build.sh   # any other OpenFOAM installation
./build.sh clean                          # from scratch
```

Use separate build directories for the two OpenFOAM installations. The script
resolves relative build paths and checks the recorded environment before reusing
objects. A clean build replaces its generated source, binaries and libraries.

Each build records the OpenFOAM it was made with (`<build>/openfoam_bashrc`); the run
scripts source that one. The two versions share one source tree; the few differences
are behind `#if CFMESH_OF_VERSION >= 14`. The build log is `<build>/build.log` and
should stay free of compiler warnings.

Building by hand: the OpenFOAM bashrc resets `FOAM_USER_LIBBIN`/`FOAM_USER_APPBIN`, so
export them *after* sourcing it, then `wmake libso meshLibrary` and
`wmake executables/cartesianMesh` in `source/`.

## Scaling an OpenMP mesh on one workstation or HPC node

From a Linux allocation with the desired cores available, use a clean case
template and a fresh scratch directory. Each run copies the input, runs the
ordinary mesher and `checkMesh`, and saves its logs. For example, on a node
allocated 192 physical cores:

```bash
python3 tests/tools/scale_mesher.py inputs/propeller build-of14 /scratch/propeller-sweep --threads 1,16,48,96,192 --repeats 3
```

The runner uses one hardware thread per available physical core and spreads
the selection across visible NUMA nodes. The scheduler's CPU affinity takes
precedence. The GUI thread selector uses the same available-core count,
including counts above 64. When the operating system hides sibling topology,
the available logical CPUs provide the fallback. `scaling.json` records the selected CPU IDs, build hashes, elapsed
mesher times, speedup, parallel efficiency and the hashes of the five native
mesh files. Check the runner status and mesh equivalence when comparing times.
Budget disk space for one output per trial. Tessera's cut-cell engine uses one
OpenMP process. A second socket in the same server can participate. Separate
MPI ranks cannot distribute one cut mesh over multiple servers.

## Running

```bash
tests/tools/run_mesher.sh <case> build [threads] [timeout min] [stall min]
tools/summary/layer_coverage.py <case>    # layer coverage by wall area, first-cell height
```

The runner writes a one-line `STATUS` and `run_summary.json`. It stops the mesher at the
time limit, when the log stops growing, when a file `STOP` appears in the case (the GUI's
Stop mesher button, the `stop_mesh` tool) and when the machine runs out of memory (less
than 4 percent available while the mesher holds more than half; `MEMORY_GUARD=0` turns
that off). A mesh whose layers were
never subdivided is flagged `-LAYERS-UNSPLIT`. Judge layers by wall area
(`layer_coverage.py`), not by the mesher's point-based coverage line.

On a repeated run the runner clears its previous generated quality reports before
starting. An early refusal cannot inherit the previous mesh check. The external
`log.time` measures the mesher process, including final repair and writing.
Post-run OpenFOAM checks and optional layer reports run afterward.

When the quality loop makes several meshes, the runner derives the layer-refinement status from
the pass written to disk. A rollback to the macro layer in that pass adds `-LAYERS-UNSPLIT`,
and `-NO-LAYERS` takes precedence if the kept mesh has no requested layers. The summary includes
the corresponding `boundaryLayerRefinement` outcome. Measure wall area and layer counts with the
layer reporter to quantify local reductions. The measured layer report excludes a sampled wall
column from coverage and thickness statistics if a cell in its stack has zero or negative
signed volume. The CLI and GUI identify the patch and number of excluded columns. The JSON
includes `nonPositiveVolumeColumns` for affected patches. The report omits the jump to a
non-positive-volume cell above the stack. Run ordinary `checkMesh` for whole-mesh validity.
For first and total thickness projected onto each wall normal, use the
[written-mesh stack audit](LAYER_STACK_AUDIT.md).

### Checking a snapped skewness rescue

When the quality loop keeps a snapped mesh with zero measured validity errors and
skewness above 4, the final gate can try interior topology changes. It freezes
every existing boundary face and vertex. The gate must resolve the repair checks
within the larger of 70 degrees and the original worst non-orthogonality.
Adjacent cells can merge through a layer row. Check the written layer coverage
and height as well as the ordinary OpenFOAM verdict.

To verify a rescue, save the kept mesh before the gate writes the result. Run
ordinary `checkMesh -constant` on both case directories and keep each output as
`log.checkMesh`. Compare the two with the command below. Taking the copy from the
same run allows an exact boundary comparison even when threaded meshing changes
the last few digits across independent runs.

```bash
python3 tests/tools/check_snapped_skew_rescue.py /path/to/kept /path/to/rescued
```

To exercise reading a saved cell with more than 255 faces, run
`tests/regression/check_wide_cell_read.sh build` and repeat with `build-of14`.
The probe checks all 262 face labels on each of two adjoining polyhedra.

The check follows selected faces and points through label renumbering. A missing
selected face, cell selections or zone addressing can cause the gate to retain
the kept mesh. It also retains meshes with additional boundary dictionary
entries or finite-volume addressing in an `fvMesh` directory. These can carry
coupling or group data tied to the original face labels. Use the boundary
audit to measure distances to the supplied surface.

The relaxed layer untangler saves the best point coordinates. A very small
face can have a different centre in incremental geometry and a full rebuild.
If restoring a saved state produces a different defect count, the untangler
rebuilds geometry for the rejected state and the saved state, then checks the
saved count a second time. It accepts the rollback only when the saved state
has a reproducible, strictly lower defect count. The normal layer transaction
and final mesh quality checks still decide which mesh is written.

## Edge cases

```bash
tests/robustness/run.py --build <build dir> --threads 3 \
    --paths snapped,snapped_layers,cut,cut_layers,cut_tri,cut_tri_layers
```

36 generated geometries built to provoke the usual mesher failures (tangent and overlapping
bodies, bodies that stick out through the domain's boundaries, flat and curved, parts thinner
than a cell, sharp tips, acute notches, hollow parts, needle and duplicate triangles, extreme
scales), each meshed on six mesher paths. A run is judged by
checkMesh **and** by the meshed volume and the body's wetted area against the exact values: a
mesh that has lost a part passes checkMesh. The table goes to `<work>/report.md`; about 25
minutes for everything. Not a hash test: run it beside the regression after changes to the
cutting or snapping stages and compare the verdicts. Known limits at the suite's cell size
(verdict AREA): parts thinner than a cell on the plain cut path (the mesher warns; they are
kept with `cutThinParts` and `recoverSharpEdges`), under-resolved acute notches, star
points and needle triangles, and on the snapped paths a body through a curved far field.
After a change to how the surface's pieces are told apart or how grid points get their side,
compare every run with the run before by the checksum of its mesh as well: a case without
exact numbers is not judged at all.

## Pre-processor

```bash
tests/preprocess/test_surface.py         # geometry operations of tools/preprocess/surface.py
```

## Sliding mesh

```bash
tests/solver/sliding_mesh/run.py [--build DIR]   # two regions meshed, joined, run; about two minutes
```

A duct whose middle turns: with nothing in the turning region the uniform stream must come
through undisturbed (the interface's error, measured), and with a paddle in it the run must
finish with the interface covered and the mass balance closed. Runs the real solver on one
process; run it for both OpenFOAM versions (`--build build` and `--build build-of14`).

## Rotational periodic coupling

```bash
tests/solver/periodic/run.py --bashrc /opt/openfoam13/etc/bashrc --work work/periodic-of13
tests/solver/periodic/run.py --bashrc /opt/openfoam14/etc/bashrc --work work/periodic-of14
```

The test uses blockMesh to build a matching sector with different radial face subdivisions,
a nearly matching sector with low output precision, and a sector with a quarter of one side
uncovered. It checks rejection before solver setup and runs foamRun on the matching case and
on the partially covered case after explicitly allowing the residual wall.

## Conjugate heat transfer

```bash
tests/solver/cht/run.py [--build DIR]            # water against steel, the exact solution; a minute
tests/solver/cht/pipe.py [--build DIR]           # heated laminar pipe, Nu = 4.364; two minutes on 16 cores
```

The water is meshed with boundary layers on the wall, the steel is added by
`tools/solver/cht.py` (face to face, cells of equal thickness), the two-region solver runs
20 s on one process, and the contact temperature and both temperature profiles are compared
with the textbook solution for two bodies in sudden contact. Run it for both OpenFOAM versions.
The solver test matrix (`tests/solver/run_matrix.py`) has `cht_` variants with flow: a gas
and a liquid, with and without a turbulence model, steady and transient.

## Publishing validation results

```bash
tools/validation/package.py --root <results> --out <staging folder> \
    --finished-markers <queue marker folder> --select tests/validation/publish.json --build <mesher build>
tools/validation/package.py verify <staging>/downloads/<case>.zip --scratch <folder> --checkmesh
tools/validation/package.py scan <folder>            # the privacy scan alone
tests/validation/package_check.py --build <mesher build> --work <folder>   # the tool's own check, a minute
```

`package.py` turns a results root of `tools/validation/runner.py` into what is published: `repo/` (a top
README with every case's counts and best result; per case a README with the reference, every run in a table,
the misses with the case's notes, pictures, and the small files to rebuild each run: `system/`, `constant/`
without the mesh, `0/`, the geometry gzip-compressed, `definition.py`, `rebuild.sh`), `downloads/<case>.zip`
(the chosen runs with the mesh and the final time, a `.foam` file, `result.json` and `VIEW.md`: open in ParaView,
the GUI's Results tab or OpenFOAM; meant as release assets, never committed), `MANIFEST.md` (sizes, sha256 of the
zips) and `TODO.md` (skipped cases, pictures not made). It can be run again at any time; it replaces `repo/` and
`downloads/` in the output folder.

* **Cases:** only finished ones: a case is skipped while a variant folder has no `result.json`, while its files
  changed within `--settle-minutes` (30), or without a marker in `--finished-markers` (the validation queue's
  marker folder). `--cases` / `--skip` take shell patterns.
* **Variants with a download:** the best PASS of each mesher path (snapped, snapped with layers, snapped with
  offset layers, offset layers, cut cells, 2D; best = smallest largest error, as in RESULTS.md), plus a case's `PUBLISH = [...]`, plus
  `--select` (`tests/validation/publish.json`) and `--variant case/variant`. ERROR and BADMESH never; MISS and
  INFO are in every table and get a download only when selected. A case over `--split-mb` (500 MB before
  compression) gets one zip per variant; a variant over `--max-zip-mb` (1900) gets none.
* **Pictures:** per downloaded variant the case's field on a plane with a detail of the cells (matplotlib from
  the cut the project's results reader makes; no OpenGL needed), and one chart per case of every run's deviation
  from the reference. What a picture shows is set in `PICTURES` in the tool.
* **Privacy:** copied text (logs, dictionaries, JSON) is cleaned of local paths, the host name and the add-on
  libraries' folder (`libs ("libdensityFluid.so")`, found through `LD_LIBRARY_PATH` by `rebuild.sh --solve`);
  then every generated file and every zip member is scanned for local paths, host names and e-mail addresses,
  and any finding fails the run (exit status 3).
* `--standalone <case>` writes one case as a repository of its own (the big cases); `--release-base <url>` makes
  the download links absolute once the repository and its release exist.

## Exporting the public tree

```bash
tools/release/export.py [--out DIR] [--name NAME] [--validation-url URL]   # default out: work/publish/mesher/tree
tests/release/export_check.py                                             # the tool's own check, under a minute
```

The public repository is not this repository's history but a fresh one, made by `export.py` from the
working tree of this checkout: the files `git ls-files` lists, minus the paths in `EXCLUDE` at the top of
the tool (each with its reason: agent instructions, internal reports, working notes), with `{{NAME}}` and
`{{VALIDATION_URL}}` filled in in `README.md`, `NOTICE` and `CHANGELOG.md` when given (left as they are
otherwise). The tree becomes a git repository with one commit, author and committer the project's public
no-reply identity, a plain message, no remote; nothing is pushed. Before the commit the tree is scanned
for private content (the scanner of `tools/validation/package.py`: local absolute paths, Windows and WSL
paths, host names, e-mail addresses other than the original cfMesh author's in the copyright headers;
plus session links and machine accounts), and after it the commit's metadata; any finding stops the
export with exit status 3 and nothing committed. A line that must hold such a pattern (the scanner's
own regular expressions, the made-up leaks its tests plant) carries the marker `privacy-scan: allow`;
the MANIFEST lists every such line. `MANIFEST.md` beside the tree (not in it) gives the file count,
the total size, the largest files and the exclude list as applied. Run it again at any time: it
replaces a folder it wrote before and refuses any other. Paths in committed files are relative or come
from the environment (`MESHER_VALIDATION_ROOT`, `GUI_TEST_BROWSER`, ...), never a local absolute path.

## Regression test

```bash
tests/regression/run.py --build          # build into $CFMESH_TEST_WORK and run all cases
tests/regression/run.py singleOrifice    # one case, reuse the last build
OPENFOAM_VERSION=14 tests/regression/run.py --build   # the same against OpenFOAM 14
```

Each case is meshed single-threaded (OpenMP results are not bit-identical across thread
counts) and the written polyMesh is hashed. All cases are in `tests/regression/cases`:
eight stock cfMesh tutorials (five octree cases and the three boundary-layer cases
`singleOrifice`, `multipleOrifices`, `elbow_90degree`) and `rotor37_coarse`, a 4x coarsened
production Rotor37 setup that exercises the boundary-layer and patch-role code, and
`singleOrifice_legacy`, the single orifice with the original cfMesh layer code
(`boundaryLayerArchitecture legacy`). The whole
suite takes about ten minutes; run all of it, not only Rotor37.

A second test takes the same shapes through every wall treatment and layer method that can go together:

```bash
tests/regression/combinations.py                         # all eight, about an hour on 32 threads
tests/regression/combinations.py --combos cut_planner rotor37_coarse
```

It compares verdicts with `combinations.json`, not meshes: checkMesh, the walls, missing patches and layers. Run it after
a change to a repair or to the quality loop. Those serve all combinations, and a gain in one has been a loss in another.

A third one looks for what nobody has thought of. It takes the same shapes with random cell sizes and layers:

```bash
tests/regression/random_runs.py 1                                             # 784 meshes, the same ones for the same number
tests/regression/random_runs.py 1 --part 0/4 --against /path/to/older/build   # a quarter of them; what goes wrong also with the older build
tests/cloud/hunt.sh 1 0 8                                                     # an eighth, on a machine without OpenFOAM (tests/cloud/README.md)
```

There is no expected result. It lists the runs that fail, or that leave a face squashed to a line.

The first two tests fail on a mesh with a face squashed to a line, which `checkMesh` does not report. To see which step of the
mesher made it, run the case with `CFMESH_TRACE_FLAT=1`. `tests/regression/check_flat_faces.sh build` tests the step that
takes such faces out, on small blocks of cells. `tests/regression/check_random_blocks.sh build` puts 6,000 random blocks with
faults of every kind through it, in a quarter of a minute, and checks that nothing is broken and next to none are left. Run
it after a change to that step, with more seeds (`check_random_blocks.sh build 1 200000`); a seed that goes wrong can be
told in words and made small (`-one SEED -words 1`, `-reduce SEED CODE`).

The rule:

* A **refactoring** must leave every hash in `golden.json` (OpenFOAM 13) and
  `golden-of14.json` (OpenFOAM 14) unchanged.
* A **behaviour change** (a bug fix, a new default) gets its own commit, updates
  `golden.json` with `--update-golden`, and states the before/after quality in the message.

A changed hash in a case your change should not touch usually means undefined behaviour.
Run that case under valgrind (`valgrind --track-origins=yes`) with a `-g` build. That is how
the uninitialised BL thickness settings were found.

## Code conventions

* Patch-specific behaviour goes through `PatchRoleMap` roles, never patch names.
* No diagnostic files written into the case directory. Report through `Info`, or behind a
  meshDict switch that writes into `<case>/diagnostics/`.
* No environment-variable switches; options belong in meshDict.
* One responsibility per file. `cartesianMeshGenerator*.C` is split by pipeline stage.
* New meshDict keywords are documented in `schema/docs/*.yaml` (the GUI and
  `docs/MESHDICT_REFERENCE.md` are generated from the schema; `tests/schema/check_schema.py`
  fails on an undocumented setting).
* Licence statements: a new C/H file starts with the project header (copy it from
  `source/meshLibrary/utilities/gapFill/gapFill.H`; the short form of
  `source/meshLibrary/utilities/cutCell/cutClipCells.H` for a file included at namespace scope); a
  file derived from an OpenFOAM class gets the header of
  `tools/solver/openfoam/bodyFixedMotion/bodyFixedNewmark.H`, naming the class; a cfMesh file keeps
  its header. A new Python, JavaScript, shell, CSS or HTML file gets the comment line
  `SPDX-License-Identifier: GPL-3.0-or-later` near the top (after a shebang; in HTML after the
  doctype). `tests/release/licence_check.py` (under a second) fails on a file with neither;
  third-party files and data go in its `EXCLUDE` list with the reason, and in `NOTICE`.
