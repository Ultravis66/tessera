# Variable-length wall and layer reconstruction

OpenFOAM 14 · mesher/robust-walls · 21 December 2026

## Decision

VP1304 still needs repair before MRF. Ordinary checkMesh passed all nine cases. The additional native face decomposition check passed **2 of 9** (Blunt NACA 0012, Snapped sphere). No written mesh had a defective boundary edge, pinched boundary point or missing, empty or unmapped patch. These are targeted tests. They do not qualify a release.

The build under test and 3d3ceb8 used identical input geometry hashes, byte-identical meshDict files and the same GUI paths. The following rows use 32 requested threads. The NACA tip ran three times because the process sampler initially missed the thread environment during startup. All three had identical mesh hashes, failure records and trial counts. The final run captured all thread settings. A failure is identified by patch and 3D face centre rounded to eleven decimal places in metres. A moved failure counts in both columns.

| Geometry | Path | Before | After | Internal | Boundary | Removed | New |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| Propeller 2.0 (VP1304) | Cut cell | 2,154 | 2,153 | 1,601 | 552 | 1 | 0 |
| Propeller 1.0 | Cut cell | 1,389 | 1,389 | 1,261 | 128 | 0 | 0 |
| Rotor 37 | Snapped | 279 | 279 | 215 | 64 | 0 | 0 |
| Airfoil | Cut cell | 38 | 38 | 37 | 1 | 0 | 0 |
| NACA 0012 tip | Cut cell | 72 | 72 | 62 | 10 | 0 | 0 |
| Small propeller | Cut cell | 68 | 68 | 50 | 18 | 0 | 0 |
| Elbow | Snapped | 40 | 40 | 33 | 7 | 0 | 0 |
| Blunt NACA 0012 | Cut cell | 0 | 0 | 0 | 0 | 0 | 0 |
| Snapped sphere | Snapped | 0 | 0 | 0 | 0 | 0 | 0 |

The [previous three-column repair](CONNECTED_EDGE_REPAIR.md) reduced the combined count from 4,044 to 4,040. This change took it from 4,040 to 4,039. Extending the same search further has a low measured return. Automatic acceptance still requires the written mesh to pass.

## Code review and changes

Both paths already reached regenerateLayers and the existing one-column, pair and three-column repairs. They already handle fan caps, unequal row counts, some wall subdivisions and hybrid transitions. A two-intersection surface cut and the seven-polygon blade study did not provide a corresponding through-layer volume repair.

* The final fallback in cartesianMeshGeneratorStacks.C uses variableWallFront.H. It follows same-patch open paths of 2–12 columns. It favours edges that must change to fit the named surface. A buried failed side can now be located by tracing other faces of its incident cells. The first row can be healthy.
* A backward pass rejects incompatible combinations on the surface. Each shared edge gets one or two projections. Unchanged edges are screened before the denser search. Projected displacement is limited to 5% of the square root of the smaller parent area. Child edge midpoints and centres must lie within 5% of the square root of the child area. Each footprint has a 2% area budget. These samples do not certify the surface everywhere.
* Proposals carry common vertex labels through staggered panels and rebuild the cells down to a shared transition. Original outline points stay fixed. Quality checks use recomputed centres. Each closing strip contributes opposite signed volume on its two sides. Summed absolute footprint sweep is capped at 5% of rebuilt layer volume and the net residual at one part per million of the original region. Wall-normal centre distances must stay within 80–120% of the originals.
* Every touched cell must survive the local checks. Overlapping proposals are committed in stable order. The OpenMP search uses private caches and point ranges. Publication and final native checks remain separate.
* This is a bounded search. It considers up to 1,024 shorter and 1,024 longer paths per invocation, up to three common stops and a single optional dividing chord per wall. It cannot bridge arbitrary branched paths, closed loops, incompatible patch seams or missing layer connectivity. A common interface may contain intermediate panels without a layer ending on either side. The walker requires a unique reciprocal panel and matching rails before continuing. Protected faces and cell subsets remain protected.

## Retained repair passes

| Geometry | Groups | Longest | Surface fits | Trials | Accepted | Two-point wins | Local gains | Team | Stage (ms) |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| Propeller 2.0 (VP1304) | 1,168 | 11 | 368 | 12,462 | 1 | 1 | 1 | 32 | 1,313 |
| Propeller 1.0 | 974 | 12 | 586 | 16,508 | 0 | 0 | 0 | 32 | 834 |
| Rotor 37 | 377 | 10 | 177 | 4,692 | 0 | 0 | 0 | 32 | 79 |
| Airfoil | 112 | 12 | 58 | 732 | 0 | 0 | 0 | 32 | 34 |
| NACA 0012 tip | 70 | 2 | 15 | 372 | 0 | 0 | 0 | 32 | 15 |
| Small propeller | 57 | 3 | 51 | 1,323 | 0 | 0 | 0 | 32 | 19 |
| Elbow | 44 | 12 | 7 | 182 | 0 | 0 | 0 | 32 | 18 |
| Blunt NACA 0012 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 |
| Snapped sphere | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 |

Of 2,802 proposed groups, 1,262 had a surface fit. The mesher accepted one repair in 36,271 trials. It placed two points along one edge between two 13-row columns on VP1304. The written mesh lost one failure on bladeEdges. The other eight meshes matched the previous build byte for byte across the five mesh files. Stage times include discovery and evaluation across passes. Applying accepted edits and renumbering are counted in full mesh time. Rejection counts identify the first failed check. Several trials may target one defect.

## Blade foot

The nearest failed boundary face is 62.35 µm from the earlier velocity spike. Its cell volume divided by face area is 6.07 µm. The normal source offset is 40.24 µm. The source segment crosses 4 internal faces, which can include sides. Proximity alone cannot establish the cause of divergence.

The surface search can fit the seven blade polygons in isolation. In the actual mesh, the old panel walk stopped after E. Allowing multiple panels between the same two cells gets through F. The first six columns can reconnect at row counts 10, 13, 10, 10, 12 and 8. The only measured stop between F and G needs nine rows in F and one in G. That requires row 11 in D, where the panels between C and D cross the proposed stop. A read-only trace found eight compatible stops for A through F and none across all seven. Further sampling of edge points alone cannot resolve this mismatch with the existing transition cells.

## Could a direct merge clear the rest?

A wall has no second fluid cell to join. Removing it opens the domain. Moving the wall to a different face changes the fluid region and can erase the feature being measured. In a separate numerical feasibility screen with the old wall polygon and wall spacing limits, 148 out of 552 boundary faces were classified as incompatible even with a freely chosen cell centre. 124 were inconclusive. A feasible centre need not be realizable by a cell.

For the 1,601 internal failures, tests/tools/screen_cell_joins.py evaluated each of 1,542 distinct owner–neighbour pairs independently on the final mesh. The screen temporarily omits every shared interface, recomputes volume and centre and examines the outer shell. The categories below overlap.

| Screen | Pairs |
| --- | ---: |
| New fan or common-base sign failure | 918 |
| Any remaining fan or common-base sign failure | 1,035 |
| Outside the ±20% wall spacing band | 1,013 |
| Worse non-orthogonality beyond 70° | 945 |
| Lower interpolation weight below 0.05 | 814 |
| Higher skew beyond 3.5 | 907 |
| Invalid local shell | 0 |
| No rejection under these tests | 0 |

No pair cleared every measured check with a clean exterior. Two pairs passed the sign, spacing, weight and angle checks but failed skew. Three others cleared the shared interface without a new sign failure or another measured violation, leaving one existing failed face each. This finding concerns one pair at a time. The screen omits protected sets, small positive quality margins and mesh-wide topology checks. The production mesher already attempts pair joins and larger joined groups of up to eight cells. This diagnostic never changes a mesh.

The next experiment should replace the transition cells at the blade root. Reuse existing surface and hybrid-cell machinery, allowing neighbouring columns to finish at different heights. Preserve the named source patch and regenerate its layers if the original transition cannot be joined safely. A physical wall must remain closed even where a layer terminates. Reject trials that breach named boundaries, shape, spacing or cell quality constraints. Track lost layer area explicitly.

## Wall fidelity

| Patch | Previous area error | Current area error | Layered (%) | Full count (%) | Median first height (µm) |
| --- | ---: | ---: | ---: | ---: | ---: |
| Rotor 37 / blade_1 | -16.51196% | -16.51196% | 85.3270 | 2.8647 | 2.9338 |
| Rotor 37 / blade_4 | -23.50942% | -23.50942% | 76.4217 | 0.2960 | 2.8597 |
| Propeller 2.0 (VP1304) / bladeEdges | -0.00021% | -0.00021% | 99.3559 | 77.3022 | 3.2245 |
| Propeller 2.0 (VP1304) / bladeThin | -0.17278% | -0.17278% | 98.6001 | 71.4633 | 1.8021 |
| Propeller 2.0 (VP1304) / blades | -0.05325% | -0.05325% | 99.2249 | 81.4845 | 14.9772 |
| Propeller 2.0 (VP1304) / hub | -0.03378% | -0.03378% | — | — | — |

The patch audit compares written boundary area with the named source. Rotor 37 still loses substantial area on blade_1 and blade_4. Treat snapped blade geometry as unresolved even if the native face test clears in a future build. Layer coverage is area-weighted. A correct patch name alone provides no guarantee of wall fidelity.

## Timing

Whole-mesh and GUI runs are single measurements. Mean CPU is CPU seconds divided by elapsed meshing seconds. GUI time includes OpenFOAM checks. Source audits and independent diagnostics run afterwards.

The historical nine-case total was 930.52 seconds. The latest total is 1,071.52 seconds (+15.2%). The new search accounts for 2.312 seconds in these runs. A large part of the difference is in existing stages before this search runs. VP1304 template generation rose from 162.73 to 179.34 seconds. Irregular region and neighbour repairs took 67.25 and 56.66 seconds on this run, averaging 1.51 and 1.61 CPU cores respectively. These are candidates for a separate performance investigation. Timings for nested stages overlap.

### Back-to-back GUI controls

These 32-thread runs used the earlier mesher, the new one twice, then the earlier one again. Case order alternated. Both the five-file mesh hash and the native failure file hash matched in each comparison. Two runs per build only give a rough comparison. Two new-build process snapshots in these controls lack GOMP_SPINCOUNT. The mesher normally sets this on startup by re-executing itself. All runs reached 32 threads.

| Case | Old runs (s) | New runs (s) | Old mean (s) | New mean (s) | Change |
| --- | ---: | ---: | ---: | ---: | ---: |
| Small propeller | 15.46, 15.27 | 15.52, 15.01 | 15.37 | 15.27 | -0.7% |
| Elbow | 49.62, 49.87 | 48.96, 49.88 | 49.74 | 49.42 | -0.7% |

### Thread sweep

| Case | Threads | Peak team | Mean CPU | Repair (ms) | Mesh (s) | GUI (s) | Failures |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| Small propeller | 1 | 1 | 1.0 | 157 | 44.51 | 57.03 | 68 |
| Small propeller | 8 | 8 | 3.49 | 27 | 16.25 | 27.38 | 68 |
| Small propeller | 16 | 16 | 4.8 | 21 | 14.72 | 25.24 | 68 |
| Small propeller | 32 | 32 | 6.27 | 19 | 13.12 | 22.57 | 68 |
| Elbow | 1 | 1 | 1.0 | 45 | 113.53 | 118.74 | 40 |
| Elbow | 8 | 8 | 3.71 | 11 | 35.24 | 39.38 | 40 |
| Elbow | 16 | 16 | 4.74 | 12 | 38.04 | 41.8 | 40 |
| Elbow | 32 | 32 | 5.33 | 18 | 49.88 | 53.41 | 40 |
| Propeller 1.0 | 8 | 8 | 2.49 | 1,132 | 265.02 | 342.13 | 1,389 |
| Propeller 1.0 | 32 | 32 | 4.97 | 834 | 225.28 | 303.82 | 1,389 |

* Small propeller had identical mesh hashes, native failure records and repair decisions at all 4 tested thread counts.
* Elbow had identical mesh hashes, native failure records and repair decisions at all 4 tested thread counts.
* Propeller 1.0 had identical mesh hashes, native failure records and repair decisions at all 2 tested thread counts.

All 27 focused native cases passed, including protected-region rollback and the oversized group refusal. The seven-column fixtures cleared six twisted panels each, covering straight, buried, uneven and subdivided configurations. The 26 Python tests covered wall offsets, cavity geometry, the merge diagnostic and solver verdicts. The GUI test switched paths and layer controls, checked current and older reports, saved and discarded settings and created a case.

The synthetic grid has 96 independent groups, 432 columns and 1,728 initially failed faces. Repair adds 24 cells. The five output mesh files must match the serial run byte for byte. Times include publishing and renumbering. The one run at four threads is a functional check.

| Threads | Runs | Fastest (ms) | Median (ms) | Slowest (ms) | Relative to serial |
| --- | ---: | ---: | ---: | ---: | ---: |
| 1 | 5 | 134.78 | 136.59 | 139.86 | 1.00× |
| 8 | 5 | 28.84 | 31.00 | 31.91 | 4.41× |
| 16 | 5 | 25.50 | 25.87 | 27.92 | 5.28× |
| 32 | 5 | 25.23 | 25.65 | 27.42 | 5.33× |


## Reproduction

Use OpenFOAM 14 and the GUI to prepare and mesh each selected geometry. Enable CFMESH_TIMINGS=1 and CFMESH_TRACE_STACKS=1 for the GUI server. The mesher uses GOMP_SPINCOUNT=2000. Open Quality to inspect the retained repair stage and native verdict. All 62 regression dictionaries passed schema validation. These 62 settings checks did not generate meshes.

Run the focused tests against the same build and point the read-only diagnostics at a serial VP1304 run containing the written mesh and the native failure list.

```bash
GOMP_SPINCOUNT=2000 TESSERA_SHARED_THREADS="4 8 16 32 1 32 16 8 8 1 16 32 8 16 1 32 32 16 8 1" bash tests/tools/check_cavity_refill.sh build-of14
OPENFOAM_VERSION=14 python3 tests/gui/check_mesh_path.py --build build-of14
python3 tests/tools/test_wall_offsets.py
python3 tests/tools/test_mesh_verdict.py
python3 tests/tools/test_cavity_constraints.py
python3 tests/tools/test_cell_joins.py
python3 tests/schema/check_schema.py
python3 tests/tools/screen_cell_joins.py "$case" > joins.csv
python3 tests/tools/diagnose_cavity.py "$case" > constraints.csv
python3 tests/tools/trace_wall_offsets.py "$case" > offsets.csv
```

## Measurements

[Controls](variable-layer-controls.csv) · [Profile](variable-layer-profile.csv) · [Results](variable-layer-results.csv) · [Rejections](variable-layer-rejections.csv) · [Walls](variable-layer-walls.csv) · [Trials](variable-layer-trials.csv) · [Changes](variable-layer-changes.csv) · [Fixture](variable-layer-fixture.csv) · [Blade](variable-layer-blade.csv) · [Joins](variable-layer-joins.csv)
