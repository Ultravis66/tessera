# Seven targeted mesh repairs

This follows the [ranked wall audit](WALL_FIDELITY.md#what-is-worth-trying-next). The reference revision is `9cb0d7f` on `mesher/robust-walls`. The results are development tests. The mesh release gate, source geometry, repair tolerances and solver gate are unchanged. No flow runs were used to decide which repairs to keep. The [run data](seven-repairs.csv) include repeat tests, the reference and a rejected smoothing variant. Each row records the source and settings hashes, worker use, memory, elapsed generation time, checks and boundary component counts. The two paths were exercised through the GUI. The complete 62-case matrix has not been repeated for these changes.

## What was already connected and what changed

1. **Shared quadrilaterals.** [The layer builder](../source/meshLibrary/utilities/cutCell/cutLayerColumns.H) checks eligible caps. Column splitting already tests diagonal choices, and the cavity join checks every surviving panel. Two later steps could still trade one failed face for another. For cut cells and snapped `legacyEnhanced` layers, [smoothing](../source/meshLibrary/utilities/smoothers/geometry/skewnessSmoother/skewnessSmoother.C) now checks the previous and proposed failure sets using both actual centres during the line search. On both paths, [fan repair](../source/meshLibrary/cartesianMesh/cartesianMeshGenerator/cartesianMeshGeneratorQuality.C) drops local splits that break a previously healthy shared quad, even if the cell total improves. A column split may still create an intermediate failure. The final written check remains necessary.
2. **Tall receivers.** Existing row restoration needs complete side panels. At a terminating end of a [variable front](../source/meshLibrary/cartesianMesh/cartesianMeshGenerator/variableWallFront.H), a single tall band can span the entire seam. After a failed clearance check the planner can now insert [a cap](../source/meshLibrary/cartesianMesh/cartesianMeshGenerator/receiverCut.H) using the existing side edges. It tests a closed cycle, the complete stitched mesh, wall spacing, combined volume and the smaller child's share. This is limited to one receiver per trial. It cannot move the far side of the surrounding core.
3. **Long layer-stop walls.** [The single chord and centre fan](../source/meshLibrary/cartesianMesh/cartesianMeshGenerator/cartesianMeshGeneratorTopology.C) already exist. [Staggered panels](../source/meshLibrary/cartesianMesh/cartesianMeshGenerator/staggeredPanels.H) try up to six three-panel layouts on two opposed straight runs. Each keeps the complete outer rim. The two chords must fit the named input, with a recomputed owner, closed shell and quality checks. No thin strips are forced against a tall cell.
4. **Interior cavities.** Existing refill methods include two poles, joined cones and dividers. [Three independent interior vertices](../source/meshLibrary/cartesianMesh/cartesianMeshGenerator/independentDivider.H) are tried after the cheaper methods on a two-cell cavity with a simple rim. Each hub moves under the signed-volume constraints of its incident tetrahedra. The candidate must satisfy tests against recomputed centres, all exterior neighbours, face addressing and total volume. This is a bounded local construction for star-shaped projections.
5. **Wall footprints and first rows.** Source chords, facet hubs and inset rings already existed. The previous ring extrusion needed two identifiable bands. [The new triangulation](../source/meshLibrary/cartesianMesh/cartesianMeshGenerator/wallTriangulation.H) projects three hubs to the named source. It clips local input triangles against each child prism and checks projected coverage, normal changes, distance and competing surfaces. A matching cap permits one or two rows of extrusion. Otherwise the attempt keeps the polyhedral owner and replaces only its wall. The full shell, swept volume and first-cell distance must pass before publication.
6. **Snapped area loss.** The final [named area and extent comparison](../source/meshLibrary/cartesianMesh/cartesianMeshGenerator/snappedPatchFidelity.H) already ran. The new trace follows assignment, projection, feature motion, untangling, reassignment, edges and layers. [Alternative labels](../source/meshLibrary/utilities/surfaceTools/edgeExtraction/edgeExtractor/coverageTransfer.H) are limited to an unbranched run of faces between two wall regions. Both area errors must decrease and the new surface fit must improve. Junctions, gaps, sharp or marked edges and other boundary types are excluded. No vertex or volume changes during reassignment. A deficit shared by every patch cannot be fixed by relabelling.
7. **Shared CAD partitions.** The shared-edge, connected and variable-length paths had a same-label assumption. [The seam test](../source/meshLibrary/cartesianMesh/cartesianMeshGenerator/cadPartition.H) requires a continuous chain of common source edge indices, opposite winding, smooth normals, no explicit feature mark and two wall patches. New edge points lie on this chain. Each side is evaluated against its own region list, including after a path reverses. The original patch IDs remain separate. A geometric coincidence alone cannot join disconnected sheets.

All seven items run within the existing quality and geometry conditions. In particular, a pass that still has a maximum skewness of 4 or higher after stack repair skips the later neighbour and cavity stages. This protects the refinement sites. The same limit can prevent a heavily distorted snapped mesh from reaching those methods. The diagnostic traces are optional. The repairs do not require the trace flags.

## Reading the diagnostics

Set `CFMESH_TRACE_QUADS=1` for an additional assembly scan and geometry histories. The trace counts exact, orientation-independent corner coordinates. A face that moves can appear as a new geometry. A separate sample of up to 4,096 pairs associates damaged faces with healthy neighbouring quads. Three matching corners allow a moved vertex, with ambiguous matches discarded. A subdivision can still reuse three corners, so these associations are diagnostic only. The sample is deterministic and is not a random population estimate.

Set `CFMESH_TRACE_PATCHES=1` for per-stage snapped patch measurements and `CFMESH_TRACE_STACKS=1` for detailed front and seam reports. Intermediate area and bounding-box extent do not establish local surface accuracy. Compare the final written mesh and the separate surface audit. A missing or changed area on a narrow patch warrants local inspection.

## Full VP1304 observations

The OpenFOAM 14 test used the validation MRF geometry with its original cut-cell offset settings, including 14 requested layers on the three blade patches. The GUI ran both ordinary and strict checks before reporting a verdict.

- At the first recorded assembly scan 114,373 shared quadrilaterals failed. The first bulk repair reduced that to 5,151. One subsequent folded-column split lowered its local total from 1,498 to 1,254 but introduced 380 new failing quad geometries. Only one of those geometries remained in the final internal quad count of 943. This does not identify the original cause of all 943.
- At the blade-foot location `(-0.016865865 -0.027296054 -0.025992704)` m the seven columns had 1, 9, 12, 10, 10, 13 and 10 rows. Previously all 48 layouts stopped at movement clearance. With the new receiver there were 9 surface, 24 volume and 15 spacing rejections. The first rejected distance was 40.08 µm against 68.31 µm originally. On all sites together 124 of 184 trials closed a cap, with zero accepted. A closed cap alone does not preserve the layer.
- Of 942 staggered layouts, six reached the full owner test and none passed. At 426 remaining wall sites, 398 alternative triangular layouts were tested and none passed source screening. No boundary concession was made for either result.
- Two of 1,378 three-point layouts passed. Overall interior repartition still cleared 14 failures, the same total as the reference. The two new successes cannot be counted as two additional net improvements.
- Of 3,167 unique cross-label mesh edges examined across all strip planners, only two were compatible. Neither produced a committed repair. This count has a wider scope than the original 739 front stops.

## Written-mesh comparison

The reference and revised cut-cell VP1304 runs used identical input surface and mesh dictionary hashes. Both passed ordinary `checkMesh`, with no defective boundary edges or pinched boundary points. Both were held by the stricter `meshFaceTets` check. The GUI read back `REVIEW(face-tets)` on the written mesh. The timing includes optional tracing on the new build. The small change in runtime is a single-pair observation.

| VP1304, 32 threads, OpenFOAM 14 | Reference | Revised |
|---|---:|---:|
| Cells | 14,096,766 | 14,096,984 |
| Failing faces | 2,153 | 2,145 |
| Affected cells | 2,896 | 2,887 |
| Internal failures | 1,601 | 1,603 |
| Hub | 18 | 18 |
| Main blades | 262 | 260 |
| Blade edges | 159 | 153 |
| Thin blade region | 113 | 111 |
| Failed both centre and base tests | 1,333 | 1,317 |
| Failed base only | 589 | 611 |
| Failed centre only | 231 | 217 |
| Interpolation weight below 0.05 | 4,601 | 4,589 |
| Faces over 70° non-orthogonality | 5,435 | 5,436 |
| Maximum non-orthogonality | 81.241° | 81.253° |
| Maximum skewness | 3.49999 | 3.50000 |
| Mesh generation | 484.05 s | 496.35 s |
| Wall volume reconstruction | 3.811 s | 3.789 s |
| Interior repartition | 0.402 s | 0.384 s |
| Peak resident memory | 33.02 GiB | 33.06 GiB |

A mutual nearest-centre comparison within 1 µm on the same patch found 531 matching boundary failures and 1,245 matching internal failures. Counts can change because a site moves or changes topology. The nearest failing face centre to the earlier velocity spike at `(-0.018910512 -0.028465706 -0.024132005)` m is still on the blades, 62.35 µm away. Proximity is not proof of causation.

All eight patches were present and mapped. The median layer count was 14 on each blade patch. Coverage at the full requested count is lower than coverage with any layers.

| Patch | Area with layers, revised | All 14, reference | All 14, revised | Revised area error |
|---|---:|---:|---:|---:|
| blades | 99.225% | 81.484% | 81.488% | −0.0533% |
| bladeEdges | 99.356% | 77.302% | 77.320% | −0.0002% |
| bladeThin | 98.600% | 71.463% | 71.460% | −0.1728% |

The independent [boundary audit](../tools/summary/boundary_audit.py) samples the distance to the corresponding named region. Input-to-mesh 99th percentiles were 26.56 µm on blades, 53.32 µm on bladeEdges and 16.33 µm on bladeThin. The maxima were 6.04, 10.04 and 2.09 mm respectively, essentially unchanged. These are patch-specific distances. A patch junction or a region omitted by triangulation can contribute to an outlier. The audit reported 9, 0 and 66 untriangulated or degenerate faces on those three regions. These observations merit inspection even with small net area errors.

## Test method and safeguards

All case meshes in this study were launched from a separate local GUI in the test workspace. Browser automation opened the case, verified the meshing path and layer method, selected the build and thread count, ran the mesher and inspected Quality. The synthetic cavities are deliberately malformed inputs to a native repair harness. They exercise individual operations directly. A harness success is not evidence of a complete production mesh.

The first completed snapped VP1304 comparison finished with one skewness failure in ordinary `checkMesh`. This exposed a reporting gap. The runner skipped the independent test, so the intermediate counts did not describe the written mesh. The native test was run separately on those files before cleanup. The revised [runner](../tests/tools/run_mesher.sh) also runs it after a single skewness failure when the ordinary check exits normally, reaches `End` and explicitly confirms sound addressing, volumes, face areas, pyramids and non-orthogonality. The ordinary failure is binding even if the additional test reports zero faults or crashes. Earlier reports are cleared on every invocation. The solver gate still requires a current pass. Quality now has a visible snapped comparison warning when the final repair invalidates the earlier measurement.

The independent audit accepts `--probe-worst`. It records the nearest triangulated mesh patch and distance at each input region's worst named interior sample. A much closer patch suggests checking the label or junction. Opposite sheets can also be close. This single probe does not replace the full named-surface or gap checks.

To exercise the repair harness after building each version, set `TESSERA_SHARED_THREADS="8 32"` and run `bash tests/tools/check_cavity_refill.sh build-of14` or the equivalent with the OpenFOAM 13 build directory. The harness regenerates the damaged inputs, uses the ordinary and native checks on the repaired cases and compares all five mesh files against one thread on four batches. The rollback and oversize cases must decline the change. The shared partition test retains both labels and areas. The separate wall tests cover both a retained polyhedral owner and a reconstructed first row.

## Snapped smoothing experiment

The snapped layer cube exposed a regression. With both new protections active, the first refinement choices changed and four failures remained on every team size. The original case passed. A controlled OpenFOAM 14 GUI comparison changed one rule at a time on the same input at 32 threads. Every trial retained final validation and the late fan checks.

| Initial smoothing protects quads | Bulk fan splits protect quads | Failures by pass | Written cells | Strict verdict |
|---|---|---|---:|---|
| Yes | Yes | 9, 4, 4, 6 | 74,403 | Review |
| No | Yes | 9, 4, 1, 0 | 81,314 | Pass |
| Yes | No | 9, 4, 4, 6 | 74,403 | Review |
| No | No | 9, 4, 1, 0 | 81,301 | Pass |

The retained snapped `constraintPlanner` path uses the second row. Before bulk splitting, a temporary quad failure can be resolved by the rest of the pipeline. The added veto in that early line search changed later refinement sites. The original displacement, skew, non-orthogonality, volume and rollback checks remain active. The temporary experiment switches were confined to the test build.

The snapped sphere with `legacyEnhanced` layers passed on both builds with 22,584 cells. On snapped VP1304 with that architecture, removing the early smoothing guard worsened the result. The guarded trial had one skewed face and 9,291 strict failures. Without it the final mesh had two skewed faces, maximum skewness 5.3153, 9,508 failures and 11,348 affected cells. Both trials required review of the changed surface. We retain the early check for `legacyEnhanced` layers and cut cells. The original `legacy` snapped early smoother is unchanged. These observations are limited to the tested geometries.

## Targeted GUI checks

The comparison column uses the earlier [readiness cases](mesh-readiness.csv) and the more recent [wall audit](WALL_FIDELITY.md). Failure counts are unique faces after writing. A review still blocks automatic simulation.

| OpenFOAM 14 at 32 threads | Earlier failures | Revised failures | Internal / boundary | Cells | Verdict |
|---|---:|---:|---:|---:|---|
| Snapped layer cube | 0 | 0 | 0 / 0 | 81,314 | Pass |
| Offset propeller control | 68 | 66 | 48 / 18 | 515,826 | Review |
| Sheet propeller control | 152 | 152 | 12 / 140 | 470,277 | Review |
| Airfoil with cut cells | 38 | 38 | 37 / 1 | 97,760 | Review |
| Rotor 37 snapped | 279 | 278 | 214 / 64 | 473,843 | Review |
| Narrow slot snapped | 0 | 0 | 0 / 0 | 11,160 | Pass |
| Narrow slot with cut cells | 0 | 0 | 0 / 0 | 19,223 | Pass |

The two small propeller controls are separate from VP1304. Each GUI run had a separate audit of the written boundary. Matching cell counts alone do not establish matching geometry. The airfoil retained its earlier mesh hash. The sheet propeller has the same failing face count with a different hash. Both its archived and revised boundary audits found 49 boundary components for two on the source. This unresolved mismatch also warrants review.

On the slot, all 1,772 snapped paths reached the lid through six cells. Of 2,143 cut-cell paths, 2,135 reached it through 8 to 17 cells. Eight missed. The optional gap count is a separate measurement. A strict pass does not ensure every path reached the other patch.

Rotor 37 still has 783 displaced wall faces. On the kept pass, `blade_4` retained 78.94% of its input area at the first assignment, 78.60% after projection, 78.60% after feature snapping, 73.30% after untangling, 75.21% after reassignment and 75.26% after layers. None of the six assignment stages across three passes had a donor that could improve both named areas. The written audit measured losses of 16.51% on `blade_1` and 23.51% on `blade_4`, essentially unchanged. At the worst input samples the distance to the corresponding mesh patch was 1.948 and 2.699 mm. The nearest triangulated mesh surfaces there were `periodic_2` at 0.225 mm and `periodic_1` at 0.189 mm. Inspect how the periodic junction clips or labels the blade before adding more layer trials. These distances alone cannot establish which patch should occupy the sample.

## Thread scaling

These are elapsed mesher seconds on this workstation, one heavy job at a time, with timing and geometry traces enabled. They exclude browser startup, the independent checks and the boundary audit. All three runs of each case matched by mesh hash within OpenFOAM 14. The process samples recorded all 32 workers doing work on both 32-thread runs.

| Case | 1 thread | 8 threads | 32 threads | Speedup at 32 |
|---|---:|---:|---:|---:|
| Small offset propeller | 45.91 | 16.41 | 15.88 | 2.89× |
| Snapped layer cube | 57.07 | 20.76 | 27.66 | 2.06× |

The offset propeller repeated at 16.16 and 15.44 s in subsequent builds, yielding the same hash. The cube was fastest at eight. At 32 the surface and layer stages took longer. The measurements do not separate scheduling, synchronization and memory costs. These are individual timings. They do not establish an optimal team size for other inputs.

The full cut-cell VP1304 trial reached 32 active workers and averaged about 9.7 CPU cores. Its 53.77 s irregular-region repair and 45.14 s neighbour repair averaged 1.44 and 1.51 cores. Both still mutate one shared mesh. Simply threading their outer loops risks conflicting point writes, stale centres and order-dependent repairs. The new wall planner took about 2 ms. The existing parallel wall volume phase including the new planner took 3.79 s. To shorten the long stages, first isolate disjoint point and cell sets, evaluate each fit on local data, then recheck overlapping proposals in deterministic order.

### Native repair timings

The 33 fixture checks passed on both OpenFOAM versions. They consist of 31 repaired cases with clean ordinary and native checks plus two expected refusals. A focused subtest at the top wall of the coupled fixture assigned the central face to a better fitting label. The marked-edge and non-wall controls kept every original assignment. The table gives single-run OpenFOAM 14 repair times in milliseconds for the four batches that compare every output file.

| Native fixture | 1 thread | 8 threads | 32 threads |
|---|---:|---:|---:|
| 144 pairs | 23.33 | 8.69 | 21.71 |
| 144 triples | 65.89 | 18.60 | 25.06 |
| 96 variable groups | 138.93 | 31.80 | 36.81 |
| 144 transitions | 98.37 | 23.22 | 23.82 |

For these small batches, eight threads were often faster than 32. For both versions, the one-thread outputs of these four batches matched the eight- and 32-thread outputs byte for byte. These small tests do not measure the throughput of a complete meshing run.

## Matched coarser VP1304 comparison

The 32-thread OpenFOAM 14 comparison used the same FMS and doubled all eleven background and local mesh size entries to limit peak storage and memory demand. The dictionaries in these two test copies differ only in the layer architecture. The GUI selected `offsetLayers` for cut cells and `legacyEnhanced` for snapped. Both requested 14 layers on each blade region. This also changes how the layers are constructed. A difference cannot be attributed solely to clipping versus snapping.

### Cut cells on the coarser settings

The single retained pass took 353.82 seconds. The written mesh had 3,754,244 cells, maximum skewness 3.5123 and no ordinary failures. The native check found 4,084 failing faces affecting 4,937 cells. Of these, 3,260 were internal, 454 on `bladeThin`, 250 on `blades`, 108 on `bladeEdges` and 12 on `hub`.

The [sector repair](../source/meshLibrary/cartesianMesh/cartesianMeshGenerator/cartesianMeshGeneratorEdges.C) separated 42 of 99 four-sided boundary edges. All 57 remaining edges have four incident boundary faces and balanced orientations. The independent audit counted four connected boundary components against two on the source. The original-resolution cut mesh had two components and zero defective edges. The primary `REVIEW(face-tets)` verdict does not display every reason for rejection.

Grouping the 57 edges by shared point IDs gives five connected groups. Coordinates are the means of the edge midpoint coordinates in each group, in millimetres.

| Edges | Patch pair at the ends of the face list | x | y | z | Mean radius about x |
|---:|---|---:|---:|---:|---:|
| 14 | bladeThin / bladeThin | −24.447 | −104.835 | −51.079 | 116.616 |
| 14 | bladeThin / bladeThin | −24.396 | −103.583 | −50.580 | 115.273 |
| 14 | blades / bladeThin | −11.821 | 44.665 | −116.695 | 124.951 |
| 1 | blades / bladeThin | −9.613 | 49.369 | −114.827 | 124.990 |
| 14 | bladeThin / bladeThin | −23.230 | −85.580 | 85.419 | 120.915 |

The repeated length matches the request for 14 rows. To determine when the contact is created, trace the same edges at the cut footprint, first extrusion, last extrusion and sector cleanup. Their lengths alone cannot identify the stage. The CAD partition repair is for smooth, connected two-sided regions. It must not relabel a four-face contact as a seam.

The largest regional distance also needs context. At the worst `bladeThin` input sample, the nearest `bladeThin` mesh face was 3.519 mm away. The nearest triangulated `bladeEdges` face was only 1.88 µm away. The worst `blades` sample was 12.375 mm from its own patch and 89.46 µm from `bladeThin`. Those comparisons flag naming or junction coverage for inspection. They do not justify ignoring the component or edge failures.

### Snapped on the coarser settings

The final GUI build generated 4,366,153 cells in 999.25 seconds. It reached 32 busy workers and averaged about 8.6 cores. At the retained first pass the thin blade patch held 93.37% of its source area after assignment, 91.29% after projection, 91.62% after feature motion, 87.86% after untangling, 96.70% after reassignment, 96.61% after edge processing and 96.62% after layers. The loss in inward extent before final cleanup was 4.47 mm. This is a bounding-box measurement.

| Candidate | Validity errors | Failing faces |
|---|---:|---:|
| First pass, kept | 1 | 9,270 |
| Second pass | 18 | 9,094 |
| Third pass | 10 | 9,621 |

The final validity repair changed the surface. The GUI correctly suppressed the earlier surface figures and requested a new comparison. Ordinary `checkMesh` failed on one face with skewness 4.79282. The additional test now ran automatically and Quality showed 9,291 failing faces affecting 11,135 cells. The initial guarded trial and this final replay had identical hashes over all five written mesh files. The failures split into 7,132 internal faces and 2,159 boundary faces, including 1,440 on `bladeThin`. There were no defective boundary edges or pinched points. Neither this run nor the alternative smoothing run was suitable for validation.

The new independent audit of the written boundary found two components and all eight patches. Thin blade area was 3.031% below the input. The worst sample on that input region was 46.246 mm from its own label and just 95.67 µm from the mesh hub. This does not establish a 46 mm physical hole. At the other end of the blade the one high-skew triangle had its centre near `(9.894, −119.734, 23.599)` mm. There were 23 native failing face centres within 1 mm of it. These are different locations.

## What to pursue next

1. Trace the four coarse cut-cell chains from the surface into the layers. Compare a pre-extrusion separation or local change to the layer footprint with the existing sector split. Require the source component count, clean edge and point checks and no additional loss of blade area.
2. On snapped VP1304, isolate the tip neighbourhood and the thin-blade to hub boundary separately. Test the tip before smoothing and after the final validity repair. Compare named and nearest-surface distances on the hub junction. The Rotor 37 periodic contacts are a useful second control for attribution.
3. On the production cut-cell mesh, 1,603 of the 2,145 failures are internal. Across all failures, 935 of 1,368 connected groups are single faces. Focus first on the incident owner and neighbour geometry at these sites. The seven-column receiver still needs more freedom beyond its fixed outer shell. Enlarging every cavity has no demonstrated benefit here.

The production-size cut result comes from the build with all seven mechanisms, before the later snapped-specific changes and diagnostic reporting fix. Its cut-cell smoothing and repair selections are unchanged. The final binary was checked on both paths, including the 32-thread offset control and the coarser snapped VP1304. The coarser cut run used the same cut path before restoring the early guard for enhanced snapped layers. Full-resolution snapped VP1304 was not run. The two coarser runs and the production-size cut run remain blocked. No CFD or full-suite release claim follows from these experiments.
