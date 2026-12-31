# Wall fidelity and the remaining face failures

Development review on 21 December 2026, starting from `841aff7`. The [repair inventory](MESH_REPAIR_INVENTORY.md) lists both paths, all documented controls, automatic operations, inactive branches and experiments. The [layer notes](LAYER_TRANSITIONS.md) and [gap measurements](GAP_PRESERVATION.md) give the geometry and reproducible tests.

**Keep zero strict failures as the acceptance target.** These failures concern the cell decomposition used by OpenFOAM. A small wall displacement on a flat panel is a different issue. The existing limited flat-wall concession leaves the decomposition test intact. Deleting a boundary face opens the fluid region. Joining neighboring cells changes their centres and can invert another face. A valid replacement has to close the entire local region.

This review used focused mesher development cases and saved diagnostic reports. No flow run or new full regression is part of it. A separate full OpenFOAM 13 and 14 comparison with wall audits is still required for release.

## Where the repairs run

| Area | Earlier implementation | Change and limits |
|---|---|---|
| Boundary-layer transitions | Both paths already regenerated stacks and tried hybrid cells. A common stop could fail when the same column needed different heights at its two seams. | One interior column can now have seams that end a complete band apart. The bridge retains the original wall, perimeter and axial intervals. A rejected candidate leaves the original untouched. This does not handle branching junctions or several height changes at once. |
| Snapped fidelity | Corner and edge projection, constrained motion and quality retries already existed. They could accept severe patch loss on the first usable volume. | Detect narrow connected source patches before building the template. Add up to two refinement levels on eligible patches. Restore rectilinear T junctions with two coplanar labels. Check wall displacement and named areas on saved candidates. A late rescue with a changed boundary invalidates that measurement. |
| Gaps | Both paths already had named gap refinement and an optional independent acceptance policy. An adjacent return could dominate the nearest distance, and missing sheets were being credited during sizing. | Filter touching and tangential contacts during source sizing. Account for extraction losses, requested sheets and potential early termination. On snapped meshes require a connected crossing for gap-based layer caps. Keep explicit layer conflict protection at touching surfaces. |
| Diagnostics | Native face decomposition, edge and point checks and selected refinement suggestions were available. | **Quality** now shows the worst snapped patch, measured wall damage, gap coverage and counts of failed faces grouped by shared cells. Different faults can coexist. A face failure takes precedence in the status while the other measurements remain visible. |

### Snapped patch control

In **Setup → Other settings → Quality**, **Protect narrow snapped patches** is on by default in 3D. It applies in memory before octree creation. Turning it off leaves the independent surface check active. Existing explicit patch targets, global minimum size and the planner's footprint limits take precedence. The [eligibility rules](MESH_REPAIR_INVENTORY.md#protecting-narrow-features) are deliberately bounded. The source width is an area-to-span estimate. The preflight identifies risk before connectivity and cost screening.

The independent screen compares areas **after combining renamed source regions**. Less than half or more than twice the source area requires review. These provisional limits screen for gross loss. Engineering acceptance requires a case-specific tolerance. The log lists changes exceeding a factor of 1.02 in either direction. The bounding-box inset is a lower bound. A correctly sized area may still be displaced. The separate distance test uses typed walls to detect points on another type of boundary. Untyped inputs need special attention. Keep an independent two-way [boundary audit](../tools/summary/boundary_audit.py) on changed geometry.

## What the GUI tests found

### A narrow strip on the saw

Two source triangles form `patch006`. Its estimated width is 0.0481 m at a nominal 0.125 m boundary size. The same mesh was obtained with a manual 0.03125 m patch size and with automatic protection. Check values below refer to the written mesh. Source-to-mesh distances use the independent named-patch audit, in the geometry's units.

| Setting | Cells | Faces on strip | Strip area / source | Worst sampled source vertex distance | Worst sampled interior distance | Decision |
|---|---:|---:|---:|---:|---:|---|
| Disabled in the GUI | 434,689 | 22 | 39.02% | 0.95041 | 0.31878 | Review patch loss |
| Automatic, two levels | 438,433 | 386 | 104.61% | 0.30501 | 0.01259 | Pass |
| Manual, three levels | 441,593 | 1,194 | 104.97% | 0.12750 | 0.00446 | Failed regular mesh check |

The table uses the independent audit, which sums triangle areas after triangulating each polygon. **Quality** uses the magnitude of each face area vector. It reported 39.02% before and 103.70% after protection. The two area conventions differ on warped faces. Source areas also differed slightly, 0.132640 and 0.132642 m² respectively. Neither convention guarantees a correct tip.

The automatic result adds 0.86% more cells. At 32 threads the final protected run took 66.24 s against 45.95 s with protection off. The unprotected result lost most of the strip. A second quality pass repaired the six face failures of the first pass. Maximum non-orthogonality rose from 65.99° to 79.69°, five faces exceed 70° and one interpolation weight is 0.04134. The remaining tip distance and the extra retry matter. The three-level experiment still had three face failures and an aspect ratio over 1,900. These measurements are the reason for the two-level cap. No geometry or quality limit was relaxed.

### Thread sweep on the protected strip

Repeated GUI runs on OpenFOAM 14 used the same input. The numbers below are single measurements. GUI time runs through the automatic written checks. It excludes the separate boundary audit. The volume-preserving surface operation is included in meshing time, with 941 calls in each run. Its dependency levels allow independent points to move concurrently, with synchronization between levels.

| Requested threads | Meshing (s) | Surface operation (s) | Through GUI checks (s) | Meshing speedup | Average CPU cores during meshing |
|---:|---:|---:|---:|---:|---:|
| 1 | 129.21 | 13.74 | 149.19 | 1.00× | 1.00 |
| 8 | 53.02 | 12.22 | 71.46 | 2.44× | 2.74 |
| 32 | 66.24 | 14.36 | 83.78 | 1.95× | 4.29 |

All runs reached the requested thread count, passed and gave the same regression mesh hash (`ee82f843b2441…`) and patch measurements. The single-thread control predates the final scheduling change, which only changes teams above one. The two multithreaded runs used the final change. The case reached 32 active workers for parts of the run. The CPU averages are sampled process time divided by meshing wall time. Small sequential levels and the independent checks limit overall scaling.

With the original work scheduling and the narrow strip protected, the 32-thread run took 99.13 s, including 55.24 s in volume-preserving motion. Reusing the per-cell work array and requesting one worker per four independent points per level gave 68.45 and 76.13 s on two runs. The latter used 28.48 s for that motion. Raising the threshold to 32 candidates per worker gave the values in the table. The limit applies only inside this operation. The fastest of the tested teams on this mesh was eight. Larger meshes need separate measurements.

### A real collision zone on Rotor 37

In a rejected trial the new passage walk also replaced the explicit contact test. It reported no conflict points on the first pass. Strict failures fell from 279 to 275 while `blade_4` lost another 6.04% of its earlier meshed area. That is a regression. The final implementation checks explicit contact separately. It recovers 230, 228 and 230 contact points over the three passes and the archived mesh hash.

The retained mesh has 473,762 cells and 279 native failures. It also has 783 displaced wall faces, with a worst offset of 1.905 mm on `blade_2`, or 2.54 local grid cells. The audit finds area losses of 16.51% on `blade_1` and 23.51% on `blade_4`. The case explicitly sizes those blades. The automatic strip planner leaves those settings intact. The new transition code was reached on a three-column group with heights 1 and 2. It rejected the proposed surface before publishing a replacement.

### The two smaller propeller controls

The sheet case retained 152 failed faces on 470,277 cells. The offset case retained 68 on 515,801 cells. Neither produced a one-band transition trial in the first trace. Rechecking the offset case with the final counters enabled gave the same mesh hash and 68 failed faces in 47 groups. Those counts refer to two smaller geometries in the test library. They must be kept separate from the full VP1304.

### VP1304 at production size

The first OpenFOAM 14 GUI run on the 32-thread offset-layer setup tested the one-band transition. The 14,096,766-cell mesh took 578.44 s to generate. Regular `checkMesh` gave `Mesh OK`. There were no defective boundary edges or pinched boundary points. The independent face decomposition found **2,153 failures affecting 2,896 cells**. The entire failure CSV and five mesh files matched the previous production run byte for byte. The boundary audit compared eight of eight named patches. The GUI held the mesh for review. A local success count within any one repair pass is insufficient evidence of improvement.

The variable-front planner tried 1,168 groups and found 368 surface fits. It cleared one failure in 12,462 trials. **No one-band plan reached evaluation.** The trace at (−0.017388248, −0.027365353, −0.025423126) m stopped at six columns. The following edge to G could not establish a common terminal pair. That happens before the comparison of the two heights within F. The earlier archived contact table tests a necessary condition for reaching G. It cannot prove that every cap and terminal panel passes the stricter production rules.

Of 870 blocked extensions in the first trace, 703 failed to find an eligible matching wall edge, 144 exceeded the turn limit, 12 could not form the neighbouring stack, four reached a patch perimeter, three had no common transition, two lacked a writable panel and two closed a loop. These are attempts, not unique failed faces. The extended trace splits the wall-edge and terminal-pair categories into more specific reasons.

**Allowing an irregular receiving cell removed that planning obstacle.** The next GUI run reached the seventh column. The actual stop on F was nine rows at one seam and eight rows at the other. It found a surface fit and tried 48 two-point layouts or profiles. Every one stopped at the aggregate spacing guard. This was progress in reach, with no improvement in acceptance. The run took 521.59 s to generate the mesh and 896.17 s through GUI checks. All five mesh files, the failed-face coordinates and the results of the eight-patch audit matched the first run. Run-to-run noise is too large to attribute the time difference to this change.

There were 1,173 variable-front groups, 335 surface fits, 11,459 trials and one accepted group. Seventy groups used the new core exit, 16 of those had a surface fit, and none was accepted. Four groups planned unequal stops, including the seven-column case. Only two found a surface fit. The earlier run considered 1,168 groups with 368 fits. Extending a path changes which groups enter the bounded search. More reach can displace an easier trial.

The new breakdown found **739 attempts blocked at edges on another patch**, 156 wall turns over the allowed limit, ten unavailable stacks, four patch perimeters, two blocked panels and two closed loops. These 913 blocked attempts need to be counted separately from the original 870. The evidence points to real label boundaries. Each of those 739 edges was found on a different label.

#### Which limit stopped the seven-column repair?

A further GUI run with [separate rejection counters](LAYER_TRANSITIONS.md#what-a-spacing-rejection-means) isolated the cause. Meshing took 484.05 s and the GUI completed its checks in 854.09 s from launch. All three runs had identical raw mesh data, named patch results, layer measurements and failed-face coordinates. The SHA-256 of the concatenated points, faces, owner, neighbour and boundary files is `10016f475ad68b3417d33d3584092ca218c45f62e7cdbb328e45049e1bf8664d`.

All 48 blade-foot trials failed in [the rail movement check](../source/meshLibrary/cartesianMesh/cartesianMeshGenerator/variableWallFront.H#L514), **before any trial volume or actual new wall distance was measured**. The attempted wall movement needs to fade to zero at the intact upper edge. The first cell on one side spans all 13 shared panels. Holding the displacement through both first rows leaves no further interval over which to taper it.

The first trial needed a normal displacement of **29.138 µm** at the G–F interface. When the first row covers the whole span the planner permits 20% of the first overlap interval, **0.686 µm** here. The request was 42.46 times the allowance. This is a planning bound. The run does not prove that every possible arrangement would violate spacing. The three displacement profiles share this test, so changing the shape of the taper alone cannot rescue a rejected placement. Neither can loosening the final cell-quality test.

The trace identifies the affected plan without assuming that face labels survive publication. The centre of the first wall was (−0.016865865, −0.027296054, 0.037633803) m. In the pre-publication trace, the seven row counts were 1, 9, 12, 10, 10, 13, 10. The seam stopped at 9 on one side of wall 45400689 and 8 on the other. The final numbering can differ.

| First stopping test in the variable-front search | Attempts |
|---|---:|
| Surface fit | 1,122 |
| Insufficient height to move the side vertices | 2,052 |
| Shell closure | 534 |
| Volume consistency | 1,521 |
| Invalid geometry | 54 |
| Changed wall-normal spacing outside 80–120% | 2,211 |
| Face decomposition | 3,458 |
| Interpolation weight | 181 |
| Non-orthogonality | 325 |
| Accepted | 1 |
| **Total** | **11,459** |

The old aggregate spacing count of 4,263 comprises 2,052 movement refusals and 2,211 wall-distance refusals. No outside-footprint, child-volume or transition-volume rejection was recorded in this run. Several trials can concern the same face and several limits might have failed if evaluation continued. These figures describe the last variable-front pass only.

Of 165 groups with a movement refusal, 71 had the first row span the entire available height in their **first recorded example**. The median requested displacement was 17.4 times the allowance in these examples, versus 1.43 times in the other 94. For the 199 groups with a wall-spacing refusal, the first example was too short in 116 and too tall in 83. This argues for changing the receiving cells where a tall first row blocks the reconstruction. It does not justify a blanket tolerance increase.

## How much of the problem can another stack repair reach?

I regrouped the existing `faceTetFailures.csv` reports by shared owner or neighbour cell. Connections are transitive. Two failed faces separated by a valid cell can belong to different groups even when they are physically close. A group containing only internal failures can touch an entirely valid wall. The [per-case counts](failure-groups.csv) count **faces** in the last four columns.

The prior [62-case archive](mesh-readiness.csv) contains 46 strict passes and 16 cases held for review. The two OpenFOAM versions have the same group counts. The 756 failures split into 543 groups, including **406 singletons**. Making the connected search longer is unlikely to address a majority of the failures by itself. Six cases account for 668 of 756 faces.

| Archived case | Failures | Internal | Boundary | Single-face groups | Largest group |
|---|---:|---:|---:|---:|---:|
| Rotor 37, snapped | 279 | 215 | 64 | 106 | 7 |
| Propeller, sheet cut cells | 152 | 12 | 140 | 142 | 2 |
| NACA 0012 wing tip | 72 | 62 | 10 | 34 | 10 |
| Propeller, offset layers | 68 | 50 | 18 | 31 | 6 |
| Packed spheres | 57 | 0 | 57 | 39 | 2 |
| Elbow | 40 | 33 | 7 | 7 | 5 |
| Other ten held cases | 88 | 66 | 22 | 47 | 7 |

The two large propellers are separate from that library. Propeller 1.0 had 1,389 failed faces, including 1,261 internal. VP1304 had 2,153, including 1,601 internal. Of those 1,601, 1,403 belonged to groups without any **failed** boundary face. Those counts alone can be misleading.

### Cross-checking VP1304 against the actual neighbouring cells

The [combined results](vp1304-failure-sites.csv) link the [join screen](../tests/tools/screen_cell_joins.py) to the [fixed-polygon screen](../tests/tools/diagnose_cavity.py) on the same saved mesh. The join screen counts all boundary types on the outer shell of each owner–neighbour pair. Only 66 internal failures have neither cell on a boundary. **1,535 of 1,601 internal failures touch a boundary cell.** It would be a mistake to assume that almost three quarters of the problem is far from the wall.

| Failed face location | Total | Fixed panels incompatible | Positive clearance in the relaxed test | Uncertain |
|---|---:|---:|---:|---:|
| Internal, incident to a boundary cell | 1,535 | 1,151 | 321 | 63 |
| Internal, neither cell on boundary | 66 | 65 | 1 | 0 |
| Boundary | 552 | 206 | 214 | 132 |

The screen allows independently chosen cell centres. Incompatibility is numerical evidence against keeping every tested polygon fixed under the spacing and orientation constraints. Positive clearance only means the relaxed calculation found room. A realizable cell still needs consistent geometry, positive volumes and acceptable neighbours. Even keeping only the wall polygon and spacing constraints left **148** boundary failures classified as incompatible, 124 uncertain and 280 with positive clearance. The earlier study also screened 1,542 distinct direct joins. None passed all its safeguards with a clean exterior.

To reproduce the cross-check, use reports produced on **one** mesh. The case folder requires its original `faceTetFailures.csv`. Using labels across different meshes is unsafe.

```sh
python3 tests/tools/diagnose_cavity.py "$case" > panels.csv
python3 tests/tools/screen_cell_joins.py "$case" > joins.csv
python3 tests/tools/profile_failed_faces.py "$case" panels.csv joins.csv
```

### Repeated polygon shapes

The [polygon counts](failed-polygons.csv) come from the failed-face VTK geometry plus the native CSV of each of the 16 held library meshes and the two archived production propellers. The [read-only tool](../tests/tools/profile_failure_polygons.py) checks face count, connectivity order, area and centre before grouping. It needs no volume mesh. Run it with the archived case directories as arguments. The file suffixes `_1` and `_32` on case names give the requested thread count.

OpenFOAM checks both a fan through the face centre and a triangulation from a corner that works for all incident cells. The labels follow the [written face diagnostic](../source/executables/meshFaceTets/meshFaceTets.C#L201). A face that fails both is counted once.

| Mesh | Failed internal quadrilaterals | Of those, failed both tests |
|---|---:|---:|
| 16 held library cases | 269 | 217 |
| Propeller 1.0 | 751 | 680 |
| VP1304 | 949 | 895 |

Among the 895 VP1304 faces, 884 have a positive projected area for all four triangles from the arithmetic mean of the corners onto the plane normal to the total area vector. That quick 2D test misses a 3D problem. The median ratio of longest to shortest edge is 25.2. A similar calculation on Propeller 1.0 gives 679 of 680 and 48.0. Edge ratio alone has no demonstrated predictive value on good faces. The fixed-panel screen classified 661 of the 949 VP1304 internal quadrilaterals as incompatible. The other 288 showed positive clearance.

The offset-layer builder [already checks both cell centres on some caps](../source/meshLibrary/utilities/cutCell/cutLayerColumns.H#L2926). The checks exclude wedges, lattice cells, blocks, bent columns and multi-member columns. At this stage another column can change the side subdivision, so a side alone does not trigger row removal. [The earlier visibility test](../source/meshLibrary/utilities/cutCell/cutLayerColumns.H#L2753) skips triangles under one millionth of the face area. A test against that provisional shell is useful for sizing. It cannot certify the final set of panels or the post-repair cell centres.

**VP1304 has a second distinctive family.** Of 552 failed boundary faces, 99 contain exactly 30 vertices. Of these, 97 have four distinct turns with two single edges and two opposite runs of 14 aligned segments. The tool treats successive unit directions with a dot product of at least `1 − 10⁻¹¹` as aligned. Ninety of those 97 fail only the corner-based test and seven fail both. A base on a long straight run can form nearly zero-area triangles with other vertices on that run. A successful centre fan does not rule this out.

The [combined side construction](../source/meshLibrary/utilities/cutCell/cutLayerColumns.H#L6670) for a cell without layers can emit exactly that pattern with 14 requested layers. It avoids narrow, skewed strips next to a full-height owner. [Splitting at common levels](../source/meshLibrary/utilities/cutCell/cutLayerColumns.H#L6504) exists on a different branch. These are strong leads. A record of the generating operation is needed to attribute each failure. The [general triangulation search](../source/meshLibrary/cartesianMesh/cartesianMeshGenerator/cartesianMeshGeneratorTopology.C#L653) stops at 24 vertices. The [wall chord](../source/meshLibrary/cartesianMesh/cartesianMeshGenerator/cartesianMeshGeneratorTopology.C#L2134) and single-stack searches admit 32. The [straight-point cleanup](../source/meshLibrary/cartesianMesh/cartesianMeshGenerator/cartesianMeshGeneratorTopology.C#L3568) can inspect up to 96 but correctly preserves a point needed by a branching face. Simply raising every size limit would repeat some work and could be expensive.

The smaller sheet propeller is different again. Of 140 failed wall faces, 96 have seven vertices. Sixty-three fail both tests. The pattern of two opposite runs of 14 is absent. This is a useful control for a surface rebuild that allows a new perimeter inside a protected patch.

## What is worth trying next

1. **Trace the first invalid version of each internal quadrilateral.** Attach temporary source labels to failed panels and a matched sample of good panels. On both paths, evaluate the actual owner, neighbour and shared base after assembly, then after joining, smoothing and each repair. Compare by geometry and provenance across stages. Where a join or movement introduces a failure, retry the local choice with its previous valid geometry. For faces invalid at birth, choose the row break or the diagonal jointly on both sides. Start with the small offset propeller, Rotor 37 and the airfoil. The affected counts give the opportunity size, not a predicted recovery rate.
2. **Split the tall receiving cell where one row covers the entire repair.** First test the measured seven-column geometry. Preserve the wall position, patch names and actual first spacing. Insert one or two internal caps in the tall neighbour or extend into the next cell, then solve the two displacement profiles together. Use the actual centre and volume checks on the assembled replacement. Reject any new failure or loss of the junction. Cache the failed movement test across identical placements with different taper profiles. Only try more complex combinations of stop heights if this measurement supports them.
3. **Test a different side layout at a layer stop.** On the VP1304 30-vertex family, compare the combined wall with the existing single chord and with two or three larger panels. Pick break points from both original edge runs. Retain all required exterior vertices. If panel centres would sit too far from the owner, split the owner at the same level or reject the plan. Compare skew, first height, per-patch error, native results and cost. Restoring 14 tiny strips against one tall cell is a known source of skew. Even a perfect fix for the 97 examples would address only 4.5% of the VP1304 total.
4. **Remesh the cells next to a fixed wall with independent interior vertices.** Begin with small internal-only groups touching valid wall cells. Keep the wall polygon, patch name, perimeter and wall-normal spacing. Replace interior dividers together. Existing refill uses bounded dividers, sweeps and up to two poles. Try several independently located interior points and search for a compatible set of tetrahedra and pyramids covering the fixed exterior exactly once. Pair every internal face twice with opposite winding. Reject overlaps, missing volume, bad first spacing or any new neighbour failure. Test with and without the independent points on identical cavities. Stop if this merely changes the location of the defect.
5. **Rebuild the wall footprint when the wall itself is incompatible.** Start with isolated failures on the smaller sheet propeller and the 148 VP1304 wall sites above. Existing splits and fitted rings retain much of the original perimeter. Permit a new connected surface triangulation inside a source-constrained perimeter, then grow the first rows from it. Require crease and patch connectivity, two-way distance, area, thickness and clearance checks. Follow rejection reasons to see whether a larger perimeter is justified.
6. **Catch patch loss at the stage that caused it.** On Rotor 37, record per-patch coverage immediately after assignment, projection, feature snapping and layer insertion. At the first large change, try alternative labels on ambiguous faces with the feature graph held fixed. Retain a candidate only if named coverage improves without introducing volume or gap damage. A global area ratio alone will miss a shifted or shortened tip.
7. **Support a shared geometric seam without merging patch names.** The new trace identifies 739 stops on edges with another patch label. Classify by label pair, dihedral angle, gap and source connectivity. A smooth CAD partition may admit a shared point projected to the common source edge, with both labels, source areas and adjacent wall-normal distances preserved. Retain hard stops for physical edges, contacts and distinct surfaces. Trace unique failed sites before assigning this a success budget.

For each experiment, save the starting and final failed sites, new failures outside the region, patch-wise distances, first height, layer coverage, connected gap counts, cell count, time and memory. Use the independent written verdict. Recheck across thread counts. A candidate that improves a count by removing geometry is a failed trial. If targeted controls show an actual improvement, the next step is full mesh regression and boundary comparison before any validation flow.

### What commercial meshers and published work suggest

- Fluent separately controls [proximity sizing](https://ansyshelp.ansys.com/public/Views/Secured/corp/v251/en/flu_ug/tgd_user_size_functions.html) and [prism collision handling](https://ansyshelp.ansys.com/public/views/secured/corp/v252/en/flu_ug/tgd_user_prism.html). It can compress layers and terminate upper rows locally, using pyramids and tetrahedra to meet the volume fill.
- Cadence [describes T-Rex](https://community.cadence.com/cadence_blogs_8/b/cfd/posts/why-use-t-rex-hybrid-meshing) advancing anisotropic tetrahedra locally, with optional recombination into prisms. This gives individual regions latitude to stop growing near collisions.
- Fluent also [combines local topology changes and smoothing](https://ansyshelp.ansys.com/public/Views/Secured/corp/v242/en/flu_ug/tgd_user_improve_mesh.html). Tessera already has variants of these operations. The open question is which exterior constraints must change together.
- [Marot, Verhetsel and Remacle](https://www.internationalmeshingroundtable.com/assets/papers/2019/22-Marot.pdf) describe a bounded search strategy for reconnecting a tetrahedral cavity. The proposed mixed-cell search with extra point placement is an adaptation to test. Their work does not establish that an arbitrary layered polyhedral cavity can be repaired.
