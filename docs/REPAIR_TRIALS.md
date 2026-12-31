# Repair trials on cut-cell and snapped meshes

Development branch `mesher/robust-walls` compared with `7701f80`. Tests here used OpenFOAM 14. Historical 62-case counts in [Regional repair](REGIONAL_REPAIR.md) apply to the earlier build.

**Review still blocks automatic CFD.** The native checks on the written mesh are required for acceptance. A pass in ordinary checkMesh cannot clear a failing face decomposition, a pinched boundary vertex or an open boundary edge. Do not use repair counters as a substitute for that verdict.

[Shared-edge reconstruction](SHARED_EDGE_REPAIR.md) follows up on the two-column experiment proposed here. It compares the next build against these results.

## Outcome on the written meshes

The two controls, a snapped sphere and a cut-cell blunt NACA 0012, passed the stricter checks. The seven challenge cases below still require review. Each had a normal checkMesh pass and no defective boundary edges or pinched boundary points. The native face decomposition test still found failing faces in all seven. The condition for the full OpenFOAM 13 and 14 regression was not met. The 62 dictionary checks are configuration tests only. No new solver run was attempted.

Each entry compares the previous revision with the final trial at 32 threads. Meshing includes the write. GUI time includes the subsequent checks. Production Propeller 1.0 and the smaller propeller regression case are different inputs. The latter uses a nominal 200 µm first layer. The production case uses 10 µm. VP1304 requests 15 µm.

| Case | Failed faces | Internal | Boundary | Mesh (s) | GUI (s) |
|---|---:|---:|---:|---:|---:|
| Propeller 2.0 (VP1304) | 2,173 → 2,157 | 1,615 → 1,601 | 558 → 556 | 517.1 → 489.0 | 893.3 → 851.1 |
| Propeller 1.0 | 1,464 → 1,408 | 1,328 → 1,273 | 136 → 135 | 285.1 → 204.0 | 360.9 → 268.4 |
| Airfoil | 48 → 38 | 41 → 37 | 7 → 1 | 24.9 → 18.7 | 27.9 → 21.6 |
| Rotor 37 | 288 → 283 | 223 → 218 | 65 → 65 | 184.5 → 156.8 | 193.4 → 165.3 |
| NACA 0012 tip | 72 → 72 | 62 → 62 | 10 → 10 | 11.1 → 9.0 | 14.6 → 12.8 |
| Small propeller | 69 → 68 | 50 → 50 | 19 → 18 | 12.7 → 12.0 | 21.8 → 21.0 |
| Elbow | 40 → 40 | 33 → 33 | 7 → 7 | 59.8 → 41.9 | 63.5 → 45.1 |

- **Airfoil** – Repairing two folded end caps cleared ten failures, six on the boundary. The baseline had seven failed boundary faces. One remains. The end-cap repair reconnected coincident points without moving them.
- **Propeller 1.0** – One split-cap stack was rebuilt. Twelve accepted interior repartitions cleared 13 failed faces. Full coverage stayed close to 73.97%, with a 10.00 µm median first height. The net reduction of 56 masks changed locations. Seven former wall locations disappeared and six new ones failed. The optional first-height switch reproduced the same mesh digest and the same native lists.
- **Snapped rotor** – Three stack rebuilds and two interior repartitions were accepted. Five internal failures disappeared, with no new failure coordinates. The 65 boundary failures remain. On this coarse case blade_1 and blade_4 still have 16.51% and 23.51% less area than their source patches. Those differences were already present in the baseline.
- **Cut-cell controls** – The tip stayed at 72. The small propeller went from 69 to 68. Its rotor area with all requested layers went from 89.577% to 89.572%.

## VP1304 at the blade foot

The new interior and wall volume stages accepted 14 interior repartitions and two stack reconstructions through split caps. All 2,157 remaining failures match earlier coordinates and patches to ten decimal places in metres. The two removed boundary failures were on blades and bladeEdges. The blade patch had 99.225% coverage with any layers, practically unchanged. Coverage with all 14 layers went from 81.488% to 81.478%. Median first height stayed at 14.98 µm. Its 95th percentile was about 98.97 µm, so the median hides substantial local variation. Coverage on bladeThin with all 14 layers decreased from 71.466% to 71.442%.

The new volume search reached its 12,000-trial budget at 979 sites. Of those attempts, 10,987 stopped on the surface or layout, 414 on spacing and 267 on decomposition. The remaining rejected attempts failed closure, volume, angle, weight or skew checks. Neither the source-only cuts nor the two-stack shared-strip template produced an accepted change here. The two accepted volume changes used the single-stack template. These counts apply to the retained pass and can include multiple trials per site.

**At the face closest to the earlier velocity peak**, 62.35 µm away, the input blade lies 41.40 µm down the inward normal ray. The local cell volume divided by wall face area is 6.07 µm. The ray crosses four internal faces before reaching the blade. Counted over all failed walls, the number with at least one crossing went from 328 to 326. The number with at least four stayed at 150. A crossing is an intersection with an internal panel. It need not correspond to a complete layer. These observations do not establish the cause of the previous flow divergence.

The original wall polygon has five corners. The stack search advanced through 11 bands with six split interfaces and tried 12 layouts. The three inset sizes all kept the same edge. Its midpoint was 25.82 µm from the mapped source. The allowed distance is 5% of the square root of the individual panel area. Even the largest allowance there was only 17.53 µm. Changing interior positions alone cannot move that midpoint.

| Inset size | Edge distance (µm) | Panel allowance (µm) | Ratio |
|---|---:|---:|---:|
| 30% | 25.82 | 17.53 | 1.47 |
| 50% | 25.82 | 15.87 | 1.63 |
| 70% | 25.82 | 13.06 | 1.98 |

[The individual wall checks](blade-foot-rings.csv) were calculated independently from the written mesh. The diagnostic replays three insets on the mapped source for faces with 3 to 12 vertices. Of 556 remaining boundary failures, 441 met this size criterion. Twelve had degenerate panels in this test. On 399 faces, at least one fixed edge exceeded the local distance bound at each of the three inset sizes. Only 16 had a size that passed the wall geometry tests. No volume fit is implied for those 16.

The [edge and its neighbours](blade-foot-edge.csv) show why a two-stack solution is worth testing here. The blocked edge of face 45403405 also belongs to the healthy face 45403406. Both are on the blades patch and the dot product of their normals is 0.997574. The edge is 469.55 µm long and the cells have a common side panel. Across the first internal interface, one column has five triangles around a common point and the other has four. The two-stack path in `rebuildStrip` requires a single face on both sides at each matched level. It cannot take this pair through the first split interface. A different edge of the failing wall face touches the hub. Those patches must remain distinct.

The independent edge analysis found the same obstructing edge at all three sizes on 399 faces. Of these, 349 have several such edges. A successful shared-edge repair at this particular blade foot would therefore leave a broader problem. The edge labels in these files are specific to this mesh. The raw mesh digests matched across the two runs used for the source and adjacent-cell measurements.

**Next experiment** – Extend the existing two-stack path to consume both triangle fans, rebuild the shared side and place a new edge vertex on the blade. Start with this pentagon and its neighbouring quadrilateral, including their upper transition cells. Expand to further neighbours only where multiple immutable edges or incompatible rails make a paired repair impossible. Require fewer source crossings, a clean decomposition in the replaced region and its neighbours, no missing or merged physical patches, comparable first-height distributions and no deterioration in whole-mesh quality. If a new partition cannot meet those conditions, preserve the previous mesh and report why.

## Controls and tradeoffs

- **Independent row repair** – On the snapped elbow at eight threads, explicitly enabling the row repair changed 40 failed faces to 39. Full coverage of fixedWalls increased from 96.94% to 97.96%. The same setting left the airfoil at 38.
- **Optional sheet comparison** – The airfoil trial increased failed faces from 38 to 44. On the elbow a single recovery pass had 12 validity errors compared with three in the best standard pass before final correction. Both candidates were rejected. The normal final correction then ran on the saved mesh. The retained mesh and the three native diagnostic lists matched the standard result on each case. A full direct recovery can follow a different refinement sequence. The single comparison did not reproduce the earlier 21-face result from direct recovery.
- **Wall checks** – In a negative control I disabled the cut-cell wall check on the airfoil. The GUI explained that comparison was unavailable and the mesher skipped the candidate. The resulting 77,652-cell mesh had only eight decomposition failures. The normal run identified 154 damaged wall faces on that grid and refined it. Without that correction the upper surface area error went from −0.013% to +0.438%, and its median first height rose from 660 to 1,166 µm. The smaller count is misleading. Keep wall checks enabled.
- **Optional outer-row joins** – With first-height protection, the small propeller still had 68 failures, including 19 boundary failures instead of 18. The tip stayed at 72. An earlier development trial with this option on VP1304 found 550 failed boundary faces and 318 crossing locations, with 2,162 failed faces in total. The blade-foot obstruction remained. This was an intermediate build. It is not an isolated estimate of the option's effect. The option remains off by default.

## Scaling and efficiency

The two scaling cases used the same settings with 1, 8, 16 and 32 threads on the 16-core, 32-thread Ryzen 9 7950X3D under WSL. Each produced one mesh digest and one set of native failure lists across all four runs. The final 32-thread repeats matched those digests. Both used all 32 workers during parts of meshing. The small propeller was fastest at 16, with 32 close behind. The elbow was fastest at eight. The additional threads can cost more than they save in small stages.

| Case | Threads | Mesh (s) | GUI (s) | Mean CPU | Peak active | Failed faces |
|---|---:|---:|---:|---:|---:|---:|
| Elbow | 1 | 94.62 | 97.68 | 1.0 | 1 | 40 |
| Elbow | 8 | 31.21 | 35.42 | 3.63 | 8 | 40 |
| Elbow | 16 | 32.58 | 37.12 | 4.33 | 16 | 40 |
| Elbow | 32 | 41.71 | 45.03 | 5.21 | 32 | 40 |
| Small propeller | 1 | 34.97 | 45.58 | 1.0 | 1 | 68 |
| Small propeller | 8 | 12.72 | 21.79 | 3.28 | 8 | 68 |
| Small propeller | 16 | 11.73 | 20.99 | 4.15 | 16 | 68 |
| Small propeller | 32 | 11.93 | 20.95 | 5.77 | 32 | 68 |

Propeller 1.0 meshing took 203.96 seconds, compared with 285.05 seconds previously. Its irregular-region stage took 50.29 seconds, down from 85.67, and the neighbour stage took 29.26 seconds, down from 39.26. Each still used about 1.1 to 1.2 CPUs on average.

VP1304 meshing averaged 9.51 CPUs and reached 32 busy workers. Its quality evaluation averaged 22.1 CPUs. Irregular-region repair took 54.60 seconds at 1.42 CPUs and neighbour repair took 45.21 seconds at 1.49 CPUs. The new volume and interior repartition stages took 0.52 and 0.38 seconds. The two runs through split interfaces took 489.44 and 488.97 seconds. Their raw five-file mesh digests, three failure lists and meshing dictionaries matched.

The time left in predominantly serial work is large. The next performance test should isolate independent neighbourhood searches in the two expensive repair routines and recheck each selected change serially. Verify output at one and 32 threads. Increasing the trial budget without improving the measured geometric rejection rates has limited support from these tests.

## What changed and what was already there

| Work area | Existing path | Change |
|---|---|---|
| Settings and selection | The enhanced sheet methods could retry a split. A diagnostic switch also controlled a corrective operation. Some expanded patch names disappeared at final renaming. | Separate row repair from the census, show prerequisites, recover renamed wall patches, and compare one optional recovery candidate with the standard result. |
| Source geometry | Projection and wall fans depended on finding a suitable point on the old footprint. | Clip source facets against the footprint in the named region. Test their centres and any spanning source edge together with the incident cells. Repair fully retraced end caps as connected strips. |
| Near-wall spacing | Offset construction could retract or combine layers. Adjacent reconstructed stacks assumed identical schedules. | Optionally keep the geometric first row and join selected outer rows. Permit unequal schedules only where all shared panels can be stitched by original face identity. |
| Regional volume | Existing paired-column and transition templates retained most of the old rails. | Build a new inset ring from the source or replace a common strip and grow four columns up to a conformal transition. Preserve the exterior and validate every affected cell. |
| Interior cavities | A single interior point, face flips, absorption and hybrid transitions were available. | Repartition connected groups with a transverse two-point divider or an interior bridge. Expand a failed group by an adjacent cell and retry within fixed bounds. |
| Parallel execution | Some small surface operations woke a full team. Trial backtracking could temporarily change points visible to other workers. | Keep proposed coordinates local, evaluate compact cavity proposals independently and commit in deterministic order. Skip unaffected fit derivatives and avoid large teams on short surface tasks. |

The common repair loop runs after meshing on both 3D paths. Offset-layer construction applies only to cut cells. Enhanced sheet controls apply to both paths. The original legacy path remains a snapped option. A single OpenMP process and a decomposed MPI mesh have different addressing constraints. The local topology edits here require a single process.

## GUI and dictionary behaviour

- **Repair interior layer rows** sets `boundaryLayers/repairLayerRows`. Existing dictionaries without that key preserve the earlier census/caps fallback. An explicit false makes a census read-only when front caps are also off.
- **Protect first height during repair** sets `boundaryLayers/preserveFirstLayer` on offset layers. It starts off. The search tries bands one to three rows wide, keeps the first band separate, recomputes centres and checks every side strip and the growth along each rail. Neighbour grading can still force a retreat. It cannot restore a target height if the wall or rails were already displaced.
- **Sheet recovery** exposes the existing automatic and height-first switches. A fresh selection enables `compareSheetRecovery`. The mesher keeps the standard result on disk, allows at most one extra candidate below 200,000 cells within the pass budget, and checks for improvement before replacing it. A candidate must also meet patch, volume, quality, coverage and first-height checks. The 5th, 50th and 95th percentiles must each stay within 5% of the standard pass where measurable. The comparison uses the same opposite-face rules as the written layer report. Earlier explicit settings retain direct recovery unless comparison is requested.
- **Quality** shows the retained pass, any comparison result, local repairs and the first reason each volume trial was rejected. A trial count can be much higher than the number of sites. Another pass may renumber all faces. Compare geometry and native evidence rather than face labels across runs.

## Guardrails and remaining limits

The new local front keeps original perimeter vertices. A single-column trial projects the inner ring onto the mapped source and carries its displacement through the first row. The two-column trial frees a common edge and reconnects to two existing transition cells. Both require enough matched topology and depth to absorb that displacement. They reject unpaired panels, bad vertex links, failed decomposition, unsafe weights or angles, excess wall displacement, and spacing or volume changes outside their bounds. The swept boundary volume is measured separately from internal repartitioning. Named sets constrain which internal panels can be replaced or removed.

Some stacks have a ring of triangles around a shared point instead of one polygon separating each pair of cells. The stack finder recognised these fans, but a later test required a single face. The single-stack repair can now replace the entire fan when every triangle has the same neighbour, no other faces use the centre and the change respects point, face and cell sets. The two-stack shared-strip layout still requires compatible sides. Setting `CFMESH_TRACE_STACKS=1` records the bands, fans, total depth, attempts and outcome at each eligible seed.

The restored post-rename folded-column path rejects a replacement if its new cells already have failing face decompositions. The optional first-row search applies to plain columns with 3 through 62 layers. It leaves the original first band intact, limits individual outward steps to at most 3.5 times the previous step, and checks the actual emitted faces before committing. The volume templates carry the mapped wall position through the first band only when the geometry permits it. A large projected source offset can exhaust the available layer depth.

For an interior group, a serial step collects a compact shell and incident centres. Workers use private points and topology, with no global addressing updates. Each winner is checked again in mesh coordinates. Conflicting neighbours are reserved and stale proposals are discarded. The search is bounded to small components and a limited set of neighbours. It does not provide an unrestricted tetrahedralisation of a new cavity of arbitrary size.

## Test procedure

The 14 native repair fixtures, nine wall-offset checks and four cavity constraint checks passed. The GUI tests covered selection, save, discard, reopening a case and the result of a skipped comparison. The settings validation read all 62 regression dictionaries.

Tests used isolated browser sessions on a WSL copy of the GUI. Each run selected the geometry, path and thread request through the controls. Optional settings were saved through the edit review. The GUI launched the mesher and its independent checks. Timing includes writing for the mesh column and application checks for the GUI column. Additional patch audits and ray traces run separately. Only original case inputs were copied. Generated meshes were removed after measurement.

From the development tree, the following checks exercise the controls and the reconstruction fixtures with a matching development build.

```sh
python3 tests/schema/check_schema.py
python3 tests/tools/test_wall_offsets.py
python3 tests/tools/test_cavity_constraints.py
python3 tests/gui/check_mesh_path.py --build "$build"
bash tests/tools/check_cavity_refill.sh "$build"
```

The meshing fixtures start with failing decompositions. They include successful reconstructions, named-interface protection, rollback and deliberately oversized groups. They also check a source edge against shallow and unmapped controls. For a VP1304 case the two diagnostic scripts read a written mesh and its current failure lists before cleanup.

```sh
python3 tests/tools/trace_wall_offsets.py "$case" --rings wall_rings.csv > offsets.csv
python3 tests/tools/diagnose_cavity.py "$case" > constraints.csv
```


## Reading the measurements

[The trial ledger](repair-trials.csv) contains the baseline and final trials. B8 includes fan reconstruction. B9 adds a final check on the sheet comparison. It respects excluded patches and requires both cut-cell sheet candidates to have wall measurements. B9 produced every final 32-thread value in the comparison table. The 1, 8, 16 and 32 thread sweeps used B8. Both cases were repeated on B9 at 32 threads. The comparison uses the same meshing dictionary and input surface for both builds. The two controls without historical counterparts are reported separately. The three archived small-case baselines and the earlier VP1304 case were measured at the same git revision as the fresh production propeller, airfoil and rotor baselines. Individual timings are indicative, with no confidence interval or guarantee on other hardware.

- `failed` counts unique faces at the end of the run. A face may fail both centre and base tests. Internal and boundary counts are disjoint. A wall count here includes any non-internal patch in the native list.
- A clean patch mapping means the requested names survived. It cannot establish local shape or first-height accuracy. Area error is a signed comparison with the source geometry. Full coverage means the requested count of rows was measured.
- `mean_cpu` is total process CPU seconds divided by elapsed meshing seconds. `observed` is the maximum observed worker count. `busy_peak` is the peak count sampled doing work. Stage timers can overlap. Blank fields denote unavailable measurements. In the negative control called walloff, zero damage from the disabled check is unmeasured. The `cut_wall_check_logged` field records whether the source measurement appeared in the log.
- `mesh_hash` uses the regression digest of the five topology and point files for suite inputs, which drops release-banner lines. External production cases use the raw five-file digest where available. `native_hash` covers all three written failure lists. Mesh digests should be compared within one case and hashing method.
