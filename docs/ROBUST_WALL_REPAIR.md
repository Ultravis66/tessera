# Tessera wall repair • 20 December 2026

[Latest surface and layer repair results](REGIONAL_REPAIR.md) · [Compare all 62 cases](CONNECTED_GUI.html)

## Earlier GUI results at `2681356` after isolated refinement

**43 of the 62 GUI cases pass the strict checks on both OpenFOAM releases.** The full-size VP1304 and the remaining 19 regression cases stay in review. Automatic solver startup remains blocked for those meshes. There is no MRF prediction to compare with the Potsdam measurements.

[Compare cases and wall coverage](CONNECTED_GUI.html) · [Explore VP1304 failures](VP1304_FAILURE_MAP.html) · [Inspect the blade-foot cell](VP1304_CONNECTED_CELL.html)

### Why the refinement radius matters

One folded face at the end of a layer stack can trigger changes to sound neighbours. The mesher already used a smaller first refinement for one isolated failure on a snapped mesh. The [same rule](ARCHITECTURE.md#symmetry-planes-and-layer-endings) now applies to cut cells with offset layers. A qualifying first request uses a radius of two local cell widths. Later retries can still use the wider search. Contact repairs, seam limits, size floors and the final written-mesh checks remain in place. The GUI reports the two-cell request even if that trial loses to another pass.

The smaller radius was tested on eleven cut-cell cases before restricting it to a single initial failure. A separate test also tried it with the constraint planner on a sharp box. The box still passed but low interpolation weights rose from one to four. The retained rule leaves that cut-cell method unchanged. The one-cell trial described below also made the hexagonal prism worse.

### GUI results on OpenFOAM 13 and 14

All 62 supplied configurations ran through the GUI, at one thread per case on each release. The [124 records](connected-regression.csv) include the previous build `ea64494`, historical hash matches and the new radius field. Each row of the table below counts configurations once.

| Path | Ordinary checks | Strict at `faa25fd` | Strict at `ea64494` | Strict now | Failed faces at `ea64494` | Failed faces now |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| Cut cell | 50/50 | 26/50 | 32/50 | 33/50 | 535 | 534 |
| Snapped | 12/12 | 7/12 | 10/12 | 10/12 | 397 | 397 |
| Total | 62/62 | 33/62 | 42/62 | 43/62 | 932 | 931 |

The new pass is `bar_leaning_through_curved_boundary`. All earlier strict passes survived. Six cases requested the two-cell radius. Three retained different meshes. The other 59 cases matched `ea64494` by hash. All 310 pairs of mesh files agreed across versions after excluding version headers. The native failure reports for faces, edges and points matched byte for byte. The historical golden hashes were left in place.

Both releases retained 317 named patches. Neither had a new change in boundary component counts or reported a defective boundary edge or pinched point. The existing component mismatch on the smaller unlayered propeller remains. The number of interpolation weights below 0.05 was unchanged in each case and totalled 19,706.

### Wall fidelity at the curved boundary

The bar crosses a spherical fluid domain. The input bar continues beyond the sphere, so the ordinary patch report compares the mesh against a larger surface than the fluid can touch. The comparison viewer keeps that original measurement and adds the error for the wetted area on all three cases that use this surface.

The [independent check](../tests/tools/check_clipped_bar.py) clips each of the 128 bar triangles against the planes of the 2,208 triangles of the convex outer wall. It sums the areas of the remaining polygons, including the end cap inside the sphere. The full area is 0.949913 m² and the clipped area is 0.539446 m². Pass the audit's `report.json` file to `python3 tests/tools/check_clipped_bar.py` to repeat the calculation. The tool verifies the input surface digest before comparing the areas.

On the bar, wetted area changed from 0.536428 to 0.536359 m². Error against the clipped reference changed from −0.559% to −0.572%. Error against the ideal wetted area of 0.542892 m² from the [case notes](../tests/regression/cases/bar_leaning_through_curved_boundary/readme.txt) changed from −1.191% to −1.203%. The fluid volume was 4.120057 m³, about 0.075% below the case reference. All five layers remained on 92.32% of the body, down 0.24 percentage points. The mesher kept the first retry without ending layers at the junction.

| Changed body patch | Area error, % | Any layers, % | Full stack, % | Median first height, mm |
| --- | ---: | ---: | ---: | ---: |
| Bar, clipped reference | −0.559 → −0.572 | 96.82 → 97.05 | 92.56 → 92.32 | 4.529 → 4.524 |
| Sphere with trimmed junction | −0.735 → −0.755 | 96.38 → 96.75 | 90.78 → 91.92 | 4.518 → 4.511 |
| Round rim, 360 sides | 0.026 → 0.026 | 96.10 → 96.10 | 86.78 → 86.78 | 2.516 → 2.516 |

The bar had the largest coverage loss. The sphere had the largest increase in absolute area error, about 0.020 percentage points. On the snapped S-bend and the blade through a side plane, the earlier layer coverage tradeoffs remain. Check the wall measurements for the intended flow before relying on a passing mesh.

### Remaining failures

Ordinary `checkMesh` can pass when individual face triangles are inverted or no vertex can triangulate a polygon with positive tetrahedra on both incident cells. Each face appears once in the [case breakdown](connected-remaining.csv). On the snapped elbow the retained pass recorded 60 failures. The final validity repair changed the cells and the written check found 68. The GUI uses the written count.

| OpenFOAM 14 | Centre only | Base only | Both | Total | Affected cells | No feasible centre |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| Cut cell | 103 | 105 | 326 | 534 | 663 | 113 |
| Snapped | 106 | 107 | 184 | 397 | 518 | 70 |
| Regression total | 209 | 212 | 510 | 931 | 1,181 | 183 |
| Full-size VP1304 | 289 | 785 | 1,388 | 2,462 | 3,354 | 190 |

In 13 regression cases, cells with no feasible centre touch 277 failed faces. This test holds existing polygons fixed. Those cells need changes to face geometry or connectivity. It excludes near-degenerate and ambiguous cases. The remaining failures also include cells whose volume centroids lie outside an otherwise feasible region.

### Full-size VP1304 on OpenFOAM 14

The large propeller has 14,095,211 cells with 14 requested offset layers. It is above the size limit for this local refinement retry. The GUI ran it again at 32 threads. Ordinary `checkMesh` passed, with no defective boundary edges or pinched points. The native face, edge and point reports matched `ea64494` byte for byte, including 1,831 internal and 631 boundary failures. The eight named patches were retained. Full-stack coverage by area was 81.48% on `blades`, 77.29% on `bladeEdges` and 71.47% on `bladeThin`.

[Inspect the face locations](vp1304-connected-failures.csv). The nearest failure to the previous velocity peak is face 45399779, owned by cell 5040223, only 0.06235 mm away. Two of its five centre triangles remain inverted. Eleven failures are within 5 mm of the peak and 105 within 1 mm of the blade–hub seam. Face-centre distances alone cannot establish the cause of the divergence. Changing relaxation would not correct these geometric failures.

### Efficiency and repeatability

Summed mesher time for the 62 cases changed from 1,490 to 1,500 seconds on OpenFOAM 14 and from 1,492 to 1,501 on OpenFOAM 13. These are single observations, with some small cases running concurrently. On OpenFOAM 14 the bar went from 5.98 to 2.34 seconds. The 360-sided rim needed an extra retry and went from 15.33 to 22.42 seconds.

The full-size propeller meshed in 475.07 seconds. All 32 threads were active in 642 samples. Mean utilisation was 9.38 cores. Peak sampled memory was 32.9 GiB. Irregular repairs took 69.2 seconds and neighbouring column repair took 52.4. The serial ordinary check took about 330 seconds and the native face test took about 20. These timings exclude the separate boundary audit.

The focused suite passed 54 tests plus source and schema checks. Fifteen further GUI verdict checks per release covered both paths, the newly passing bar, unresolved cases and stale-mesh protection.

### Smaller propeller

The GUI used the same smaller propeller surface with eight requested layers. It switched paths and selected both snapped methods at 32 threads. All three meshes stay in review. Full stack measures the fraction of rotor area with all requested layers.

| Path | Method | Cells | Failures at `ea64494` | Failures now | Full stack | Rotor area error |
| --- | --- | ---: | ---: | ---: | ---: | ---: |
| Cut cell | Offset layers | 515,709 | 70 | 70 | 89.577% | -0.303% |
| Snapped | Legacy enhanced | 504,614 | 46 | 46 | 81.052% | -1.567% |
| Snapped | Constraint planner | 504,619 | 37 | 37 | 81.369% | -1.567% |

The GUI requested seven thread counts on the smaller cut-cell propeller. All requested counts were observed. The mesh hashes and the native face, edge and point reports matched at every count. Each timing is a single observation. GUI time includes checks through the displayed verdict.

| Threads | Mesher seconds | Speedup | GUI seconds |
| ---: | ---: | ---: | ---: |
| 1 | 30.03 | 1.00× | 39.25 |
| 2 | 19.29 | 1.56× | 28.03 |
| 4 | 13.49 | 2.23× | 22.42 |
| 8 | 10.52 | 2.85× | 19.21 |
| 16 | 9.52 | 3.15× | 18.42 |
| 24 | 9.61 | 3.12× | 18.41 |
| 32 | 9.67 | 3.11× | 18.42 |

The fastest measurement was 9.52 seconds with 16 threads. Speedup at 32 threads was 3.11×. The full-size validation case was measured only at 32 threads.

## Earlier GUI results at `ea64494` after straight-edge repair

**42 of 62 regressions pass the strict checks on OpenFOAM 13 and 14.** The remaining 20 cases and VP1304 stay in review. Automatic solver startup remains blocked on those meshes. No MRF run or comparison against the Potsdam measurements was made on this build.

[Inspect the 62 cases and their walls](CONNECTED_GUI.html) · [Explore the propeller](VP1304_FAILURE_MAP.html) · [Inspect the nearest blade-foot failure](VP1304_CONNECTED_CELL.html)

### What changed on both paths

After joining cells or rebuilding layer stacks a straight edge may contain several vertices that no other edge uses. Joining a face centre to the edge segments can give positive volumes while every possible base vertex produces a flat tetrahedron. The new [repair](ARCHITECTURE.md#removing-redundant-vertices-along-straight-edges) removes redundant points across all incident faces in one operation. It preserves patch names and endpoints. A bend, an intersecting edge or a protected point stops removal at that vertex. This step runs on both 3D paths. The GUI reports how many vertices were removed. The run summary also counts the edits.

Six focused tests used the native OpenFOAM 14 checker before and after the edit. Two subdivided cubes went from one failure to zero after removing eight and twelve points. Both passed the ordinary and boundary checks as well. The other four tests verified that the repair left a named point set, a bent edge, an empty patch and a valid mesh unchanged.

### Browser regressions

Each supplied configuration was run from the GUI at one thread per case on each release. The table counts configurations once. The [124 results](connected-regression.csv) include the measured changes against `55f94e1` and the match to the older regression hashes.

| Path | Ordinary checks | Strict at `faa25fd` | Strict at `55f94e1` | Strict now | Failed faces at `55f94e1` | Failed faces now |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| Cut cell | 50/50 | 26/50 | 32/50 | 32/50 | 555 | 535 |
| Snapped | 12/12 | 7/12 | 10/12 | 10/12 | 397 | 397 |
| Total | 62/62 | 33/62 | 42/62 | 42/62 | 952 | 932 |

All previous strict passes survived. Fifty-eight meshes kept the same hash as `55f94e1`. The remaining four were cut-cell meshes. They lost a total of 62 redundant vertices in 12 edits. The final 20 fewer failures all involved finding a common decomposition base. The number of affected cells fell from 1,200 to 1,182.

| Case | Vertices removed | Failed faces before | Failed faces now |
| --- | ---: | ---: | ---: |
| Acute notch | 36 | 35 | 17 |
| Round rim with 72 sides | 21 | 2 | 1 |
| Hexagonal prism | 2 | 2 | 1 |
| Needle in symmetry plane | 3 | 0 | 0 |

On the needle the first attempt now passes without refinement or thinning layers near the patch junction. The retained mesh has 24,701 cells. Full-stack coverage of the body recovered from 80.19% to 80.33%. Its area error changed from −0.791% to −0.772%. Maximum non-orthogonality rose from 78.77° to 78.89°. One interpolation weight remains below 0.05.

Across all 317 named patches per release, the audit found no reduction in coverage or new change in component counts relative to `55f94e1`. On the notch, absolute area error decreased by about 0.0000011 percentage points. It remains 6.865%. The earlier coverage tradeoffs on the S-bend inlet and the blade through a side plane remain. The small unlayered propeller still has a discrepancy in boundary components. The count of interpolation weights below 0.05 held steady in every case, totalling 19,706.

All 310 pairs of mesh files matched across releases after excluding version headers. The native failure lists for faces, edges and points were identical across the two releases. Eleven meshes per release also matched the historical regression hashes. The older hash files were left in place.

### Why a valid-looking mesh still fails

Ordinary `checkMesh` passed every regression and the large propeller. The native face test has two additional requirements. Each edge joined to the face centre must form a positive tetrahedron with the incident cell centre. At least one vertex must also give a usable fan of triangles on both sides of an internal face. Both tests run on the written mesh. On the snapped elbow the retained pass had three validity errors and 60 failed faces in 106,933 cells. A final validity repair merged five pairs of cells and moved 26 points. The written mesh had 106,928 cells and 68 failed faces. The Quality panel now explains the change and uses the written count for solver access.

[Remaining failures by case](connected-remaining.csv) count each failed face once. The centre-only column counts failures of the first requirement. The base-only column counts failures of the second.

| OpenFOAM 14 | Centre only | Base only | Both | Total |
| --- | ---: | ---: | ---: | ---: |
| Cut cell | 103 | 105 | 327 | 535 |
| Snapped | 106 | 107 | 184 | 397 |
| Regression total | 209 | 212 | 511 | 932 |
| Full-size VP1304 | 289 | 785 | 1,388 | 2,462 |

At least 184 regression cells touching 278 failing faces across 14 cases have no possible centre satisfying all triangle constraints with those polygons held fixed. The calculation excludes two ambiguous cells and two near-degenerate cells. Fixing these cells requires changing their faces or their connectivity. Moving the cell centre alone cannot satisfy the check.

### Full-size VP1304 on OpenFOAM 14

The GUI ran the prepared water case with 14 offset layers and 32 threads. The mesh has 14,095,211 cells. It passed ordinary `checkMesh`. The written mesh still has **2,462 failures in 3,354 cells**, down from 2,577 in 3,419 cells. All 1,831 internal failures remain. On the boundary the count fell from 746 to 631. There were zero defective edges and zero pinched vertices. The number of interpolation weights below 0.05 stayed at 4,596.

The repair removed 988 redundant vertices in 60 edits. All 115 cleared faces had failed only the base test, including 80 on `blades`, 33 on `bladeThin` and two on `hub`. Three additional faces now have a usable base but still fail the centre test. No new face labels appeared in the failure list. The number of centre failures remains 1,677.

[Review every failed face](vp1304-connected-failures.csv). The closest one to the earlier velocity peak is still face 45399779 on `blades`, owned by cell 5040223. Two of its five centre triangles are inverted. The face centre is 0.06235 mm from the peak. Eleven failures are within 5 mm of that peak. The number within 1 mm of the blade–hub seam fell from 115 to 105. These distances use face centres. Proximity alone does not establish the cause of the earlier divergence.

In 190 affected cells touching 363 failures the existing faces leave no feasible centre. The blade-foot cell shown in the viewer has a different problem. A point with positive triangle clearances exists, but the computed volume centroid falls outside that region. Its worst triangle is inverted by about 3.73 µm in the wall-adjacent cell. Changing the mesh must also preserve the first layer and neighbouring cells.

All eight named patches survived the audit. Full-stack coverage remained 81.48% on `blades`, 77.29% on `bladeEdges` and 71.47% on `bladeThin`. Median first heights were 14.98, 3.22 and 1.80 µm respectively. Coverage with at least one layer on `blades` fell by 0.0000204 percentage points. The largest increase in absolute area error was about 0.0000061 percentage points on `bladeThin`. A straight-edge edit changes how a warped face is measured even when every remaining vertex stays fixed.

The mesher took 472.27 seconds, compared with 471.90 on the preceding build. It used all 32 threads in 635 samples and averaged 9.45 active cores. Peak sampled memory was 33.0 GiB. Neighbouring column repair took 52.4 seconds and irregular repair took 68.6. The serial checks added approximately 332 seconds for ordinary `checkMesh`, 20 for native face decomposition and 10 for the layer walk. The timings exclude the separate boundary audit.

### Efficiency and reproducibility

A cache now reuses measurements of unchanged neighbours during the search for a connected group. The search discards the cache after each seed. It also skips shells larger than 64 faces and attempts to undo a protected subdivision. Across seven paired pilot runs the mesh hashes and failure sets were identical with and without the change. Irregular repair time fell from 6.22 to 5.60 seconds in that comparison.

One trial exposed a cost problem. Removing vertices on the notch reduced failures from 35 to 17. Dropping below the threshold of 32 triggered a much broader refinement with 44 failures, which the mesher discarded. Keeping the limit on distributed defects reduced the observed time from 55.58 to 21.36 seconds for the same retained mesh. A residual of eight or fewer failures can still qualify for local refinement.

Summed mesher time across the 62 cases fell from 1,510 to 1,490 seconds on OpenFOAM 14 and from 1,503 to 1,492 seconds on OpenFOAM 13. These are single observations with some small cases running concurrently. Irregular repairs on OpenFOAM 14 took 36.3 seconds in total, down from 41.4. The retained passes tried 158,886 larger groups and accepted three. At 143 tracked boundary faces the first-cell distance increased by over 20% owing to earlier joins. The largest ratio was 2.499.

The focused suite passed 54 tests plus schema and source checks. The GUI ran a further 14 verdict checks per release, including the needle and notch, both path selections, unresolved cases and protection against using a stale mesh.

### Smaller propeller

The GUI used the same smaller propeller surface with eight requested layers. It switched paths and selected both snapped methods at 32 threads. All three meshes stay in review. Full stack measures the fraction of rotor area with all requested layers.

| Path | Method | Cells | Failures at `55f94e1` | Failures now | Full stack | Rotor area error |
| --- | --- | ---: | ---: | ---: | ---: | ---: |
| Cut cell | Offset layers | 515,709 | 70 | 70 | 89.577% | -0.303% |
| Snapped | Legacy enhanced | 504,614 | 46 | 46 | 81.052% | -1.567% |
| Snapped | Constraint planner | 504,619 | 37 | 37 | 81.369% | -1.567% |

The GUI requested seven thread counts on the smaller cut-cell propeller. All requested counts were observed. The mesh hashes and the native face, edge and point reports matched at every count. Each timing is a single observation. GUI time includes checks through the displayed verdict.

| Threads | Mesher seconds | Speedup | GUI seconds |
| ---: | ---: | ---: | ---: |
| 1 | 29.93 | 1.00× | 39.25 |
| 2 | 19.29 | 1.55× | 28.03 |
| 4 | 13.25 | 2.26× | 22.43 |
| 8 | 10.18 | 2.94× | 19.22 |
| 16 | 9.34 | 3.20× | 18.42 |
| 24 | 9.41 | 3.18× | 18.41 |
| 32 | 9.69 | 3.09× | 18.42 |

The fastest measurement was 9.34 seconds with 16 threads. Speedup at 32 threads was 3.09×. The full-size validation case was measured only at 32 threads.

### Further trials outside the reported build

After writing these meshes, three independent read-only tests examined the remaining polygons. None wrote a mesh, cleared an entire case or fixed the blade-foot failure. Their results are local estimates. The face counts above use only the native checks.

- Retrying polygon splits and changes of diagonal after the cell joins reduced the estimate on the elbow by three and on Rotor 37 by eleven. The estimate on VP1304 fell by 44. The trials did not combine those changes with further smoothing.
- Contracting short edges with local shape and volume limits cleared one estimated face on a twelve-sided prism and one on VP1304.
- Retrying vertex adjustment after the joins reduced the local estimate on the elbow from 68 to 50, on Rotor 37 from 328 to 309, and on the smaller layered propeller from 70 to 69. Trying alternate base vertices on the small cases also reduced the estimate on `blade_sides_cross` by two and on `box_turned_thick_fans_in_blocks` by one. On VP1304 the full search took about 94 seconds including loading the mesh. The estimate fell from 2,462 to 2,417. Allowing vertices that already lay farther from the wall to participate made no further improvement. A second adjustment would need to respect the cumulative movement and spacing limits of the first one.

The large number of centre failures remains the main obstacle. The current wall fan requires every existing point to be close to the input patch at the scale of the new triangles. The earlier measurements below show where this rules out rebuilding a column around a single new centre. A different subdivision must also work across adjoining cells and keep the first layer on the blade.

### Testing a smaller refinement region

A separate OpenFOAM 14 GUI experiment reduced the radius of ordinary refinement requests around decomposition failures on eleven cut-cell cases in review. Both one and two local cell widths cleared `bar_leaning_through_curved_boundary`. At two cell widths one other case improved, nine had unchanged failure counts and none had more failures. At one cell width four improved but the hexagonal prism went from one failure to ten. These trials used the smaller radius for repeated requests as well as the first one. They are excluded from the result table.

## Earlier GUI results at `55f94e1` after symmetry and junction repair

**42 of 62 regressions pass the strict checks on both OpenFOAM releases.** Automatic solver startup remains blocked for 20 cases and the full-size VP1304. The propeller has 2,577 failed faces, including one within 0.063 mm of the earlier blade-foot velocity peak. This build has no MRF result or comparison with tank measurements.

[Inspect each case and its walls](CONNECTED_GUI.html) · [Explore the propeller](VP1304_FAILURE_MAP.html) · [Inspect the nearest blade-foot failure](VP1304_CONNECTED_CELL.html)

### What passed through the GUI

The test ran all 62 supplied configurations in the browser at one thread per case on each release. The table counts each configuration once. The [124 results](connected-regression.csv) compare the previous build `7124e13` and the current one. The first column of strict results gives context from the earlier irregular-region repair at `faa25fd`.

| Path | Ordinary checks now | Strict at `faa25fd` | Strict at `7124e13` | Strict now | Failed faces at `7124e13` | Failed faces now |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| Cut cell | 50/50 | 26/50 | 30/50 | 32/50 | 564 | 555 |
| Snapped | 12/12 | 7/12 | 9/12 | 10/12 | 404 | 397 |
| Total | 62/62 | 33/62 | 39/62 | 42/62 | 968 | 952 |

Every previous strict pass survived. Exactly three meshes changed. The 59 others had the same hash as `7124e13`. All 310 pairs of mesh files matched across releases after excluding their OpenFOAM version headers. The native face, edge and point reports matched byte for byte. Both runs retained 317 named patches, with no new changes to boundary component counts and no reported boundary edge or point defects. The small unlayered propeller still has a discrepancy in boundary components. It is one of the cases in review.

The [repair rules](ARCHITECTURE.md#symmetry-planes-and-layer-endings) protect named boundaries while allowing local changes in layer coverage. The GUI shows a warning when layers end at a junction and reports movement along symmetry planes and the removal of collapsed edges.

- **Snapped S-bend** — A test with tighter local refinement initially appeared clear. The final exact projection onto the symmetry plane created two zero-length edges. OpenFOAM found six failed faces in that test. The quality loop now projects before scoring and checks the projected mesh again. On the retained mesh it straightened a row at three points and welded two collapsed edges. Relative to `7124e13`, failures fell from seven to zero in 67,290 cells.
- **Blade through a side plane** — Eight failures cleared in 49,439 cut cells. A failed boundary polygon shared an edge with a second named patch. Once refinement stalled, a single retry ended layers around the remaining sites within 1.75 local cell widths.
- **Needle in a symmetry plane** — The same junction rule cleared the only failed face in 24,667 cut cells. The fallback requires offset layers, user-enabled layer recovery and remaining refinement and repair budget. A broader trial described in the earlier section had made some cases substantially worse.

### What changed at the surface

Full-stack coverage is the percentage of patch area with every requested layer. Each pair gives the earlier measurement at `7124e13` followed by the current result. The dashboard includes the other patches and median first heights.

| Case and patch | Area error (%) | Any layers (%) | Full stack (%) |
| --- | ---: | ---: | ---: |
| Blade through side plane, blade | −0.100 → −0.183 | 98.83 → 98.33 | 96.66 → 95.42 |
| Blade through side plane, hub | −0.123 → −0.108 | 99.53 → 99.21 | 99.15 → 98.43 |
| Needle, body | −0.772 → −0.791 | 95.76 → 95.72 | 80.33 → 80.19 |
| S-bend, walls | −0.188 → −0.152 | 99.96 → 99.92 | 99.91 → 99.84 |
| S-bend, inlet | −1.837 → −2.159 | 45.58 → 41.02 | 45.58 → 41.02 |
| S-bend, outlet | −4.090 → −4.573 | 37.90 → 39.04 | 37.90 → 39.04 |

The S-bend inlet had the largest coverage loss. Its median first height fell from 32.74 mm to 16.27 mm. On the walls it changed from 7.996 mm to 7.986 mm. The maximum non-orthogonality rose from 73.60° to 77.16° and the minimum interpolation weight fell from 0.06137 to 0.05254. Across the entire suite the count of weights below 0.05 stayed unchanged in each case, totalling 19,706. The blade case retains 28 such faces. Its minimum weight is 0.00653. Review these figures before deciding whether a strict pass suffices for a particular flow.

### Remaining geometry problems

The native check examines triangles formed by joining each edge to the face centre. It also needs a vertex which triangulates the face with positive tetrahedra on both incident cells. The [failure breakdown](connected-remaining.csv) counts each failed face once. A failed face remains a blocker even if ordinary `checkMesh` accepts the mesh. On `elbow_90degree` the internal estimate is 60 failures. The GUI uses the 68 found in the written mesh.

| OpenFOAM 14 | Centre only | No usable base only | Both | Total |
| --- | ---: | ---: | ---: | ---: |
| Cut cell | 103 | 125 | 327 | 555 |
| Snapped | 106 | 107 | 184 | 397 |
| Regression total | 209 | 232 | 511 | 952 |
| Full-size VP1304 | 286 | 900 | 1,391 | 2,577 |

At least 184 of the 1,200 affected regression cells have no possible centre consistent with all their centre triangles at the current face coordinates. These cells touch 278 failing faces across 14 cases. They require changes to face geometry or topology. The calculation conservatively excludes two ambiguous and two near-degenerate cells. The same analysis for the validation propeller finds 190 infeasible cells touching 369 failures.

### Full-size VP1304 on OpenFOAM 14

The GUI used the prepared water case with 14 offset layers. The written mesh has 14,095,211 cells. All three native failure reports match `7124e13` byte for byte. Ordinary checks passed and the boundary has no defective edges or pinched points. Of the 2,577 failing faces, 1,831 are internal and 746 lie on the surface. The failures involve 3,419 cells. There are also 4,596 interpolation weights below 0.05.

[Inspect the failure locations](vp1304-connected-failures.csv). The closest failed face to the earlier velocity peak is 45399779 on `blades`, owned by cell 5040223. Two of its five triangles are inverted. Eleven failed faces lie within 5 mm of that peak, and 115 lie within 1 mm of a blade–hub seam. These distances use face centres. Proximity alone does not establish the cause of the previous divergence. The new symmetry repair and guarded junction fallback did not change these measurements.

All 32 threads were active in 630 samples during meshing. Mean utilisation was 9.35 cores and peak sampled mesher memory was 33.0 GiB. The mesher took 471.9 seconds. Ordinary `checkMesh` and native face decomposition took approximately 330 and 20 seconds, respectively. The irregular repair took 69.1 seconds and neighbouring column repair took 52.0 seconds. The tests leave solver startup blocked.

### Cost and repeatability

Summed mesher time for the 62 cases rose from 1,494 to 1,510 seconds on OpenFOAM 14 and from 1,498 to 1,503 on OpenFOAM 13. These are single observations, with some small cases running concurrently. The OpenFOAM 14 run spent 41.4 seconds on irregular repairs. The retained passes tried 158,720 larger cell groups for three accepted changes, and recorded 143 unsplit faces where first-cell distance rose by more than 20%. The largest ratio was 2.499. Most large-group attempts do no useful work. The highest-priority performance targets are rejecting these attempts earlier and reducing repeated measurement of unchanged cells.

The focused suite ran 54 tests plus schema and source checks. Fourteen additional browser verdict checks per release covered the two cut-cell changes, the snapped S-bend, earlier passes, unresolved defects and stale-mesh protection.

### Smaller propeller on OpenFOAM 14

The following three runs use the same smaller propeller surface with eight requested layers at 32 threads. The GUI switched the path and layer method for both snapped runs. All three remained in review.

| Path | Method | Cells | Failed faces | Full stack by area | Rotor area error |
| --- | --- | ---: | ---: | ---: | ---: |
| Cut cell | Offset layers | 515,709 | 70 | 89.577% | -0.303% |
| Snapped | Legacy enhanced | 504,614 | 46 | 81.052% | -1.567% |
| Snapped | Constraint planner | 504,619 | 37 | 81.369% | -1.567% |

The GUI used each requested thread count on the smaller cut-cell case. All seven mesh hashes matched. Native face, edge and point reports were identical. Each timing is one observation. GUI time includes checks through the displayed verdict.

| Threads | Mesher seconds | Speedup | GUI seconds |
| ---: | ---: | ---: | ---: |
| 1 | 29.86 | 1.00× | 39.25 |
| 2 | 19.40 | 1.54× | 28.02 |
| 4 | 13.28 | 2.25× | 22.43 |
| 8 | 10.38 | 2.88× | 19.22 |
| 16 | 9.72 | 3.07× | 18.42 |
| 24 | 9.63 | 3.10× | 18.42 |
| 32 | 9.82 | 3.04× | 18.43 |

The shortest recorded mesher time was 9.63 seconds with 24 threads. At 32 threads the mesher ran 3.04 times as fast as the single-thread run. This comparison measures the small regression case only.

### Further experiments outside the reported build

The scores above use the original regression settings. In 16 additional GUI runs on OpenFOAM 14, Grid shift was set to −⅓ of the largest cell size. No other setting was changed. Eight cases had fewer failing faces and eight had more. The total went from 290 to 308. The largest full-stack loss was 12.64 percentage points on `bar_leaning_thick_layers`. A change to grid placement is therefore not an automatic fallback in this build.

| Case cleared with the alternate grid | Failed faces at the default | Full stack on body (%) | Weights below 0.05 | Minimum weight |
| --- | ---: | ---: | ---: | ---: |
| `prism_12_sides_fans_in_blocks` | 6 | 84.72 → 85.34 | 300 → 280 | 0.00827 → 0.00857 |
| `bar_leaning_through_curved_boundary` | 1 | 92.56 → 88.94 | 12 → 9 | 0.03214 → 0.00643 |
| `wedge_knife_thinning` | 1 | 88.64 → 83.07 | 2 → 4 | 0.00909 → 0.01217 |

A read-only search on the 17 smaller failing cases tried different ways of assigning intact outer panels to two cells, including splitting a single cell along a ring of existing edges. None met all of the local checks. A second experiment found a different opportunity. Some long polygons contain several straight runs of edges. On the validation propeller, 57 trial edits could remove 997 redundant points where every incident face shared the same two neighbours. These are estimates from local checks on the written mesh. The propeller verdict is unchanged.

### Why the wall can prevent a stack repair

An additional read-only scan traced 1,001 wall ends of candidate stacks from the final VP1304 failures. The scan used the input surface with matching patch names. It cannot be equated with the 2,396 attempts made earlier, before changes in the face numbering, cells and neighbours.

The present stack builder puts one new point on a patch and connects it to the edges of the wall polygon. Each existing endpoint must be within 5% of the square root of its proposed triangle area from that patch. A very short edge makes the proposed triangle small. If the existing endpoint is too far from the patch, moving the new point within its permitted radius cannot make the triangle large enough.

For an edge from `a` to `b`, cap centre `c` and a proposed point `q` with `|q − c| ≤ R`, the triangle area is at most `(|(a − c) × (b − c)| + R |b − a|) / 2`. The repair uses `R = 0.4 √A` where `A` is the cap area. In 692 of the 1,001 wall ends, at least one existing corner exceeded the distance allowed even at this upper bound. This applies to 281 of the 416 end faces which themselves failed the native checks. In the regression set, the same condition affected 56 of 94 traced cut-cell ends and 141 of 195 snapped ends.

The closest failure to the earlier blade-foot velocity spike did pass the surface placement step. Its remaining problem is that the cell centre is on the wrong side of two of the face triangles. The proposed point and the rebuilt cells need separate checks.

## Earlier GUI results at `7124e13` after connected repairs

**The solver remains blocked for VP1304 and 23 regression cases.** Both OpenFOAM versions now accept 39 of the 62 regression cases under the strict checks. The written VP1304 mesh still has 2,577 failing faces. Flow convergence and tank data agreement remain untested on this build.

[Filter the GUI results](CONNECTED_GUI.html) · [Inspect the propeller](VP1304_FAILURE_MAP.html) · [View the blade-foot cell](VP1304_CONNECTED_CELL.html)

### Results on OpenFOAM 13 and 14

The GUI ran the same 62 supplied configurations once per release at one thread per case. The table counts each case once. All 310 pairs of mesh files matched after excluding the OpenFOAM version header. The native failure lists matched byte for byte. The historical regression references remain unchanged.

| Mesh path | Ordinary passes | Strict passes at `faa25fd` | Strict passes now | Failed faces at `faa25fd` | Failed faces now |
| --- | ---: | ---: | ---: | ---: | ---: |
| Cut cell | 50/50 | 26/50 | 30/50 | 612 | 564 |
| Snapped | 12/12 | 7/12 | 9/12 | 414 | 404 |
| Total | 62/62 | 33/62 | 39/62 | 1,026 | 968 |

Six cases cleared their remaining decomposition failures. Cut cell gained the blade on a slab seam, the 360-sided rim, the twisted shallow junction and the sharp-edged thin plate. Snapped gained the layered cube and `multipleOrifices`. The failed-face count fell on 16 cases and stayed level on 46. Every previous strict pass survived. Of the 62 mesh hashes, 41 match `faa25fd` and 11 match the older golden files.

The [124 result rows](connected-regression.csv) use `previous_failed` for `faa25fd`. The decision combines ordinary validity, native decomposition and boundary topology on the written mesh with the configured quality and layer requirements. The internal estimate for `elbow_90degree` was 60 failures. OpenFOAM found 68 in the written file, so the GUI uses 68. A pass under these checks cannot guarantee flow convergence.

### What changed around the walls

The [shared repair](ARCHITECTURE.md#rebuilding-irregular-regions) now tries a wider vertex adjustment on a smooth surface, a different diagonal between adjacent faces, and connected groups of up to eight cells. It also detects coincident endpoints and almost collinear triangles. A seam repair updates the incident cells together, checks each closed cell and checks that boundary faces still form a single ring at each affected point. The GUI shows what the retained pass changed.

The retained meshes include 32 additional vertex fits, five diagonal changes, three larger group repairs, seven coincident edges removed and one flat triangle retired per release. In isolated OpenFOAM 14 tests a flat triangle went from one failure to zero and an edge with coincident endpoints went from two to zero. A patch with just one face was preserved even though the face failed. A valid narrow triangle stayed intact.

- All 317 named patches were retained per release. The audits show no new changes in component counts, no defective boundary edges and no pinched points. The unlayered small propeller still has 49 boundary components against two in its input. That discrepancy needs investigation even with the point and edge checks clear.
- The largest increase in patch area error was 0.0129 percentage points. Full-stack coverage fell by 0.228 percentage points on the snapped cube and rose by 0.957 on the 360-sided rim. On 145 tracked, unsplit faces, the first-cell distance increased by more than 20% following repairs. The largest ratio was 2.499.
- Across all geometries the number of interpolation weights below 0.05 fell from 19,707 to 19,706. Five geometries had more such faces. On `multipleOrifices` the count rose from 53 to 63 and the minimum fell from 0.00471 to 0.00239. Check these small weights when assessing solver readiness even where the decomposition passes.

### Repair cost and remaining defects

Summed mesher time on OpenFOAM 14 fell from 1,547 to 1,494 seconds. On OpenFOAM 13 it fell from 1,566 to 1,498 seconds. These are single observations summed across runs. Some small cases overlapped. The outer loop requested 49 refinements in 29 cases, down from 60 in 30 cases. On OpenFOAM 14 the irregular repair itself took 40.8 seconds, up from 16.8. The retained passes tried 160,395 larger groups for three accepted changes. Early rejection of unsuitable groups and reuse of unchanged face measurements are priorities for performance work.

OpenFOAM tests triangles from the face centre to each edge and also looks for a usable base vertex. For an internal face the base must work on both sides. The columns below are disjoint. The [case breakdown](connected-remaining.csv) counts each failed face once.

| OpenFOAM 14 | Centre test only | No usable base vertex only | Both | Total |
| --- | ---: | ---: | ---: | ---: |
| Cut cell | 104 | 129 | 331 | 564 |
| Snapped | 106 | 107 | 191 | 404 |
| Regression total | 210 | 236 | 522 | 968 |
| Full-size VP1304 | 286 | 900 | 1,391 | 2,577 |

With the existing face polygons held fixed, at least 188 of the 1,215 affected regression cells have no possible centre on the correct side of every face triangle. These cells occur in 16 cases and touch 287 failed faces. This calculation excludes ambiguous and degenerate cases. It addresses only the centre test. A movable centre cannot by itself resolve all remaining cases.

### Full-size VP1304 on OpenFOAM 14

The GUI used the prepared water validation geometry, 14 offset layers and 32 threads. Ordinary `checkMesh` passed. The native decomposition test on the written mesh failed. The separate edge and vertex checks found no boundary defects. Automatic solving remains disabled.

| Measurement | At `faa25fd` | After repair |
| --- | ---: | ---: |
| Cells | 14,095,194 | 14,095,211 |
| Failed internal faces | 1,858 | 1,831 |
| Failed boundary faces | 768 | 746 |
| Total failed faces | 2,626 | 2,577 |
| Affected cells | 3,469 | 3,419 |
| Failed face centres within 1 mm of a blade–hub seam | 122 | 115 |
| Within 5 mm of the earlier velocity peak | 11 | 11 |
| Cells with no feasible centre for the fixed polygons | 197 | 190 |
| Interpolation weights below 0.05 | 4,596 | 4,596 |
| Tracked first-cell distances increased by more than 20% | 343 | 323 |
| Meshing seconds | 439.25 | 475.96 |

[Search the failure map](VP1304_FAILURE_MAP.html) or [download the native failures and distances](vp1304-connected-failures.csv). Distances use face centres. The nearest failure to the old velocity peak is on `blades`, face 45399779 in cell 5040223, 0.06235 mm away. Two triangles around this face centre produce inverted tetrahedra. The [blade-foot view](VP1304_CONNECTED_CELL.html) uses the new mesh and lets you test a hypothetical centre shift without changing any files. The location alone cannot explain the earlier solver instability.

A scan of every face in the written mesh found the three vertices of the old 6.01 × 10⁻²⁴ m² blade triangle, each at its original position to within 10⁻¹² m. They are consecutive vertices of boundary face 45216475. The old three-corner face is absent. An adjacent hub face, 45216474, still fails both tests with its centre 0.09488 mm from the old triangle centre.

The 190 affected propeller cells with no feasible centre touch 369 failed faces. Of these cells, 152 touch a boundary. They require changes to the face geometry or connectivity. On a separate set of 900 propeller faces the centre test already passes and the base-vertex test fails. A repair needs to test both criteria on both sides of each interface.

| Wall | Any layers by area | All 14 by area | Median first height in µm | Failed faces |
| --- | ---: | ---: | ---: | ---: |
| blades | 99.2249% | 81.4811% | 14.977 | 382 |
| bladeEdges | 99.3559% | 77.2924% | 3.225 | 184 |
| bladeThin | 98.6000% | 71.4739% | 1.802 | 160 |

The hub has 20 failing faces. The layer generator again warned that 874 grid points had a cell size over 1.5 times the local layer thickness. The maximum ratio was 4.17. The stack builder rebuilt 523 of 2,396 candidates. First trials on 1,620 rejected stacks failed during surface placement. The remaining irregular repair adjusted 264 boundary points, retiled 247 panels and joined 479 cells. Its widest search tried 50,000 groups and accepted 2. The largest tracked first-cell distance ratio was 2.499.

All 32 threads were active during 641 sampling intervals. Mean utilisation was 9.29 cores. Peak sampled mesher memory was 33.0 GiB. Irregular repair took 69.5 seconds, up from 38.9. Neighbouring column repair took 52.3 seconds. The serial `checkMesh` and native decomposition checks took approximately 329 and 20 seconds.

The three blade patches contain 726 failing faces covering about 69.35 mm², or 0.086% of the audited blade area. The blade-edge patch has the highest fraction at 0.428%. These area ratios describe the extent of the damage. A small area cannot establish numerical safety. VTK did not return a positive triangulated area for eight faces on `blades`, 65 on `bladeThin` and 13 on `hub`. The area denominator is therefore approximate.

### Further tests outside the reported build

In a separate in-memory trial on the snapped S-bend, moving three interior vertices tangentially within the symmetry plane cleared six folded faces. The maximum change in first-cell distance was 1.60%. A separate surface adjustment cleared one of seven failures in the local estimator. Neither trial changed these GUI meshes.

An exploratory GUI build tried ending offset layers locally in ten small cut-cell cases. Two passed. Full-stack coverage on the needle fell by 0.145 percentage points. On the blade through a side plane, full-stack coverage dropped by 1.239 percentage points on the blade and 0.715 on the hub. Both had a failed face sharing an edge with another patch. None of the other eight cases had that feature. Some became much slower or worse, including a hexagonal prism with 329 failures on the last discarded attempt. This experiment motivates a single guarded retry at a patch junction after ordinary refinement stalls. The table at the top excludes all these trials.

### Smaller layered propeller on OpenFOAM 14

These GUI tests used the smaller regression geometry with eight requested layers. For the two snapped runs the GUI switched the same propeller from Cut cell to Snapped and selected the corresponding layer method.

| Mesh path | Method | Cells | Failed faces at `faa25fd` | Failed faces now | Full stack by area | Rotor area error |
| --- | --- | ---: | ---: | ---: | ---: | ---: |
| Cut cell | Offset layers | 515,709 | 74 | 70 | 89.577% | -0.303% |
| Snapped | Legacy enhanced | 504,614 | 53 | 46 | 81.052% | -1.567% |
| Snapped | Constraint planner | 504,619 | 39 | 37 | 81.369% | -1.567% |

All three remain in review. The seven cut-cell runs used the requested thread counts. Mesh hashes and the three native failure lists matched across runs. Each time is one observation. GUI time includes the interval from clicking Run mesher to the reported verdict.

| Threads | Mesher seconds | Speedup | GUI seconds |
| ---: | ---: | ---: | ---: |
| 1 | 29.76 | 1.00× | 39.25 |
| 2 | 19.35 | 1.54× | 28.03 |
| 4 | 13.23 | 2.25× | 22.42 |
| 8 | 10.61 | 2.80× | 19.20 |
| 16 | 9.68 | 3.07× | 18.41 |
| 24 | 9.60 | 3.10× | 18.41 |
| 32 | 10.00 | 2.98× | 19.22 |

The shortest observed mesher time was 9.6 seconds on 24 threads. The 32-thread run was 2.98 times faster than one thread. The large validation propeller has different memory and compute demands, so these timings do not establish its ideal thread count.

## Earlier GUI results at `faa25fd` after rebuilding irregular regions

Each row shows results for one OpenFOAM release. The GUI ran the 62 supplied configurations on both OpenFOAM 13 and 14, with one thread per case. The results agreed across versions. The full-size propeller is a separate test on OpenFOAM 14.

| Mesh path | Ordinary passes | Strict passes at `71f6d49` | Strict passes now | Failed faces before | Failed faces now |
| --- | --- | --- | --- | --- | --- |
| Cut cell | 50/50 | 17/50 | 26/50 | 803 | 612 |
| Snapped | 12/12 | 6/12 | 7/12 | 683 | 414 |
| Total | 62/62 | 23/62 | 33/62 | 1,486 | 1,026 |

[Filter the results offline](IRREGULAR_GUI.html) or [download all 124 GUI runs](irregular-regression.csv). The `previous_failed` column refers to `71f6d49`. The number of failing faces fell in 31 cases and stayed the same in 31. All previous strict passes survived. The new passes include the blade on a hub seam, the rotated cube with layers and the snapped intake port. The snapped rotor still accounts for 333 failures.

The strict decision uses ordinary mesh validity and the native face, boundary edge and vertex checks on disk, along with the configured quality and layer requirements. It does not certify every optional OpenFOAM diagnostic or solver convergence. For `elbow_90degree`, the mesher estimated 62 failures and the final file check found 70. The latter determines the verdict. All 310 pairs of mesh files match after excluding the OpenFOAM version header. The native failure lists agree across versions. The historical regression references were left intact. Only 11 of the OpenFOAM 14 meshes match those older references.

### Boundary fidelity and repair cost

The [shared repair](ARCHITECTURE.md#rebuilding-irregular-regions) fits points to the input surface, rebuilds runs of faces across neighbouring cells and tests small cell groups for a join. If a small mesh has a few failures left, the mesher can request finer local cells and keep the best completed pass.

- The boundary audits retained all 317 named patches per release. No defective boundary edges or pinched points remained. The unlayered small propeller lost its three pinches. It still has 166 defective faces and 49 boundary components against two in the input geometry. This needs investigation. Component counts can also differ where input surfaces intentionally intersect.
- Among the tracked, unsplit boundary faces, 154 first-cell distances increased by more than 20%. The largest ratio was 2.499. The GUI reports this loss of local resolution. On the wide-junction trimmed sphere the measured layer coverage of one patch fell by 1.45 percentage points.
- Across 17 cases, 194 of 1,278 affected cells have no possible centre inside all their face-triangle planes. These cells touch 300 failed faces. Changing the centre alone cannot clear them. Degenerate faces and ambiguous results were excluded from this count.
- Summed OpenFOAM 14 mesher time rose from 1,119 to 1,547 seconds. This is a sum of per-case timings, with some small runs overlapping. The new local search used 16.8 seconds. The outer loop requested 60 further refinements in 30 cases. Rebuilding the mesh on those retries dominates the extra cost.

### What still fails on the written meshes

OpenFOAM checks both the triangles from the face centre to each edge and the availability of a vertex that gives a valid triangulation. Internal faces must use a common triangulation for both cells. The three columns below are disjoint. See the [per-geometry breakdown](irregular-remaining.csv) for counts of affected cells and the fixed-face feasibility test.

| OpenFOAM 14 | Centre test only | No usable base vertex only | Both | Total |
| --- | ---: | ---: | ---: | ---: |
| Cut cell | 114 | 129 | 369 | 612 |
| Snapped | 109 | 108 | 197 | 414 |
| Regression total | 223 | 237 | 566 | 1,026 |
| Separate full-size VP1304 | 306 | 900 | 1,420 | 2,626 |

On 900 propeller faces the centre test passes, yet no common base works. A check limited to centre triangles would miss them. The cell-centre feasibility study addresses only the centre test. A feasible solution there cannot certify a mesh.

A further diagnostic tried moving the subdivision point of a neighbouring internal panel, then recomputing both cell centres and checking their incident faces. On the saved regression meshes this appeared to resolve 82 faces. Requiring the first-cell distance to stay within 20% of its initial value on every affected wall and checking each new triangle reduced that count to 29. No additional case passed. These were in-memory trials. Neither set of changes is in the reported GUI meshes or the mesher.

### Full-size VP1304 with 14 offset layers

The GUI used the existing water validation geometry and mesh settings, with 32 threads and OpenFOAM 14. The written mesh passed ordinary `checkMesh`, including the volume and pyramid checks. The separate native face test failed. Two GUI runs produced the same [list of failing faces with locations](vp1304-irregular-failures.csv). Automatic solving remains disabled.

| Measurement | At `71f6d49` | After repair |
| --- | ---: | ---: |
| Cells | 14,095,690 | 14,095,194 |
| Failed internal faces | 2,496 | 1,858 |
| Failed boundary faces | 1,004 | 768 |
| Affected cells | 4,671 | 3,469 |
| Failed face centres within 1 mm of a blade–hub seam | 188 | 122 |
| Within 5 mm of the earlier velocity peak | 12 | 11 |
| Faces with interpolation weight below 0.05 | 4,726 | 4,596 |
| Meshing time in seconds | 395.23 | 439.25 |

The layer generator warned about 874 grid points where the adjacent cells exceeded 1.5 times the total requested layer thickness. At the worst point the ratio reached 4.17. Thin features there may be under-resolved even if the mesh is topologically valid.

The new stage took 38.9 seconds. It completed 177 local fits, adjusted 158 boundary points, rebuilt 250 panels and joined 496 cells. There were no defective boundary edges or pinched points. The first-cell distance increased by more than 20% at 343 tracked faces, with a maximum ratio of 2.499.

| Wall | Any layers by area | All 14 by area | Median first height in µm | Failed faces |
| --- | ---: | ---: | ---: | ---: |
| blades | 99.2249% | 81.4661% | 14.977 | 390 |
| bladeEdges | 99.3559% | 77.3256% | 3.225 | 188 |
| bladeThin | 98.5998% | 71.4632% | 1.802 | 166 |

The hub has 24 failing faces. The nearest failure to the earlier velocity peak is still just 0.06235 mm away, on blade wall face 45399656 in cell 4774459. Two triangles around the face centre produce inverted tetrahedra. [Explore the blade foot](VP1304_CELL.html) to see the measured cell and a hypothetical shift. The slider has no effect on the mesh. Proximity alone cannot establish the cause of the earlier solver instability.

A separate blade face, 45400405 in cell 13921372, has an area of just 6.01 × 10⁻²⁴ m². Its centre lies on the blade–hub junction, 37.74 mm from the earlier velocity peak. The previous build contains the same near-zero face at this location under label 45401340. It fails both decomposition tests. The three vertices are distinct. The shortest edge measures 46.56 nm, but the altitude to the longest edge is only 5.40e-19 m. The seam builder needs to detect nearly collinear cuts as well as coincident vertices before creating layers.

At least 197 affected cells have no feasible centre with their face polygons held fixed. The next repair needs to change the interfaces of these cells and their neighbours together, while retaining the wall seam and protecting the first layer. A test that checks only the total pyramid volume would miss the individual inversions.

The guarded in-memory trial described above also reduced the full-size residual count from 2,626 to 2,553 in its local estimator. It took 30 seconds including loading the mesh. It did not directly repair the wall face nearest the earlier velocity peak. Only the result from the native check of the written GUI mesh counts towards acceptance.

All 32 mesher threads were active during 627 sample intervals. Mean utilisation was 9.92 cores and peak sampled memory was 33.1 GiB. The serial `checkMesh` and native decomposition checks took approximately 335 and 19 seconds respectively. The combined local repair and measurement stage took 136.2 seconds, including 51.5 seconds on neighbouring columns and 38.9 on irregular regions. The timings overlap. The main opportunities are to avoid repeating work on unaffected cells between passes and to parallelise independent groups of cells. Keep the final native check on the full written mesh.

### Smaller layered propeller on OpenFOAM 14

These GUI runs used the regression propeller. The validation propeller above has different geometry and mesh settings.

| Mesh path | Method | Cells | Failed faces at `71f6d49` | Failed faces now | Full blade stack by area |
| --- | --- | ---: | ---: | ---: | ---: |
| Cut cell | Offset layers | 515,709 | 125 | 74 | 89.577% |
| Snapped | Legacy enhanced | 504,632 | 62 | 53 | 81.061% |
| Snapped | Constraint planner | 504,627 | 48 | 39 | 81.372% |

The rotor surface area was 0.303% below the reference surface for cut cell and 1.567% below it for both snapped methods. All three remain in review.

All seven cut-cell runs used the requested thread counts. Their mesh hashes and 74 failed faces agreed. Times are single observations and include the automatic repairs. The GUI column measures from the Run button to the reported verdict, including validation.

| Threads | Mesher seconds | Speedup | GUI seconds |
| ---: | ---: | ---: | ---: |
| 1 | 28.66 | 1.00× | 38.46 |
| 2 | 18.56 | 1.54× | 27.23 |
| 4 | 12.51 | 2.29× | 21.62 |
| 8 | 9.77 | 2.93× | 18.41 |
| 16 | 8.89 | 3.22× | 17.61 |
| 24 | 8.94 | 3.21× | 17.62 |
| 32 | 9.26 | 3.10× | 17.72 |

The shortest observed mesher time was 8.89 seconds on 16 threads. The 32-thread run was 3.10× faster than one thread. The serial validation work also limits end-to-end speedup. Further timing work should isolate repeated octree construction and serial checks without weakening the written-mesh decision.

## Earlier GUI results at `71f6d49` after layer restoration

A damaged wall cell can span several layers even when its sides still have a separate panel for each row. The new repair follows these panels, inserts the missing internal faces and checks the resulting cells together. It tries every layer first. If that fails, it groups rows into thicker cells. Each accepted replacement preserves the existing outer faces, connects to the surrounding cells and passes both native decomposition tests locally.

| Mesh path | Ordinary passes | Strict passes | Failures before neighbour repair | Before layer restoration | Latest failed faces |
| --- | --- | --- | --- | --- | --- |
| Cut cell | 50/50 | 17/50 | 1,555 | 817 | 803 |
| Snapped | 12/12 | 6/12 | 1,071 | 683 | 683 |
| Total | 62/62 | 23/62 | 2,626 | 1,500 | 1,486 |

OpenFOAM 13 and 14 produced the same results. Both GUI sweeps used the original settings and one thread per case. All 310 pairs of mesh files were identical after excluding the version in the header. The native face, edge and point failure lists matched across versions. Across the entire update, 37 cases had fewer failing faces, 25 had the same count and none had more. The reduction was 43.4%.

### What changed during layer restoration

| OpenFOAM 14 case | Collapsed columns restored | Replacement cells | New internal faces | Failed faces | Unchanged boundary faces |
| --- | --- | --- | --- | --- | --- |
| Smaller propeller with offset layers | 9 of 11 | 66 | 57 | 137 → 125 | 49,845 |
| Leaning bar with thick layers | 1 of 1 | 12 | 11 | 8 → 6 | 9,410 |

The two meshes kept all their point coordinates, boundary polygons and internal faces. The new interfaces form ten disjoint chains starting at the wall. The comparison used separate GUI runs before and after restoration and read the actual OpenFOAM files. For the smaller propeller, blade area with all eight requested layers rose from 89.570% to 89.587%. The other 60 cases retained identical mesh hashes on the same release, including all 12 snapped cases. Both paths use the new repair. This suite has yet to demonstrate a successful restoration on a snapped case.

The independent wall audits covered all 317 named patches per release. The measurements matched the previous build, with IDs shifting by the number of inserted faces. There were no defective boundary edges. Three point contacts remained on the smaller propeller without layers. The two cases with restored layers still require review.

At least 284 of the 1,965 cells involved in the remaining failures have no centre that satisfies every face triangle with the existing polygons held fixed. These cells occur in 26 cases and touch 419 failed faces. This uses the plane test described below. Results for identical meshes were reused and the changed meshes were analysed again.

[All 124 case results](robust-wall-regression.csv) include the original failing-face count in `before`, the count immediately before restoring layers in `previous_failures` and the latest count in `after`. The column `mesh_matches_previous` compares against commit `c38fa3b`. 13 of 62 OpenFOAM 14 hashes match the historical regression files. The historical references are unchanged.

### Propeller 2.0 • VP1304

The full-size GUI run used OpenFOAM 14 with 32 threads and the same 14-layer request. It passed ordinary `checkMesh` and the edge and point tests. The written mesh still failed the native decomposition check. Automatic solver launch remained blocked. No MRF calculation or comparison against the tank data was run.

| Stage | Cells | Failed faces | Defective boundary edges | Mesher time |
| --- | --- | --- | --- | --- |
| Before neighbouring repair | 14,094,288 | 6,316 | 28 | 5 min 37 s |
| Neighbouring repair and point check | 14,094,148 | 3,783 | 0 | 6 min 28 s |
| With collapsed layer restoration | 14,095,690 | 3,500 | 0 | 6 min 35 s |

The final stage restored 144 of 177 eligible columns and produced 1,686 layer cells. It repaired 283 failing faces. The restoration search and publication took 2.15 seconds. All 692,304 boundary points passed. The two-sided wall measurements across all eight patches agree with the preceding build.

| Patch | Coverage before restoration | Coverage now | All 14 before | All 14 now | Median first height now in µm |
| --- | --- | --- | --- | --- | --- |
| blades | 99.2248% | 99.2249% | 81.4661% | 81.4809% | 14.98 |
| bladeEdges | 99.3560% | 99.3560% | 77.3174% | 77.3041% | 3.22 |
| bladeThin | 98.5964% | 98.6002% | 71.4706% | 71.4671% | 1.80 |

All 283 resolved failures were internal. Matching the patch and face centre to 0.1 nm found no failures in new locations. The 1,004 failing boundary faces are unchanged. The [3,500 current face locations](vp1304-failures.csv) are sorted by distance to the earlier velocity peak. Positions and distances are in millimetres, and areas are in square millimetres. A neighbour of −1 denotes a boundary. Labels are specific to this write.

The area with all 14 layers rose by 0.015 percentage points on blades and fell by 0.013 on bladeEdges and 0.004 on bladeThin. In all three cases, the first-height median remained within 0.01 µm of the previous value.

There are 4,671 affected cells. For at least 218, even the best possible centre fails a triangle-plane check with the current faces held fixed. The nearest remaining failure to the earlier velocity peak is 0.06235 mm away on the blades patch. Its labels on that mesh were face 45400591 and cell 4912156. Two of the five face-centre triangles still produce inverted tetrahedra. The viewer at the top now uses the corresponding cell from the newer mesh.

To locate this failure on the input, I found 1,789 triangle edges shared by the hub and one of the three blade patches. The shortest distance from the earlier velocity peak to those segments is 0.364 mm. The failed face nearest the peak is 0.305 mm from the junction. In total, 188 failing face centres are within 1 mm of that junction. The blade patches request layers, and the hub has none. The repair did not reduce the number of failed faces within 5 mm of the earlier peak or within 1 mm of the blade–hub junction. This proximity cannot establish why the earlier flow diverged.

All 32 mesher workers accumulated CPU time in 617 sampling intervals. The mean was 10.69 busy cores. Peak sampled memory was 33.1 GiB. The serial `checkMesh` took approximately 330 seconds and the native face, edge and point checks took approximately 20 seconds in addition to meshing.

### Smaller propeller at `71f6d49`

Each method below used 32 threads in the GUI. These measurements use the smaller regression geometry.

| Path | Layer method | Cells | Failed faces | Area with all eight layers | Rotor area error |
| --- | --- | --- | --- | --- | --- |
| Cut cell | Offset layers | 515,724 | 125 | 89.587% | -0.303% |
| Snapped | Legacy enhanced | 504,637 | 62 | 81.061% | -1.567% |
| Snapped | Constraint planner | 504,633 | 48 | 81.372% | -1.567% |

The offset-layer case produced the same mesh hash at all seven thread counts. The fastest sample used 16 threads. These are single timings per setting. GUI times include the final checks.

| Requested | Observed | Mesher seconds | Speedup | GUI seconds |
| --- | --- | --- | --- | --- |
| 1 | 1 | 27.07 | 1.00× | 36.07 |
| 2 | 2 | 16.89 | 1.60× | 26.43 |
| 4 | 4 | 11.35 | 2.39× | 20.82 |
| 8 | 8 | 8.61 | 3.14× | 17.62 |
| 16 | 16 | 7.82 | 3.46× | 16.81 |
| 24 | 24 | 7.87 | 3.44× | 16.81 |
| 32 | 32 | 8.01 | 3.38× | 16.81 |

### Open issues at that point

The common repair needs intact side rows. A damaged blade junction or an irregular snapped cell may lack that structure. The next reconstruction needs to include the adjoining damaged cells, keep the outer interface to sound cells fixed and rebuild the internal transition. A candidate has to pass the wall audit and decomposition tests. The smaller unlayered propeller also needs a way to remove false fragments and resolve pinched points. The current meshes do not meet the full acceptance goal.

## Earlier experiments through commit `c38fa3b`

The sections below document the earlier builds, including the point test and the local sizing trials. Mesh labels and timing measurements in these sections belong to those runs.

### Neighbouring column repair

Both three-dimensional paths can adjust free interior vertices, rebuild neighbouring columns together and subdivide a difficult face with identical pieces on the two sides. A separate operation can open a gap at a four-sided boundary edge when two disconnected fluid regions meet. It rejects a separation that damages the local geometry. The GUI reports the repairs and runs the final mesh checks even when Full checks is cleared.

The comparison uses identical mesh settings before and after this update. The previous build already included individual stack repair, the strict gate and boundary edge detection. The earlier private backup predates those features. Regression runs used one mesher thread per case through the browser. Every test used an isolated copy of its settings and input geometry. Each result has an independent wall comparison against the same input surface.

### Regression results

| OpenFOAM | Path | Cases | Regular passes | Strict before | Strict now | Bad faces before | Bad faces now | Bad edges now |
| --- | --- | --- | --- | --- | --- | --- | --- | --- |
| 14 | Cut cell | 50 | 50 | 13 | 17 | 1555 | 817 | 0 |
| 14 | Snapped | 12 | 12 | 5 | 6 | 1071 | 683 | 0 |
| 14 | All | 62 | 62 | 18 | 23 | 2626 | 1500 | 0 |
| 13 | Cut cell | 50 | 50 | 13 | 17 | 1555 | 817 | 0 |
| 13 | Snapped | 12 | 12 | 5 | 6 | 1071 | 683 | 0 |
| 13 | All | 62 | 62 | 18 | 23 | 2626 | 1500 | 0 |

In OpenFOAM 14, 37 cases improved, 25 tied and 0 regressed by final failing-face count. The reduction is 42.9%. The search rebuilt three coupled groups across 24 cells, including the notch and a snapped cube. Newly passing cases include shallow junction flat wall, bunnyOctree, thin plate offset layers stl, box fans in blocks, swept wing fans in blocks.

All 310 pairs of points, faces, owner, neighbour and boundary files match byte for byte after excluding the OpenFOAM version text in the header. The regression hashes include that text, so all 62 differ between versions. The face and edge failure reports also agree in all 62 cases. In OpenFOAM 14, 25 hashes match the previous build and 13 match the repository regression baseline. The original golden files were left unchanged. The strict checks test mesh validity. The hash comparison tracks changes to the written mesh.

| OpenFOAM 14 sweep | Strict passes | Failed faces | Elbow failures |
| --- | --- | --- | --- |
| Previous build | 18 | 2626 | 162 |
| Constrained fits and seam separation | 21 | 1646 | 97 |
| Wider search and larger face pieces | 23 | 1596 | 162 |
| Restored elbow repair and alternate diagonals | 23 | 1500 | 81 |

An intermediate version skipped the neighbouring repair as soon as the configured skewness limit was reached. This lost a useful repair on the snapped elbow before its final validity pass. The updated search runs below 4. The requested acceptance limit still applies on the written mesh. On Rotor 37 a trial also changed the next refinement pass and lost blade area. The final version skips this search on passes already at or above 4.

All 317 named patch comparisons in OpenFOAM 14 are in the audit table. The largest increase in absolute area error was 6.93044e-06 percentage points on layer_fallback_acute_notch, patch body. The largest decrease in wall area with any detected layers was 0.01141 percentage points. For the full requested count it was 0.003614 percentage points. The acute notch went from one shared edge to zero. Layer coverage estimates can change when neighbouring cells are regrouped.

### VP1304 • 32 threads, OpenFOAM 14

| Build | Cells | Regular check | Failed faces | Bad edges | Weights below 0.05 | Max skewness | Mesher seconds | Verdict |
| --- | --- | --- | --- | --- | --- | --- | --- | --- |
| Before | 14,094,288 | Pass | 6316 | 28 | 4747 | 3.4999839 | 337.33 | REVIEW(face-tets) |
| After | 14,094,148 | Pass | 3783 | 0 | 4727 | 3.4999944 | 393.69 | REVIEW(face-tets) |

The mesher separated 28 shared edges. It accepted 1731 interior fits, 140 pair joins, and 614 face subdivisions during the neighbouring repair. No multi-pair reconstruction passed on this geometry within the 60,000-trial budget. The new search took 52.16 seconds on the retained pass. Face counts come from the written mesh. A single adjustment may repair multiple faces.

Distance from each failed face centre to the previous velocity peak at (−0.018910512, −0.028465706, −0.024132005) m. This is a spatial comparison. It cannot establish the cause of divergence.

| Build | Within 0.1 mm | Within 1 mm | Within 2.5 mm | Within 5 mm | Nearest in mm |
| --- | --- | --- | --- | --- | --- |
| Before | 3 | 3 | 8 | 18 | 0.06037 |
| After | 1 | 1 | 5 | 12 | 0.06235 |

The nearest remaining failure is on the blades patch at (−18.91390, −28.43025, −24.08083) mm. In this write it is face 45399049 on cell 5033083. The five vertices span 56.86 µm in the face-normal direction. The cell volume divided by wall face area gives 6.07 µm and the centre is 1.83 µm from the face plane. Two of the five triangles around the face centre form inverted tetrahedra with the cell centre. The common vertex-base test alone passes this face. The two internal failures nearby were repaired.

The optional Python wall display and layer audit now use signed projected triangle areas for polygon centres, matching OpenFOAM 13 and 14. On that wall face the previous triangle-magnitude formula placed the centre 0.272 µm away from the native value. The new calculation matched to within 10⁻¹³ m. The native written-mesh test and mesher already used the projected formula.

| Patch | Build | Faces traced | Any layers | All 14 | Median first height in µm | Median stack in mm |
| --- | --- | --- | --- | --- | --- | --- |
| blades | Before | 221124 | 99.22% | 81.46% | 14.98 | 1.119 |
| blades | After | 221126 | 99.22% | 81.47% | 14.98 | 1.119 |
| bladeEdges | Before | 239612 | 99.36% | 77.31% | 3.22 | 0.204 |
| bladeEdges | After | 239612 | 99.36% | 77.32% | 3.22 | 0.204 |
| bladeThin | Before | 158486 | 98.60% | 71.47% | 1.80 | 0.122 |
| bladeThin | After | 158486 | 98.60% | 71.47% | 1.80 | 0.122 |

The layer walk covers every positive-area face on each requested blade patch. A split or join can interrupt that walk. The two-sided wall audit also measures the original surface against the mesh, including regions between vertices.

The retained pass reports 0 hard wall failures. The finer wall check flags 2,903 faces with a vertex over 5% of a face size from the surface and 60,353 further faces reaching across a junction to a different patch. These are in-process counts. The independent patch audit below measures the written mesh. On bladeThin, the mesher estimates that 9.52% of the surface is thinner than the local cells. In those areas the part thickness averages 83 µm and the local cell size averages 125 µm. This limits the accuracy of the sharp edge.

| Patch | Area error before (%) | Area error now (%) | Max vertex distance now (µm) |
| --- | --- | --- | --- |
| bladeEdges | -0.000213 | -0.000213 | 381.444 |
| bladeThin | -0.172774 | -0.172774 | 151.914 |
| blades | -0.053260 | -0.053260 | 911.090 |
| hub | -0.033797 | -0.033793 | 795.617 |
| shaft | -0.215797 | -0.215797 | 66.668 |

### Where the tests fail

The centre test checks every triangle from a face edge to the face centre. The base test asks whether one vertex can be used as a common triangulation base for the incident cells. A positive total volume and an acceptable skewness do not guarantee either condition. A face failing both checks counts once in the total.

| Set | Total | Internal | Boundary | Centre only | Base only | Both |
| --- | --- | --- | --- | --- | --- | --- |
| Regression, OF14 | 1500 | 984 | 516 | 302 | 419 | 779 |
| VP1304 before | 6316 | 4838 | 1478 | 938 | 2075 | 3303 |
| VP1304 now | 3783 | 2779 | 1004 | 418 | 1373 | 1992 |

### Point contacts and thin walls

After adding the boundary point test, both GUI sweeps reproduced every mesh hash from the preceding run on the same release. All 317 patch comparisons, failed face lists and defective edge lists matched on each release. The test examined 1,376,556 boundary points per suite and found three pinches, all on the smaller unlayered cut-cell propeller. The number of strict passes stayed at 23.

Every edge at these three points has two oppositely oriented sides. Two separate loops of boundary faces meet at each point. The fluid cells at each contact form a single connected group, so assigning the two loops to disconnected groups of cells cannot resolve this case. The GUI crosshair identifies the first location. The case file `boundaryPointFailures.csv` lists them all. A result produced without this point check cannot enable automatic solver launch.

The smaller propeller has two surfaces in the input and 49 edge-connected boundary components with the original settings. The 47 smaller components together contain 427 faces covering 0.0001632 m². This is a wall fidelity concern despite the small total area and a single connected fluid region. Component counts can legitimately differ for intersecting inputs. On VP1304 the input and the primary mesh each have two components.

| Small propeller, no layers | Threads | Cells | Failed faces | Near the three sites | Pinches | Boundary components | Rotor area error | Verdict |
| --- | --- | --- | --- | --- | --- | --- | --- | --- |
| Original settings | 1 | 462,284 | 174 | 7 | 3 | 49 | -0.328% | REVIEW(face-tets) |
| Original settings | 32 | 462,284 | 174 | 7 | 3 | 49 | -0.328% | REVIEW(face-tets) |
| Local sizing | 32 | 469,032 | 172 | 5 | 1 | 49 | -0.327% | REVIEW(face-tets) |
| Finer at remaining pinch | 32 | 483,081 | 171 | 7 | 0 | 49 | -0.327% | REVIEW(face-tets) |
| Three thin-part levels | 32 | 587,911 | 264 | 3 | 3 | 84 | -0.266% | FAIL(1) |

The local sizing trial requested 0.78125 mm cells in three 6.25 mm radius spheres, each centred on an original pinch. The near count uses those same spheres. The finer trial halved the size again at the remaining pinch. The thin-part trial raised the maximum number of thin-part refinement levels from two to three on the original case without the spheres. These trials use independent GUI cases. They do not change the defaults or regression results.

The original settings produced the same mesh hash and defect lists on one and 32 threads. Local sizing removed two pinches. A second trial requested 0.390625 mm at the remaining point and removed all three, with 171 failing faces still present. All 49 boundary components remained. Raising the thin-part limit everywhere to three instead left four damaged wall faces. Regular OpenFOAM rejected three incorrectly oriented faces. The 264 decomposition failures and three pinches for that rejected run were measured separately after the GUI had blocked it.

For replay, start from `tests/regression/cases/propeller_cut_cells` in a separate case. Replace its `system/meshDict` with the [finer trial settings](examples/propeller_local_points.meshDict). The three spheres below use metres. The finer trial changed only the requested size at point 430906. Point IDs can change after remeshing.

| Original point | Centre (m) | Radius (m) | First cell size (m) | Second cell size (m) |
| --- | --- | --- | --- | --- |
| 39342 | (0.89784010750193466, 0.10833333333333588, 0.33332325928074047) | 0.00625 | 0.00078125 | 0.00078125 |
| 430906 | (0.78176095259311262, −0.072896573153389821, −0.050908073639359903) | 0.00625 | 0.00078125 | 0.000390625 |
| 450340 | (0.81627185231569688, 0.12081547118255037, −0.26670931534623399) | 0.00625 | 0.00078125 | 0.00078125 |

### Cells that require a change of shape

With the face polygons held fixed, can any cell centre lie on the inward side of every triangle joining an edge to its face centre? Each signed-distance constraint defines a half-space. An offline linear program maximised the smallest signed distance over all possible centre positions. A negative optimum indicates that even the best position violates at least one triangle. Changing the centroid alone cannot help such a cell.

| OpenFOAM 14 | Affected cells | No feasible centre | Of those, touching a boundary | Failed faces touching those cells |
| --- | --- | --- | --- | --- |
| Cut cell | 1,031 | 173 | 129 | 251 |
| Snapped | 957 | 115 | 82 | 175 |
| All 62 cases | 1,988 | 288 | 211 | 426 |
| VP1304 | 5,035 | 236 | 187 | 500 |

This conservative count requires a negative margin larger in magnitude than 10⁻⁷ of the cell radius measured to face centres. The calculation omits near-zero triangles and excludes cells with collapsed faces from the count. It does not test common-base visibility, skewness, weights or whether a valid location can be realised as a volume centroid. An uncounted cell can still be invalid. The written OpenFOAM test decides acceptance.

One extreme example is face 302461 in the tip region of `layer_rows_airfoil_cut_cells`. Six different vertex labels trace just three distinct coordinates in opposite directions. The native area is 8.27 × 10⁻²⁵ m². Round-off places the reported centre far from the actual vertices. Inspect the failed-face surface when locating a nearly collapsed polygon.

A separate read-only experiment tried changing which of two neighbouring cells owns one or two panels and rebuilding the shared polygon. It kept the outer faces fixed. Only one of 612,490 trials over all 1,500 failing faces passed the preliminary geometric filters. These filters included volume, wall distance, angle, skewness and decomposition. The experiment did not publish a mesh, and this operation is excluded from the production search.

### VP1304 repeat with the point check

A separate 32-thread GUI run produced 14,094,148 cells. The wall comparisons and the native face and edge reports agreed with the preceding VP1304 run. All 692,304 boundary points passed the new point check. The mesher took 388.35 seconds. The sampled regular OpenFOAM check took 330.53 seconds and the native face, edge and point check took 19.70 seconds. Threads reached 32 with an average of 10.71 busy cores during meshing.

For cell 5033083 near the earlier velocity peak, two of the five wall triangles have signed distances of −3.734 and −1.486 µm from the volume centre. This particular cell does have positions that satisfy the triangle-plane constraints. For example, maximising the minimum clearance to all 60 triangle planes while keeping the three wall distances within 20% gives a hypothetical clearance of 1.93 µm. Getting just 0.1 nm of positive clearance under those spacing constraints requires a change of at least 28.54 µm in at least one global coordinate of the centre. OpenFOAM computes that centre from the bounding faces. A solver setting cannot relocate it.

[Open the interactive blade-foot cell](VP1304_CELL.html) in a browser to inspect the five signed distances. If viewing online source, download the HTML file and open it locally. The visualisation uses measured coordinates in a local frame. The slider demonstrates the geometric constraint and has no effect on a mesh.

### Local refinement at the blade foot

A separate full-size run uses the saved refinement sphere near the earlier velocity peak. Its radius is 2.5 mm and its requested cell size is 0.25 mm. The local runs share their own settings. They are excluded from the primary before and after comparison.

| Run | Cells | Failed faces | Failed edges | Within 1 mm | Within 2.5 mm | Low weights | Verdict |
| --- | --- | --- | --- | --- | --- | --- | --- |
| Previous | 14094288 | 6316 | 28 | 3 | 8 | 4747 | REVIEW(face-tets) |
| Updated | 14094148 | 3783 | 0 | 1 | 5 | 4727 | REVIEW(face-tets) |
| Previous + local | 14101233 | 6334 | 28 | 0 | 0 | 4773 | REVIEW(face-tets) |
| Updated + local | 14101080 | 3804 | 0 | 0 | 0 | 4744 | REVIEW(face-tets) |

Local sizing eliminated the five failures within 2.5 mm of the prior velocity peak. The nearest one is now 3.58 mm away, and the whole mesh has 21 more failures. Both meshes still require review. A smaller residual count in that neighbourhood cannot demonstrate flow stability.

### Execution profile

VP1304 reached 32 worker threads with 617 observation intervals in which all 32 accumulated CPU time. The sampled peak resident memory was 33.0 GiB. CPU time divided by the sampled mesher duration gives approximately 10.59 busy cores on average. The native checkMesh process used one thread for approximately 336 seconds. Meshing took 56 seconds longer than before, including 52 seconds for the new search. The search is a candidate for parallel trials on disjoint neighbourhoods.

Across the 62 one-thread OpenFOAM 14 cases, the new neighbouring search used 16.6 seconds across all passes. Rotor 37 took 411 mesher seconds over 3 passes. Layer refinement accounted for 219.7 seconds and mesh optimisation for 106.7 seconds. Repeated work in those two stages is a useful target for profiling. The detailed repair timings overlap the overall quality measurement.

### Smaller propeller • GUI path comparison

| Path | Method | Cells | Bad faces before | Bad faces now | All 8 layers | Rotor area error |
| --- | --- | --- | --- | --- | --- | --- |
| Cut cell | Offset layers | 515667 | 283 | 137 | 89.57% | -0.30% |
| Snapped | Legacy enhanced | 504637 | 104 | 62 | 81.06% | -1.57% |
| Snapped | Constraint planner | 504633 | 63 | 48 | 81.37% | -1.57% |

These three runs use the same smaller geometry and 32 threads. The two snapped runs start from the cut-cell case, switch path in Setup and save the selected layer method. Performance on these runs cannot establish the result on VP1304.

### Thread scaling

| Requested | Observed | Mesher seconds | Speedup | GUI seconds | Failed faces |
| --- | --- | --- | --- | --- | --- |
| 1 | 1 | 26.1 | 1.00× | 35.25 | 137 |
| 2 | 2 | 16.74 | 1.56× | 25.63 | 137 |
| 4 | 4 | 11.4 | 2.29× | 20.82 | 137 |
| 8 | 8 | 8.48 | 3.08× | 17.62 | 137 |
| 16 | 16 | 7.64 | 3.42× | 16.81 | 137 |
| 24 | 24 | 7.68 | 3.40× | 16.81 | 137 |
| 32 | 32 | 7.98 | 3.27× | 17.07 | 137 |

The small offset-layer propeller ran once per thread count on OpenFOAM 14. The fastest measured mesher run used 16 threads. GUI time includes final checks. All seven settings produced the same mesh hash. Worker counts show the maximum observed, and some phases run serially. A reliable speed estimate needs more than one timing per setting.

## What other meshers do

Fluent smooths prism growth and can compress layers or terminate them in steps near collisions. It also uses local changes such as edge swaps and node insertion to improve poor elements. These are useful precedents for treating a damaged stack as a group and checking the transition back into the core. [Fluent prism generation](https://ansyshelp.ansys.com/public/views/secured/corp/v252/en/flu_ug/tgd_user_prism.html) and [mesh improvement](https://ansyshelp.ansys.com/public/Views/Secured/corp/v252/en/flu_ug/tgd_user_improve_mesh.html) describe those choices.

NASA Cart3D distinguishes disconnected fluid regions within a cut cell. CGAL describes separating non-manifold surface neighbourhoods by duplicating vertices. Tessera traces the connected volumes incident on the affected edge, then requires a measurable transverse clearance and rechecks the affected cells. [NASA Cart3D mesh generation](https://www.nas.nasa.gov/publications/software/docs/cart3d/pages/meshGeneration.html) and [CGAL polygon mesh repair](https://doc.cgal.org/latest/PMP_Mesh_repair/) give the background.

Tessera still needs a general way to remove a malformed patch of cells and rebuild the transition to the next sound layer. A useful next test is to retain the outer surface and the surrounding good faces, try different layer counts inside that region and reject any replacement with an open interface, a wall error or a new decomposition failure.

## VP1304 reference for a future flow run

The saved whole-domain MRF case uses a diameter of 0.25 m, 15 revolutions per second and an inlet speed of 3 m/s. The advance coefficient J = U/(nD) is 0.8. For the nearest measured point, SVA Potsdam reports J = 0.7985, KT = 0.5117, 10 KQ = 1.1836 and open-water efficiency 0.549. The torque coefficient KQ is therefore 0.11836. These are blade-only measurements from test 11F0395. See [SVA Report 3752, table on page 2.13](https://www.sva-potsdam.de/wp-content/uploads/2016/04/SVA_report_3752.pdf#page=20) and [SVA open-water corrections](https://www.sva-potsdam.de/wp-content/uploads/2016/03/explanation_OWT.pdf#page=5).

Integrate the blades, bladeEdges and bladeThin patches together. Exclude the shaft and hub for this comparison. The blade-foot openings and shaft gap in the prepared geometry have been closed. SVA lists density 998.99 kg/m³ and kinematic viscosity 1.124 × 10⁻⁶ m²/s at 15.6 °C. The prepared case uses 998.67 kg/m³ and 1.070 × 10⁻⁶ m²/s. Record the geometry differences and match the water properties and advance coefficient before interpreting small performance differences. Compare the mean loads and their drift alongside residuals. Pressure, velocity and turbulence relaxation should be checked if iterations are unstable.

[Per-case regression results](connected-regression.csv) · [Repair design](ARCHITECTURE.md#local-topology-reconstruction) · [GUI checks](../gui/README.md#mesh-acceptance)
