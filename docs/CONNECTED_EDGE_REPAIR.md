# Connected multi-edge reconstruction

OpenFOAM 14 · mesher/robust-walls · 21 December 2026

## Written meshes

The implementation under test was compared with f127efc, which already included two-column repair. Both builds used matching source file hashes, byte-identical meshDict files and the same meshing paths. The GUI requested 32 threads for these comparisons. Of nine cases, **2 passed the strict checks** (Blunt NACA 0012 and Snapped sphere). All passed ordinary checkMesh. No mesh had defective boundary edges, pinched boundary points, missing patches, empty patches or unmapped patches.

| Case | Path | Before | After | Internal | Wall | Cleared | New |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| Propeller 2.0 (VP1304) | Cut cell | 2,155 | 2,154 | 1,601 | 553 | 1 | 0 |
| Propeller 1.0 | Cut cell | 1,392 | 1,389 | 1,261 | 128 | 3 | 0 |
| Rotor 37 | Snapped | 279 | 279 | 215 | 64 | 0 | 0 |
| Airfoil | Cut cell | 38 | 38 | 37 | 1 | 0 | 0 |
| NACA 0012 tip | Cut cell | 72 | 72 | 62 | 10 | 0 | 0 |
| Small propeller | Cut cell | 68 | 68 | 50 | 18 | 0 | 0 |
| Elbow | Snapped | 40 | 40 | 33 | 7 | 0 | 0 |
| Blunt NACA 0012 | Cut cell | 0 | 0 | 0 | 0 | 0 | 0 |
| Snapped sphere | Snapped | 0 | 0 | 0 | 0 | 0 | 0 |

Across the nine meshes, 2 improved and 7 were unchanged by failure count. The final failure lists contained **4 fewer failing faces**. The comparison matches patch names and three-dimensional face centres rounded to 11 decimal places in metres. It counts moved failures as both a removal and an addition. [Changed locations](connected-edge-changes.csv)

## Connected repairs in retained passes

The GUI reported 3 accepted groups among 9,507 candidates, including 0 accepted groups with unequal rows. This operation locally cleared 4 faces. The recorded times cover discovery and evaluation for all passes. Applying changes and renumbering the mesh are included in the full mesh time. [Accepted trials](connected-edge-trials.csv)

| Case | Groups | Accepted | Staggered | Trials | Surface or layout | Other rejections | Peak team | Time (ms) |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| Propeller 2.0 (VP1304) | 4,081 | 1 | 0 | 508,288 | 344,264 | 164,023 | 32 | 2,083 |
| Propeller 1.0 | 2,881 | 2 | 0 | 499,318 | 302,521 | 196,795 | 32 | 1,463 |
| Rotor 37 | 1,447 | 0 | 0 | 116,027 | 26,271 | 89,756 | 32 | 422 |
| Airfoil | 644 | 0 | 0 | 70,397 | 23,149 | 47,248 | 32 | 158 |
| NACA 0012 tip | 207 | 0 | 0 | 9,828 | 7,620 | 2,208 | 32 | 39 |
| Small propeller | 144 | 0 | 0 | 24,258 | 6,498 | 17,760 | 32 | 84 |
| Elbow | 103 | 0 | 0 | 3,851 | 491 | 3,360 | 32 | 15 |
| Blunt NACA 0012 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 |
| Snapped sphere | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 |

The existing pair repair stayed active. The connected stage found three additional repairs. Each joined three columns of 13 rows. On Propeller 1.0, two repairs removed one internal failure and two wall failures. The change on VP1304 removed one bladeEdges failure away from the critical location. Neither propeller gained a new failing location. The snapped path evaluated the new operation on Rotor 37 and the elbow but accepted no connected repairs. The snapped sphere already passed.

The 4,096-group work limit counts planned groups. The final report excludes groups that overlapped an earlier accepted change. The VP1304 result therefore describes a bounded search. It does not establish that all possible wall groups were tried.

### Why trials stopped

The most frequent rejections on both large propellers were the surface and layout checks. On snapped Rotor 37, the largest count came from face decomposition (51,424 trials). On the snapped elbow, it came from non-orthogonality (1,907 trials). Relaxing the surface tolerance would leave those problems in place. On the airfoil, layer spacing alone stopped 22,216 trials.

[Rejection counts by check](connected-edge-rejections.csv) report the first failed check in each attempted layout. Multiple trials can concern the same face. The figures should not be read as counts of unique defects.

## The VP1304 blade foot

The nearest failed wall face is 62.35 µm from the position of the earlier velocity spike. Cell volume divided by wall area gives a depth of 6.07 µm. The wall-normal displacement to the named source is 40.24 µm. The segment to the source crosses 4 internal faces. Crossings can include side panels. These measurements describe a geometric problem and cannot identify the cause of divergence on their own.

The mesher tried both shared edges at the blade foot, following 10, 13 and 10 rows. The next edge on the third wall was 26.35 µm from the blade, beyond its 21.47 µm limit. Following the out-of-tolerance edges led through seven wall faces on the blades patch. All six shared edges would have to change to fit these walls while preserving the original vertices and area limits.

The following edges exceed the midpoint limit even if a single child occupies the largest allowed replacement area. The cap is 0.05 × √(1.02 × parent area). The trace uses the actual named blade triangles, unmodified mesh points and adjoining faces identified by vertex labels. [Full trace](connected-edge-blade.csv)

| Wall face | Edge | Opposite face | Opposite patch | Distance (µm) | Limit (µm) | Excess (µm) |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| 45403525 | 0 | 45403524 | blades | 25.82 | 20.46 | 5.36 |
| 45403525 | 1 | 45403513 | blades | 25.97 | 20.46 | 5.51 |
| 45403513 | 0 | 45403525 | blades | 25.97 | 21.47 | 4.50 |
| 45403513 | 2 | 45403512 | blades | 26.35 | 21.47 | 4.87 |
| 45403512 | 0 | 45403516 | blades | 26.57 | 24.04 | 2.53 |
| 45403512 | 1 | 45403513 | blades | 26.35 | 24.04 | 2.30 |
| 45403516 | 1 | 45403512 | blades | 26.57 | 25.37 | 1.20 |
| 45403516 | 2 | 45403521 | blades | 28.03 | 25.37 | 2.65 |
| 45403521 | 2 | 45403518 | blades | 54.31 | 30.38 | 23.93 |
| 45403518 | 0 | 45403521 | blades | 54.31 | 49.41 | 4.90 |

### A larger surface test

The sixth face (45403521) shares an edge with the seventh whose midpoint is 54.31 µm from the blade. None of the seven standard projection fractions on that edge could meet both the shift limit and the two new segment limits. I therefore tried a denser grid on the sixth face, allowing one point on each of the two required edges. After screening for shift and segment bounds, 83 and 7 locations remained on its two edges, giving 581 pairs. I checked all 45 non-crossing polygon partitions of the resulting six vertices at each pair.

No split passed the size, orientation, area and midpoint checks together. With a single intact polygon the centre lay 34.29 to 37.13 µm from the blade. Its limit was at most 30.04 µm. This is a result for the sampled positions. It does not rule out a different construction.

With two projected points on the last edge, a second search found a wall layout spanning the seven original faces. The layout splits the first and sixth walls. It uses nine polygons, preserves all 17 directed exterior edges and moves no old vertices. Its maximum area change per parent is 0.844%. The tightest projection moves 30.045 µm against a 30.077 µm limit. This is a small margin.

The [saved surface proposal](../tests/tools/refill/connected_wall.json) records the original points and connectivity, seven fractions on six shared edges, and the new polygon indices. The [replay test](../tests/tools/check_connected_wall.py) checks the source hash, projects each point against the named blade triangles and independently measures all nine children. Five deliberate changes were rejected, covering excessive shift, a missing vertex, reversed winding, a perimeter split and a displaced face centre.

This proposal is **surface only**. The production repair still handles three columns. A larger repair would have to carry both points along the same layer interface, find compatible stopping rows across seven columns and check the assembled volume cells. In particular, the first column has a wall depth of only 6.07 µm. A successful surface fit alone gives no assurance that its neighbouring cells have valid volumes, face tetrahedra or layer spacing.

## Audit

The earlier [shared-edge repair](SHARED_EDGE_REPAIR.md) already joined two layer columns. Three other paths in this branch addressed related problems.

| Existing path | What it can do | Why it could miss this defect |
| --- | --- | --- |
| sourceWall and jointRepair | Insert two surface crossings and adjust nearby cells | A straight chord between crossings can miss the surface. The new points do not continue through the stack. |
| refillRegion and the connected cavity repair | Replace connected groups of cells | These operations keep the external wall perimeter fixed. |
| regional and regeneratePair | Adjust adjacent columns and use a common growth profile | They leave the wall edges in place. |
| planStrip and advancePair | Rebuild a shared edge across staggered rows and triangle fans | The second edge on the middle face must stay fixed. A separately healthy neighbour may be absent from the queue. |

All four paths were wired in. The new operation reuses stack discovery, strip traversal, source lookup, side construction, panel stitching, cell checks and publication. It runs after the existing one-column and two-column attempts, before the interior repartition. The snapped and cut-cell paths both reach it through regenerateLayers. It requires a source octree, a skewness below 4, a remaining face decomposition failure, and an eligible wall stack. It runs on an undecomposed mesh in shared memory.

## Repair rules

1. Search a failing wall and its immediate wall neighbours. A middle wall can be healthy. Join two compatible strips by matching vertex labels with opposite winding. Require the same patch, aligned normals, three distinct columns and a failed face in their union. Preserve protected panels, hub points, zone boundaries and patch names.
2. Follow each side independently to a common stopping row in the middle column. Preserve the actual positions of hanging vertices on each rail. If the outer columns meet in a common cell, end at an earlier transition with three distinct cells.
3. Project candidates on both edges onto their named source. Try the midpoint and positions at 20%, 33% and 12.5% from each end. Test an intact middle polygon with both points inserted, a cut joining the two points, cuts to existing corners and fans based at either point. Build the middle once per layout. Prefer intact neighbours. Reuse the outer layouts across placements on the opposite side.
4. Use the original cap as the reference for orientation, area and displacement. Keep original wall vertices fixed. The wall shift limit is 5% of the square root of the smaller parent area. Each new wall face must pass its own centre and edge-midpoint tests. Old unmodified edges, new half-edges and chords are included. Total wall area per footprint must stay within 2%.
5. Recompute cell centres and volumes from the assembled shells. Close the second seam with oppositely signed triangles in the swept-volume calculation. Check shell connectivity, positive volume, face decomposition, interpolation weights, skew, non-orthogonality and layer spacing. Retain at least one repaired face and no failed faces in the trial. A shorter attempt is possible only at a common interface with complete transition cells.
6. Publish accepted, non-overlapping proposals in deterministic order. All three columns change together. An unsuccessful candidate leaves no new points or panels in the mesh.

## Limits and interpretation

The operation treats two edges and three columns at once. It cannot change a blade-to-hub seam, cross a protected divider or replace an arbitrary number of neighbouring walls. The current bound is 4,096 candidate groups per invocation. Each group gets up to 80 cell trials over the full height and 32 each at up to two shorter heights. Each pair of positions has an additional limit of 16 cell trials. The reported attempts also include layouts rejected during surface checks.

Open **Quality** to inspect the retained pass. The connected repair line reports candidate groups, trials, accepted groups, locally cleared faces, staggered repairs, surface or layout rejections, other rejections and peak team size. The layer volume total includes these attempts. Counters describe the work done locally. The written failure lists determine whether the finished mesh may proceed to the solver.

The GUI runs used the standard checkMesh and native face decomposition tests. The optional extended checkMesh sweep was off. No automatic launch is allowed on unresolved meshes. There was no new CFD run. These targeted tests do not replace the outstanding 62-case mesh regression on OpenFOAM 13 and 14.

## Wall measurements

[Patch measurements](connected-edge-walls.csv) compare area, first-layer height, layer coverage and source distances on the final written meshes. The percentage errors compare patch area with the mapped source area. Small changes in layer coverage can affect a much larger count of fine faces.

The seven unchanged cases had identical mesh and failure digests. On VP1304, coverage at the full requested layer count changed by less than 0.001 percentage points on each measured blade patch. The bladeEdges patch lost 0.00055 percentage points of full coverage. On Propeller 1.0 the corresponding coverage increased by 0.00471 percentage points. The largest shift in measured median first-layer height across both propellers was 0.000031 µm. These are small differences. Existing errors remain important, particularly the 23.51% and 16.51% area deficits on Rotor 37 blade_4 and blade_1, unchanged from the baseline.

The seven smaller cases also have older regression snapshots. Only the snapped sphere matched its stored snapshot exactly, on both builds. The other six already differed from those snapshots at f127efc. The regression geometry comparison reported no material change on these six. Their old reference files were left alone.

## Performance

| Case | Baseline (s) | Upgraded (s) | GUI (s) | Peak memory (GiB) | Connected stage (s) | Stage mean CPU cores |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| Propeller 2.0 (VP1304) | 482.67 | 485.19 | 848.43 | 33.06 | 2.083 | 16.23 |
| Propeller 1.0 | 202.6 | 204.18 | 267.73 | 9.38 | 1.463 | 19.56 |
| Rotor 37 | 156.05 | 156.42 | 165.3 | 1.31 | 0.422 | 22.36 |
| Airfoil | 18.64 | 18.82 | 21.56 | 0.43 | 0.158 | 23.91 |
| NACA 0012 tip | 9.35 | 8.95 | 12.69 | 0.62 | 0.039 | 9.33 |
| Small propeller | 12.1 | 11.82 | 20.99 | 1.38 | 0.084 | 20.61 |
| Elbow | 41.34 | 41.56 | 45.14 | 0.48 | 0.015 | 15.33 |
| Blunt NACA 0012 | 1.31 | 1.31 | 4.72 | 0.31 | 0.0 | — |
| Snapped sphere | 2.31 | 2.27 | 4.02 | 0.15 | 0.0 | — |

The meshing timer includes writing the mesh. The GUI timer also includes the independent checks. The patch audits and subsequent blade tracing are separate. Each production timing represents one run, so small differences can reflect measurement noise. [Full run records and hashes](connected-edge-results.csv)

Workers discover neighbouring strips and construct proposals in parallel. The mesher queues at most 256 middle walls at once and evaluates groups in batches of 128. Each job has private space for candidate points. It builds each outer partition on demand and reuses it for the other arm. Once all workers have finished a batch, one ordered pass resolves overlaps and compacts the new points.

### Small propeller

| Requested | Observed | Peak team | Accepted | Connected (ms) | Mesh (s) | GUI (s) | Mean CPU cores | Failures |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 1 | 1 | 1 | 0 | 939 | 35.65 | 44.78 | 1.0 | 68 |
| 8 | 8 | 8 | 0 | 136 | 12.67 | 21.79 | 3.33 | 68 |
| 16 | 16 | 16 | 0 | 88 | 11.82 | 21.0 | 4.25 | 68 |
| 32 | 32 | 32 | 0 | 84 | 11.82 | 20.99 | 6.0 | 68 |

The sweep produced 1 distinct five-file mesh digest and 1 distinct failure-list digest. The lowest recorded time was 11.82 s. Connected candidate logs matched in order across thread counts.

### Elbow

| Requested | Observed | Peak team | Accepted | Connected (ms) | Mesh (s) | GUI (s) | Mean CPU cores | Failures |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 1 | 1 | 1 | 0 | 122 | 94.17 | 97.66 | 1.0 | 40 |
| 8 | 8 | 8 | 0 | 19 | 30.79 | 33.81 | 3.65 | 40 |
| 16 | 16 | 16 | 0 | 19 | 32.16 | 35.41 | 4.35 | 40 |
| 32 | 32 | 32 | 0 | 15 | 41.56 | 45.14 | 5.22 | 40 |

The sweep produced 1 distinct five-file mesh digest and 1 distinct failure-list digest. The lowest recorded time was 30.79 s. Connected candidate logs matched in order across thread counts.

### Propeller 1.0

| Requested | Observed | Peak team | Accepted | Connected (ms) | Mesh (s) | GUI (s) | Mean CPU cores | Failures |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 8 | 8 | 8 | 2 | 2,626 | 220.77 | 288.39 | 2.51 | 1389 |
| 32 | 32 | 32 | 2 | 1,463 | 204.18 | 267.73 | 4.74 | 1389 |

The sweep produced 1 distinct five-file mesh digest and 1 distinct failure-list digest. The lowest recorded time was 204.18 s. Connected candidate logs matched in order across thread counts.

At the 32-thread setting, the connected stage used a team of 32 on each production propeller. It averaged 16.22 active CPU cores on VP1304 and 19.56 on Propeller 1.0. On VP1304, it took 2.083 seconds of 485.19 seconds total, or 0.43%. On Propeller 1.0, it took 1.463 seconds of 204.18 seconds total, or 0.72%.

The existing irregular-region repair took 53.95 seconds on VP1304 and 50.64 seconds on Propeller 1.0. It averaged 1.43 and 1.12 CPU cores respectively. Neighbour repair took another 44.49 and 29.17 seconds at 1.51 and 1.20 cores. These older operations offer considerably more scope for speed improvements than further tuning the new stage.

The 144-group fixture was fastest with eight threads. Its median was 14.25 ms, compared with 17.94 ms at 32 threads and 50.945 ms at one. For the small propeller the connected stage sped up by 11.18× between one and 32 threads. Its full mesh sped up by 3.02×, with the same measured time at 16 and 32.

The snapped elbow used 94.17 s with one thread, 30.79 s with eight, 32.16 s with sixteen and 41.56 s with 32. Its connected stage took 122, 19, 19 and 15 ms respectively. Increasing the thread count helped the new stage, but eight threads gave the lowest measured end-to-end meshing time on this case.

With eight and 32 threads, the two successful Propeller 1.0 repairs came from the same 2,881 groups in the same order. At 32 threads, the connected stage took 44.3% less time and the entire mesh took 7.5% less time than at eight. The comparison covers only a single timed run at each setting.

Mesh digests cover points, faces, owner, neighbour and boundary. The regression harness strips release banners for suite cases. The two production propellers use raw hashes. The observed count is the peak process thread count. Mean CPU cores are measured by adding user and system CPU time and dividing by elapsed time.

## Focused tests

The OpenFOAM 14 tests exercised 22 fixtures. Nineteen had to remove the defects and pass the written face, edge, boundary point and checkMesh tests. Three exercised refusal or rollback. The new cases covered the following conditions.

| Fixture | Expected outcome |
| --- | --- |
| shared_chain | Rebuild 144 groups and remove all 1,728 failing faces with 6,912 cells retained. Protect named perimeter faces. |
| shared_chain_auto | First prove that two separate pair attempts fail. Then allow the production sequence to repair both defects together. |
| shared_chain_step | Join staggered rows and retain the two hanging points at the row transition. |
| shared_corner | Reach a damaged end through a healthy neighbour on a turn. Verify each column’s volume independently after projecting both edges. |
| shared_chain_ridge | Detect a chord across a recessed surface and leave every original point, face and cell unchanged. |

The ridge test guards against treating an unmeasured chord as a perfect fit. Each chord starts with an unmeasured value and is checked against the source before use. The two large fixtures compare all five written mesh files against the serial run.

### Controlled timing of 144 connected repairs

| Threads | Runs | Fastest (ms) | Median (ms) | Slowest (ms) | Speedup vs serial |
| --- | ---: | ---: | ---: | ---: | ---: |
| 1 | 5 | 48.96 | 50.95 | 52.15 | 1.00× |
| 4 | 1 | 19.15 | 19.15 | 19.15 | 2.66× |
| 8 | 5 | 13.46 | 14.25 | 20.99 | 3.58× |
| 16 | 5 | 16.13 | 16.32 | 16.88 | 3.12× |
| 32 | 5 | 17.68 | 17.94 | 19.51 | 2.84× |

This timer includes the reconstruction, committing all changes and renumbering the fixture. Four threads supplied one verification sample. Each other setting has five timings. [Timing samples](connected-edge-fixture.csv)

## Reproduce

Use a separate OpenFOAM 14 build and one fresh case at a time in the GUI. Select the saved path and layer method from [the case records](connected-edge-results.csv) and retain the remaining settings. Choose the thread count, generate the mesh and inspect the retained pass under **Quality**. The server environment had GOMP_SPINCOUNT=2000, CFMESH_TIMINGS=1 and CFMESH_TRACE_STACKS=1. Each written mesh was checked with the native OpenFOAM utility and an independent boundary audit.

The 22 offset, cavity and solver verdict tests passed. The GUI tests covered older summaries, the new counters and switching paths and layer methods. All 62 regression dictionaries passed the schema checks. Those checks validate settings only.

These commands run the focused tests against an existing build. The final command needs the original VP1304 source file from the validation case.

```bash
GOMP_SPINCOUNT=2000 TESSERA_SHARED_THREADS="4 8 16 32 1 32 16 8 8 1 16 32 8 16 1 32 32 16 8 1" bash tests/tools/check_cavity_refill.sh build-of14
OPENFOAM_VERSION=14 python3 tests/gui/check_mesh_path.py --build build-of14
python3 tests/tools/test_wall_offsets.py
python3 tests/tools/test_cavity_constraints.py
python3 tests/tools/test_mesh_verdict.py
python3 tests/schema/check_schema.py
python3 tests/tools/check_connected_wall.py /path/to/constant/triSurface/vp1304_mrf.fms
```
