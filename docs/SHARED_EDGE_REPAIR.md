# Shared-edge reconstruction

OpenFOAM 14 · mesher/robust-walls · 21 December 2026

The follow-up [connected multi-edge repair](CONNECTED_EDGE_REPAIR.md) tests two shared edges together across three columns.

## Written meshes

The code under test is 940dd23. Each comparison used the same source-file hash, identical meshDict contents and the same meshing path as the baseline, with 32 threads requested in the GUI. All 9 meshes passed ordinary checkMesh. The stricter checks passed on **2 of 9**. VP1304 still requires review, so no CFD run was started.

The shared-edge stage accepted 23 of 3,347 eligible pairs in the retained passes. Of these, 23 repairs involved existing triangle fans and 7 involved staggered rows. A pair can belong to both groups. The two counts at the right of the table compare failing locations in the written meshes.

| Case | Path | Before | After | Internal | Wall | Cleared | New |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| Propeller 2.0 (VP1304) | Cut cell | 2,157 | 2,155 | 1,601 | 554 | 2 | 0 |
| Propeller 1.0 | Cut cell | 1,408 | 1,392 | 1,262 | 130 | 16 | 0 |
| Rotor 37 | Snapped | 283 | 279 | 215 | 64 | 4 | 0 |
| Airfoil | Cut cell | 38 | 38 | 37 | 1 | 0 | 0 |
| NACA 0012 tip | Cut cell | 72 | 72 | 62 | 10 | 0 | 0 |
| Small propeller | Cut cell | 68 | 68 | 50 | 18 | 0 | 0 |
| Elbow | Snapped | 40 | 40 | 33 | 7 | 0 | 0 |
| Blunt NACA 0012 | Cut cell | 0 | 0 | 0 | 0 | 0 | 0 |
| Snapped sphere | Snapped | 0 | 0 | 0 | 0 | 0 | 0 |

The 23 accepted pairs correspond to 22 fewer failing locations across the nine written meshes. Propeller 1.0 accepted 17 pairs, including four with staggered rows. A later interior repair cleared 12 faces compared with 13 in the baseline. The net improvement was 16 faces, of which 11 were internal and five were on the wall. Both removals on VP1304 were on the bladeEdges patch, away from the blade foot.

The locations are keyed by patch and three-dimensional face centre rounded to eleven decimal places in metres. This avoids treating face renumbering as a repair. New locations can include a changed face near a previous failure. The sample is targeted. It does not establish a pass rate for the full regression set.

## What changed

The previous build (e26ad36) could split two adjacent wall columns. It looked for one polygon per interface and stopped at a fan of triangles. Earlier repair passes often created exactly those fans. A large number of single-column trials could also exhaust the budget before the pair was tried.

Both cut cells and snapped meshes use the same layer regeneration stage. This is shared-memory OpenMP work. It applies to a single mesh with a source octree and no processor boundaries. The repair runs automatically once the skewness is below 4 and that stage sees residual face decomposition failures at a wall or in reachable layer cells. A mesh without such failures needs no shared-edge repair. The boundary-layer method still determines which stacks are available.

1. Start with a failing wall, then consider walls reached from damaged internal faces. Match the same two vertex indices in reverse order on the same input patch. Follow the two sets of layer edges and recover a ring only when all its triangles share one hub and the same two cells.
2. Match each shared panel by its two endpoints. Advance only the column that reaches its next full interface. A coarse column keeps the hanging points where it meets several shorter rows. End the repair at a common edge under two transition cells.
3. Try a midpoint and two off-centre positions on the shared edge. If the surface checks rule out all three, try both fifths and then both eighths measured from the ends. Project the new point onto the named source surface. Carry the offset through the inner rows and return to the old edge at the transition. Keep all existing wall vertices fixed.
4. Try a two-way cut, an intact polygon with the new edge point, or a fan from that point. The two sides can choose different layouts. Reuse the projection, surface checks and each side's proposed faces across combinations. Stop repeating a single-column wall test if only the interior layout would change.
5. Recompute actual cell centres and volumes. Check oriented cell shells, swept volume, decomposition from both cells, interpolation weights, non-orthogonality, skewness and layer spacing. Reject the entire pair on failure. Do not cross a named interface or a zone boundary, or retire a protected hub.
6. Commit non-overlapping winners in seed and edge order. Retire unused triangles, remap affected face labels and their named sets, and remove unused hubs. The new shared point is inserted once in the transition panel. A rejected layout leaves no new topology in the mesh.

Discovery and trial evaluation run in parallel with private geometry caches. Workers use disjoint ranges in preallocated point storage. Mesh publication runs in a fixed order. The queue is limited to 2,048 eligible pairs per invocation and evaluates up to 128 together. Small batches use fewer workers. Face addressing assigns each receiver a disjoint range of faces. Small meshes limit the team for renumbering and addressing to one worker per 4,096-cell block. Surface searches have a synchronized five-warning limit.

## Reading the GUI

Open **Quality** after meshing. The shared-edge line reports the retained pass, including attempts involving split caps, accepted pairs, local repairs, rejection counts and peak team size. Shared trials are included in the overall layer volume totals. One trial can repair multiple faces. A local repair can also be superseded by a later quality pass.

The written mesh is decisive. The stricter test evaluates face-centre triangles and a common base for the two sides of each internal face. Ordinary OpenFOAM checkMesh can succeed while this test still finds failures. The solver interlock stays in place.

## What ran on each case

| Case | Eligible pairs | Accepted | Through fans | Staggered accepted / tried | Shared stage (ms) | Mesh before (s) | Mesh after (s) |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| Propeller 2.0 (VP1304) | 1,767 | 2 | 2 | 0 / 1150 | 214 | 488.97 | 482.67 |
| Propeller 1.0 | 920 | 17 | 17 | 4 / 476 | 113 | 203.96 | 202.60 |
| Rotor 37 | 392 | 4 | 4 | 3 / 224 | 30 | 156.78 | 156.05 |
| Airfoil | 134 | 0 | 0 | 0 / 2 | 9 | 18.74 | 18.64 |
| NACA 0012 tip | 55 | 0 | 0 | 0 / 30 | 3 | 9.00 | 9.35 |
| Small propeller | 44 | 0 | 0 | 0 / 6 | 5 | 11.96 | 12.10 |
| Elbow | 35 | 0 | 0 | 0 / 3 | 4 | 41.91 | 41.34 |
| Blunt NACA 0012 | 0 | 0 | 0 | 0 / 0 | 0 | 1.35 | 1.31 |
| Snapped sphere | 0 | 0 | 0 | 0 / 0 | 0 | 2.32 | 2.31 |

The timer for the shared stage covers discovery and trials across all passes. Counts come from the retained pass. Whole-mesh times include publication, renumbering, and writing the mesh. These are single runs, so small timing differences may be noise. The separate GUI time also includes validation. An independent audit matched the named patches. There were no missing, empty or unmapped mesh patches, defective boundary edges or pinched boundary points in this sample.

## Propeller 2.0

The Potsdam VP1304 mesh has 14,096,701 cells. The closest remaining wall defect is 62.35 µm from the previous velocity spike. Its volume divided by wall area is 6.07 µm. The source lies 40.24 µm away in the normal direction. The segment to the mapped source crosses 4 internal faces. Crossings can include side panels. This is a geometric warning and does not establish the cause of the solver divergence.

The two footprints at the critical edge are 0.6816 and 0.1641 mm². Its midpoint is 25.82 µm from the source. The permitted shift there is 20.25 µm, based on the smaller wall face. This explains why the central placement cannot pass. A split nearer an endpoint still has to satisfy every child-face and layer-volume check.

The repair reached faces 45403458 and 45403459 through 13 panels, with 10 rows on one side, 13 on the other and 12 split caps. The actual rejection came before projection. On 45403459, edge 1 meets a third wall face, 45403447. Its midpoint is 25.97 µm from the blade. If this edge stays fixed, at least one child must contain it. Even giving that child the entire permitted area of 102% of the parent would only allow 20.46 µm. The [wall edge measurements](shared-edge-blade.csv) give this upper bound for each edge. The other three pairs tried on the failing pentagon were rejected on surface, spacing or face decomposition checks.

A repair that moves both shared edges while preserving the surrounding mesh needs at least three columns. An offline geometric test varied both split positions from 8% to 92% in 1% steps, plus 12.5% and 87.5%. Of 3,008 combinations remaining after the displacement and first-face tests, 784 met the surface tests on the first two faces for at least one layout. A direct cut joining the two new points never passed. These are potential placements only. They still need the third face, the reconstructed cells and the final mesh checks. The production code changes one shared edge at a time.

| Measurement | Before | After |
| --- | ---: | ---: |
| Failures within 1 mm of the spike | 1 | 1 |
| Failures within 2 mm | 3 | 3 |
| Failed wall faces whose source path crosses an internal face | 326 | 324 |
| Failed wall faces with four or more crossings | 150 | 150 |

| Patch | Mesh | Area error (%) | Layer coverage (%) | Full count (%) | First height (µm) | P95 distance (µm) |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| bladeEdges | Before | -0.0002 | 99.3559 | 77.3108 | 3.2247 | 4.7322 |
| bladeEdges | After | -0.0002 | 99.3559 | 77.3040 | 3.2246 | 4.7322 |
| bladeThin | Before | -0.1728 | 98.6001 | 71.4419 | 1.8021 | 3.7022 |
| bladeThin | After | -0.1728 | 98.6001 | 71.4588 | 1.8021 | 3.7022 |
| blades | Before | -0.0533 | 99.2249 | 81.4784 | 14.9772 | 4.9955 |
| blades | After | -0.0533 | 99.2249 | 81.4870 | 14.9772 | 4.9955 |
| hub | Before | -0.0338 | — | — | — | 27.0610 |
| hub | After | -0.0338 | — | — | — | 27.0610 |

Coverage uses area. The first-layer height is the median on the written mesh. Full count is the fraction of the patch area with the requested number of rows. Area error compares a boundary patch to its mapped source. P95 is the 95th percentile of source distance at interior samples.

The VP1304 blade median first height was unchanged at 14.977 µm. Full layer coverage on the main blade rose by 0.009 percentage points while the bladeEdges patch lost 0.007 points. The coarse snapped Rotor 37 case still has large differences in mapped area on blade_1 and blade_4, down 16.5% and 23.5% relative to their source areas respectively. Both area differences predate this change. Retaining patch names does not guarantee wall fidelity.

## Scaling

The connected fixture has 6,912 input cells, 144 disjoint damaged pairs and 576 failing triangles. It checks zero remaining decomposition and boundary defects after repair. All five mesh files have identical SHA-256 hashes across worker counts. The timer includes discovery, evaluation and publication. Each entry below is the median of five fresh runs. The 4-thread run is a separate correctness check.

| Threads | Initial (ms) | First tuning (ms) | Final (ms) | Final speedup |
| --- | ---: | ---: | ---: | ---: |
| 1 | 16.54 | 17.64 | 16.74 | 1.00× |
| 8 | 9.04 | 7.43 | 6.27 | 2.67× |
| 16 | 14.20 | 10.65 | 8.59 | 1.95× |
| 32 | 23.55 | 14.32 | 8.89 | 1.88× |

The initial build supported matched rows. The first tuning added staggered rows, reduced idle work during renumbering, and partitioned owner and neighbour updates. The final build also reduced cell adjacency overhead, reused surface samples and extended the split-position search.

### Small propeller

| Requested | Observed | Peak team | Pairs repaired | Shared stage (ms) | Mesh (s) | Speedup vs 1 thread | GUI (s) | Mean CPU cores | Failures |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 1 | 1 | 1 | 0 | 37 | 34.95 | 1.00× | 45.58 | 1.0 | 68 |
| 8 | 8 | 8 | 0 | 6 | 12.79 | 2.73× | 21.79 | 3.29 | 68 |
| 16 | 16 | 16 | 0 | 6 | 11.56 | 3.02× | 20.19 | 4.2 | 68 |
| 32 | 32 | 32 | 0 | 5 | 12.10 | 2.89× | 20.95 | 6.11 | 68 |

The sweep produced 1 distinct five-file mesh digest and 1 distinct failure-list digest. The fastest measured mesh used 16 threads.

The 44 candidate records matched in order, including all per-pair acceptance and rejection counts.

### Elbow

| Requested | Observed | Peak team | Pairs repaired | Shared stage (ms) | Mesh (s) | Speedup vs 1 thread | GUI (s) | Mean CPU cores | Failures |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 1 | 1 | 1 | 0 | 15 | 94.61 | 1.00× | 98.49 | 1.0 | 40 |
| 8 | 8 | 8 | 0 | 4 | 30.93 | 3.06× | 35.42 | 3.64 | 40 |
| 16 | 16 | 16 | 0 | 4 | 32.17 | 2.94× | 37.02 | 4.33 | 40 |
| 32 | 32 | 32 | 0 | 4 | 41.34 | 2.29× | 44.59 | 5.24 | 40 |

The sweep produced 1 distinct five-file mesh digest and 1 distinct failure-list digest. The fastest measured mesh used 8 threads.

The 35 candidate records matched in order, including all per-pair acceptance and rejection counts.

### Propeller 1.0

| Requested | Observed | Peak team | Pairs repaired | Shared stage (ms) | Mesh (s) | Speedup vs 8 threads | GUI (s) | Mean CPU cores | Failures |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 8 | 8 | 8 | 17 | 160 | 218.49 | 1.00× | 282.81 | 2.45 | 1392 |
| 32 | 32 | 32 | 17 | 113 | 202.60 | 1.08× | 267.68 | 4.64 | 1392 |

The sweep produced 1 distinct five-file mesh digest and 1 distinct failure-list digest. The fastest measured mesh used 32 threads.

The 920 candidate records matched in order, including all per-pair acceptance and rejection counts.

Propeller 1.0 was repeated because it exercised both split caps and staggered rows in successful repairs. With the same 920 candidate records, the 32-thread stage took 29% less time than at eight threads. The full mesh took 7% less time. The small propeller and the elbow both reached their lowest times below 32 threads. The 144-pair test also ran fastest with eight. Use the full team for large repair batches, and measure overall performance on each workload.

Mesh digests cover points, faces, owner, neighbour and boundary. The regression harness strips release banners for suite cases. The production propellers use raw hashes. The observed count is the peak process thread count. Mean CPU cores are user plus system CPU time divided by elapsed meshing time. The GUI setting caps the workers available for parallel work. Some steps use fewer workers or run in a fixed order.

## Where the time went

Both production propellers reached 32 workers during shared-edge evaluation. The trial timer excludes applying the final changes. Timers can be nested, so the rows should be read individually.

| Case | Operation | Elapsed (s) | Mean CPU cores |
| --- | ---: | ---: | ---: |
| Propeller 2.0 (VP1304) | sharedEdges | 0.214 | 10.90 |
| Propeller 2.0 (VP1304) | rebuildIrregularRegions | 54.407 | 1.42 |
| Propeller 2.0 (VP1304) | rebuildNeighbours | 44.688 | 1.51 |
| Propeller 1.0 | sharedEdges | 0.113 | 12.53 |
| Propeller 1.0 | rebuildIrregularRegions | 50.411 | 1.12 |
| Propeller 1.0 | rebuildNeighbours | 29.327 | 1.20 |

On each propeller, shared-edge discovery and evaluation together took less than 0.1% of meshing time. The existing irregular-region and neighbour repairs took tens of seconds with fewer than two cores active on average. For the next efficiency pass, profile their candidate generation and separate independent work from changes that must be committed in order. [Recorded timers](shared-edge-profile.csv)

## Reproduce

Use a separate build of this branch and a fresh case in the GUI. The runs used OpenFOAM 14 with GOMP_SPINCOUNT=2000, the standard checkMesh run and the native written-mesh check. The optional extended checkMesh sweep was off. Select the path and layer method from [the case records](shared-edge-results.csv). Leave the other saved settings in place. Choose the thread count, generate the mesh and inspect the retained pass under **Quality**. Enable CFMESH_TIMINGS and CFMESH_TRACE_STACKS in the server environment for detailed timings and pair traces. The diagnostic scripts need the written polyMesh and faceTetFailures.csv.

On OpenFOAM 14, 15 fixture cases passed, the deliberately invalid joint rolled back, and the oversized group was declined. The 22 offset, cavity and verdict tests, the GUI checks and the dictionary schema checks passed. The hard cases still fail the stricter test, so the full 62-case OpenFOAM 13 and 14 regression remains outstanding.

The following commands check the focused fixtures against an existing OpenFOAM 14 build.

```bash
GOMP_SPINCOUNT=2000 TESSERA_SHARED_THREADS="4 8 16 32 1 32 16 8 8 1 16 32 8 16 1 32 32 16 8 1" bash tests/tools/check_cavity_refill.sh build-of14
OPENFOAM_VERSION=14 python3 tests/gui/check_mesh_path.py --build build-of14
python3 tests/tools/test_wall_offsets.py
python3 tests/tools/test_cavity_constraints.py
python3 tests/tools/test_mesh_verdict.py
python3 tests/schema/check_schema.py
```

[Location changes](shared-edge-changes.csv) · [Wall measurements](shared-edge-walls.csv) · [Fixture timing samples](shared-edge-fixture.csv)
