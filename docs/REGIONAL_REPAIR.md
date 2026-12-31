# Surface reconstruction and layer regeneration

[Later targeted OpenFOAM 14 trials](REPAIR_TRIALS.md) cover the subsequent changes to sheet recovery, wall and interior reconstruction, and thread scaling. The full regression below applies to the earlier revision.

20 December 2026 · `mesher/robust-walls` · compared with [26cca18](CAVITY_REFILL.md)

**46 of 62 supplied cases passed strict validation on each release,
up from 45.** All 62 passed ordinary checks. The other 16 meshes and
the separate Potsdam VP1304 propeller still require review. The new
repairs run automatically on both 3D paths. The solver gate remains
in force.

[Compare the supplied cases](CONNECTED_GUI.html) · [Inspect the VP1304 failures](VP1304_FAILURE_MAP.html) · [Trace the blade wall](VP1304_WALL_DEPTH.html) · [Inspect the owner cell](VP1304_CONNECTED_CELL.html)

## What was already connected

Both 3D paths reached the same quality loop. It could already project
one point onto the source, split walls and internal faces, rebuild a
single stack, work on neighbouring columns and refill cavities. There
were also isolated pyramid splits. Three gaps limited that machinery.

| Problem | Change in this build | Remaining limit |
|---|---|---|
| A triangle edge and a collinear chain on the other side could look like an opening during sizing. Later wall projections could use inferred names after a merge. | Subdivide a long edge on import using existing vertices. Resolve the actual patch map on both paths. On a curved wall, try a ring of independently projected points as part of the volume fit. | Exact shared endpoints, opposite winding, one region and no feature edges for the import repair. The projected ring keeps the existing perimeter. Sampling cannot prove the error between samples. |
| A bad side panel could hide the wall that starts a layer column. Feature splitting and renaming could lose the layer selection. | Resolve layer settings before merging patches. Seed the interior fit from adjacent wall normals. Also try two complete columns together, sharing the intervening panels and grading their rows together. | Skip the first-row fit on ambiguous mixed destinations. Paired stacks need the same row count and a continuous shared strip. |
| An interface could require a new cell type on just one side. | Try pyramids and tetrahedra with an optional residual polyhedron. A new divider must match on both sides. | Bounded local candidates. Named dividers cannot be repartitioned. No unconstrained replacement of the outer core. |

The volume stages use fresh cell centres and recheck neighbours. A
rejection removes candidate points. Accepted trials are counted on
the pass where they happened. The GUI shows the selected pass and
the verdict for the files on disk separately. Automatic launch still
requires the independent written-mesh checks. See the
[algorithm and bounds](ARCHITECTURE.md#surface-reconstruction-and-regional-layer-repair)
and [GUI acceptance rules](../gui/README.md#mesh-acceptance).

## Validation

Used the original 62 case settings on each release, with one mesher
thread per case for reproducibility. A browser selected the build and
thread count in an isolated GUI, ran the mesher, waited for the quality
checks and read the result. Failure counts refer to distinct faces.
The two releases appear separately in the files and count once
in the table. The full-size propeller and switched paths are separate.

| Path | Ordinary checkMesh | Strict passes before | Strict passes now | Failed faces before | Failed faces now |
|---|---:|---:|---:|---:|---:|
| Cut cell | 50/50 | 35 | 36 | 458 | 449 |
| Snapped | 12/12 | 10 | 10 | 336 | 328 |
| Both | 62/62 | 45 | 46 | 794 | 777 |

All 45 previous passes were retained. Every case either retained or
reduced its total number of failing faces. The 52 unchanged meshes matched the previous build's file
signatures. The five mesh files and the three native failure lists were
also compared between OpenFOAM releases for all 62 cases. The mesh
comparison ignores the release banner.

| Change in distinct failing faces | Before | Now |
|---|---:|---:|
| Elbow, snapped | 45 | 40 |
| Blade on floor sheet, cut cell | 4 | 0 |
| Rotor 37, snapped | 291 | 288 |
| NACA 0012 tip, cut cell | 74 | 72 |
| Layered airfoil, cut cell | 50 | 48 |
| Acute notch, cut cell | 16 | 15 |

The elbow's selected pass recorded 51 failures before later edits.
The independent check of the written mesh found 40. The latter
determines the verdict. It remains in review.

[Results on both releases](refill-regression.csv) · [Remaining cases](refill-remaining.csv) · [Changes by face location](regional-changes.csv) · [All passes on OpenFOAM 14](regional-trials.csv)

### Why a successful local repair made the prism worse

On the 12-sided prism the initial pass improved from eight failing
faces to seven. A new tessellation tied at seven, so the old stopping
rule skipped the next refinement. The first trial build consequently
finished with seven failures instead of one. The final rule permits a
normal-radius retry on a small changed boundary when both passes meet
the wall, layer, link and skew requirements. It uses the existing
budgets. The GUI replay reached one failure again, so the prism remains
in review. The saved mesh is preserved across a tie.

### Wall fidelity and interpolation weights

The comparison covered 317 patches on each release. Patch names and
connectivity checks were unchanged. No written mesh in the suite had
a defective boundary edge, a pinched point or a wall flagged as damaged
or unmeasured. These checks still allow local geometric errors.

* On the blade on a floor sheet, two input edges were subdivided. The
  signed error in blade area improved from −2.242% to −0.954%. Full
  layer coverage rose from 95.19% to 99.35%. Reported first-layer
  thickness fell from 209.6 to 183.1 µm. The cell count rose from
  13,702 to 15,884 and peak skewness from 3.31 to 3.41.
* On the cut-cell blade at a hub seam, full blade coverage rose from
  93.20% to 93.39%, while coverage by at least one layer fell from
  97.94% to 97.83%. The number of faces with interpolation weight
  below 0.05 rose from 36 to 55. This case still passes. The snapped
  layered cube gained one such face and multiple orifices lost one.

[Wall and layer changes against the previous build](refill-wall-changes.csv)

### Checks of the individual operations

The [native fixtures](../tests/tools/check_cavity_refill.sh) include
one input edge that must split and five that must stay intact. They
check subset propagation, orientation, unchanged coordinates and a
second import pass. A controlled pair of warped neighbouring stacks
cleared two failed faces across four layer cells. The transition test
cleared one failed face with four tetrahedra and four pyramids. The
same trials with a missing wall mapping or a protected divider must
leave the original mesh intact. The repaired fixtures are written and
checked again with `checkMesh` and `meshFaceTets`.

A separate OpenFOAM 14 diagnostic exercised a four-point projected
ring on a deliberately bowed input. It produced five child panels and
passed both checks. The starting test wall was valid. This demonstrates
the candidate geometry only.

The [GUI verdict test](../tests/gui/check_mesh_verdict.py) exercises the
actual controls, including the blade on a floor sheet and the 12-sided
prism. It also changes a previously accepted mesh to check that a stale
result blocks the solver. All 23 verdict checks and the stale-mesh test
passed on both releases. To repeat these checks from the project root
with both builds and Playwright installed, run the following in the
Linux development workspace.

```bash
for build in build-of14 build
do
    bash tests/tools/check_cavity_refill.sh "$build"
    python3 tests/gui/check_mesh_verdict.py --build "$build"
done
```

### Which repairs survived selection

The selected GUI passes contained nine first-row repairs in 769 trials,
with 118 interior point moves. Five repairs were on cut-cell meshes and
four on snapped meshes. Of 293 curved wall candidates, none produced a
ring that qualified for the volume fit. There were 1,642 paired-stack
trials and 75,983 hybrid trials. Neither produced an accepted change in
the selected passes. Two discarded passes of the smaller
`propeller_cut_cells` each accepted a local three-pyramid transition
that cleared a face. The saved regression mesh still has 153 failures.
That example is separate from the full VP1304.

To see which tests stopped the trials, a separate in-memory replay
used the 15 affected written meshes from OpenFOAM 14. It called the same
stack and hybrid routines with diagnostic counters. This starts after
the mesher's later edits, with the input surface and final patch names.
It has a different candidate count from the earlier in-process repair.
No mesh was published. Each trial is classified at its first rejection.
Other causes include early exits before the common validator.

| Trial on the saved mesh | Attempts | Most frequent first rejection | Second most frequent |
|---|---:|---|---|
| Paired stacks | 1,624 | Wall or sector spacing, 858 | Invalid geometry, 332 |
| Hybrid transition | 75,137 | Face decomposition, 29,795 | Shell, 19,320 |

[Replay by case](regional-recheck.csv) · [Residual face constraints](regional-interfaces.csv) · [Diagnostic method](../tests/tools/diagnose_cavity.py)

Of the 777 faces in review, 451 were internal and 326 were on the
boundary. With the existing panels fixed, the diagnostic ruled out a
satisfactory centre for 553, found room for 178 and could not classify
46. The wall-only test ruled out 78 boundary faces. A feasible
hypothetical centre still has to be realized by an actual cell with
valid neighbours and acceptable spacing.

## Snapped path switches

In a separate OpenFOAM 13 GUI sweep, 13 cut-cell examples were
switched to snapped at eight threads. All 13 passed the ordinary
checks, three passed strict validation and ten remained in review.
On the 12 cases with previous native counts the total fell from 485
to 477. The hexagonal prism improved from 119 to 116, the 12-sided
prism from 93 to 92 and the swept wing from 42 to 38.

The other case was the blade at a hub seam, which previously failed
three ordinary checks before a native count was available. On the
unchanged STL the new importer split two blade-cap edges and reduced
the reported opening from 25 mm to 0.020 mm. The latter gap remains
open. The snapped Legacy Enhanced result has 25,546 cells. Maximum
skewness fell from 21.91 to 2.05. The same five mesh files matched
apart from the version header on OpenFOAM 13 and 14. Both still have
**two failed faces**. The cut-cell version passes.

The median layer count on the blade is four, but the median weights
each layered face equally. Just 5.89% of blade area and 3.57% of hub
area have all four layers. The blade area error is −3.79%. This is a
poor substitute for the cut-cell result when near-wall resolution
matters.

[All 13 pairs](regional-switched.csv) · [Patch audit](regional-switched-patches.csv) · [Blade at the hub on both releases](regional-seam.csv)

## Potsdam VP1304

The full-size validation case used the original surface, settings and
14 requested offset layers on OpenFOAM 14 through the 32-thread GUI.
The published mesh has **14,096,485 cells**. Its ordinary check passed
with peak skewness 3.500 and maximum non-orthogonality 81.24°. It has
zero defective boundary edges and zero pinched points. The strict
verdict is **REVIEW**. No MRF run or comparison with experiments was
made.

| Written mesh | Previous | Current |
|---|---:|---:|
| Failed wall faces | 612 | 558 |
| Failed internal faces | 1,611 | 1,615 |
| Distinct failed faces | 2,223 | 2,173 |
| Affected cells | 2,934 | 2,930 |
| Low interpolation weights | 4,604 | 4,601 |
| Failed wall faces with a measured internal crossing | 378 | 328 |
| With four or more measured crossings | 171 | 150 |

Matching failures by patch, rounded centre and area found 2,054 common
locations, 169 seen only in the previous mesh and 119 only in this mesh.
All 119 newly recorded locations were internal. A moved face can change
this signature. The net reduction of 50 hides the increase in internal
failures.

The run accepted 45 first-row fits out of 1,884 trials, involving 556
interior point moves. Nine of 2,163 paired-column trials rebuilt 252
layer cells and cleared nine failures locally. No hybrid transition
passed in 32,000 tries. The ring search found 411 sites and admitted no
ring to the volume fit. Of the remaining failed faces, 1,440 were
incompatible with the fixed-panel test, 538 had clearance and 195 were
uncertain. On the blade patch, full-stack coverage was 81.49%, up
0.023 percentage points. Its signed area error was −0.053%.

### Blade foot

The face closest to the previous velocity peak is still 0.06235 mm
away. Face `45402910` on owner `5036136` has a volume-to-area length
of 6.07 µm. The ray along the inward normal crossed internal panels
at 5.38, 19.20, 29.69 and 39.40 µm before hitting input blade triangle
`505372` at 41.40 µm. The earlier face number was `45400715`. The
local geometry is unchanged. This is a significant geometric error
near the velocity spike. It does not establish the cause of divergence.

On this line, 10.03 µm separates the input blade from the next
interior face. At the case's 15 µm first-layer cap, rebuilding that
first layer from the blade would reach 56.40 µm. The next existing
interface beyond this is at 66.34 µm. This estimate is local to the
ray. The edges of the proposed patch also need to be checked.

The ray study only examined failing wall faces. On 350 of 558 the
inward projection to the nearest source exceeded the volume-to-area
length. For 328 the trace reached the source, with up to 13 intervening
faces. The other 22 had no confirmed local intersection. The remaining
208 did not trigger a ray. The in-process warning at 358 faces covers
a different point in the repair sequence.

[Written mesh](refill-vp1304.csv) · [Failed faces](vp1304-refill-failures.csv) · [Current traces](regional-offsets.csv) · [Previous traces](joint-offsets.csv) · [Reproduce the ray test](../tests/tools/trace_wall_offsets.py)

## Runtime and scaling

The sum of individual mesher times in the GUI suite was 1,561.1 s
on OpenFOAM 14 and 1,554.8 s on 13. Previous totals were 1,558.0 s
and 1,551.8 s. The change is about 0.2% on both releases. Cases ran in
small batches, so this sum differs from the elapsed duration of a suite.

The 184,358-cell NACA tip used OpenFOAM 14 with the original offset
layers. Every thread count was observed in the mesher. The five mesh
files matched the single-thread result at every setting. All runs
reported 72 failed faces. These are single samples on this machine.

| Threads | 1 | 2 | 4 | 8 | 16 | 24 | 32 |
|---|---:|---:|---:|---:|---:|---:|---:|
| Meshing, s | 22.42 | 16.79 | 13.53 | 11.94 | 11.89 | 12.49 | 13.17 |
| GUI including checks, s | 27.14 | 21.53 | 17.52 | 15.90 | 15.90 | 16.71 | 17.52 |

VP1304 took 517.06 s to mesh, compared with 508.52 s previously.
The GUI reported 893.32 s through validation. The mesher peaked at
32 active threads and averaged 9.09 CPU cores during sampling.
Ordinary `checkMesh` alone took about 337 s on one thread. The
decomposition and layer checks also ran on one thread. Keep the
32-thread option for large jobs. The small-case sweep does not support
assuming that 32 threads always gives the shortest time.

[Thread sweep](refill-scaling.csv) · [VP1304 process measurements](regional-workers.csv)

## What is still missing

The propeller still needs a larger repair than this build can provide.
A replay of the remaining written-mesh failures found that 926 of 2,122
paired-column trials first failed the spacing checks. For hybrid trials,
12,254 of 32,000 first failed decomposition, 8,020 failed the shell test
and 6,963 first exceeded the angle limits. None cleared the remaining
defects. The replay is diagnostic and runs after all retained edits.
[VP1304 replay counts](regional-recheck-vp.csv)

Start the next experiment at the measured blade-foot crossing. Extract
a patch that spans the entire normal ray plus a band of sound neighbours.
Rebuild the wall footprint on the input blade, including the perimeter
where needed. Choose an outer interface beyond the last crossing.
Regenerate columns to that interface, allowing adjacent columns to end
at different levels. Fill the transition against the sound outer cells
and roll the entire patch back if geometry, spacing, connectivity or
native decomposition fails.

Test that patch in isolation first. A useful change should reduce both
wall crossings and internal failures, keep the blade and hub separate,
preserve layer coverage and survive writing. The same control case
should then be run through both GUI paths. Increasing retry counts on
the current candidates alone would leave the blade-foot perimeter and
the four intervening panels in the way.
