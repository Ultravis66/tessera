# Joint wall and volume repair

Historical results from `26cca18`. See [the latest repair study](REGIONAL_REPAIR.md) for the current build.

20 December 2026 · `mesher/robust-walls` · compared with [77cf543](CAVITY_REFILL.md)

**45 of 62 supplied meshes passed strict validation on each OpenFOAM release.**
The new stage removed 48 failures on balance, distributed across nine
cases. All previous strict passes stayed green. The other 17 cases and
the separate VP1304 propeller still require review. Automatic CFD stays
blocked for these meshes.

[Interactive comparison](CONNECTED_GUI.html) · [Blade cross-section](VP1304_WALL_DEPTH.html) · [Failure map](VP1304_FAILURE_MAP.html) · [Owner cell](VP1304_CONNECTED_CELL.html)

## Existing capability and the missing step

Both GUI choices already reached the same 3D quality routine. It had
projected wall fans, division of a wall and an opposing panel in a
stack, cavity refills and an optimizer that moves several interior
points and recomputes volume centres. The last surface pass ran its
interior fitting **before** trying wall subdivisions. A candidate
that required both operations together could fail at either step.

The new pass stages a wall split, an internal split or both. While
the children are still provisional it moves nearby interior points,
recomputes real cell volumes and centres, and checks the affected
neighbourhood. On rejection it rolls back the points, centres,
volumes and subdivisions. The original wall perimeter stays fixed.
Any inserted wall point is projected onto the mapped input surface.
Surface samples and child-normal bounds restrict the change between
vertices. These samples do not bound the error everywhere.

A trial can move up to 30 interior points and affect up to 120 cells.
The split search covers polygons with 4 to 12 vertices, with at most
12,000 trials per pass. It excludes paired boundary patches and
protects named point sets. It cannot replace a region of arbitrary
size or regenerate multiple neighbouring wall perimeters. See the
[implementation and limits](ARCHITECTURE.md#joint-wall-and-volume-repair).

## Supplied cases

| Path | Cases | Ordinary checkMesh | Strict passes | Previous failed faces | Current failed faces | Affected cells |
|---|---:|---:|---:|---:|---:|---:|
| Cut cell | 50 | 50 | 35 | 493 | 458 | 549 |
| Snapped | 12 | 12 | 10 | 349 | 336 | 450 |
| Total per release | 62 | 62 | 45 | 842 | 794 | 999 |

The retained passes tried 1,156 layouts, accepted 49 and moved points
804 times. A point may count more than once. All 49 accepted trials
moved interior points. Four also split a wall, all on the packed
spheres. The other 45 split internal faces, 32 in cut cell and 13 in
snapped. No retained trial split both the wall and its opposing
divider. An accepted local trial need not reduce the final count by
one. The quality loop can keep a different pass, and later validity
repairs can change the written result.

| Case | Previous | Current |
|---|---:|---:|
| NACA 0012 wing tip with offset layers | 95 | 74 |
| Rotor 37 coarse, snapped | 304 | 291 |
| Packed spheres | 61 | 57 |
| Airfoil cut-cell rows | 53 | 50 |
| Small cut-cell propeller | 155 | 153 |
| Crossing blade sides | 8 | 6 |
| Small offset-layer propeller | 70 | 69 |
| Acute notch | 17 | 16 |
| Twelve-sided prism | 2 | 1 |

The original OpenFOAM 14 prototype left 818 failing faces. Expanding
the trial search for internal dividers improved that to 794 without
changing the written-mesh checks. A small concave-wall fixture caught
a trial that fixed the target and left two neighbouring failures.
The final version requires the additional active wall failures to clear.

Of the 794 remaining faces, 457 are internal and 337 are on the boundary.
Comparing by patch, centre and area rounded to 12 decimal places in
SI units gives 65 previous-only and 17 current-only records. A moved
failing face can appear on both lists. The elbow's retained pass
reported 55 failures and the written mesh had 45. The final decision
uses the native test on the written mesh.

[Regression by release](refill-regression.csv) · [All repair passes](constrained-trials.csv) · [Location changes](constrained-changes.csv) · [Remaining cases](refill-remaining.csv)

## What moving a centre can still achieve

With the local face shapes held fixed and the existing constraints
on wall distance, the centre diagnostic found the following results.
It checks both sides of a shared face with the same decomposition
base. A possible centre does not guarantee that mesh vertices can
realize it. A negative result only applies to the tested constraints.

| Test on supplied cases | Incompatible | Possible centre | Inconclusive |
|---|---:|---:|---:|
| All surrounding panels fixed, 794 faces | 561 | 187 | 46 |
| Wall polygon alone, 337 boundary faces | 81 | 240 | 16 |

The first row supports changing local face geometry. The second
identifies places where retaining the wall polygon itself restricts
the solution. [Face-level tests](constrained-interfaces.csv) include
both the centre and base failure flags.

## Wall fidelity

All 317 patches per release were audited. Patch sets and component
counts stayed unchanged. There were no reported damaged or unmeasured
wall faces, boundary edge defects or pinched boundary points in the
62 cases. Pre-existing differences from the source remain. The small
cut-cell propeller has 49 mesh components against two input components.

The thick-layer bar still has two failures. The new fit made an
earlier pass competitive and the mesher kept it. The body changed
from 1,147 to 649 polygons. Relative to the bar inside the flow
domain the area shortfall rose from 1.145% to 1.211%. Full-stack
coverage rose from 66.25% to 68.30% and any-layer coverage from
91.07% to 92.85%. Median first height rose from 1.354 to 2.245 mm.
On the twelve-sided prism, full-stack coverage dropped by 0.49
percentage points. The wing and propeller examples should also be
checked against their intended wall resolution before use.

Internal faces with interpolation weight below 0.05 increased from
19,698 to 19,719. The hexagonal prism added 16, the twelve-sided
prism added four, Rotor 37 added two and the bar lost one. The
quality loop selected different meshes on some cases even when
the number of failed faces was unchanged.

For ten of the twelve changed meshes we also replayed the preceding
build through the OpenFOAM 14 GUI with one thread. Their hashes matched
the archived references. In five, 103,721 original exterior polygons
were identical, including point order and coordinates. For the packed
spheres all existing corners were preserved. Four wall faces became
eight polygons, with precisely two oppositely oriented occurrences of
each new diagonal. The thin plate, thick-layer bar and both prism
cases changed exterior corners as well. These comparisons cover the
whole retained mesh. They cannot attribute every change to one trial.

[Patch changes](refill-wall-changes.csv) · [Exterior checks](constrained-boundary.csv) · [Polygon and corner counts](joint-exterior.csv) · [Area clipped to the flow domain](../tests/tools/check_clipped_bar.py)

## Switching methods in the GUI

Thirteen additional OpenFOAM 13 cases started from disposable cut-cell
examples. We selected **Snapped**, reviewed and saved the edits,
reopened the cases, verified the selected path and ran with eight
threads. We repeated those steps on both builds. The settings and
source geometry hashes matched within each pair. These trials are
separate from the 62-case totals.

| Case | Previous failed faces | Current failed faces |
|---|---:|---:|
| Leaning blade in a sharp corner | 0 | 0 |
| Packed spheres | 0 | 0 |
| Shallow junction on a sphere | 0 | 0 |
| Crossing blade sides | 3 | 2 |
| Hexagonal prism | 122 | 119 |
| Twelve-sided prism | 95 | 93 |
| Leaning bar with gradual retraction | 32 | 32 |
| Round rim, 72 sides | 191 | 185 |
| Shallow junction on a twisted wall | 2 | 2 |
| Sphere with an acute junction | 3 | 2 |
| Sphere through a curved boundary | 8 | 8 |
| Swept wing | 45 | 42 |
| Blade on a hub seam | Ordinary checks failed | Ordinary checks failed |

Patch sets and connectivity were unchanged. Of the twelve cases that
reached native face checking, three passed and nine stayed in review.
Their failures fell from 501 to 485. The extra runs accepted 16
internal splits with point motion. The shared algorithm is exercised
by both paths. We have yet to observe a real snapped case accepting
a simultaneous wall split and interior move.

### Snapped blade on a hub seam

The mesh hash was identical on both builds. The snapped sheet using
`legacyEnhanced` had 19 validity errors on the kept pass, and all 46
joint trials were rejected. After final repair the written mesh failed
three ordinary checks. There was one non-orthogonality error, five
incorrectly oriented faces and a maximum skewness of 21.91. The GUI
hid the solver shortcut and the solver launch check rejected the mesh.
The blank native counts in the comparison mean that the regular check
stopped the run. The supplied cut-cell case passes.

Inspection of `surfaceGapSize()` showed a separate limitation. Each
long cap edge meets five shorter blade edges at the same location.
Those edges have no matching opposite triangle in the original
connectivity. The estimator searches for open edges on a *different*
patch, so it pairs these blade edges with the hub below, 25 mm away.
That measurement imposes a minimum refinement cell size of 75 mm near
the seam on this case. The bottom rim is only about 0.02 mm from the
opening in the hub. The same estimate occurs in the passing cut-cell
case, so the estimate alone does not establish why snapping failed.

[Switched examples](joint-switched.csv) · [Switched patch checks](joint-switched-patches.csv)

### Isolating input geometry and layer method

Both OpenFOAM versions reproduced the following independent snapped
runs with eight threads. Each requested four layers. The original
input remained unchanged in the regression cases.

| Blade on a hub | Layer method | Meshing passes | Max skew | Written result | Blade area with all four layers |
|---|---|---:|---:|---|---:|
| Original | legacyEnhanced | 1 | 21.91 | Failed 3 ordinary checks | 0.09% |
| Original | constraintPlanner | 1 | 21.91 | Failed 3 ordinary checks | 0.09% |
| Original | legacy | 1 | 1.81 | Strict pass | 0% |
| Cap edges matched | legacyEnhanced | 3 | 2.08 | 3 native failures | 5.89% |
| Cap matched and hub stitched | legacyEnhanced | 1 | 1.83 | Strict pass | 0% |
| Stitched and consistently oriented | legacyEnhanced | 1 | 1.83 | Strict pass | 0% |

The [test generator](../tests/tools/blade_seam_variants.py) emits an
ASCII STL for an isolated copy. Its default mode divides two cap
triangles at the existing side points. It keeps all original vertices,
reduces the number of open edges from 28 to 16 and changes the reported
seam from 25 mm to 0.0200 mm. Local refinement can then proceed.
The `--stitch-hub` option also moves four opening corners by about
28.3 µm each and divides two hub triangles to match the blade foot.
It removes the remaining open edges and reduces hub area by 1.7584 mm².
The `--orient-outward` option includes both changes and corrects the
six shared edges whose adjacent triangles had equal winding.

The passing snapped variants measured a median of three layers and
a blade area shortfall of about 4.1–4.2%. The supplied cut-cell case
had a median of four and full-count coverage of 93.2%. Switching
methods or joining separated surfaces automatically based only on the
face count could sacrifice the wall resolution or close an intentional
gap. These fixtures demonstrate the effect of the edits. No automatic
stitch or method change was introduced.

[Controlled comparison on both releases](joint-seam.csv)

## VP1304 on OpenFOAM 14

We replayed the preceding build on the supplied Potsdam propeller
before testing the new build. Its native failure list matched the
archived result byte for byte. Both builds used cut cell with offset
layers and a 32-thread request through the GUI. Input geometry and
mesh settings were the same. The blade patches request 14 layers,
a 15 µm first-height cap and 1.2 mm total thickness.

| Written result | Previous | Joint repair |
|---|---:|---:|
| Cells | 14,095,253 | 14,095,253 |
| Ordinary checkMesh | OK | OK |
| Failed faces | 2,397 | 2,223 |
| Internal | 1,778 | 1,611 |
| blades | 295 | 291 |
| bladeEdges | 183 | 180 |
| bladeThin | 123 | 123 |
| hub | 18 | 18 |
| Affected cells | 3,238 | 2,934 |
| Face-centre failures | 1,645 | 1,621 |
| Decomposition base failures | 2,118 | 1,948 |
| Interpolation weights below 0.05 | 4,598 | 4,604 |

The two decomposition tests can flag the same face. The new layout
search accepted 173 of 4,521 proposals. Six split a wall and moved
interior points. Another 161 split internal faces and moved points.
Six internal splits succeeded without moving points. These counts
exclude the earlier 17 interior fits and two wall-only subdivisions.
The new stage recorded 3,110 point moves. The final mesh had no
defective boundary edges or pinched points. The minimum interpolation
weight remained about 0.000313.

Coverage by all 14 layers was 81.5% on blades, 77.3% on bladeEdges
and 71.5% on bladeThin, unchanged at this precision. The construction
log warned that about 9.5% of bladeThin lay on sections thinner than
the local 125 µm cells. Those sections averaged about 83 µm thick.
The warning concerns the thin-edge patch. The particular blade-foot
failure below is on blades.

The older stack stage rebuilt 523 of 2,396 candidates. It assigned
1,620 rejections to its surface-positioning stage, which includes the
wall fit and the geometry needed to spread displacement through the
stack. The later cavity refill used all 108,000 trials, accepting
44 changes and removing 45 failures locally. These stages occurred
on both builds.

[Written mesh record](refill-vp1304.csv) · [Failing faces and distances](vp1304-refill-failures.csv) · [Local measurements](VP1304_WALL_DEPTH.html)

### Why the blade-foot face is still unsafe

At the face closest to the previous velocity peak, the centroid
diagnostic finds a feasible point. The actual cell centre is an
integral of the geometry and cannot be assigned to that point
independently. The new optimizer found no acceptable repair there.
Its centre is 62.35 µm from the previous peak. This proximity does
not establish a cause of the divergence.

The same face changed ID from 45400041 to 45400715. Its owner is
5036136. The nearest point on the mapped blade projects 40.24 µm
inward from the written face centre. The owner volume divided by
the wall area is only 6.07 µm. A second test followed the inward
normal and intersected blade triangle 505372 at 41.40 µm. We
confirmed the intersections independently by cutting a plane through
the full mesh and checking the sequence of owner and neighbour cells.

| Crossing along the normal | Distance from the written wall (µm) | Cell entered |
|---|---:|---:|
| Wall face 45400715 | 0.00 | 5036136 |
| Internal face 16287340 | 5.38 | 5016425 |
| Internal face 16287335 | 19.20 | 5016430 |
| Internal face 16287363 | 29.69 | 5016440 |
| Internal face 16287405 | 39.40 | 5036016 |
| Input blade | 41.40 | inside 5036016 |
| Internal face 16352683 | 51.43 | 5036008 |
| Internal face 16352673 | 66.34 | 5036007 |

A direct wall projection would intersect four existing internal
faces. These may include side faces. Allowing 15 µm from the blade
on the same ray reaches 56.40 µm. The first existing face beyond
that point is at 66.34 µm. A cavity boundary there would still
need a full 3D feasibility check.

### How widespread is the offset?

The GUI displays a low-cost warning during repair. It compares the
inward component of the nearest-point displacement with cell volume
divided by wall area. On the written mesh we independently screened
all 612 failing boundary faces. Of those, 402 exceeded the threshold,
matching the in-process count. Tracing those rays found crossings on
161 faces of blades, 169 of bladeEdges and 48 of bladeThin.

| Failed boundary faces | Previous | Joint repair |
|---|---:|---:|
| Above the screening threshold | 407 | 402 |
| Reached the input beyond at least one interior face | 382 | 378 |
| Crossed four or more faces | 171 | 171 |
| Above threshold but no local ray intersection | 25 | 24 |
| Within threshold, no ray attempted | 212 | 210 |

The longest completed walk crossed 13 faces. This screen does not
test the rest of the mesh or prove that the other walls are clear.
Separately, the fixed-panel diagnostic found 1,445 incompatible faces,
583 with possible centre locations and 195 inconclusive. On the 612
boundary faces, 158 were incompatible even considering the wall alone.
By patch, centre and area, 2,105 failures matched the previous run,
292 previous records disappeared and 118 current records were new.
All 118 were internal faces.

[Current rays](joint-offsets.csv) · [Previous rays](joint-original-offsets.csv) · [Reproduce the ray test](../tests/tools/trace_wall_offsets.py)

## What to try next

1. **Rebuild the wall before constructing the layer stack.** Begin with
   the blade-foot patch and include neighbouring polygons sharing its
   perimeter. Mark source deviations relative to first-cell depth,
   preserve patch seams and feature curves, then subdivide and project
   the patch against the input triangles. Repeat until the deviation
   and intersections are controlled. The existing junction chord
   check and single-polygon subdivisions cover only part of this work.
2. **Remove and regrow the surrounding volume to a clear interface.**
   Select the outer boundary using the last measured intersection
   plus room for the new wall cells. Grow the affected rows together.
   Preserve the requested first height where possible. In tight
   regions, locally end outer rows and use pyramid and tetrahedral
   transition cells. Validate the entire replacement and roll back if
   any required geometry, quality or connectivity check fails. [Ansys
   Fluent documents local prism termination and transition filling](https://ansyshelp.ansys.com/public/Views/Secured/corp/v251/en/flu_ug/tgd_user_prism.html)
   for collisions and poor quality. Resolving the misplaced wall first
   is the specific recommendation for this mesh.
3. **Test a separate thin-edge refinement.** Choose a local size using
   the local thickness distribution. Compare wall area, through-gaps,
   first height, stack coverage, native failures, time and memory
   before expanding to the rest of the blade.

Keep ordinary checks, native face decomposition, boundary topology and
surface fidelity as separate requirements. No MRF calculation or
experimental comparison was attempted on this mesh.

## Verification and cost

We ran every supplied case through an isolated browser GUI with the
configured method and one mesher thread on OpenFOAM 13 and 14. All
310 pairs of mesh files matched after excluding the version header.
The three native failure lists per case matched byte for byte. On
each release, 50 mesh hashes matched the preceding build and ten
matched the historical golden files. The golden files are untouched.
Both builds passed all nine focused cavity tests, including the
positive joint repair and rollback cases. Seven wall-offset tests
cover successful and inconclusive traces and stale face data. On each
release, 21 extra GUI verdict checks passed, including the new wall
repair and offset indicators. Changing a previously passing mesh on
disk blocked solver hand-off. The method-selection, save, discard and
reopen checks also passed.

The sum of mesher times rose from 1,552.35 to 1,557.99 seconds on
OpenFOAM 14 and from 1,539.72 to 1,551.80 seconds on OpenFOAM 13.
These are single observations. Small regression cases shared machine
resources. The separate GUI scaling sweep reproduced the same
184,358-cell wing-tip mesh and 74 failing faces at every setting.

| Requested and observed threads | 1 | 2 | 4 | 8 | 16 | 24 | 32 |
|---|---:|---:|---:|---:|---:|---:|---:|
| Meshing seconds | 19.33 | 14.23 | 11.32 | 10.35 | 10.16 | 10.51 | 10.84 |

The full propeller mesher took 508.52 seconds, compared with 488.01
seconds for the fresh reference run and 489.32 seconds in the prior
report. Peak resident memory was about 33 GiB. Across 1,254 process
samples, all 32 threads were active in 665 intervals. CPU time
averaged 9.11 cores. The standard serial check took about 332 seconds,
the native face test about 20 seconds and the layer walk about ten
seconds. The GUI reported the verdict after 873.62 seconds. The
independent surface audit and diagnostic rays were additional checks.

[Thread sweep](refill-scaling.csv) · [VP1304 process measurements](constrained-workers.csv)
