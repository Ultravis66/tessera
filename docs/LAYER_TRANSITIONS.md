# Replacing a transition cell between unequal layer stops

[The earlier blade-foot trace](VARIABLE_LAYER_REPAIR.md#blade-foot) found eight possible stopping heights across six columns on VP1304. The seventh column connected only at row 9 of F. The six-column repair could reach row 8 of F. A finer selection of wall points could not close that difference.

## What was already wired

Both snapped and cut-cell meshes enter the common [quality pass](../source/meshLibrary/cartesianMesh/cartesianMeshGenerator/cartesianMeshGeneratorQuality.C). It remeasures defects after topology changes. At maximum skew below 4, a remaining native face decomposition failure can seed [layer regeneration](../source/meshLibrary/cartesianMesh/cartesianMeshGenerator/cartesianMeshGeneratorStacks.C) on a non-decomposed mesh with a source octree. The existing regional, hybrid, single-column, paired and connected repairs run before the final [variable wall front](../source/meshLibrary/cartesianMesh/cartesianMeshGenerator/variableWallFront.H).

The panel walk already supported unequal row counts **across** a shared edge, several panels in a band, hanging side vertices and triangulated caps. What it still required was one terminating cap for both sides **within** each column. Two individually legal stops could therefore be incompatible along a chain.

## What changes

The common-stop plan retains priority. If it cannot form a damaged, disjoint group, the planner can try one interior column whose two seams end exactly one complete band apart. Each seam independently requires an exact shared cap edge and a reciprocal writable panel joining distinct cells beyond it. The two walks through the middle column must agree on its parent cells, cap sources and ordered corners through the shorter stop.

The replacement polyhedron takes the lower cap sectors, terminates the dividing face there and connects to a single upper cap. The shorter seam ends in its original interface panel. Only the longer seam continues across the replacement. Extra panels on the short side are retained. Both incident cells share the same vertices at each seam. The original axial intervals remain present, including the band between the two stops. The operation never removes a layer or deletes a wall face to make room. Layer coverage on the final written mesh still needs independent measurement.

The same limits apply to projected wall points, patch membership, footprint, original perimeter, named subsets, edge closure, face decomposition, interpolation weight, skew and non-orthogonality. The replacement and the final transition cells each keep volume within 10% of the original. Their volumes are excluded from the 5% wall displacement allowance. Wall-normal spacing must stay within 20%. The shared check recomputes centres and volumes for the entire trial before publication.

This fallback uses one height plan within the existing path and trial limits. It cannot cross a missing panel, a protected seam, a patch change, multiple differently ending columns or a height difference spanning more than one band. With `CFMESH_TRACE_STACKS=1`, a variable-front trace for this plan ends with `transition <wall> left <rows> right <rows>`. An accepted local trial still needs the independent written-mesh checks.

## Where the layer ends at an irregular cell

The first full VP1304 trace with that change still stopped between F and G. The panel walk had required the cells beyond a proposed stop to have matching *opposite* rings. The final pair of cells only receives the split incoming caps and the common panel. None of its other faces need an opposite ring. A separate failure can occur when one column runs out before the common edge.

The extended planner first keeps earlier structured stops. If none exist, the variable front may end at the two original receiving cells. For an irregular receiving cell it requires the exact cell across the incoming cap. It excludes every part of that cap, then requires one unique remaining face on the terminal edge, shared by both cells. Fixed cells, protected faces, incompatible cell sets, repeated cells, missing panels, pinches and failures of the usual geometry checks still disqualify a trial. The irregular cell is never treated as a prism or swept to an invented next row. On an existing path this extension is restricted to a wall edge that fails the footprint test if left untreated.

With `CFMESH_TRACE_STACKS=1`, `coreStop` identifies this exit on a planned path. A failed search now reports whether the edge belongs to another patch, the neighbour lacks a wall on the same patch, the polygon is outside the allowed size, both cap edges never align, or the last reciprocal panel is missing or protected. The counts are path attempts. Several can refer to one site.

### What a spacing rejection means

The variable-front log retains the aggregate `spacing` count. Five mutually exclusive counters identify the **first** stopping test per trial.

| Counter | What prevented the change |
|---|---|
| `railRoom` | A proposed wall point needed more normal movement than the available height. If the full first row of one side reaches the end, the allowance is 20% of the first panel interval. Otherwise it is 75% of the remaining height beyond both first rows. |
| `outsideFootprint` | A wall face outside the permitted footprint changed. |
| `wallSpacing` | A recomputed wall-normal distance fell outside 80–120% of its earlier value. |
| `childVolume` | A subdivided column cell fell outside the open range of 0.25–3 times its target share. |
| `transitionVolume` | The volume of an end or bridge cell would change by more than 10%, or it failed the basic ratio check. |

With tracing enabled the log gives the first example in deterministic trial order for the four numerical checks. `shift`, `limit` and the two wall distances use mesh coordinates. `hold` counts panel intervals through the first complete row on both sides and `panels` counts the full available span. A failed example says nothing about later checks that did not run. These counters are observations and do not alter acceptance.

## Focused test

The `variable_transition` case in [the refill suite](../tests/tools/check_cavity_refill.sh) has three columns, staggered axial intervals, two damaged fan caps and a named perimeter. The central column permits stop 2 on its left and stops 1 or 3 on its right. Locking the upper cap leaves only the lower transition, which exceeds the permitted volume change. That trial must leave the input intact. Unlocking the cap permits stops 2 and 3. The fixture checks both sets of rail vertices, the original corner coordinates, layer cell count, paired cell edges and all protected faces. The suite reads the written mesh back for native decomposition, boundary manifold and ordinary mesh checks.

The `variable_transition_batch` fixture repeats this arrangement in 144 disjoint groups in one 8,352-cell mesh. Mirroring 72 groups makes either seam the shorter one. The locked run must reach a cell rejection in every group with zero published repairs. The timed portion starts after unlocking and ends after publication, before file output. Running the refill suite with `TESSERA_SHARED_THREADS="8 32"` compares the boundary, faces, owner, neighbour and points files against the single-thread result by SHA-256. These small cases measure the local operation including publication. Whole-mesh scaling requires separate GUI measurements.

The `variable_core` fixture replaces the upper quadrilateral of the first receiving cell with two named triangles. It has no quadrilateral opposite the incoming cap. The test requires both triangles, their original vertices and the remaining outside faces to survive. It repeats the protected-cap rejection and the independent mesh checks.

### OpenFOAM 13 and 14 results

The three transition fixtures passed on both versions, along with `variable_ribbon`, `variable_step` and `variable_tile`. In the core fixture, the single complete band on A is deliberately thin. An earlier test with thickness 0.60 at unit cross-section correctly stopped at the layer eligibility check before reaching the new code. The test uses 0.30 for that merged band. The eligibility threshold stays at 0.4 times the square root of the cross-sectional area.

The 144-group batch produced byte-identical mesh files across all three team sizes within each version. The following single measurements time the repair and publication stage on the final builds. Only the two single-group fixtures enable detailed tracing by default. The batch is small and the fastest team varied across repeated development runs. The [full-size trace](WALL_FIDELITY.md#vp1304-at-production-size) measures actual applicability separately.

| Version | One thread (ms) | Eight threads (ms) | 32 threads (ms) | One to 32 speedup |
|---|---:|---:|---:|---:|
| OpenFOAM 13 | 76.26 | 20.13 | 17.98 | 4.24× |
| OpenFOAM 14 | 77.11 | 17.11 | 21.82 | 3.53× |
