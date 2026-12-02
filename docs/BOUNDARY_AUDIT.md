# Patch boundary audit

Use the audit to locate pits, protrusions, missing surface coverage, patch assignment errors,
and displaced boundary rims in a written mesh.

~~~sh
python3 -B tools/summary/boundary_audit.py /path/to/case --out /path/to/audit
python3 -B tests/regression/check_boundary_audit.py
~~~

The dependencies are NumPy, SciPy and VTK 9. The audit reads `constant/polyMesh/{points,faces,boundary}`
using the shared mesh report readers and resolves `surfaceFile` from `system/meshDict`.
Supported reference formats are FMS, STL, OBJ, and legacy VTK polydata. Multisolid ASCII STL
and FMS preserve source patch names. A format with one unlabelled surface region uses the
filename stem. Use `--surface` to override the resolved input file. The report includes hashes
of the reference surface and the three boundary files.

## Detached boundary components

The JSON field `boundaryComponents` compares all input triangles with all original
mesh boundary polygons. Components connect through shared indexed edges across patch
names. Triangulation diagonals and vertex-only contact do not join components.
The report also counts edges incident to one face or more than two faces on each
surface. The source uses the point indexing returned by its file reader.

Use `--require-component-count` when the input represents the complete boundary
of the requested fluid domain. The command still writes its report and exits with
status 1 if the counts differ. A wing and a separate outer sphere normally give
two components. Legitimate multi-body inputs can have more. Equal totals alone
cannot establish wall fidelity or detect every closed gap. For a thin clearance,
inspect the patch junctions and the gap walk as well.

## Planar openings and symmetry planes

The optional opening check compares the footprint of each named patch with the union of its input triangles. It uses the original mesh polygons, including their rims and any holes. Missing area, excess area and overlap are measured separately as percentages of the reference area. The distance limit applies to both directions around every projected rim and to mesh displacement normal to the input plane. Mismatched patch names, invalid face rings and mixed winding on the mesh fail the check. A repaired projection of an invalid ring contributes to the area report while its invalidity remains a failure.

The command below uses example limits of 1 mm and 0.1%. Choose limits appropriate to the physical opening and surface precision. The command prints JSON and exits with status 1 when a requested patch fails. It requires the boundary audit dependencies and Shapely 1.8 or later (`python3-shapely` on Ubuntu 22.04). The check runs on demand.

~~~sh
python3 tools/summary/opening_fidelity.py "$CASE" inlet outlet --distance-m 0.001 --area-pct 0.1
~~~

Apply this check to a single planar opening per patch or a coplanar collection. For curved farfields use the bidirectional patch distances in the boundary audit. For rotational periodic pairs use the solver's transformed coverage check. A geometric footprint test on each side alone cannot establish partner coverage.

The 3D Cartesian mesher constrains every output patch of OpenFOAM type `symmetryPlane` to its input plane. It follows the actual patch rename and merge map. A point shared by two planes is projected onto their common line. Input faces merged into a single symmetry plane must be coplanar within source precision. The quality loop measures the constrained mesh, and the same constraint applies with the quality loop disabled. This restores the plane condition. The opening check measures the remaining in-plane outline error independently.


### Mesh resolution across a thin domain

On a NACA 0012 test disk of radius 50 m and span 1 m, the snapped constraint planner with
`maxCellSize 3.2` produced a mesh around the airfoil but lost the outer freestream. The written
side patches shared 72 vertices across two parallel planes 1 m apart. Changing only
`maxCellSize` to 0.25 m recovered the disk on OpenFOAM 13 and 14. The two sides had separate
rims, each missed less than 0.001% of its specified footprint, and ordinary `checkMesh` passed
with 1,133,243 cells. The mesher took about 42 s on 16 physical cores.

In this two-layer test, the first cell measured about 0.10 mm. No sampled column had two
confirmed cells at the requested growth ratio. Five extended check categories also remained.
The 0.25 m setting is a tested resolution for this disk. For a different span or enclosure,
measure the actual side footprints, freestream, and wall stacks again.

## Patch correspondence

The audit matches exact patch names, applies declared `renameBoundary.newPatchNames`
and `defaultName`, and groups reference patches renamed to the same target. When an imported
surface uses different labels, provide the correspondence explicitly with repeated
`--map REFERENCE=MESH` options. The report records the correspondence, empty mesh patches,
reference patches without mesh coverage, and mesh patches with no reference. These cases
remain visible as geometry blocks when present. Proximity to a different patch can mask a
lost thin wall, so the primary measurements use only the corresponding patch. A separate
field measures how much closer a foreign patch is when the difference exceeds the numeric floor.
Mesh-to-reference results also give distance to any input patch, within that floor, and report the
area over the absolute threshold by this measure. Comparing the two distances distinguishes an
off-surface defect from a patch that lies on another region.

## Distances and affected area

Each direction queries the unique vertices of the triangulated patches and four deterministic
interior points per triangle against the other triangulated surface. The interior points are the centroid and the three
permutations of barycentric coordinates (0.6, 0.2, 0.2). VTK triangulates mesh polygons, and
the report retains their original global mesh face IDs. Vertex statistics weight vertices equally.
Interior statistics weight the sample points by one quarter of their triangle area. The reported
maxima are sampled maxima. In regions with large triangles or a defect smaller than the sample
spacing, inspect the local geometry before drawing a conclusion about the continuous maximum.
The report counts degenerate faces and faces that VTK could not triangulate. A vertex referenced
only by omitted faces is outside the vertex sample.
For nonplanar faces, the triangulation defines the surface used in these measurements.

The relative distance divides by `h = sqrt(mesh polygon area)`. Mesh vertices use an
incident-face scale, and reverse samples use the mesh polygon they hit. The report measures the
area with error above 0.1 h, 0.5 h and `--absolute` (default 0.0005 input coordinate units).
The numeric floor for relative and foreign-patch tests is one billionth of the reference bounding
box span. An affected component joins selected triangles across shared edges. The report gives
the total count and the largest components' area, bounds, peak locations and original cell IDs.
`sampledArea` weights each affected triangle by its fraction of threshold exceedances.
`area` includes the full area of every affected triangle. `topology` uses every triangle to
detect disconnected pieces of each patch.

Signed offset uses the oriented reference normal, positive in the direction of that normal,
in both directions. A value is reported only where the reference winding is locally coherent,
the closest point lies inside a triangle, and the displacement is nearly normal with surface
normals aligned within 30 degrees when ignoring their winding. The report records the area
fraction for which sign is available. The sign describes a local offset from the input
triangulation. Interpreting it as a protrusion into the fluid or a pit requires the reference
orientation. Unsigned tilt above 30 degrees is reported independently.

## Rims and layers

Patch interfaces are edges shared by two distinct mapped patch names. Open edges are listed by
patch. The audit compares each named rim in both directions against the same named rim, sampling
endpoints and three interior points along each edge. A rim with no counterpart is listed with its
length and no distance. Non-manifold edges are counted separately. It also samples input creases
above 30 degrees within individual patches and measures those points' distance to the matching
mesh surface. That measurement tests coverage at an input crease. A named seam comparison
still provides the direct displacement test where the input assigns distinct patch names.

The audit carries over the existing `run_summary.json` layer report for entries whose eligible face
counts match the written mesh. The layer reporter excludes zero-area faces, and the audit records
that exclusion separately. Look at the wall area with any stack and with the full requested layer
count, then the first-height fifth percentile, median thickness, and outward jump. These are
measurements of the sampled wall columns from the existing layer reporter. They can reveal
local reductions and pinches even when the boundary position barely moves. A null layer report
means no matching layer measurements were available.

## ParaView

Open `boundary.vtm` and keep the accompanying `boundary/` directory beside it. The colored
surfaces include the mesh, input surface, named rims and input creases. Choose **distance** in
Cell Data for peak interior error, switch to **vertexDistance** in Point Data to locate moved
vertices, or color by **signedOffset** to view the locally signed subset. **distanceToAnyPatch**
shows the mesh's broader physical agreement with the input. Use **Extract Block**
to isolate a patch or compare the two directions. **Threshold** on **offSurface50pctH** or
**offSurfaceAbsolute** selects the affected triangles using their fraction of exceeding samples.
The **sourceCellId** field provides the original global mesh face number on mesh blocks and the
original triangle number on reference blocks. Use a fixed color range when comparing versions.
`--json-only` skips ParaView export.

## Tip clearance and fluid connectivity

Measure a clearance on the same physical lines through the original surface and the
mesh. For a Rotor 37 case prepared with named tip and shroud patches, run

~~~sh
python3 -B tools/summary/gap_clearance.py "$CASE" blade_tip shroud --cells
python3 -B tests/tools/check_gap_clearance.py
~~~

Each probe starts at an input tip triangle centroid and points toward the nearest
point on the input shroud. The tool finds the closest intersection with each named
mesh patch along that line within four input gap widths of its corresponding
reference point. Change the reach with --reach and specify renamed mesh patches
with --mesh-source and --mesh-opposing. Widths are in mesh units. Quantiles and
coverage percentages use input triangle area. Every missing wall hit contributes
to the reported missing area.

With --cells the tool counts the fluid cells along each open, matched segment.
It intersects the actual mesh polygons and verifies the sequence against owner
and neighbour labels. Baffles, multiple crossings of a folded face, and hits on
an edge shared by multiple faces have separate indeterminate outcomes. The
histogram and all coverage percentages use the entire sampled input area as
their denominator. A clearance measured on the named walls can exist even if a
segment intersects another wall. The segment count makes this visible. One line
per input triangle can miss a defect between probe locations. The reported
extrema describe the sampled lines.
