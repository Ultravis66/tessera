# Architecture

This repository is cfMesh (Franjo Juretic, Creative Fields) ported to OpenFOAM 13 and 14,
with improvements for difficult geometry such as turbomachinery passages. The executable
is `cartesianMesh`; the work happens in `libmeshLibrary`.

## Layout

```
source/
  executables/
    cartesianMesh/             main(): the quality loop around the generator
    cartesian2DMesh/           writes a planar mesh with empty front and back patches
    meshRepair/                the cut-cell repair on an existing mesh
    meshQualityFields/         OpenFOAM's per-cell quality measures (for the GUI)
    meshDebug/                 probes of single faces and cells (for the GUI)
  meshLibrary/
    cartesianMesh/             cartesian mesher: octree -> template mesh -> generator
    cartesian2DMesh/           generator used by the 2D executable
    tetMesh/ voronoiMesh/      other cfMesh generators in the library
    utilities/                 everything the meshers share, see below
schema/                        every meshDict setting (type, default, tier, help)
gui/                           browser GUI and its server
tools/                         summary reports, schema tools, assistant tools
tests/                         regression suite (mesh hashes), schema check, run_mesher.sh
docs/                          guides and design notes
```

## The cartesianMesh pipeline

`cartesianMeshGenerator::generateMesh()` (in `cartesianMeshGenerator.C`) is a short list of
workflow steps; each step's code lives in the file named in the table. Each step is a
`workflowControls` step, so a run can stop or restart at any of them, and its wall time is
logged ("Step X took N s").

| Step (workflow name) | Member function(s) | File |
|---|---|---|
| templateGeneration | `createCartesianMesh`; with cut cells, `cutCellMesher::cut` clips the cells at the surface and the next four steps are skipped. With the `offsetLayers` layer method the cut runs at the layers' outer edge and the same function extrudes the layer cells back to the wall, so the three layer steps below are skipped too. With `cutCell/enabled` written as false all steps run as for a snapped mesh: `cutCellMesher::offsetLayersFromSheet` turns the first height, growth and count into a thickness for each patch and hands over to the constraint planner | `cartesianMeshGeneratorSurface.C`, `utilities/cutCell` |
| surfaceTopology | `surfacePreparation` | `cartesianMeshGeneratorSurface.C` |
| patchAssignment | `extractPatches` | `cartesianMeshGeneratorSurface.C` |
| surfaceProjection | `mapMeshToSurface`, `extractPatches` | `cartesianMeshGeneratorSurface.C` |
| edgeExtraction | `edgeExtractionStep` (transition detection, `mapEdgesAndCorners`, `optimiseMeshSurface`) | `cartesianMeshGeneratorSurface.C` |
| boundaryLayerGeneration | `generateBoundaryLayersSafely` (retries, `generateBoundaryLayers`) | `cartesianMeshGeneratorQuality.C`, `cartesianMeshGeneratorBoundaryLayers.C` |
| meshOptimisation | `meshOptimisationStep` (`optimiseFinalMesh`) | `cartesianMeshGeneratorOptimise.C` |
| boundaryLayerRefinement | `boundaryLayerRefinementStep` (`snapSurfaceBeforeBLRefinement`, `refBoundaryLayers`) | `cartesianMeshGeneratorRefineBoundaryLayers.C` |
| (always) | `finaliseMesh`: final validation, periodic face-fan merge, `renumberMesh`, `replaceBoundaries`, the cut-cell repair gate (`cutCellMesher::finalRepair`), closing reports | `cartesianMeshGeneratorFinalise.C` |

With `boundaryLayerArchitecture legacy` the three layer steps and the last row are replaced
by the original cfMesh functions (`legacyGenerateBoundaryLayers`,
`legacyOptimiseFinalMesh`, `legacyRefBoundaryLayers`, then renumber and rename only) in
`cartesianMeshGeneratorLegacyLayers.C`; none of the fork's layer guards run.

`offsetLayers` always goes through the cut. The cut computes the layer front from distances
to the layered walls, clips the Cartesian core to that front, and builds columns from the
resulting cap faces. With `cutCell/enabled` written as false (`cutCellMesher::snappedCore`)
the front and the walls without layers are then the surface of a second, ordinary snapped mesh
without layers, which takes the place of the clipped core. `cutCellMesher::enabled` is true for
offset layers in both forms, so what it guards acts on both.

Construction (reading meshDict and the surface, the octree) is in
`cartesianMeshGenerator.C`. Quality helpers shared by several stages are in
`cartesianMeshGeneratorHelpers.H`.

### Quality loop (meshQuality in meshDict)

`executables/cartesianMesh/cartesianMesh.C` runs the generator, then per pass the targeted
repairs below and keeps the best complete mesh. The first priorities are
a valid domain, intact walls and skewness below the acceptance limit. Layer
retention and zero face-tet failures then take precedence over smaller changes
to skewness and residual failure counts. A cut wall with at most 256 damaged
faces outside the offset-layer path can request one local refinement within
the existing quality budget. The minimum cell size and seam protection still apply.

The final fan search can reuse its measurement if the mesh is unchanged.
`relaxWarpedCaps` checks all cells touching a proposed move and their faces,
including the centres across those faces. Boundary vertices stay fixed.
It first tries moving interior points toward the plane of the face. Only
then does it try to move remaining free points to give positive signed
volumes on both sides of a shared triangulation. It recomputes actual
centres before accepting either move. Each sweep considers at most 12,000
trials on polygons with four to sixteen vertices. A point used by an
accepted move is fixed for the remainder of this repair.
Trials are discarded if a new face fails, a validity test gets worse, or a
cell volume changes by more than 20 percent. Low interpolation weights below
0.05 may not fall further. A local trial is a prediction. The independent
`meshFaceTets` executable uses the OpenFOAM decomposition check on disk,
after mesh numbering, projection and any snapped-mesh rescue. It also checks
all boundary edges together, including seams where each individual patch
may look sound. Every edge needs exactly two sides of opposite direction.
See `boundaryEdgeFailures.csv` for the vertex IDs, midpoint in metres, side
count, orientation balance and first and last incident faces and patches.
The edge check assumes a closed volume. Intentional baffles can also trigger REVIEW.

There is a second test at each boundary point. Each corner of a boundary
face has one outgoing edge. Following its opposite side to the corner at
the same point on the next face defines a permutation of the corners.
A manifold point has exactly one cycle, even at a junction of named
patches. The checker walks these cycles in linear time after the edge sort.
It counts points at defective edges separately because the permutation is
undefined there. The point test detects pinches even when the two loops
belong to a single connected surface. It does not detect coincident points
with different labels or intersections away from vertices.

The third test counts faces squashed to a line, inside the mesh and on its
boundary: an area under a millionth of the length squared. `checkMesh` accepts
any area above 1e-300. No flux passes through such a face, but its direction is
rounding error, and the terms of a wall face use that direction. A strip with an
edge across at both ends, far wider than the last digits of its coordinates, is
not counted: it is the side of a cell in a very thin layer. The mesher, the check
and `meshDebug` share this measure (`flatFaces.H`).
`squashedFaces.csv` has the patch, centre, area and length of each. The count
is a warning in `run_summary.json` and does not change the verdict.

`flatFaces::fold` (`foldFlatFaces.C`) takes such faces out. It runs at the end
of `finishQuality`, before `closePinches`, in `meshRepair` and the validity gate
after their repairs, and once more in `writeMesh`, for both mesh kinds and every
layer method.

1. Look over all faces for squashed ones, and for edges shorter than a
   ten-thousandth of the edges beside them. Nearly all squashed faces come
   from such an edge: the points of a layer column without height, or two feet
   of the layers in one place. Any later split there leaves a piece without area.
2. Make the ends of such an edge one point. The last column of a layer that
   runs out can have a height of next to nothing without being zero. Its points
   become one all at once: two of them alone would tilt the cells above.
3. Close a squashed face like a zip. Where its outline turns back, the point
   nearer to the turn goes into the edge to the farther one, in every face with
   that edge, and the turn goes out of the face. No point moves. This goes on until
   nothing is left of the face. Two such faces can lie on the same line, one on
   each side of an edge where walls touch. They go together, and the boundary is
   open until both are gone.
4. Keep a change only if the cells round it stay closed, with four faces at
   least, the boundary is as sound as before, and no face or cell gets worse by the
   measures of `checkMesh`, its aspect ratio among them. If that fails, further tries accept a little more,
   far from the limits, and may move an inner point of a very flat cell by up
   to six percent of the cell size. Where nothing gives way any more, a last
   try accepts whatever stays within the limits, and moves such a point by up to
   fifteen percent in any direction. In the quality loop the limit is
   `targetMaxSkewness` (3.5), because the mesh is made again for a face above it.
   When the mesh is written it is a tenth below `maxAcceptableSkewness` (3.8).
   A face that was refused is tried again only when something near it changed.
5. Two walls can touch along a line, where only the squashed face joins the
   cells on both sides. Each side gets points of its own there. If the cells hang
   together at both ends of such an edge, its ends stay as they are, and one side
   gets a point of its own in the middle.
6. If all that fails, the squashed face becomes part of a face beside it with the
   same cell or cells. It is a slit without width in the outline of that face.
7. A cell of four faces needs each of them. One of the others is divided into
   triangles round its centre (`toDivide`), and the step runs again: now the cell
   can do without the squashed one.
8. A cell can lie on both sides of a line and touch itself there, with another
   cell between. The squashed face on that line holds its two sides apart and has
   to stay. One of its points moves off the line, by a tenth of its length or so,
   and it gets an area. A point on the wall moves along the wall and stays on it to
   a thousandth of a face, one between two patches moves along the line there, and
   one in a corner stays (`widen`, `onWall`).
9. The centre of a squashed face can lie anywhere, and it draws the centre of its
   cell along. Some cells pass the checks only because of that, for example one
   that goes round a trailing edge. They fail as soon as the face is gone, so it
   stays. `finishQuality` then tries the last step on a copy of the mesh. The faces
   left after it (`squashedSites`) go to the quality loop, which makes another mesh
   with finer cells there, twice at most. Of two valid meshes with an equally sound
   wall, the one with fewer such faces is kept.

10. If a face would stay after all that in the finished mesh, the step runs once
   more, and all inner points of a flat cell may move together, each by as little as
   brings the centre back (`nudgeAll`). A mesh without such a face never gets there.

The ways are tried from the gentlest limits to the widest, all of them with one
limit before any with the next (`remove`, `take`, `sound`).

The step is not part of `finaliseMesh`, because the windows of a local remesh
must keep the faces on their border. `CFMESH_TRACE_FLAT=1` writes a line after
every step of the mesher that made a squashed face, with its place, and the
reason for each one that could not be taken out. The 2D mesher does not use
it: joining points in one of its two planes only would spoil the mesh. A
mesher run on several MPI ranks leaves it out.

The native fixture `tests/tools/check_boundary_links.py` uses tetrahedra
that share a point, edge or face. Set `MESH_FACE_TETS` to the checker
executable in the matching OpenFOAM environment. The point case has zero
face-tet failures and zero bad edges, yet requires review.

`checkMesh` counts the connected regions of a mesh by handing the lowest face
number on from cell to cell until nothing changes. With cells numbered for the
solver that took most of its time on large meshes. `libtesseraQuickRegions`
(`source/quickRegions`) holds this one function of OpenFOAM's `libmeshTools`
under its own name, joins the cells on both sides of each face and gives the
same region numbers. `tests/tools/run_mesher.sh` loads it for `checkMesh` alone
(`LD_PRELOAD`); every check is still OpenFOAM's own, and `QUICK_REGIONS=0` runs
it without the library.

The separate read-only `meshLayerWalk` measures all positive-area faces on
3D layered patches with the same signed-volume and opposite-face rules as
the Python sampler. Cell splits and joins can interrupt this estimate.
The runner
invokes `tools/summary/mesh_verdict.py` to combine the measurements.
The managed solver checks the saved verdict and mesh file metadata again
before clearing old results. A REVIEW leaves a diagnostic mesh in the case.

### Does the mesh have the shape of its input?

`shapeCheck` (`shapeCheck.H`, called by `checkShape` in `writeMesh`) holds the
mesh that is written against the input surface. It changes nothing. The wall
checks of the two mesh kinds look for points of a wall that lie off the surface,
and for wall that is missing on the side of the flow. Where the mesh closes a gap both
find nothing: a face runs from one side to the other with each point on a surface,
and what lies behind it looks like solid. Beside a boundary that is no wall
nothing else looks, because `narrowGaps` seals gaps between walls only.

1. The middle of every boundary face (the mean of its points) is measured to the
   nearest triangle. More than 0.8 of a cell counts: a face across a closed gap is
   off by half its width at most.
2. The surface is sampled every half cell, its sharp edges too (`missingWall`,
   with `inOpenFlow`). A sample more than one cell from every boundary face counts
   if a cell of flow fits in front of it, on an edge along the normal of either
   wall. The flow is where the cells of the mesh are: in the same closed pieces of the
   surface (`flowPieces`). From there an open way has to lead to the mesh, straight or past other
   such samples. That leaves out walls in another body, beyond the domain or
   between bodies that touch, sealed gaps, and pockets the mesh leaves out. The
   back of a mesh face shows no open way if surface lies on it: that is a seal,
   and what is behind it was left out on purpose. A face across a gap that was
   left open lies on nothing.
3. A cell is the size asked for: on the patch (`cutCellMesher::sizesAsked`) or in a
   refinement zone of the user. On a thin tip the mesher makes cells a sixteenth of
   that by itself, and the loss of half a large cell there would count as eight.
4. Two things are not in the surface any more, or not where the cells are. A body that
   crosses no other can be lost when others are cut along their crossing
   (`crossingParts::leftOut`). And a mesh can be made inside a body beside the
   domain, with nothing in the domain itself: then the walls of the outermost piece
   count, if it has patches of a type other than wall.

What is found goes to `wallShape` in `run_summary.json`: the number of places,
and for the worst twelve the position, the patches, the distance in metres and in cells.
`mesh_verdict.py` makes `REVIEW(shape)` of a mesh that passed everything else,
and the warning says what to do. An open surface is not measured, and the log
says so. The 2D mesher does not have the check.

### Local topology reconstruction

The last wall fan search can try the projected area centroid and points
visible from every edge when collinear vertices make the vertex average
unsuitable. It projects onto the original patch and keeps the wall-distance
guards. Point smoothing removes resolved IDs from the remaining work list.

Both 3D paths call `reconstructLocalTopology` before pass ranking. It checks
up to 20,000 remaining faces in label order. Its sparse working copy stores
only changed face pieces, joined cell shells and nearby centres.

1. Try chords on polygons with 4–32 vertices. Reject chords already present
   as edges. Split both sides together. A boundary split requires an unpaired
   planar face on an ordinary wall, patch or symmetry plane.
2. Try the common interface of the two cells, then other sides of either
   cell. Delete every common face and form one shell of at most four original
   cells. Never join across a cell subset or erase a face subset member.
   Revisit sites once after nearby changes. When no pair works, test a
   connected group of three or four cells together. Limit these trials
   to 50,000 and prefer broad shared interfaces.
3. Try removing a short interior edge by identifying its endpoints. Check
   all incident cells. Skip triangles that would disappear, shared adjacent
   edges, subset conflicts and boundary vertices.

The search requires a positive volume, a closed oriented shell with a single
cycle at every vertex, positive pyramids and a working decomposition at the
target. It rejects new failed faces and guards skewness, angles, weights and
wall-normal spacing. A join must conserve volume to one part per million.
Splits and contractions permit at most 15% volume change per affected cell.
The operations can change layer counts. The method is bounded and may
leave failures for review.

After these operations, both paths use `rebuildLayerStacks` on remaining
failures. It follows corresponding polygon rings in both directions. An
intermediate ring can already be divided into triangles sharing a centre.
Disjoint paths along the side edges separate the existing panels. A trial
carries the same sector partition through all levels of the damaged run.
It can combine consecutive sectors or keep healthy levels at either end.
The transition cells receive matching triangles. Existing wall vertices
stay fixed and new wall centres are projected onto the named input patch.

The stack search checks at most 20,000 seeds, 32 vertices per ring and
48 levels. It skips processor meshes and coupled end patches. Trials check
the shell, signed pyramids, decomposition, angles, skewness, interpolation
weights and wall spacing. The predicted volume swept by a fan is the
dot product of its centre displacement and area vector divided by three.
Each parent must agree with that prediction within a millionth of its
volume. The change is bounded to 10% per parent and 5% over the stack.
Rejected trials restore the point count and leave the original faces intact.
The final check on disk is still required.

For a pass with maximum skewness below 4, the mesher then tries
`rebuildNeighbours`. This keeps the earlier refinement decisions intact
when excessive skewness already requires another grid. Final acceptance
still uses the stricter of 4 and the configured limit. The search works
on up to 20,000 residual face IDs in deterministic order.

1. Optimise up to 16 interior points near a failure. Each derivative
   includes the change in cell and face centres. A collinear triangle has
   no useful normal, so the derivative uses a lower bound on area scaled
   to the size of the seed face. The test for accepting a face still uses
   the actual tetrahedra. A first search limits displacement to 45% of
   the shortest incident edge. A final attempt allows 90% with a check
   that the projection of each incident edge onto its original direction
   retains at least 30% of its length. The search checks volume and
   wall-normal distance against their initial values within 20%.
2. When joining two cells would spoil an opposite face, follow the
   shared panels to a matching pair one level over. Extend the trial
   only along a connected cycle of four cells, up to 32 pairs. Evaluate
   the new shells together. Keep the original neighbourhood if any
   check fails. The pass has a budget of 60,000 pair trials.
3. Try alternative subdivisions on faces of up to 24 vertices. Search
   over triangulations and consecutive groups of edges around one new
   point. The two cells use the same subdivision. A new wall point must
   project onto the named input patch. Check wall samples at vertices,
   edge midpoints and piece centres.

A separate pass handles four-sided boundary edges. For each chain it
groups the cells at each vertex by connectivity through internal faces
containing that vertex. Only a split into two sectors is supported.
The replacement must give every affected vertex one closed, oriented
boundary link. At the split the mesher moves points inward by at most
1% of a local edge or face scale. A sector can stay fixed. The gap must
open across the edge and in a consistent direction. Points already
farther than 5% of the local face scale from their input patch must stay
as close or move closer. The trial also checks the volume and wall spacing
of affected cells within 2%, face decomposition, angle, skewness and
interpolation weight. A rejection restores the original face labels and
point field. This test covers local contacts and cannot rule out remote
surface intersections or every kind of non-manifold point.

Both paths then remeasure the mesh if a join, fit, subdivision or seam
separation could have changed the remaining failure list. On a pass with
maximum skewness below 4, `restoreCollapsedColumns` looks for coarse cells
whose side panels still describe the layers. It starts at one wall or patch
face and follows the reversed edges of each quadrilateral to the next ring.
The opposite cap must close the column with the expected orientation.

- Only complete rows qualify. The cell must have a single boundary face,
  3–16 vertices on each ring, 2–48 rows and at most 260 faces. The search
  stops after about 20,000 incident cells or 150,000 additional cells.
- Each rail advances away from the wall. The dot product between successive
  unit normals must be at least 0.94 and the dot product with the initial
  normal must be at least 0.35. A curve can turn gradually across many rows.
- The first trial restores every row. If this fails, skip one to three
  consecutive outer interfaces while keeping the first row. Only then try
  combining rows at the wall or retaining a single internal cap. The
  original points and outer panels stay in place. The adjacent cells
  keep their faces and centres.
- The recovered first cell must place its centre within 20% of the
  half-height measured between its bounding rings, projected onto the
  wall normal. That distance cannot exceed 120% of the old coarse-cell
  distance. Each child must have 50–150% of the volume estimated from
  its two end areas and the displacement between their centres.
- The shell and volume checks require conservation to one part per million.
  Every face on a restored cell must pass both decomposition tests, including
  the opposite side of a shared face. New interfaces must also meet the
  angle, skewness and interpolation weight limits. If a trial fails, the
  current column stays available for another partition.

`restoredLayers` counts the replacement cells, including the first.
At this stage the increase in cell count is `restoredLayers - restoredColumns`. Later joins can change that count. For
a direct file comparison, give `tests/tools/check_restored_columns.py`
two case directories produced with matching settings before and after
enabling this repair. It verifies the original surface, all internal rings,
the new wall-connected chains and the native count of repaired faces.

### Rebuilding irregular regions

After restoring any complete rows, the mesher measures the current
faces again. Both 3D paths run `rebuildIrregularRegions` on residual
failures when the maximum skewness is below 4. The search takes up
to 20,000 sites in face order. It indexes incident faces once and tries
the following changes before publishing a new mesh.

1. Fit up to 30 vertices from the two cells around a failure together.
   A smooth point on a single ordinary wall or patch can slide. Patch
   junctions, symmetry points and points in named subsets stay fixed on
   the boundary. Project the derivative onto the local tangent plane.
   In the initial fit limit movement to 7.5% of the shortest incident edge or
   2.5% of the smallest adjacent boundary face scale, whichever is less.
   Use the square root of face area as the scale. A moved point must
   stay as close to its input region as before, within a tolerance of
   one hundred-millionth of the local scale. Reject the entire fit if
   any affected cell fails the local checks. If the fit fails, the
   thin-layer retry uses the smaller of 7% of the longest incident
   surface edge and 8% of the smallest adjacent surface face scale as
   the total wall travel limit. Interior points can use 15% of their
   longest edge when that permits more movement. The retry retains
   the same point anchors and volume and first-height bounds.
2. Walk across the incident cells to roughly parallel panels without
   requiring equal vertex counts or a complete row of side faces.
   Try common subdivisions of one to four panels, then the connected
   group of up to 24. Adjacent cells use the same new triangles. Keep
   the perimeter fixed and project each new boundary hub onto its own
   input region. Reject any projected subdivision that changes an
   incident volume by more than 5%. An unpaired wall may also be split
   along a chord. Check the winding of both new faces and sample the
   chord and the two centres against the input region.
3. On a thin internal interface, splitting a face can conserve volume
   while shifting the centroids sideways by several layer heights.
   Try five hub depths. At each depth solve for the two coordinates
   in the tangent plane using the change in relative centroid position.
   Recompute both cell centres and check every interface in their shells
   at each candidate. Require positive oriented triangles, a usable
   decomposition on both sides, a weight of at least 0.05 and at most
   70 degrees of non-orthogonality on the new pieces.
4. Two adjacent polygons sharing one edge can exchange their diagonal.
   Preserve the surrounding ring and require the same owner, neighbour
   and face subset membership. On a boundary require the same ordinary
   patch, check its input surface at the new centres and at three points
   on the diagonal, and recheck the first-cell distances. Both edited
   cells must retain closed, consistently wound shells.
5. When necessary, remove internal partitions between two to four
   connected cells. An internal fan centre may disappear only when
   its full incident set is accounted for and it has no point subset
   membership. Keep all wall vertices and wall faces during a join.
   First limit the change in wall-normal distance to 20%. In a second
   attempt allow up to 2.5 times the original distance on unpaired
   ordinary and symmetry boundaries. This can cost local layer resolution.
   The GUI reports increases beyond 20% and the largest measured ratio
   on tracked, unsplit boundary faces. It also reports the number of
   moved boundary points, retiled panels and joined cells.
6. When these local changes fail, try larger connected cell groups.
   Grow from each side of the bad face, favouring wide interfaces and
   failing neighbours. The search retains five candidates per depth,
   considers up to six extensions per candidate and stops at eight
   original cells or 50,000 trials across the mesh. A group must succeed
   as a whole with a 20% first-height limit. Each trial checks the
   entire new shell and every remaining interface before replacing cells.
7. Resolve degenerate edges and seams using the incident cells on both
   meshing paths. Only consecutive points within one trillionth of the
   largest face edge qualify for welding. A flat triangular face with a
   middle vertex on its longest edge can be retired by inserting that
   vertex into every other face using the edge. Check that projection
   falls strictly inside the edge and that the relative altitude is at
   most one trillionth. Preserve patch names and reject removal of a
   patch's last face. Reject changes to faces in named subsets or
   welding a point in a named subset. Check cell closure, boundary
   point links and the quality of all incident faces before publishing.
   The script that verifies the final mesh also checks the entire
   boundary across patches.

Eliminating coincident vertices may change the computed centre of a
warped face. The seam repair bounds the cell volume change by 0.2%
and the net volume change within the edited region by 0.05%. It
cannot create a new interpolation weight below 0.05. On a face already
below that value, the local estimate can fall by up to 0.1% relative.
The native face decomposition and final mesh acceptance limits are
unchanged.

### Removing redundant vertices along straight edges

A polygon may have long runs of collinear vertices after layers or cells
have been joined. The triangle fan from its centre can be valid but every
base vertex can produce a zero-volume tetrahedron. Removing a vertex
from only one of the faces along the edge would leave unmatched sides.

On both 3D paths, after the symmetry checks, index the faces incident on
the remaining failing polygons. Consider at most 20,000 seeds. A seed
must have 4 to 96 vertices. For each redundant vertex, verify that every
incident polygon has the same two immediate neighbours there, in either
order. Preserve vertices in named point sets. Preserve all face and patch
labels, the original endpoints and all remaining coordinates.

Test all eligible points together, then individual straight runs, then
single points. Require strict order along the final segment, including
after adjacent points are removed. Every point must lie within one part
in ten billion of the segment length from the line. Reject duplicate
edges, any triangle that would lose a corner and any edit that overlaps
an accepted change. Use the same incident-cell, boundary-ring, volume,
interpolation and wall-distance checks as for seam repair. No edit can
delete a face. Publish accepted changes together and remeasure.

The retained pass records `straightPoints` for the removed vertices and
`straightRepairs` for accepted groups of faces. These values are separate
from the failure count on the written mesh.

When a mesh starts this final cleanup with more than 32 failed faces
and still has more than eight afterwards, keep the local improvement
without using it to trigger a broader refinement. This preserves the
cost limit on distributed damage. A small residual cluster can still
qualify for the existing refinement and junction recovery.

### Repartitioning a cavity with a fixed outer shell

Both 3D paths call `refillCavities` from `finishQuality`. This runs after
the straight-edge pass, on a fresh measurement if that pass changed the
mesh. It reuses the stack repair's trial cells, geometry, subset mapping,
and publication step. It does not require a recognisable prism stack.
Earlier regional joins can merge cells into one. A refill can replace
several cells in one operation, keep separate cells where layers meet,
or insert a new wedge. The GUI runs it automatically on both paths.

1. **Pairs.** Start across failed internal faces. For boundary failures,
   look across the owner's internal faces. Try other neighbours of an
   internal failure with the remaining budget. Trace the perimeter of a
   single panel, a known fan or the seam between the two parts of the
   shell. Limit pairs to 64 face incidences, 16 divider panels and a
   perimeter of 3 to 16 vertices. Allow 60,000 partitions per pass.
2. **Connected failures.** In `stackRepair::refillRegions`, connect cells
   across failing internal faces. Gather whole components of 3 to 14
   cells. If several dividers fold, try a separate interior point for
   each affected polygon. Rebuild the dividers together so a failure
   on the other side of a middle cell can be repaired in the same trial.
   Also try a new division of the entire shell around one common point.
3. **Adjacent cells.** An isolated failure can need a larger cavity too.
   Try a third cell sharing a face with each parent. For a wall failure,
   try two mutually adjacent neighbours of the owner. Consider up to
   2,000 such triples. The two group searches share 48,000 additional
   trials per pass, at most 32,000 of them on whole components. Limit
   each group to 144 face incidences and 48 internal panels. These
   bounds limit cost. Some sites can remain unvisited.
4. **Trial partition.** Keep the oriented outer polygons, patch names,
   points and outside neighbour addresses fixed. Check the combined
   shell for a closed surface and single vertex links. For a common
   interior point, group cones over the outer panels. Only edges between
   different groups need dividers. Try moving panels between groups or
   making an extra wedge. Reject protected divider faces, differing
   cell-set memberships and removal of points in named sets. Skip
   processor meshes.
5. **Acceptance.** Check closed cells and vertex links, positive volumes
   and pyramids, both decomposition tests, interpolation weights, angles
   and skewness, including the unchanged neighbouring centres. Require
   at least one repair and zero failed faces in the replacement. Conserve
   total volume to one part per million. Each original cell slot must
   hold 20% to 250% of its previous volume. Each additional cell needs
   at least 1% of the total. At a wall the distance to the new owner
   centre must stay within 20% of the old distance.
6. **Publication.** Discard staged points and cells after a failed
   trial. Reserve successful cells and their face neighbours against
   overlapping edits, then publish the accepted replacements together.
   Remeasure the result. A later pass may supersede this one. The GUI
   reports the retained pass. The `multi*` counters are included in the
   `refill*` totals. Native checks on disk determine the final verdict.

### Surface and layer repair after refill

The GUI's cut-cell and snapped choices both run `cartesianMesh` and
reach `finishQuality`. The older wall chord, projected fan, polygon
tiling and variable-point fits remain in place. Refill can change
face labels and volume centres, so the subsequent repair uses a fresh
measurement whenever refill publishes a change. Like the neighbouring
cell repairs, this step needs a serial mesh, the source octree and
maximum skewness below 4. OpenMP is supported. At most 20,000 sorted
failed face labels enter this search.

1. **Find a target.** `centreClearance.H` builds signed half-spaces for
   the incident cells' face-centre triangles and one common base on
   the failed polygon. Each wall contributes a pair of planes limiting
   the normal displacement to 20% of the existing distance. The search
   projects the old centre onto successively tighter constraints. It
   tries each base and minimises the sum of squared displacements.
   Clearance must exceed a margin of 1e-7 times the cell scale. A
   degenerate triangle, excessive travel or numerical failure can leave
   the search without a target. This result cannot prove infeasibility.
   The offline diagnostic below also tests for a certificate of
   incompatibility.
2. **Fit interior points.** A failing wall with no target even in
   isolation goes directly to the surface search. For other failures
   the fitter can adjust up to 30 unprotected interior points from the
   two incident cells and a supporting row beyond their opposite faces.
   It considers up to five initial failed faces together. Target
   directions guide the first six iterations. A second attempt can use
   the target's common base if the first attempt used a different one.
   Finite differences recompute the signed volume and actual centroid
   of each affected cell. The solver checks the entire incident region
   on every proposed update. It rejects new failures, reversed edges,
   excess skew or angle, loss of interpolation weight below the local
   bound, or changes over 20% in volume or wall distance. At most 120
   affected cells and eight active failed faces may take part. With up
   to 32 remaining sites the fitter allows 84 quality bounds, 100 rows
   and 36 iterations. Larger sets use 30 bounds, 36 rows and 20 iterations.
3. **Subdivide walls.** After the point-only fits, try two noncrossing
   chords or a bent chord projected onto the mapped source region.
   Only unpaired wall or generic patch polygons with 4 to 24 vertices
   are eligible. Preserve the old perimeter and patch, reject duplicate
   edges, test positive winding and a normal cosine of at least 0.9.
   Sample child centres and three positions on each new segment within
   5% of the square root of child area. Limit total area change to 2%.
   These are sampled bounds on geometric error. The existing panel
   check recomputes the owner's centre, limits its volume change to 5%,
   checks incident faces and requires a closed vertex link. New panel
   heights must lie between 20% and 180% of the parent distance. Other
   wall faces keep the 20% change limit. Commit complete tilings
   together and map every original face subset to all its children.

The retained pass records `clearanceSites`, `clearanceTargets`,
`wallTargetsMissed`, `coupledFits`, `coupledPoints` and `wallSplits`.
A point moved by two accepted fits counts twice. The final native check
on the written mesh remains authoritative.

### Joint wall and volume repair

Both paths call `cavityRepair::jointRepair` from `constrained`. The
older repairs above remain the first attempts. A failed centre search
on the original polygon does not exclude the joint trial. Process
walls first, followed by internal faces, with at most 12,000 trials
per repair pass. This stage can split polygons and move the existing
interior rows together. It does not delete and regrow an entire patch.

* **Propose a layout.** For a polygon with 4 to 12 vertices, consider
  straight chords and a centre fan. For a wall with at most eight
  vertices, also try bent chords with one projected point. Keep every
  original wall vertex fixed and restrict any new wall point and
  geometry samples to the mapped input region. Exclude coupled patches.
  Check winding and edge reuse. For wall children, intersect their
  oriented triangle and normal-height constraints before fitting.
  Rank candidates by their effect on cell volumes and centres. A wall
  trial may include a straight split of a disjoint opposing divider.
* **Recompute geometry during the fit.** Snapshot the affected cells,
  install the trial children and evaluate their area vectors and area
  centres. Use signed pyramid volumes to recompute the real centroids
  on both sides of each split for every affected point perturbation.
  Constraints include the child index so one height or triangle bound
  cannot replace a sibling's bound. The wall trial includes up to four
  more existing failures in the incident cells. An internal trial may
  leave existing failures elsewhere. Neither may introduce a new
  failure in the neighbourhood.
* **Limit the search.** Use up to 30 movable interior points, 120
  affected cells and eight active failed faces. Exclude named point
  subsets and previously divided incident cells. With up to 128 sites,
  try up to eight single layouts and twelve paired combinations per
  wall, with up to 22 iterations each. Larger sets use three single
  layouts, two combinations and twelve iterations.
* **Validate together.** Recheck closed shells and vertex links,
  positive child orientation, both decomposition tests and quality
  limits on the affected faces. Use the pass skew target, angle limit
  and a minimum interpolation weight of 0.05 on split internal faces.
  Limit volume changes on recut cells to 5% in this trial and 20%
  cumulatively in the stage. A wall child must keep 20–180% of the
  parent's normal distance. Other wall distances retain the 20%
  tolerance. Wall normal cosine and total area change limits are 0.9
  and 2%. For internal dividers use 0.8 and 12.5%. Discard a failed
  layout and restore the original points, centres and volumes. Publish
  a successful subdivision with its face subset memberships.

The retained pass records `jointTrials`, `jointRepairs`, `jointWalls`,
`jointInterfaces`, `jointPoints`, `jointMovedRepairs` and
`jointMovedWalls`. The last two count trials with actual point motion.
The second of these also requires a wall split. A split of an internal
face alone never increments the wall count. A moved point contributes
once per accepted trial. A subsequent quality pass or final validity
repair can still change the written mesh.

For still-failing, unsplit, mapped wall and patch faces, compare the
inward projection of the vector from face centre to the nearest source
point against owner volume divided by face area. `deepWallOffsets`
counts exceedances at this stage. It is a warning for selected faces.
The final written mesh and solver gate use independent native checks.

### Surface reconstruction and regional layer repair

The 3D cut-cell and snapped generators use the same surface loader and
the same final repair sequence. These steps require no GUI option.
The first one runs on the imported surface. The others operate on the
volume mesh during the quality loop, before the independent file check.

1. `conformSurfaceEdges` in `conformSurfaceEdges.H` identifies open
   edges with an oppositely directed chain of two to 64 edges on the
   same input region. The chain must use the exact same endpoint
   labels. Every vertex on the cycle must have open-edge degree two.
   Intermediate vertices must advance monotonically within a perpendicular
   tolerance of 1e-7 times the long edge length, accounting for STL
   coordinate rounding. Reject features, an existing spoke or a reversed
   child. Replace the triangle with a fan from its opposite corner and
   propagate its face subsets. Invalidate the geometry and adjacency
   caches before taking surface metadata and building the octree.
   This is an in-memory subdivision. The source file, coordinates and
   gaps between distinct endpoints stay intact. An explicit
   `geometryPreprocessing.reportOnly` disables this step.
   `conformedSurfaceEdges` counts long edges split on import.

   `conformPatchSeams`, in the same file, does this between patches. Where
   two patches meet along a straight line, one of them often has points that
   the other has not, for example a floor beside the side of a box. From a
   point that both have, the two open edges are followed as a zip is closed:
   the longer gets the end of the shorter as a point, if that point lies on it
   within 1e-5 of its length (plus the rounding of the coordinates). No
   point is moved or added. At most 1000 pieces are made of one triangle.
   Without the common edge a snapped mesh did not see that there is a corner,
   and cut it off by up to two cells. `seamPointsBetweenPatches` counts the
   points put into edges.

2. After the first constrained point fits, `regrowRow` looks at the wall
   faces of both cells beside a remaining failure. This catches a side
   panel that would be a poor starting cap. An imported `patch` can carry
   layers too. Resolve the requested global and per-patch layer counts,
   including explicit zeroes, before renaming feature-split patches.
   Carry this selection through the actual patch merge map. Skip a
   destination if any populated source patch had no layers. Trace unambiguous
   first-row edges, excluding boundary and protected vertices. Try the
   old normal height and a height estimated from volume divided by wall
   area. Use 35% of the displacement toward the wall normal as a starting
   position for the existing constrained fit. Test the whole strip first.
   For up to 32 failures, individual rails can also seed a fit. Each fit
   recomputes the centres of all affected cells. Check the original
   volume, face-quality and wall-distance limits before accepting.
   The pass limit is 3,500 trials.

3. On a failed mapped wall with four to eight corners, `partitions`
   samples the face centre and the midpoint of each spoke. If the
   largest distance to the input exceeds one quarter of the current
   centre-to-wall distance, try projecting a ring at 45% or 70% of the
   distance from the centre to the rim. Fill it with one polygon or a
   fan using another projected point. Keep the perimeter. In addition
   to the joint repair checks, sample the child centres and new chords.
   Require their distance to the input to be at most half the old
   centre-to-wall distance and at most 90% of the original sampled
   deviation. This tests samples only. A source fold or crossing between
   samples may still be missed.

4. Remeasure after the constrained stage before using face labels again.
   `stackRepair::regional` matches neighbouring strips by shared panel
   labels through at least two rows. Both columns must have the same
   number of rows. Try a shared growth schedule calculated from the
   cumulative row heights, then the original distribution. Project wall
   hubs to the named input regions. Rebuild both stacks with independent
   sector widths and stitch matching side panels once. Compute the
   swept volume and sector thickness separately for both stacks.
   Test all resulting faces with both new centres, including the
   transitions at either end. Reject a spacing change over 20% on a
   boundary, or any remaining decomposition failure in the trial.
   The pass limit is 6,000 trials.

5. `stackRepair::hybrid` tries a one-sided transition for a failed
   interface, then nearby interfaces. Cone selected triangles and
   quadrilaterals to an interior point. Keep the other cones together
   in a residual polyhedron, or separate additional cones. An optional
   triangulated divider has the same panels on the opposing cell.
   Named interfaces cannot be repartitioned. A split cannot transfer
   more than 10% of the smaller original volume. Each new core cell
   needs at least 1% of its parent's volume. The shell, signed volume,
   common decomposition, weight, angle, skew and spacing checks apply
   before publication. The pass limit is 32,000 trials.

Both topology stages reserve neighbouring cells until publication.
The original point count is restored on each rejection. A successful
trial still has to survive pass selection, later edits, writing and
the native checks. The Quality view reports local results separately
from the written-mesh verdict. Local counts cannot be added to obtain
the net change in failed faces.

These bounded repairs leave the original wall perimeter in place.
An arbitrary defect that crosses several unequal stacks or cuts back
through a sharp feature may need a larger surface patch and a new
outer interface. No step authorizes flow on a mesh under review.

### Preventing folds and rechecking later edits

- Cut-cell construction checks cap visibility through eligible ordinary
  columns. It first tries combining up to four rows at the core end.
  A wall-end fallback keeps the existing first-height bound. For an
  additional shared-base failure, both adjacent volume centres must
  already be available. Only an outer-row merge is allowed. Recheck all
  levels, including the actual lateral strips. The final interval must
  be at most 2.5 times its predecessor along every rail. Keep the
  original layout if no such alternative passes. A cut-cell
  merge that would fold a combined wall polygon can instead keep its
  original panels if they decompose, the merge passes, skewness does
  not increase and the two volume estimates agree within 1%.
- Standard snapped prism construction screens the wall child and
  the common base of its first cap even with the optional front census
  disabled. Up to 512 extra seeds per invocation may try displacements
  of 1%, 2%, 3% and 5% in either direction. Rebuild the prospective
  children of the affected parents and match shared faces by point set.
  Each accepted trial must reduce the failed set without adding a new
  member, preserve valid pyramids and keep volumes within 10%. A mixed
  parent type that cannot be evaluated blocks this trial.
- Snapped layer refinement can revisit a row with a failing child even
  when both cells agree on the shared cap. The trial must preserve the
  first row, guard the surrounding cells and improve the failure counts.
- Joins and projections change incident centres. If there are no straight
  points to remove, the mesher can reuse the interior fit and the panel
  operations on that updated geometry. A final snapped validity repair
  can also change the saved mesh after ranking. Below one million cells,
  the non-skew rescue rechecks the result and tries interior fitting with
  every boundary point fixed. The extra fit limits wall-distance changes
  to 5%. A failed global quality comparison restores the rescued points.

### Verifying a cavity repair

Build first, then run `tests/tools/check_cavity_refill.sh build-of14`
or supply the OpenFOAM 13 build directory. The test checks named sets,
a concave wall with and without a source mapping, a four-point fit with
and without a locked point set, a joint wall split and interior-point
move that fixes three faces, rollback of a rejected variant with the
same topology, incompatible diagonals, the centre
projection at three scales, a warped divider, a collapsed column, twisted
chains of 3 and 14 cells, and rejection of an oversized chain.
Additional checks cover a subdivided surface with a named subset,
protected and mismatched seams, two adjacent layers with warped
interfaces and a hybrid transition of four tetrahedra and four
pyramids. Rejecting either volume trial must leave the input intact.
The script writes
the repaired meshes and independently checks them. Run
`tests/tools/check_local_decomposition.sh` in the corresponding sourced
environment for the polygon indexing and orientation cases.

After `meshFaceTets`, use the optional read-only diagnostic on a serial
case with NumPy and SciPy installed. It reads the mesh and matching
`faceTetFailures.csv`. It can need several GB on large cases.

```sh
python3 tests/tools/diagnose_cavity.py /path/to/case > constraints.csv
python3 tests/tools/test_cavity_constraints.py
```

To measure wall offsets independently, run the following after
`meshFaceTets` while the serial mesh and source surface are available.
Use the Python environment for the boundary audit, including NumPy
and VTK.

```sh
python3 tests/tools/trace_wall_offsets.py /path/to/case > offsets.csv
python3 tests/tools/test_wall_offsets.py
```

The tool checks owner labels, patch ranges and recorded face centres.
For offsets above the depth estimate it casts a ray from the written
face centre along the inward normal, with a search length of the
square root of the wall area. It intersects the original triangles
on the mapped patch, then walks through the mesh using the face-centre
triangle fans and owner/neighbour addressing. Only a completed walk
has a crossing count. Side faces can contribute. A missing local hit,
ambiguous crossing, fold or traversal limit stays unresolved. A face
below the screening threshold has no ray measurement. Neither the
screen nor the ray certifies the rest of the surface.

For the separate centre diagnostic, use the following procedure.
For each failed polygon, try each vertex as a shared base. Orient all
face-centre triangles out of each incident cell. Add the base triangles
of this polygon and constrain the existing wall-normal distances to
within 20%. For each side, maximize the minimum signed distance from a
hypothetical centre to the triangle planes. A common base must work
on **both** sides. The `fixed_panels` column reports the result.
For a boundary polygon, `wall_alone` repeats this test using just the
polygon and its distance bound. Distances are scaled by the greatest
face-centre distance in the cell.

- `incompatible` means every candidate base has an obstruction on at
  least one side. The numerical test requires nonnegative weights on
  the constraints whose normals cancel and whose combined bound on
  the margin is below −1e−7.
- `clearance` means a common base has a margin above 1e−7 on each
  side. The centres are independent test points. A real partition must
  produce these conditions at its actual volume centres, satisfy the
  neighbouring faces and pass all remaining mesh checks.
- `uncertain` covers near-zero margins, degeneracies and inconclusive
  numerical results. This analysis never changes the mesh or verdict.

### Cost of searching neighbouring cells

During the search for a connected group, several proposed joins reuse
the same outside faces. Keep their measurements before the join in a
cache for one failing face. Compute candidate cell centres and trial
quality independently. End the search and discard the cache after an
accepted join. Reject a group immediately if its outer shell exceeds
64 faces or an irregular join touches a validated subdivision. These
conditions already ruled out the change in the full evaluation.

### Symmetry planes and layer endings

On either 3D path a folded row of faces on a symmetry plane can
survive the cell joins. Remeasure after the joins so that the repair
uses current cell labels. On a pass with up to 32 failing faces, find
reflex corners on the symmetry plane. Move only interior vertices of
one flat patch, using the widest pair of neighbours on opposite sides
of the corner. Project the displacement into the plane. Try 15%, 25%
and 37.5% of the shift, bounding the full shift at 40% of the span.

A point shared with a second patch stays fixed. The surface optimizer
labels suspect points in `invertedBoundaryPoints`. The repair keeps
their labels and set membership and leaves points in other named sets
fixed. On a snapped mesh those marks are taken out before the last
repairs, which leave a mesh with named sets alone for the most part.
Limit the trial to 64 corners and 256 incident cells. All their
faces must pass the local decomposition test. Limit each volume change
to 15%, the net change to 0.05% of the original local volume and
first-cell distance changes to 20%. Check the angles, interpolation
weights and skewness before retaining the new coordinates.

The quality loop now makes the exact projection onto the input symmetry
planes before ranking a candidate. It remeasures even when all the
movement is within round-off. If projection brings adjacent vertices
together, the seam repair above can weld them and recheck the mesh.
The writer uses those same coordinates. The final native file checks
remain authoritative. In a trial on the snapped S-bend, applying exact
projection after ranking hid six decomposition failures on two edges.

The final pass is remeasured after publication. For up to 32 residual
face failures on a mesh below one million cells, the outer loop can
try local refinement at the octree size of each failed face centre.
This asks for half the current spacing, subject to the configured
size floors, open seams, pass count and repair budget. Allow up to
four requests. When the best mesh has one to four failures and a
retry stalls on a mesh below 200,000 cells, try a wider neighbourhood
once before stopping on further stagnation. For a small mesh with
five to 32 unresolved faces, also allow a normal-radius request on
the first tie if the patch face counts changed. Both passes must
meet the skew target and have intact layers, walls and boundary links.
The tie uses the existing retry and pass budgets. Keep the best
complete pass, since finer cells can introduce new failures at their edges.

When the first pass has a single failed face on a snapped mesh or on
a cut-cell mesh with offset layers, request refinement within two local
cell widths instead of three. This limits the disturbance to nearby
layers. Keep the larger radius for multiple faces and contact repairs.
The run summary records `isolatedRefinementRadius` only if the size
and seam limits permit the request. A later pass can still win.

With offset layers, a remaining defect can be at a patch junction
where a finer grid keeps reproducing a folded layer ending. For up to
eight residual failures on a mesh under 200,000 cells, check whether
a failing boundary face actually shares an edge with another named,
unpaired patch. Save the best pass settings if the wall, cell, boundary
link, layer and skewness checks are clear and layer fallback is enabled.

After ordinary refinement stalls, allow one final whole-mesh trial
within the configured pass count and repair budget. Restore those
settings and locally end the layers in a radius of 1.75 cell widths
around each residual site. Skip the trial for windowed or closed-wall
recovery. Reject a damaged wall without starting another retreat loop.
The trial must eliminate all estimated decomposition failures without
new validity or boundary link errors, loss of a patch, or skewness
above target. Limit the domain volume change to 0.05% and each patch
face count change to 2%. The number of weights below 0.05 must not
increase and the smallest weight can fall by at most 0.1% relative.
These limits do not bound layer coverage directly. Review the patch
measurements for any local loss of near-wall resolution.

Before ranking small, otherwise valid passes, follow each boundary
vertex link across all patches. A closed surface requires one oriented
cycle per vertex. Use the number of defective links to rank passes
when both were checked. Request a finer octree level around up to
32 affected vertices. If a nominal step falls below the size floor by
at most one part in a trillion, round up to the floor. A larger shortfall
still rejects the request. The final native edge and vertex checks apply
to every mesh size. An unresolved result remains in review and blocks
automatic solving.

Accepted edits are published together. The modifier restores upper triangular
face ordering after joins. The global quality measurement runs again on the
result. The retained pass records counts and search time under
`quality.reconstruction`. Those seconds are included in `repairTimes_s.measuring`.
The independent written-mesh verdict remains authoritative. These changes
apply to threaded serial meshes, with no processor-interface reconstruction.

The offset-layer builder checks triangle visibility on selected warped
first layers. It can combine up to four layers into a thicker first cell
if all levels pass the column checks and the new thickness is at most five
times the first. This can change the achieved first-cell height. Compare
the measured layer distribution with the wall model for the intended flow.

| Repair | What it fixes | Where |
|---|---|---|
| `reduceSkewness` (`skewnessSmoother`) | skewed faces, isolated inverted pyramids: point moves | `cartesianMeshGeneratorQuality.C`, `utilities/smoothers/geometry/skewnessSmoother` |
| `splitFacesAtSharpEdges` (`sharpEdgeFaceSplitter`) | layer cells across sharp convex creases (before layers) | `cartesianMeshGeneratorQuality.C`, `utilities/surfaceTools/sharpEdgeFaceSplitter` |
| `repairFaceTets` | face-tet failures on warped faces: triangle fans | `cartesianMeshGeneratorQuality.C` |
| `reconstructLocalTopology` | shared polygon divisions, small cell unions and guarded interior edge contractions | `cartesianMeshGeneratorTopology.C` |
| `refillCavities` | new interior partitions for pairs and connected groups of up to 14 cells | `cartesianMeshGeneratorStacks.C` |
| `restoreCollapsedColumns` | missing internal interfaces where every side row survives | `cartesianMeshGeneratorStacks.C` |
| `rebuildLayerStacks` | matching sections, split side panels, grouped sectors and core transitions | `cartesianMeshGeneratorStacks.C` |
| `relaxWarpedCaps` | bounded interior point moves on warped faces | `cartesianMeshGeneratorQuality.C` |
| `splitFoldedColumns` (`cellReplacer`) | diagonal splits of folded quad stacks and matching simple stacks of five to eight corners | `cartesianMeshGeneratorQuality.C`, `utilities/meshes/cellReplacer` |
| `splitFoldedColumns(target, skewMode=true)` | skewed faces next to layer columns (blade/hub junctions): prism split along the diagonal that lowers local skewness | `cartesianMeshGeneratorQuality.C` |

With cut cells, the repair gate runs once more after these repairs, before the pass is
measured (`cartesianMeshGenerator::cutCellFinalRepair`).

On a snapped mesh, the executable can reopen the best pass once for the final
validity gate. The skewness-only branch in `cutCellFinalRepair.H` restricts
changes to interior topology and verifies every ordered boundary polygon.
`cutCellWriteMesh.H` maps selected faces before changing the mesh.
The normal runner then checks the written mesh with OpenFOAM. The
[developer guide](DEVELOPMENT.md#checking-a-snapped-skewness-rescue) covers
refusal conditions and how to reproduce the same-run boundary comparison.

Boundary-layer refinement is transactional: a recovery snapshot is taken before refinement,
and a rejected refinement rolls back to it instead of aborting.

## Utilities

| Directory | What it does |
|---|---|
| `octrees/` | surface octree, refinement, octree addressing |
| `meshes/` | `polyMeshGen` mesh storage, modifiers, checks (`polyMeshGenChecks`) |
| `surfaceTools/` | mesh surface engine, mapping vertices to the input surface, edge/corner extraction |
| `boundaryLayers/` | layer insertion (`boundaryLayers`), refinement (`refineBoundaryLayers`), detection, junction classification (`BLRepairPlan`), height planning |
| `boundaryLayers/legacy/` | the layer classes of original cfMesh (upstream commit 071ab75), unchanged except that class names carry the prefix `legacy` and two lines are adapted (marked `(fork)`): the method `boundaryLayerArchitecture legacy`. Do not edit the logic; driven by `cartesianMeshGeneratorLegacyLayers.C`, which repeats the original step order |
| `smoothers/` | volume and surface optimisers, untangling, BL optimisation |
| `cutCell/` | cut-cell boundary (`cutCellMesher`): clipping, and the repair that makes the result pass checkMesh |
| `gapFill/` | measures narrow gaps between patch pairs and sets the refinement and layer caps for a cell count across them (called from `cartesianMeshGeneratorBoundaryLayers.C`) |
| `meshQualitySettings/`, `runSummary/` | the quality loop's settings, and the run summary written at the end |
| `triSurfaceTools/` | operations on the input surface (feature edges, curvature, patch tools) |
| `decomposeCells/`, `faceDecomposition/` | split non-standard cells and faces |
| `checkMeshDict/` | validates meshDict |
| `workflowControls/` | step bookkeeping for restartable runs |

## Geometry agnosticism

The mesher never recognises patches by name. Special handling (endwalls, blades, periodic
transitions, flow inlets/outlets) is driven by the `patchRoles` map in meshDict, see
[MESHDICT.md](MESHDICT.md). A geometry that declares no roles gets the generic behaviour.
