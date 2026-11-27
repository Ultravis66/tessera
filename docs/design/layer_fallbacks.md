# Offset layers: where the wall of the mesh stands off the surface

Started 2026-11-25 after the user looked at the exported propeller mesh (8 offset layers, stack
4.77 mm, cells 6.25 mm on the blades): "wall extruding through the boundary layer in some areas".
This note records what those areas are, what was changed, what was tried and not kept, and what
is left. Measured with `tools/summary/wall_standoff.py <case> <patch prefix>` (the distance of every wall
face's centre and points from the surface; pictures with `tools/summary/mesh_slice.py`).

## What the areas are (propeller, before)

Three kinds, told apart by measurement:

| Kind | Faces | Area (m2) | What it is |
|---|---|---|---|
| chamfer | 100 | 5.26e-3 | the wall cuts a sharp concave corner off; its points lie on the surface, its middle up to one stack off it |
| lump | 260 | 1.11e-3 | a hollow lump of wall beyond a thin edge or over a crevice: wall points up to one stack off the surface |
| large face | 81 | 5.42e-3 | a large face on a curved wall (the hub, cells 25 mm): chord sag, the resolution asked for |

The whole rotor wall is 1.07 m2. The first two are defects; together 0.6 % of the wall.

**Chamfer.** Nearly all of it is one place: the step where the shaft (radius 60 mm) meets the
hub's front face (to radius 80 mm). The layers' outer edge has a crease over a concave edge,
midway between the walls, and the cut cuts that crease off. The face across the corner has feet on
both walls, its wall face runs straight from foot to foot: a chamfer 10 mm wide all round the
shaft. Concave edges were not handled at all (only convex ones: fans, spread hairs).

**Lumps.** About 16 places on the blades' edges, tips and roots, each about 1 cm2. Three causes:

1. Faces of the layers' outer edge that run ACROSS a thin edge (3 faces, the largest lumps). Whether
   a boundary face of the cut is a face of the outer edge was decided at its centre: nearer the
   outer edge than the wall. Such a face has all its points on the outer edge, on the two sides of
   the blade, and its centre near the blade's edge: it was taken for a wall face and left where it
   was, with the sides of the columns round it as walls of a hollow.
2. Faces under which neither layers nor one cell fit (6 faces): left as wall at the outer edge by
   design ("the last resort").
3. Cells the final repair absorbs into the wall (10 cells): single-cell columns at the edge with
   small wall faces far to the side of the cell's centre (boundary skewness 5 to 12). Merging does
   not cure that, a pyramid on a tiny wall face is refused (a tiny cell), so the cell is removed
   and its other faces become wall.

## What was changed

- `boundaryLayers/followConcaveEdges` (on), `concaveEdgeAngle` (60): the faces of the outer edge
  are divided along the plane midway between the two walls of a sharp concave edge, and the
  dividing points stand on the edge (cutDistanceField.H collects the edges, cutLayerFans.H cuts,
  cutLayerColumns.H sets the feet). Each column then stands on one wall up to the edge. This is
  the "feature recovery" of Wang and Chen (AIAA 99-3300) for their projected front. Left out
  within 2.5 stacks of a sharp convex edge: where a blade's leading edge runs into its root the
  hairs of the two treatments cross (measured: absorbed cells 8 -> 24 without this limit).
- `boundaryLayers/outerEdgeFacesByPoints` (on): a face whose points are all nearer the outer edge
  than the wall is a face of the outer edge, whatever its centre says.

Propeller after both (same quality figures: max skewness 3.49, max non-orthogonality 79.95, passes):

| Kind | before | after |
|---|---|---|
| chamfer | 100 faces, 5.26e-3 m2 | 8 faces, 1.7e-4 m2 |
| lump | 260 faces, 1.11e-3 m2 | 157 faces, 5.7e-4 m2 |
| absorbed cells | 10 | 8 |

Sphere, cylinder, NACA 0012 (the other exported meshes): no chamfers or lumps before, and the
meshes are the same cell for cell after.

## Tried and not kept (do not repeat without a new idea)

- **Open columns** (`openFailedColumns`, kept as a switch, off): where nothing fits under a face,
  drop the face and let the grid cell above take the space down to the wall. The opened cells have
  16 to 30 faces towards the layer cells round them, 1 to 9 of them invalid; the final repair
  removed the whole grid cell: lumps of 2.3 stacks instead of 1 (lump area 5.7e-4 -> 1.43e-3).
- **Block fans on thin stacks** (`knifeEdgeFansFrom 0.3`, stack 0.76 cells): the mesh fails, 148
  absorbed cells. The block fans need stacks thicker than the cells, as designed.
- **Automatic refinement at the edges** (`minCellSize` a quarter of the blade cells): 1243 absorbed
  cells, lump area 5.4e-3. That is the thick-stack regime without block fans.
- **Thinning towards sharp edges** (`knifeEdgeThickness` 0.5 and 0.25): lump area unchanged
  (1.0 to 1.5e-3); the plain cut then meets a part 1 mm thick on 6 mm cells and warns that it
  comes out blunt.

## The lumps, second round (2026-11-25, evening): `joinFailedColumns`

The user saw pictures of the 12 remaining lumps and asked for them to go. What each was, found
with `CFMESH_ABSORB_DEBUG=1` and `CFMESH_LAYER_DEBUG` (new file `.join`):

1. **Strips of wall on a cell without layers.** A column's side that lies on the boundary (its
   neighbour has no column) was made as one face per layer, also when the column is ONE cell:
   eight strips as low as the layers on a cell as high as the stack, far to the side of its
   centre. The mesh check's skewness refuses them (5 to 12), nothing in the final repair cures
   that, and the cell was removed: 4 of the 10 absorbed cells. Now one face, where the side
   becomes a piece of the layered wall itself. (Not in a flat side plane: one face there set the
   final repair off on a cylinder between two planes, 124 merges where 16 had done, and the
   largest non-orthogonality went from 78.8 to 80.7. The strips stay there.)
2. **Cells without layers that lean.** A cell that leans by more than about 58 degrees over a
   small wall face fails the boundary skewness by that alone (the check divides the centre's
   sideways offset by 0.4 of its height over the face, or the face's own extent). The column
   builder judged a single cell only by volume and pyramids. Now it computes that skewness
   (`oneCellSkew`), and a cell over 3.2 is joined with a neighbouring face into one cell if the
   joined cell passes: 62 cells on the propeller.
3. **Faces under which nothing fits** are joined with a neighbour the same way (tried: each
   neighbour alone, the best two, three, all; a single cell before a layered column): 4 of 6.
4. **The last two**: small triangles whose three feet lie nearly in line along a sharp edge
   without a fan, the wall image turned over. No cell stands on such an image, alone or joined
   (the joined cell fails to see its centre from that sliver by a hair; accepting it anyway was
   tried: the final repair removed the joined cell, a larger lump). Their feet now go to one
   point, so the cell ends in a point on the wall and has no wall face. Only where the image is
   clearly turned over (cosine to its face under -0.2) or a sliver (under 0.06 of the face's
   area): on the rim of a thin disc the images stand on end under their faces (cosine -0.01 to
   -0.07, area a fifth to a third), carry valid cells, and keep their feet.

Propeller, all four together (quality unchanged: max skewness 3.49, max non-orthogonality 79.95):

| | first upload | after the first round | now |
|---|---|---|---|
| lump faces (a wall point off the surface) | 260, 11.1 cm2 | 157, 5.7 cm2 | 0 |
| chamfer faces | 100, 52.6 cm2 | 8, 1.7 cm2 | 3, 0.8 cm2 |
| faces without a column | 6 | 6 | 0 |
| cells absorbed by the final repair | 10 | 8 | 1 (0.7 mm) |

The three faces left are single flat faces that span the geometry's own notches at the blade
roots (grooves 2 to 5 mm wide where the blade and hub surfaces cross): the mesh does not follow a
crevice narrower than a cell, and nothing stands out into the flow there.

**Not together with the fans in blocks.** With `knifeEdgeFansOblique` on as well, the thick-stack
propeller failed its mesh check (one face of skewness 4.1) and the tilted box went from 747 to 915
faces over 70 degrees: the joining took cells beside the blocks. Until the two are brought
together, `joinFailedColumns` is inactive when the block fans are on, and those meshes are as
they were. (Found after the commit that introduced the joining had been pushed: the fan cases
were run in the same command as the push. Run them BEFORE.)

## Ideas not needed in the end (kept for a case that still shows lumps)

What the other mesh generators do (literature search of 2026-11-25): none leaves the wall at the
layers' outer edge. They shrink the layers towards the place (Fluent: compression, limited by a
ratio between neighbouring columns; STAR-CCM+: shrink, then drop layers, then retract to none;
snappyHexMesh: no layers where the thickness falls under a minimum), and the core mesh always
meets the true wall. For this mesher that means one of:

1. **Collapse onto the wall, in the column builder.** The points of a face that gets no column
   move to their feet, so the face lies on the wall and the columns round it end in wedges at
   those points; the faces touching them are judged again, and what fails collapses too. Needs:
   level points that coincide for a collapsed hair, the modes decided in a loop, and a face that
   lies across a thin edge divided along the edge after the collapse.
2. **Retreat with a ramp.** Collect the failed places in a first pass, set the layer thickness to
   zero there with a ramp over a few stacks (`limitedThickness` already carries the gap limit and
   the knife-edge thinning), and cut again. Costs a second pass; and on a part thinner than the
   cells the plain cut is blunt as well (see the thinning trial above).
3. The absorbed cells need the same: either predicted in the column builder (judge the single
   cell with checkMesh's boundary skewness and treat a failing one as a face without column), or
   the final repair moves the points of the lump it leaves onto the surface.

Whichever is done: run the regression, the edge-case suite (all six paths, row by row against the
main line) and the layered regression cases before it is merged.
