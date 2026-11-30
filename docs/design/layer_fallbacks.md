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

## NASA Rotor 37 (2026-11-27): seams, and what the case's settings decide

The user saw the wall standing off the blades in pictures of the validation mesh (1.17 million
cells, 5 layers, first cell 0.05 mm, stack 0.45 mm, cells 1 mm on the blades, 0.5 mm on the tip
and 0.25 mm along the blade edges). `joinFailedColumns` had halved it against the mesh of
2026-11-22 (wall points off the surface on 2.5 % of the blades' area in 1106 spots, then 1.2 % in
710), but it had not gone as on the propeller. Measured place by place
(`wall_standoff.py <case> blade --tol 1e-4`, the off-surface faces sorted by where they lie and
by what the builder and the final repair report next to them):

| Place | Share of the off-surface area | What it is |
|---|---|---|
| blade root | 63 % | the corner between blade and hub cut off, the wall up to 0.6 mm (1.4 stacks) off |
| tip rim | 21 % | the side layers roll over the rim onto the tip, which has no layers; 1100 cells removed by the final repair |
| leading and trailing edge | 7 % | 56 single cells without layers, leaning over a small wall face, removed by the final repair |
| where the blade meets the periodic planes, a few large faces | 9 % | not looked into |

**The root is a seam.** Blade and hub are separate surfaces in the STL: the blade's bottom rim
is open and lies on the hub (within 0.09 mm), the hub has a hole under the blade with other rim
points; the two share 2 to 4 edges. The concave edges are collected from pairs of triangles
that share an edge, so this corner was never seen (the log said 12 edges, 10 faces divided).
Now an open edge of a layered wall with another layered wall within
`boundaryLayers/concaveSeamReach` (0.3) of the layer thickness (or of the cell there, if
smaller) of its middle, the walls turned towards each other by `concaveEdgeAngle` or more, is
a concave edge like the others (cutDistanceField.H). Where two rims run along each other the
shorter edges are taken first and an edge along one already there is left out. Rotor 37: 47
seam edges, 304 faces divided, the root's off-surface area 116 -> 18 mm2. What is left of it
lies at the seam's ends: within 2.5 stacks and a cell of the leading and trailing edge the
corner is not followed (see above: the hairs of the two treatments cross), and where the blade
passes through the periodic planes.

**The tip and the thin edges are the case's settings**, and the log already said so:

- *Layers on the tip.* With them the rim's 1100 removed cells are gone. Both walls of the gap
  then have layers, each takes a third of it and two grid cells go between: 0.0625 mm cells
  in the gap, 2.87 instead of 1.17 million cells. With `maxGapFraction 0.14` the grid cells
  stay 0.125 mm (1.30 million); the layers in the narrowest part of the gap are then 0.05 mm
  thick each.
- *Thinning towards sharp edges* (`knifeEdgeThickness 0.5`). The leading edge is 1.4 cells
  wide and the trailing edge 0.8; layers 1.8 cells thick have to fan out round them, their
  cells lean, and the ones that lean most become single cells that the final repair removes (a
  lump one stack tall in the flow just outside the edge). Thinned to half a cell at the edge:
  removed cells away from the tip 55 -> 9, and nothing off the surface along the edges.
- *Fans in blocks* (`knifeEdgeFansOblique`) on this mesh: 18 000 wedge columns are made, the
  mesh then fails its quality check and goes into remeshing passes with face-tet failures. Not
  usable here.

| Rotor 37, 4 mm mesh | wall points off the surface | spots | removed cells | cells |
|---|---|---|---|---|
| as validated on 2026-11-27 | 1.22 % of the blades' area | 710 | 1190 | 1.165 million |
| seams followed | 0.56 % | 606 | 1191 | 1.166 |
| and layers on the tip (a third of the gap each) | 0.31 % | 112 | 145 | 2.875 |
| and 0.14 of the gap each | 0.29 % | 76 | 55 | 1.301 |
| and thinning towards sharp edges | 0.21 % | 40 | 9 | 1.297 |

All five pass checkMesh (largest non-orthogonality 80.0, skewness 3.5). The validation case
has these settings as the variants `layers_edges` and `layers_edges_choke`
(tests/validation/cases/rotor37.py); the mesh validated so far is kept as it was.

Not done: whether thinning should be on by default (it changes every layered mesh with a sharp
convex edge; the propeller trial above found no gain there); the seam's ends; the periodic
planes; seams whose walls turn away from each other (a convex seam would be a knife edge).

## Stacks several cells thick (2026-11-30): a wing in a sphere

The case: a NACA 0012 wing (chord 1 m, span 1.2 m, square tips, knife trailing edge) in a sphere,
20 layers from 0.1 mm at ratio 1.25 (a stack of 34 mm) on walls asked at 10 mm cells, the nose
refined to 2 mm. The cut along the layers' outer edge runs through cells of 2 to 16 mm, so the
stack is 2 to 17 cells thick. The mesher did not finish (stopped by the user after 10 minutes;
25 minutes on 8 threads were not enough).

What happened. Round the tip's rim and at the corners where it meets the trailing and leading
edges every column of the stack runs into the edge. With the hairs spread over the wall, the
columns narrowed to under a quarter at the wall or leaned, and 1657 of them were made as one cell
from the layers' outer edge to the wall. Such a cell is up to 17 times taller than wide; each of
the twenty layer cells of every column beside it meets it with its centre far above or below, at
83 to 88 degrees: 16 600 faces over 80 degrees before the repair. The final repair mends them one
merge per neighbourhood per round (350 items a round, 11 s a round). At the corners 22 faces of
the layers' outer edge got no column at all and stood as wall 34 mm off the wing.

What was changed, each measured on that case before the final repair:

| | columns made as one cell | faces over 80 degrees | faces without a column | finished |
|---|---|---|---|---|
| before | 1657 | 16 597 | 22 | no (over 25 min) |
| columns of thick stacks keep their layers (`tallLayerColumn 3`) | 288 | 188 | 20 | 36 s, one face of skewness 4.6 left: fails |
| and the layers thin towards sharp edges where they are over two cells thick (`knifeEdgeThinFrom 2`) | 714 | 45 | 3 | 19 s, passes |

(With the thinning more columns are single cells, 0.55 % of the layered area against 1.9 %: they
are the short ones at the thinned edges, not the tall ones that carry the steep faces.)

- `tallLayerColumn`: a column of a stack at least three grid cells thick is not tested for
  narrowing at the wall (it narrows gently whatever it stands on, like the wedge of a fan), is
  layered when it stands on a sliver of a grid face, and where its first layer cells are not valid
  the first of them are one cell with the layers above kept. Columns of ordinary stacks are judged
  as before. Not kept: the same for every column that narrows gently (it improved the cylinder,
  78.8 to 64.8 degrees, and halved the single columns on the layered Rotor 37, but pinched layer
  cells were among what stopped the Rotor 37 flow run; it needs that run to be tried again), and
  a larger lean for tall columns (same reason).
- `knifeEdgeThinFrom`: the answer to "should thinning be on by default" above. Thin stacks, where
  the propeller trial found no gain, are left alone; where the layers at a sharp edge are more
  than two cells thick they thin to one cell at the edge, as `knifeEdgeThickness 1` does. A hair
  is bent only at an edge the layers thin towards. Thinning only the edges that get no fan was
  worse at the corners (6 faces without a column, 751 steep faces) than thinning all.
- Not together with the fans in blocks (`knifeEdgeFansOblique`): tried, the turned box gained (wall
  area +2.7 % to +0.7 % of the true area, faces over 70 degrees 618 to 556) but the lens with a
  curved rim lost (45 to 118) and the thick-stack propeller too (1629 to 1660, largest 80.7 to
  82.7 degrees). With that switch the stack keeps its thickness as before.

The finished mesh: 768 736 cells in 19 s, layers on 98.0 to 99.7 % of each wall, largest
non-orthogonality 81.1. Near the tips and the trailing edge (within about twice the stack) the
layers, the first cell included, are thinner than asked.

Not done: the wall cell size is not kept out to the layers' outer edge (walls asked at 10 mm
gave columns 16 mm wide under the 34 mm stack: the refinement round a layered wall should reach
as far as its layers); the repair still makes one change per neighbourhood per round.
