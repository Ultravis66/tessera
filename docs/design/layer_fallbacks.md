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

## Lumps, third round (2026-12-06): columns absorbed by the final repair, and the retreat

Seen by eye on a propeller with a stack of 4.8 mm (8 layers from 0.2 mm at ratio 1.3) on 3.1 mm
cells, no edge refinement, none of the settings above: eight lumps of wall as high as the layers.
241 wall points lay off the surface, up to 4.87 mm. Seven of the eight were single-cell columns
that the final repair had "absorbed into the wall" (a wall face without area, or skewed 6 to 11
against a limit of 4); the eighth was the one face that "got no column". On Rotor 37 with a tip
that has no layers the same thing happens about 1 100 times along the tip rim, where the blade
layers roll over the edge onto the tip (tip area 16 % too large), at the published sizes as well
as at coarser ones, and in the mesh of November too: it is not new, the meshes that looked right
used the settings of the sections above (layers on the tip, `maxGapFraction 0.14`,
`knifeEdgeThickness 0.5`) or a stack thinner than the cells.

What was changed (all on by default, no setting needed):

- The final repair counts a whole layer column as a large cell (`cutCellRepair.H`, where a cell
  becomes a candidate for being absorbed): a column whose depth reaches the pit limit is absorbed
  only when no other change mends it. Propeller: 7 absorbed columns to 3.
- The "feet put in one point" rule is repeated (`cutLayerColumns.H`). Putting the feet of a face
  in one point leaves the faces beside it with their feet in a line, a wall face without area
  that the first pass did not see. Later rounds take those (area under a thousandth of the cap
  face, feet in three or more distinct points). Propeller: 3 to 2.
- The retreat, `boundaryLayers/retreatFromFailedColumns` (default 1 round then, 2 since the fourth round below, 0 off). Both kinds of
  place (a column absorbed by the final repair, a cap face that got no column) are noted with
  their height, if that is at least a quarter of the cells round them. If there are any, the mesh
  is made once more with the layers a tenth as thick at those places, growing back by
  `knifeEdgeSlope` times the distance beyond one layer height (`surfaceData::retreatLimit`,
  applied in `limitedThickness`, so the cut, the feet and the columns all see it). A lump as high
  as the layers becomes a dent a tenth as deep. Propeller: 2 to 0, wall points more than 1 mm off
  142 to 1 (largest 4.87 to 1.35 mm), 60 to 98 s. Rotor 37 at the published sizes with its
  settings unchanged: points more than 0.1 mm off 5 405 to 276, tip area +15.8 to +0.36 %, cells
  absorbed 1 072 to 117, 67 to 215 s (one extra pass, and one more for quality). With layers on
  the tip as well: 127 points.

Not mended by this: with `knifeEdgeThickness 0.5` on that propeller the second pass still absorbs
8 cells, one of them a whole column (one round is the default; more rounds are allowed, up to 3).
Near a place the layers retreat from, the first cell is thinner than asked.

What the retreat costs, seen on the same meshes. Where the place is a knife edge thinner than the
cells, the layers were what made the edge thick enough for the cut; thinned to a tenth, the edge
is cut back as it is without layers (propeller: one trailing edge 3 mm short over one cell, at
0.781 -0.049 0.071, where the 4.9 mm lump stood). And the cells there are a tenth the size: at
Rotor 37's tip rim one tetrahedron 0.02 mm across was left with three faces on one neighbour and
one on another, singular for a least-squares gradient; the final repair now merges such a cell
(`cutCellFinalRepair.H`, "cells with one or two neighbours and no wall face"). A milder retreat
(a quarter instead of a tenth) was not tried; it is the first thing to try if the cut-back edge
or the small cells are a problem.

The holes seen on the same day through the blades of a coarse Rotor 37 (2 mm cells on blades 0.7
to 1.5 mm thick) are not a layer fallback: see `cutCell/thinPartCells`. The refinement of thin
parts measured only patches of type wall, and an STL has no types, so nothing was refined.

## Lumps, fourth round (2026-12-06, later): what the retreat left

Seen by eye on the meshes of the third round: one lump at a propeller blade tip, lumps along one
blade's tip rim on Rotor 37, and two "inverted-looking" pockets where blade 2 passes through
periodic plane 2. Each had its own cause, and none was cured by more of the same retreat.

- **Layers that end at a sharp rim** (`cutDistanceField.H`, the block after the knife edges;
  `surfaceData::rimLimit`). Where a layered wall ends at a sharp convex edge (the knife-edge
  angle) with a wall without layers, the layers rolled over the rim onto the bare wall, and the
  grid cells beside the roll (9 to 28 inner faces each, one of them invalid) were absorbed. The
  retreat took those places one by one and never finished: 648 places noted on Rotor 37 at the
  published sizes. Now the layers thin towards such an edge from the first pass, to a tenth at
  the edge, growing by `knifeEdgeSlope` times the distance. The edges are found on the surface:
  an edge of a layered triangle with no layered triangle on its other side, a triangle of a
  patch without layers within 0.3 of the layer thickness of its midpoint, the two normals at the
  knife-edge angle or more, and convex. First pass: whole columns absorbed 484 to 38, places
  noted 648 to 12, tallest lump along the rim 0.17 to 0.075 mm (0.045 mm is the thinned stack
  itself).
- **A retreat at a knife edge keeps half a cell** (`rtKeep`, set where the retreat places are
  read). The propeller's last lump: the retreat thinned the layers to 0.48 mm at a knife-sharp
  blade tip in 3.1 mm cells, the cut then could not take the layers' outer edge round the knife,
  clipped the tip and left a lump of 1.35 mm. With half a cell kept there the lump is gone and
  no place is left after the first round; the largest offset is 0.21 mm, where two sliver
  cells of under a millimetre were absorbed.
- **Two rounds by default.** On Rotor 37 at the published sizes one place on a blade's trailing
  edge is thinned in the first round, and a new one appears 1.35 mm along the same edge, where
  the layers come back to full thickness (a face of the layers' outer edge 0.08 mm across with
  its normal along the edge, a step in that edge). The second round takes it and nothing
  follows; a third round changed nothing. A round is made only while a place is left, so the
  other meshes cost the same as with one.
- **Where the layers end at a flat boundary, thin parts need two cells** (the thin-part step of
  the octree creator). Blade 2 is 0.72 mm thick in 1 mm cells where it meets the periodic plane:
  1.62 cells with its layers, over the limit of 1.5, so it was not refined. The face of the
  layers' outer edge in the cell at the plane (a quad of 0.77 mm) is not a cap face and gets no
  column, and the sides of the columns beside it stand open: two pockets, at 0.22097 -0.03883
  0.00371 and 0.22193 -0.03870 0.00375. A layered triangle within its own reach (two cells) of
  a triangle of a patch without layers now uses 2 instead of 1.5. Both pockets gone; 1.4 to
  3.2 % more cells on Rotor 37, none on the propeller.

- **A column is told by its reach** (`pitDepthOf` in `cutCellRepair.H`). The third round's rule
  that a whole column is absorbed only when nothing else mends it measured the cell's height
  along the normal of its wall faces. The cell of a fan wrapped round a knife edge (13 inner
  faces, one wall face of a tenth of a cell at one end, skewed 7) is flat along that normal and
  was absorbed in every pass, unnoted: a lump 0.45 mm high across blade 3's leading edge at
  0.20695 -0.00242 0.00167, in the mesh of the third round too. A cell whose points lie as far from its
  wall faces' points as three quarters of the layer thickness (the column limit before it is
  capped by the wall face's width) now counts with that distance as its height. A split behind
  the wall face takes the cell instead. Measured against the capped limit, slivers with a small
  wall face at the propeller's tip counted as columns too; the uncapped limit leaves them alone. Rotor 37 at the published sizes: no wall point
  more than 0.1 mm off the surface is left.

Tried and not kept:

- More retreat rounds as the cure for the rim and for the propeller tip: the failure moves along
  the edge (propeller lump 1.35 to 0.84 mm after two more passes).
- A tenth at knife edges, and the knife-edge thinning settings on the propeller
  (`knifeEdgeThinFrom 1`, `knifeEdgeThickness 0.5`): 13 and 9 lumps of up to 3 mm instead of one.
- Counting a face as a cap face by its points on a clip plane (`facePatches`): the pocket at the
  periodic plane became a dent 0.26 mm into the blade.
- The factor 2 for every layered wall: the regression propeller went from 515 000 to 860 000
  cells with no measurable gain.
- `knifeEdgeFansOblique` on Rotor 37 with layers on the tip: three quality passes, largest
  non-orthogonality 87.6, 18 000 faces over 70 degrees, more places off the surface.

Left: with layers on the tip, five single cells (0.12 to 0.2 mm) are absorbed along blade 4's
knife-sharp leading edge, where it slants through the grid near periodic plane 1 (0.22445 0.03833
0.00314 and four more); each wraps the edge beside the fan, and pair, triple and star merges,
moves and splits all leave one invalid face. And at the corners of the domain (shroud or hub,
periodic plane, inlet or outlet) of the coarse mesh seven places stand 0.45 mm off (four points
each), five open column sides in 3.5 mm cells; they were there before the third round.

## Lumps, fifth round (2026-12-06, night): the wall is measured, and layers can end at nothing

The fourth round's "no wall point more than 0.1 mm off" came from a script that measured each
wall point against the whole surface. A point in or next to a flat boundary is at no distance
from that boundary, so the script was blind exactly where the defects were: the eye found a band
of steps along the tip rim, lumps at blade tips beside a periodic side, and odd cells at the
corners of the domain. The lesson is the first item.

The rule behind all of it: **a fallback gives up layers, never the wall's position**, and the
mesher finds its own failures by their effect, not by a list of causes.

- **The wall check** (`wallCheck` in `cartesianMeshGeneratorFinalise.C`; `cutCell/wallCheck`,
  `cutCell/wallCheckRetreat`). Every point of a wall face against the walls only (the patches
  that were in the last cut's distance field), every point of a face of a flat boundary against
  that boundary. A face counts when a point is farther off than a twentieth of the face's own
  size; faces on the surface that reach onto another patch are counted apart ("bridging").
  With offset layers, a face more than 0.15 of the layer thickness off is handed to the
  retreat like a face without a column. One search per point, a second only where the nearest
  wall is another patch's: 1 s for three calls on the propeller (per face and per patch it took
  55 s a call). The scripts that go with it: `offlist2.py` (places), `offkind.py` (steps along
  the wall, open column sides across it).
- **Beyond a flat boundary the layered wall goes straight on** (`surfaceData::layerDistance`).
  The layers were measured from the wall as it is, so beyond an exactly cut plane their outer
  edge came round the wall's end ("seam") and was cut on a slope in every cell astride the
  plane. Outside the domain only, next to the seam, the distance is now taken from the wall
  continued in the plane of its last triangle. Inside the domain the same rule was tried and
  dropped: it moved the outer edge where a wall really ends.
- **Where a sharp edge ends on a flat boundary, the wall goes on as its two sides**
  (`surfaceData::seamWedgeAt`, `seamWedges`). "The plane of its last triangle" has no meaning
  at the vertex where a trailing edge runs out through a side plane: the normal there is the
  mean of the two walls of the edge, weighted by the corner angles of their triangles, and
  the plane square to it is a flat wall across the wake. The rule above, new in this round,
  put the layers' outer edge beyond the plane on that wall: `swept_wing_fans_in_blocks` got
  cap faces 10 to 18 mm from the wall in the cells astride the plane, three without a column,
  the wall 20 mm off after the first pass and 6 mm off in the final mesh, where the released
  build has 1.5 mm. The regression passed (the goldens hold volume and areas); the boundary
  audit against the released build found it. Past such a vertex the two walls of the edge now
  continue each in its own plane, on its own side of the edge's line, and the edge along that
  line; the distance is that to the nearer half plane, or to the line. The same in the wall's
  own distance (`rawSignedF`, where the old plane was harmless as long as the vertex normal
  lay between the walls, and a spurious sheet of wall when the weights put it elsewhere) and
  in the push of grid points off the surface. For the layers the value goes on from the
  plane: where the nearest wall point seen from the plane lies inside the domain (the edge
  leans over the flow) by the continued walls, otherwise unchanged along the plane's normal,
  as for a smooth wall that leans away. The wing: one pass, no face off the wall, no retreat.
  Rotor 37 has 12 such edge ends and its meshes are unchanged by it.
- **A face of the outer edge is told by the walls** (`facePatches`, the test by points). The
  nearest surface point of a point in a periodic plane is in that plane, at no distance, so a
  face across a blade's tip edge where the blade runs out through the side was never taken
  for the outer edge. The search now skips flat boundaries that are cut exactly.
- **A hair in two planes stays on their line** (`flatOf2`, `intoPlanes` in
  `cutLayerColumns.H`). At the corner of an inlet and a periodic side over a hub the hair was
  kept in the nearer plane only; its foot lay 10 to 20 micrometres inside the domain, the
  column's side left the other plane and became wall, as high as the layers, at every such
  corner. The seven corner places of the coarse mesh (0.45 mm) are gone.
- **Layers end at nothing before a rim without layers** (`rimLimit`, `thinnedOut`,
  `boundaryLayers/rimClearCells`). With the fourth round's taper to a tenth (45 micrometres on
  Rotor 37) the layers' turn over the rim is far smaller than a cell. Faces reaching from the
  outer edge beside the blade onto the tip were taken for tip wall; the junction point of
  outer edge and tip sat on a lip 45 micrometres beyond the blade; points of the outer edge
  that shared such a face were taken to be on the tip and became their own feet, so the wall
  faces of their columns stood 45 micrometres off and the sides of the last columns stood
  open. Coarse mesh: 3 372 steps, 6 769 open column sides, 12 830 faces off in all, against
  103 on the mesh with layers on the tip. A tenth is not an end the grid can follow; nothing
  is. Four pieces:
  1. the thickness is `knifeEdgeSlope` times the distance beyond `rimClearCells` cells from
     the rim, and nothing within;
  2. where it is under a thousandth of the patch's thickness the wall is cut like a wall
     without layers (`layerDistance` answers "no layered wall", the level set is the raw
     distance);
  3. a boundary face with some points on the outer edge and the rest on a wall (within a
     thousandth of the thickness) is a face of the outer edge, and such a point is its own
     foot: the column is a wedge that closes on the wall. A point that only shares a face of a
     wall without layers and stands off it keeps its hair to the layered wall;
  4. no patch-junction point on a cut line that starts or ends on a thinned-out wall
     (`regionAt` answers -1), so the rim is cut straight across.
  Without piece 4 the first attempt was worse than the taper (17 521 faces off, 60 places):
  the junction of blade side and tip was recovered as a sharp edge, 266 cells wrapped round it
  had a small wall face seen from behind and were absorbed whole, and 2 725 junction points
  left on the straight cut line divided the faces in which the layers end. With all four:
  12 830 to 293 faces off (coarse), 13 015 to 274 (published sizes); cut repair 379 merges and
  21 absorbed cells to 1 and none; faces without a column 416 to 9. The price: the rim is a
  bevel of up to a cell (bridging faces 913 to 2 892), and a strip of about two cells beside
  it has no layers.
- **Where thinning cannot help, refine** (`nextLayerRetreat`, `layerRefineSpots`,
  `boundaryLayers/retreatRefinement`). A place at a sharp convex edge whose lump is no more
  than 0.6 of the cell there already has the layers at half a cell; thinning gives the same
  mesh. Its cells are refined one level within three cells, through the same refinement
  spheres the quality loop uses, in the same round. Rotor 37 with layers on the tip: the
  leading-edge places of the fourth round's "left" list (single cells wrapped round the edge,
  0.125 mm) come out at 0.063 mm. A place that fails again after thinning is refined only
  while a round is left after that one.

Tried and not kept:

- The repair's wall-distance veto (`cutCell/maxWallRepairDistance`) as a default: at 0.1 mm
  it removes the absorbed cells on the mesh with layers on the tip, and the coarse mesh fails
  its check (cells that are invalid and may not be absorbed stay invalid). A veto has no
  answer of its own; the retreat and the refinement are that answer.
- Refining every place that fails again, in any round: a trailing edge 0.27 mm thick in 1 mm
  cells, refined in the last round, came out 0.43 mm off where the lump had been 0.27 mm (new
  faces without a column in the finer cells, and no round left to thin them); with three
  rounds, 0.45 mm at another place on the same edge. Such a part is thinner than its cells
  along its whole length and needs them in the settings: with blade 3 and 4 at 0.25 mm the
  place is gone (2.37 million cells for 1.40), and so it is with one refinement sphere of
  1.5 mm at the place, there from the first pass (no more cells: 1 397 221 for 1 397 408);
  in both meshes another place is then the largest, 0.157 mm on blade 4.
- Preferring a merge or a move slightly above the targets to an absorb that moves the wall:
  of the five cells absorbed on a leading edge only one has a valid alternative at all.
- A rim floor below a tenth without the wedge end; junction points at a bare rim (above).

Left:

- *(Ended in the sixth round, below. What follows is kept as it was written; two things in
  it were wrong. The place was not a matter of cell size: the feet of the hairs kept in the
  plane were not on the blade, and "finer cells there end it" held only because finer cells
  moved the feet. And of the three ways out named at the end, the second was built.)*
  Rotor 37, one place on every mesh (two on the coarse one), at 0.18485 0.03259 0.03733:
  0.27 mm off the wall (0.40 and 0.35 mm coarse). Blade 3 runs out through periodic side 1
  there at 18 degrees, a millimetre above the hub, 0.27 mm thick, in cells of 1 mm, with no
  edge refinement (the edge file covers the blade in the middle of the passage only). The
  place lies in the periodic plane: the sliver of flow between blade and plane has no column,
  and the side of the column next to it is wall. A point of the outer edge in a flat boundary
  keeps its hair in that plane, so at 18 degrees the hair is 3.3 times the thickness long and
  leans 72 degrees; the column is made as one cell, and where the retreat has thinned the
  layers beside it (at `knifeEdgeSlope`, steeper than the plane rises) the outer edge runs
  down towards the seam, the hairs of its two points in the plane meet there, and the cell
  is pinched. Each round moves the place a cell along. Finer cells there end it (above). What
  would end it at any size: columns square to the wall and cut by the plane like every other
  cell (layers built before the planes clip), or one wedge cell between the last such column
  and the plane; or, short of that, layers that keep under the plane where a wall leans over
  it by more than 45 degrees (thin to nothing towards the seam, as at a rim), at the price of
  a strip without layers along such a junction. The last was thought through and not built:
  where the bare strip meets the layers of a second wall in a corner (the hub), the level set
  goes by the nearest wall alone, and feet, faces and hairs all take a layered patch to be
  layered everywhere.
- The propeller: five places 0.15 to 0.21 mm off in 3.1 mm cells, sliver cells with a face at
  81.5 degrees removed by the final repair; under 0.15 of the layer thickness, so not handed
  to the retreat.
- A rim between a layered wall and one without layers is bevelled, not sharp. A sharp one
  needs the cells wrapped round the edge split in two along it, as `cutEdgeCells.H` does in a
  mesh without layers; the wedge end of the layers would then meet a sharp edge.
- The same step would make the last fallback exact everywhere: a place where the layers
  cannot be kept would become, locally, the mesh without layers. Today a retreat place keeps
  a tenth of the thickness (half a cell at a sharp edge), and a lump of that height can stay.

## Lumps, sixth round (2026-12-07): a wall that leaves through a flat boundary at a shallow angle

From here on, "release 2.0.0" means the build installed on 2026-12-06: 2.0.0 plus the sliver
merge of `boundaryLayers/minOuterCellFraction` (commit 1d165ac, part of 2.1.0).

The fifth round left one place on every Rotor 37 mesh, where blade 3 runs out through periodic
side 1 at 18.9 degrees, and put it down to cell size. It was two other things, and neither has
to do with how thick the blade is.

**The feet were not on the wall.** A hair kept in a flat boundary has its foot on the line where
the layered wall meets that boundary (the seam). The foot was found by going to and fro between
the wall and the plane, twelve turns, and then put into the plane. Each turn closes in by the
square of the cosine of the angle between wall and plane: at 90 degrees the first step is there,
at 45 degrees twelve turns leave a four-thousandth of the way, at 18 degrees a third. Rotor 37
at the published sizes: 247 feet in the plane but off the blade, the farthest by 0.14 mm (0.3 of
the layers). Every column at such a hair has a wall face with that corner off the wall; the
wall check found the faces and handed the place to the retreat, and the thinned layers failed a
cell further along in every round, which looked like a part too thin for its cells. Now
(`seamOf`, `seamPoint`, `settleFlatFoot` in `cutLayerColumns.H`): the seam is taken from the
surface (the edges of the wall's triangles that lie in the plane), and a foot the turns leave
more than a thousandth of the layers off the wall goes to the nearest point of the seam; where
the wall has no edge in the plane the turns go on, with the limit of their geometric series as
the next start. The feet are measured afterwards and the log warns of any still off.

**The hair leans, at any thickness.** With its foot on the seam, a hair in the plane is
1/sin(angle) layer thicknesses long and 90 degrees minus the angle off the wall's normal: 3.2
times and 72 degrees at 18. Thinning the layers changes the size of that and not its shape. No
layers fit in the column (`maxLayerSkewAngle`, 45 degrees): it is made as one cell or gets none,
and a thin layer cell that ends on the boundary at that angle has its boundary face far to the
side of its centre (skewness about 7 for the first layers at 18 degrees; the mesh check allows
4). So, where the wall leans over the flow:

```
        plane (periodic side, no layers)
   S ------------------- C ------------- - - -     C  point of the layers' outer edge, in the plane
    \ .                  |    outer edge           F  its nearest point on the wall (hair square to the wall)
     \   .    closing    |                         S  its foot on the seam (where the hair in the plane ended)
      \     .   cell     |   ordinary column
       \       .         |   of layer cells
        \         .      |
   wall  \ - - - - - - - F
```

- **The hair stands square** (`squareHair`): where the hair in the plane would lean more than
  `maxLayerSkewAngle` (its length over the distance to the wall above 1/cos of that), it goes to
  the nearest point of the wall like every other hair, and the column is an ordinary one. Not a
  hair in two flat boundaries, on a wall, of a fan's ray, with a foot on a sharp convex edge or
  with its foot within a twentieth of its length of the plane. A point made over a sharp
  concave edge (a blade's foot on the hub) takes its foot on that edge and, as seam point, the
  corner where the seams of the two walls meet.
- **One closing cell per edge of the outer edge in the plane** with a square hair at an end
  fills the wedge S-F-C: the column's side (one face per layer, now inside the mesh), a face
  in the plane (Cu Cv Sv Su), a face on the wall (Fv Fu Su Sv) and a triangle at each square
  hair (C F S), shared with the next closing cell. Where one end's hair is kept in the plane
  (the angle rises past the limit along the seam, or a corner of the domain) the row ends in a
  cell that closes in a point.
- **Over a curved wall** the way from F to S runs over one or two more points on the wall
  (`wallPath`) and the wall face is divided there; the triangles at the hairs follow. One flat
  face from the feet to the seam stands 0.09 of the layers inside a sphere of 16 layer
  thicknesses that meets the plane at 10 degrees. Three pieces at most: a fourth lies so far
  to the side of the cell's centre that the mesh check calls it skewed.
- **Each closing cell is checked before it is built** (`closingCellFits`): a square hair needs
  one closing cell on each side; the cell must have its centre in sight of every face (the
  smallest pyramid at least a twentieth of an even share); its boundary faces must pass the
  mesh check's skewness with a margin (3.2); and each wall face must lie within a tenth of the
  hair's length of the wall. A hair that fails goes back into the plane with the foot it had,
  and the edges are gone over again, since that changes its neighbours' cells.

That makes the fallback ladder at such a junction: closing cell; hair in the plane (the mesh as
it was, with its feet on the seam); one cell without layers; a cell joined with its neighbour;
no column (the wall check sees it); the retreat; refinement. Each step gives up layers, none the
wall's position, and the steps below the first are the ones every other column has.

What the later stages do with a closing cell: nothing. The merge of small cells outside the
layers leaves cells of the layer region alone, and the final repair keeps a wall cell on a
layered patch that reaches as far from its wall faces as 0.75 of the layers. All closing cells
of the meshes below are found again in the final mesh, with positive volume.

Measured (wall points more than 0.1 mm off the walls; places are groups of such points):

| case | release 2.0.0 | checkpoint cb10c33 | now |
|---|---|---|---|
| Rotor 37 coarse | 21 places | 2 places, 0.40 mm | none; 120 hairs square, 122 closing cells |
| Rotor 37 published sizes | 4 | 1, 0.27 mm | none; 151, 153 |
| Rotor 37 published, layers on the tip | 8 | 1 | none; 150, 152 |
| the same with a refinement sphere at the place | | 1, 0.16 mm | none; 167, 170 (2 hairs sent back) |
| flat wall through an inlet at 20 degrees | 4 places, 0.35 mm | | none; 23, 24 (1 back) |
| the same at 5 / 10 / 30 / 40 / 44 degrees | 15 / 13 / 3 / 3 / 3 places | | none in each |
| the same at 46 / 60 degrees (hairs stay in the plane) | 2 / 3 places | | none |
| 20 degrees, cells 0.25 mm / one layer | 4 / 4 places | | none; 69, 70 / 34, 35 |
| 20 degrees, twelve layers 3 mm thick | fails the mesh check (97 degrees), 53 places, 3 mm | | passes (89 degrees after the quality loop), none |
| twisted wall, 14 to 51 degrees, two planes | 6 places, 0.31 mm | | none; 32, 34 (2 back) |
| sphere through an inlet at 20 / 10 degrees | none / 7 places, 0.49 mm | | none; 34, 34 / 30, 30 |
| wheel cut by a floor at 20 / 35 degrees | none / none | | none; 25, 27 in each |

Closing cells on Rotor 37: non-orthogonality 32 to 34 degrees in the median, 67 to 79 at most
(the mesh's own ceiling is 80), inner skewness 2.6 at most, boundary skewness 2.5 at most. The
coarse mesh needs the same retreat rounds as before for its other places (a trailing edge at
mid-span, the tip, the corner on the side where the blade leans away); the junction itself no
longer fails. Area error of the two blades that leave through the sides, coarse: -0.45 to
-0.38 % and -0.17 to -0.13 %. Regression (30 cases) identical on OpenFOAM 13 and 14; three
new cases (`shallow_junction_flat_wall`, `_twisted_wall`, `_sphere`). The scripts: `jq.py`
(finds each closing cell again in the final mesh and measures it), `mkjunction.py` and
`mkbodies.py` (the test geometries); not in the repository.

Thought through and not built:

- **A fan of wedge cells round the seam instead of one closing cell** (the layers turned
  through the wedge, each layer a thin cell from the column's side to the seam). It keeps the
  layers' resolution up to the plane, where the closing cell is one cell on a strip of wall
  thickness / tan(angle) wide. The cells are wedges of 2 to 5 degrees with a knife edge on the
  seam; every one would have to pass the checks the closing cell passes once, and their faces
  on the plane are as skewed as the layer cells that failed there. One cell that is valid
  first.
- **A one-cell column that takes its wedge itself** (one cell from the outer edge to wall and
  seam, where the column beside the closing cell has no layers anyway): saves a face between
  two cells without layers, the worst of which is at 79 degrees. Postponed; it needs the
  one-cell check to know about the wedge.
- **The end of a row merged into the column beside it** (the cell that closes in a point is a
  flat tetrahedron on the plane, faces at 60 to 76 degrees): the merged layer cells are not
  star-shaped.

Left:

- **The side where the wall leans away from the flow** is as it was: hairs in the plane, the
  columns fan out round the seam, valid, with faces up to the ceiling of 80 degrees (69 of the
  70 faces over 70 degrees in the flat-wall case with fine cells are there).
- **The strip under the closing cells has one cell on it**, no layers: 2.9 layer thicknesses
  wide at 20 degrees, 5.7 at 10. A wall-resolved boundary layer is not resolved on that strip.
- **A sliver face of the outer edge between two closing cells can still get no column.** One
  on the Rotor 37 mesh with the refinement sphere (a face 0.03 mm wide, 0.065 mm off the wall
  after the retreat's three rounds); none on the other meshes.
- **A floor without layers that shares its plane with a layered flat wall** (the slip floor
  beside a no-slip plate) is not cut exactly, so a body that meets that floor at a shallow
  angle has no hairs kept in it and gets no closing cells: a wheel cut by such a floor at 20
  degrees has the wall up to 0.5 mm off in 22 places (0.8 mm in 32 places in 2.0.0). One
  thing was mended there: only the layers of the wall in the floor's plane roll onto the
  floor; the points of another wall's layers on it were taken for the end of a roll too.
- The propeller's five places (fifth round) are unchanged.

The constraint planner with cut cells (the other layer architecture; read, not changed). There
the cut is at the wall itself and the layers are extruded inward afterwards, so a foot cannot
be off the wall: the bug above cannot occur. What would carry over is the rule and two of the
tools. The wall check runs there too, but only reports: the thickness it compares with is the
offset layers' (zero otherwise), so nothing is handed on, columns are not protected in the
final repair, and there is no retreat. And at a seam with a flat boundary the layers' hairs
are turned into the plane or slid along it, which is the leaning column again, with no closing
cell. To use the ideas there: a layer thickness per patch for the wall check and for the
repair's protection of columns; "no layers here" as the answer where cells are removed today
(`generateBoundaryLayersSafely`); and the closing wedge at seams where the hair in the plane
leans past the limit. Not started.

## Corners, seventh round (2026-12-07, later): wall faces across a sharp concave edge

Found by measuring the wall's faces instead of its points. After the sixth round no wall point
of the Rotor 37 meshes is more than 0.1 mm off the surface, but 101 wall faces of the mesh at
the published sizes have their centre 0.10 to 0.38 mm inside the flow (the layers are 0.45 mm),
in 18 places, all of them at the junction of a blade with the hub: every point of the face is
on the surface, some on the blade and some on the hub, and the face runs straight across the
corner. Release 2.0.0 has 118 such faces there (and 2 600 with a point off the wall, the lumps
of the rounds before). On the propeller the same thing, 38 faces more than 0.5 mm inside the
flow (layers 4.8 mm), among them five of 1.6 mm at the 90 degree corner between shaft and
housing.

The cause: along a sharp concave edge the faces of the layers' outer edge are divided over
the edge, and the points made there stand on it (`cutLayerFans.H`). Not within
`2.5*ceThick + ceH` of a sharp convex edge (`nearKnife`: hairs moved at the root of a blade's
leading or trailing edge cost more cells than the corner was worth), nor where no crossing is
found. A column there has feet on both walls.

First built and not kept (approach A): a point E on the concave edge under every edge of a
face that joins a foot on one wall with a foot on the other, put into every face at that edge,
the wall face divided along the corner, the corner part of the column's first cell. 95 faces
divided, 10 cells refused, 24 faces still more than 0.1 mm inside the flow, mesh valid. Two things were wrong with it. The measure of
a cell's faces (each face's pyramid as a share of an even split of the volume) refuses a first
layer cell with a corner under it by its nature: the corner's faces are a twentieth of the
others. And every edge is shared: a cell that was refused took the points away from the two
cells next to it.

Kept (approach B, `boundaryLayers/cornerCells`): nothing of the columns changes, and the
corner under such a face is a cell of its own.

- An edge of the face is one across a corner if its middle is off the wall by more than
  max(0.05 of its length, 0.02 of the layers), its feet are not both on sharp convex edges
  (those faces take the points of that edge), a concave edge lies within the edge's own
  length of its middle with the middle in the corner's opening, and the nearest point of the
  corner is not within 0.05 of the length of a foot. E is the point of the concave edges that
  the edge comes nearest to. A foot that stands on a concave edge already is a point on the
  corner as well.
- The face must have exactly two points on the corner. The feet and the points E, in the
  face's order, are divided along the corner between those two (through the corner's own
  points where it bends): one piece on each wall, of the patch of the nearest wall. Over each
  edge across the corner stands an end face (foot, foot, E): an inner face between the corner
  cells under the two faces at that edge, or a boundary face where the other face keeps its
  wall face. A face is planned from its own feet alone; the one thing checked across faces is
  the edge rule further down.
- The corner cell is top (the old wall face, now inside the mesh), pieces and end faces. It is
  made if: volume positive and the centre at least 0.05 of volume/surface above every face
  (the height measure, not the share of the volume: a narrow piece is a small face of a sound
  cell); boundary skewness of pieces and ends at most 3.2; centre and edge middles of
  the pieces within max(0.3 of what the face stood off, 0.02 of the layers) of the wall; the
  top within 75 degrees of the line between the two cell centres and its skewness at most 3;
  and the face stands off the wall by at least a tenth of the layers (under that the corner
  would be a flake). Of two corner cells whose shared end face is over 75 degrees, the smaller
  is no cell of its own.
- Fallback: a corner that is no cell of its own (it failed, or it would have under four faces:
  two feet on the corner and no edge across it) becomes part of the column's cell at the
  wall, whose wall face is then the pieces and end faces. That cell is measured with and
  without the corner (no worse in shape, the new boundary faces not skewed, the pieces on the
  wall, the face towards the second layer within 75 degrees or no further than it was). Where
  it fails the wall face stays as it was.

The tests were first stricter (top within 60 degrees, the share-of-volume measure): 99 corner
cells, 22 faces left, 35 faces still more than 0.1 mm inside the flow, more than approach A,
because every refused face gives its two neighbours a boundary end face that stands off. With
75 degrees and the height measure: 115 cells, 6 left, 14 faces.

One bug on the way, worth remembering: a piece "without area" (under 1e-3 of its longest edge
squared) was left out. Where a blade leaves through a flat boundary the feet on its rim there
stand in one line with the corner's end to 1e-5 of the length; the piece between them was
dropped, three edges were then in one face only, and after the final repair had moved one of
the points the cell was open by 0.01 to 0.03 of its surface (checkMesh fails). A piece is a
face however narrow, and the measures decide; only a piece with no area at all (1e-9) fails
the plan. `opencell.py` finds such cells in a mesh (sum of the area vectors per cell, and the
edges that are not in two faces).

A second one, found by the boundary audit and not by the mesh check's verdict: an edge of the
boundary in four boundary faces. A face Z that stays across the corner, with the same point E
of the corner under two of its edges that meet in a foot f, between two faces whose corners
are made: their end faces at those edges are boundary faces (Z keeps its wall face), both
contain the edge E f, and so do the pieces beyond them. The space under Z is then a fin of
"solid" standing on the wall along that edge, with flow on both sides. Every cell is closed
and valid and the mesh check passes, but it reports the patch as "multiply connected (shared
edge)" (the audit: `boundaryComponents.mesh.nonManifoldEdges`). Rotor 37 coarse and at the
published sizes had one such edge each, at the root of one blade's leading edge. Now the
edges of all new boundary faces and of the wall faces that stay are counted before the cells
are made, and where one would be in more than two, the corner whose face stands off the wall
less is not made (one face more stays in each of those two meshes; none of the other cases
has such an edge). `nmedge.py` lists such edges in a mesh.

Measured (wall faces with the centre more than 0.1 mm inside the flow; propeller 0.5 mm):

| mesh | sixth round | now | follow the edge (own cell + part of the column's) | stay |
|---|---|---|---|---|
| Rotor 37 coarse | 83 in 24 places | 7 in 5 | 78 + 5 | 4 |
| Rotor 37 published sizes | 101 in 18 | 13 in 7 | 114 + 3 | 8 |
| the same with layers on the tip | 83 in 18 | 11 in 7 | 108 + 3 | 4 |
| the same with the refinement sphere | 81 in 18 | 10 in 7 | 106 + 3 | 4 |
| propeller, fine | 38 in 35 | 18 in 17 | 29 + 0 | 43 (and 21 flakes) |

All five pass the mesh check, no open cell, no cell with a singular least-squares gradient,
largest non-orthogonality at the ceiling as before, faces over 70 degrees +1, +19, +13, +1, +22
(of 558 to 2464), cells within 0.5 %. Regression (33 cases, OpenFOAM 13 and 14): 31 identical;
`blade_on_hub_seam` (24 corner cells, 32 to 2 faces across the junction, largest
non-orthogonality 67.2 to 73.6 degrees, every wall face on the wall of its patch where 10 were
not) and `propeller_offset_layers` (8 + 1) change. Robustness 56 of 56 good; of its shapes
`star_extrusion` gets 101 corner cells (wall faces with the centre more than 0.2 mm inside the
flow 154 to 25; 26 faces stay, at the ends of the star's concave edges) and `acute_notch` one.
The 18 shallow-junction cases of the sixth round are unchanged (no corner cells there).

Left, all at the foot of a sharp convex edge on a wall, where the hub and the blade's two
sides meet and the corner turns round the foot:

- **Three edges of the face across a corner** (feet on the hub and on both sides of the
  blade): three points on the corner, the plan needs two. The two largest on the propeller
  (1.5 and 1.7 mm). Not built: one piece between each two consecutive points on the corner,
  closed by the corner's way between them; the ways must tile (a point of the corner that lies
  on another piece's way has to be in it), which a check that every edge of the planned cell
  is in two faces would guard. The edge between the blade's two sides crosses the sharp convex
  edge, so its end face is a chord through the blade's edge, in the solid.
- **One edge across a corner** (the second crossing is at a foot that stands near the corner
  but not on it, or was refused by the tests above). Not built: that foot as the second point,
  or a fan of triangles from E, each tested on the wall.
- **The corner's end with two feet in one line with it** (three faces on Rotor 37, 0.12 to
  0.30 mm): the piece between them has no area at all. Not built: no piece, and the foot in
  between put into the end face's edge instead.
- **Neither cell valid**: the blade at the periodic plane (the narrow piece above; four faces
  on Rotor 37, 0.28 to 0.38 mm), and on the propeller pieces that do not lie on the curved hub
  within the tolerance.
- **Flakes**: a face under a tenth of the layers off the wall is left (0.41 to 0.45 mm on the
  propeller at the shaft; beside them one face 0.6 mm inside the flow and one 0.6 mm in the
  solid remain).

A complete answer for the foot of a sharp convex edge would treat the three surfaces together
(the two concave edges and the convex one that meet there); the pieces above are steps towards
it, each small, none built.

Scripts (not in the repository): `offfaces.py` (wall faces by the distance of their centre,
`--list` with each face's points by wall and its cell), `opencell.py`, `nmedge.py`, `patchcheck.py` (wall
faces whose centre lies on another wall than their patch's), `shot.py --off --offmax`.

## Corners, eighth round (2026-12-07, night): the ends of a corner, and blades through the casing

Where the seventh round stopped: 7 to 13 wall faces per Rotor 37 mesh with the centre more than
0.1 mm inside the flow, at the feet of the blades' leading and trailing edges and where the
corner of blade and hub leaves through a periodic plane. And one case the corner cells had not
seen: Rotor 37 with the blades through the casing instead of a tip gap (817 000 cells), where a
blade meets the casing at about 40 degrees on one side. Without corner cells that mesh has 268
such faces, with the seventh round's 64: along the sharp side every face stayed across the
corner.

Six changes, all in how the corner under one face is planned and which cell takes it
(`cutLayerColumns.H`). The columns do not change, and every corner is measured before it is
made, as before.

1. **The corner's point in a flat boundary.** An edge of the face whose column's side lies in
   a flat boundary (both feet in its plane) gets, for its point on the corner, the point where
   the concave edge meets that plane, and the end face over it is a face of that boundary.
   Before, it got the nearest point of the corner; a corner that crosses the plane at a slant
   has that point inside the domain, and the end face leaned in from the boundary: a wall face
   in the flow, 0.06 to 0.36 mm on Rotor 37 at the periodic planes.
2. **A piece without width is no face.** A piece whose points lie in one line (within a
   hundredth of its length) has a normal that means nothing, and the measures of the cell were
   noise. Left out alone, its edges are in one face only and the cell is open (the bug of the
   seventh round). Now one of its edges stands for it: that edge takes the piece's other
   points in every face that has it (an end face, the other piece, the pieces and the end face
   of the corner next to it). Never an edge of the face of the outer edge itself, the columns'
   faces do not change: one to a point on the corner, the longest. Where two such pieces would
   go into one edge, the later corner is not made. It happens where the feet on a blade's rim
   at a flat boundary stand in one line with the corner's end, and where the feet on a blade's
   leading or trailing edge stand in one line with that edge's foot: 3 to 8 pieces per Rotor 37
   mesh, 17 with the blades through the casing.
3. **A face with no room under it.** One point of the corner under two of its edges, a single
   foot on one side and feet in one line with that point on the other: a sliver with two feet
   on a blade's leading or trailing edge, next to the edge's foot. The face and one of its end
   faces together are the other end face, nothing is under it. Left as a wall face it kept the
   corners on its two sides apart: their end faces met along one edge, four boundary faces at
   it, and the edge rule of the seventh round refused one of the two (the tent of a face in
   front of a blade's edge). Now the corner on the side of its longer end takes it: the face is
   an inner face between its column's cell and that corner cell, its shorter end one between
   that cell and the corner cell on the other side. Only where that corner is made and both
   faces lie between their two cells' centres within 75 degrees. None to two per mesh.
4. **The closing cell of a shallow junction follows the corner too.** Where the corner of
   blade and hub leaves through a periodic plane, the last column's side lies in the plane, and
   if one of its hairs stands square to the wall (sixth round) the wedge between column and
   plane is a closing cell. Its wall face ran from the two feet to the plane straight across
   the corner, as the column's did: 0.17 mm inside the flow, next to a corner cell whose end
   face there was a wall face as well. Now the closing cell has a face on each wall from that
   hair's way to the corner, as far as the corner's point in the plane (which its face in the
   plane takes), and the corner cell's end face is the face between the two cells. Only where
   the closing cell is then no worse than it was (its centre sees its faces, its boundary faces
   not skewed, the new faces on the wall) and that end face lies within 75 degrees between the
   two centres. One per Rotor 37 mesh.
5. **Corners sharper than about 50 degrees.** An edge counted as one across a corner if the
   corner lay within the edge's own length of its middle. In a sharp corner the two feet stand
   closer to each other than to the corner, and every face along it stayed. Now the corner may
   be up to four lengths off if the straight lines from its point to the two feet lie on the
   walls (the middle of each within max(0.05 of the line, 0.02 of the layers)) and the feet
   stand on the corner's two walls, one on each side of the plane midway between them (`ceMid`
   of that concave edge). The last condition came from a small test case: two feet on one
   wall, round a trailing edge next to the blade's foot, have the corner under their chord as
   well and lines to it that lie on that wall; four such faces were planned, refused and
   counted as staying.
   Tried first for that and not kept: leaving out, in the search for the corner's nearest
   point, the concave edges that have both feet on one side. A foot that stands exactly on
   the nearest edge gives a product of zero, that edge was left out and the end of an edge
   further on taken: 18 faces with one crossing instead of two on the casing case. The test
   belongs on the pair, where it can only refuse.
6. **Two corners as one cell.** A corner that is no cell of its own and cannot be part of its
   column's cell either becomes one cell with the corner next to it, across their end face,
   where the two together pass what a corner cell must, each one's face towards its column
   included, and their end faces towards other corner cells lie within 75 degrees. In a sharp
   corner the cells are long wedges side by side; the small one under a triangle between two
   larger faces fails the 75 degrees towards them, and its column's cell with such a wedge on
   it is no cell. 3 with the blades through the casing, 1 on Rotor 37 at the published sizes.

Measured (wall faces with the centre more than 0.1 mm inside the flow; propeller 0.5 mm):

| mesh | cells | no corner cells | seventh round | now | follow the edge (own cell + part of the column's) | stay |
|---|---|---|---|---|---|---|
| Rotor 37 coarse | 1 028 378 | 83 | 7 | 0 | 81 + 5 | 0 |
| Rotor 37 published sizes | 1 277 604 | 101 | 13 | 0 | 119 + 5 | 0 |
| the same with layers on the tip | 1 399 628 | 83 | 11 | 4 in 1 place | 109 + 5 | 1 |
| the same with the refinement sphere | 1 403 455 | 81 | 10 | 4 in 1 place | 107 + 5 | 1 |
| Rotor 37, blades through the casing | 816 903 | 268 | 64 | 26 in 6 places | 380 + 8 | 24 |
| propeller, fine | 1 780 885 | 38 | 18 | 18 in 17 places | 29 + 0 | 43 (and 21 flakes) |

Faces with the centre more than 0.1 mm inside the solid (a chord or a cut corner): 2 to 4 per
Rotor 37 mesh in the seventh round, none now; the casing case 28 (35 without corner cells);
the propeller 3 as before.

All six pass the mesh check with the largest non-orthogonality under 80 degrees (the casing
case had 80.6 without corner cells), no open cell, no boundary edge in other than two boundary
faces, no cell with a singular least-squares gradient and no hole through a blade; faces over
70 degrees, in the table's order, 0, +1, 0, +16 and 0 against the seventh round and +11 on the
casing case against no corner cells (of 558 to 2464). Boundary audit against the
seventh round, largest distance of a mesh face from any patch: hub 0.29 to 0.05 mm at the
published sizes (0.26 to 0.09 coarse, 0.18 to 0.11 with layers on the tip), blade_1 0.16 to
0.11, blade_2 0.22 to 0.06, blade_4 0.13 to 0.03; the propeller is unchanged. The area of the
hub and of the two cut blades went down by 0.01 to 0.09 % and that of the periodic patches up
by 0.003 to 0.010 %; by place (`patcharea.py`) the whole difference lies at the four spots
where a blade crosses a periodic plane at the hub, about 2 mm2 of wall faces that stood in the
periodic planes.

Regression (OpenFOAM 13 and 14): all 33 cases identical to the goldens of the seventh round.
The two cases with corner cells (`blade_on_hub_seam`, `propeller_offset_layers`) use none of
the six changes, and `rotor37_coarse` of the suite makes no corner cells at all. So two new
cases, small enough for the suite (2.7 s each):

- `blade_through_side_plane`: a blade with a round trailing edge on a floor, through two
  side planes at 20 degrees, 49 429 cells. Changes 1 to 3 and the closing cells: 6 corner
  cells, none stays, 2 pieces without width, 1 face with no room, 15 closing cells. No wall
  face more than 0.1 mm off; release 2.0.0 has 13 (8 at the point where blade, floor and
  plane meet, up to 0.48 mm, with a wall point 0.55 mm off) and 3 in the solid. Audit against
  the release: area error of the blade -0.97 to -0.10 %, of one side plane -0.92 to +0.006 %.
- `blade_leaning_sharp_corner`: a blade leaning over its floor at 40 degrees (140 on the
  other side), made as a separate body with a seam of 0.02 mm, 41 055 cells. Changes 2, 5 and
  6: 63 faces follow (62 + 1), 5 stay (2 not two points on the corner, 3 not valid), 3 corners
  share a cell, 2 pieces without width. 2 wall faces over 0.1 mm (0.135 and 0.149 mm, one at
  each end of the blade); release 2.0.0 has 71 (63 across the junction, up to 0.47 mm). Area
  error of the blade -3.66 to -0.20 %.

Both have no open cell, no boundary edge in other than two faces and no singular cell. Change
4 is in no suite case: the closing cell next to a corner appears on the six large meshes only.
Settings test: 51 work, 27 no effect here, 19 have effect, 2 not covered. Robustness: 56 of 56
good, with the suite's notch surface as it was then; that surface was folded, and on the mended
one the count is 54 of 56 (ninth round).

An observation on the way, not a result: the sphere case ends with 0.4 % more cells than in
the seventh round (1 403 455 against 1 397 573), although its mesh differs by two cells before
the final repair of the first pass (the same 113 bad faces between the same cells). The repair
then removed two more small wall cells on the leading edge of the blade that runs along a
periodic plane, at mid-span and far from any corner; the retreat took those places in, and the
later passes differ. The wall check at the end is the same (24 faces, the farthest point
0.065 mm). The mesher is deterministic: the same build gives the same mesh with 5 and with 10
threads, by checksum, on three of these cases. My reading, not verified: the repair's choice
between mends that are about equally good depends on the order of the cells, and two cells
more shift it. Worth knowing before a change is judged by a cell count.

Left:

- **Rotor 37 with layers on the tip, one place** (4 faces of 0.11 to 0.15 mm at the foot of
  one blade's leading edge on the hub): one face stays because neither cell is valid, and the
  end faces of its neighbours towards it stand off.
- **Blades through the casing, 6 places.** The largest (15 faces in the flow and 21 in the
  solid, up to 0.26 mm) is where a blade meets the casing and a periodic plane together; a
  wall point stands 0.29 mm off there, with and without corner cells: a place where the
  layers failed, of the kind of the earlier rounds, not a face across a corner. One more such
  place at the hub (a point 0.16 mm off, 1 + 3 faces). The four others are corners at the
  casing with 2 or 3 faces each, 0.14 to 0.27 mm: faces that stay (the edge rule, or pieces
  that do not lie on the wall within the tolerance) and the end faces towards them.
- **The propeller**, unchanged: 18 faces more than 0.5 mm inside the flow (up to 1.7 mm), all
  at the eight ends of the blade roots, where the blade's blunt trailing edge fans out on the
  hub and the features are the size of a 3 mm cell. 33 faces have not two points on the
  corner (some with a third crossing, between two feet on the blade), 10 are not valid, 21
  are flakes. Finer cells at the roots do not mend them (tried in the ninth round: 23 faces
  in 16 places, up to 1.2 mm, with cells of 1.6 mm there).

Limits found with the test shapes, all of them in release 2.0.0 as well and none addressed:

- **A sharp wedge under cells much coarser than the layers** (40 degrees, 2 mm cells, layers
  of 0.62 mm): the corner is closed by faces that bridge it 4.4 mm out, beyond the reach
  within which a foot counts as near a concave edge (`ceCell`, 2.2 times the layers plus 1.5
  cells). 147 faces in the release, 118 now.
- **A layered wall that meets a patch without layers that is not one plane** (the four sides
  of a box as one patch): a ramp of wall faces as high as the layers along the junction
  (0.31 mm, 52 faces in `blade_on_hub_seam`). The rules for flat boundaries need one plane
  per patch.
- **Triangles without area in the input surface** (a fan from one corner along a straight
  edge leaves them): a burst of wall faces up to 6.5 mm off at one place of that edge, on a
  mesh that passes the mesh check; one variant of the shape failed it (skewness 4.1). The
  test surface was mine and is mended (a strip instead of the fan); the reproducer is kept
  outside the repository (`repro_zero_area_triangles`).

Scripts (not in the repository): `leftx.py` (the corners that were refused: why, feet,
middle), `surfshot.py` (the input surface with its sharp edges), `mkbladeplane.py` and
`mklean.py` (the two test shapes), `audcmp.py` (two audit reports side by side),
`patcharea.py` (where a patch's area differs between two meshes).

## Ninth round (2026-12-07, after the eighth): a spike on the propeller, and a search that stopped counting

The eighth round left the propeller's blade-root ends with "not tried: finer cells". Trying
them (`propeller_rootfine`: the fine propeller with a refinement sphere of 1.56 mm cells round
each of the eight root ends) gave something else: a mesh that passes the mesh check with a
spike of wall from a blade to a point 0.19 m behind it. Wall check: 101 faces with a point off
the surface, the farthest 194 mm, at (1.1333 0.0691 0.2333). Release 2.0.0 makes the same spike
on that case (a wall point 191 mm off). The root ends themselves: 23 faces more than 0.5 mm
inside the flow in 16 places, the largest 1.245 mm, against 18 in 17 places and 1.727 mm without
the spheres. Finer cells are not the answer there.

### What the spike was

One grid point, in a 50 mm cell 0.19 m from the blade, had the wrong side. `CFMESH_CUT_PROBE`
at that point: the mesher's nearest triangle was 0.1908304 m off, on the far side of the blade,
and the point counted as solid. All triangles compared one by one (`triprobe.py`): the nearest
is 0.1881956 m off, at a vertex of the near side, 2.6 mm nearer.

Two readings were wrong before the right one:

1. *The vote among triangles is off where clip planes are in use.* The sign of a point is
   taken from its nearest triangle, and where several triangles are about equally near (an
   edge, a vertex) from a vote of them; that vote is skipped when the case has clip planes.
   Switching it on for that case removed the spike, because the other triangles outvoted the
   wrong one. It also changed two robustness cases (53 of 56 good; `acute_notch` and
   `body_through_boundary`). Asking why those two changed is what led to the cause, and the
   change was taken out: `cutDistanceField.H` is as it was. (The variant is kept outside the
   repository, `cutDistanceField.H.e1_vote`.)
2. *The search reaches only so far.* It does not: `findNearestSurfacePoint` widens its box
   until it finds something and then searches once more with a box that is sure to hold the
   nearest triangle.

The cause: both passes gather the octree leaves in their box with
`meshOctreeCube::dataLeavesInBox`, and that function returns when its list holds more than
50 000 leaves. It says nothing, and the leaves are gathered in the order of the tree, not by
distance. A point 0.19 m from a surface that is resolved with cells of 1.6 mm has more than
50 000 leaves with triangles in its box; the list ended before the leaf with the nearest
triangle. Every search that reads such a list has the fault: `findNearestSurfacePoint` (both
passes), `findNearestSurfacePointWithin`, `findNearestSurfacePointInRegion`,
`regionWithinDistance`, `findTrianglesInBox`, `findEdgesInBox` and the searches for the nearest
edge. On this case 89 grid points per pass had such a box; one got the wrong side.

### The search down the tree

Where the list reached the limit (`meshOctreeCube::maxLeavesInBox`, the same 50 000), the four
searches for the nearest triangle no longer read it. They go down the octree from the top
(`nearestBelow` in `meshOctreeFindNearestSurfacePoint.C`): at each cube the children are taken
nearest first; a child is left out when it holds no triangle, lies outside the box the search
is limited to, or is not nearer than the best triangle found so far. At a leaf each triangle
is measured once (a stamp, as before), with the same filters for patches and regions as the
list code. A triangle replaces the best one only when it is strictly nearer. Nothing is left
out that could be nearer, so the search is exact whatever the number of leaves.

Why not for every search: where two triangles are equally near (a point over an edge), the
one found first is kept, and the list and the tree find them in different orders. A point
over the edge between two patches would get another patch, and meshes would differ in small
ways everywhere. With the tree search only where the list is cut short, a mesh without such
a search is the same bit for bit.

Left as they were: `findTrianglesInBox`, `findEdgesInBox` and the edge searches (they return
what the short list holds; they are counted, and the log says so if there is one), and runs
on several processors.

Checks in the code: counters for boxes cut short, searches by tree, and with
`CFMESH_NEAREST_CHECK` in the environment each search by tree is compared with all triangles
of the surface. The mesher's log, after the wall check: "Surface search: N searches of the
surface so far held more than 50000 octree leaves in their box, where the list of leaves
stops; M of them, for the nearest triangle, went down the tree instead and missed none".

| case | searches over the limit | compared with all triangles | wall check before | after |
|---|---|---|---|---|
| propeller with fine cells at the roots | 89 per pass (178) | 178, none differs | 101 faces, 194 mm | 11 faces, 0.21 mm |
| propeller, fine (the eighth round's) | 81 per pass (162) | | 11 faces, 0.21 mm | the same mesh by checksum |
| Rotor 37, five meshes | none | | | the same meshes by checksum |

The fine propeller had 81 such searches all along and was lucky: its short lists held the
nearest triangle.

Test: `tests/regression/check_nearest_many_leaves.sh BUILD_DIR` compiles
`nearest_many_leaves.C` against a build, as `check_octree_proximity.sh` does. A plate of two
triangles with one small triangle above each corner, the octree refined ten levels at the
surface (66 579 leaves with triangles); from 1.3 m above each corner the five searches are
compared with the probe's own distance to every triangle, and the counters must show that the
boxes were cut short and went down the tree. It passes on OpenFOAM 13 and 14 in 2 to 3 s.
With `old` as second argument it builds for a library from before the change: release 2.0.0
gives 5 answers that are not the nearest triangle (the plate at 1.287 m where the small
triangle is at 1.2 m).

### What the two robustness cases showed

Both were called good before and after, and both were wrong in ways the suite did not see.

**`body_through_boundary`** (a sphere of radius 0.3 at x = 0.9 through the outlet at x = 1,
neither surface trimmed). The side of a grid point comes from its nearest triangle. Inside the
sphere, points nearer to the outlet's plane than to the sphere take the outlet's side: flow, a
pocket 0.2 deep on the axis. Past the outlet, points nearer to the sphere than to the plane
take the sphere's side: flow again, a shell round the cap. By region (`regions.py`):

| | volume | cells past x = 1 | cells inside the sphere | body area |
|---|---|---|---|---|
| exact | 7.916224 | 0 | 0 | 0.754 |
| cut cells, no layers (release 2.0.0 and now) | 7.957811 | 0.014114 | 0.026008 | 2.251 |
| with layers, release 2.0.0 | 7.918513 | | | 0.773 |
| with layers, eighth round | 8.004662 | 0.014022 | 0.075931 | 2.728 |
| with layers, now | 7.918513 | | | 0.773 |

With layers the release is right for a reason that has little to do with the fault: the
layers' outer edge closes the ring where pocket and shell touch the flow, they become regions
of their own, and regions not joined to the main flow are removed ("500 cells in 2 regions
that are not joined to the main flow region removed"). The wall check then finds 68 faces off
the wall along that ring, the farthest 19 mm. Since the third round such places go to the
retreat. It thinned the layers there, the thinner layers no longer closed the ring, and pocket
and shell joined the flow: 1 454 faces off and 75 mm after the first round, 1 624 and 109 mm
after the second, 1 796 in the final mesh. The suite had no numbers for this case and called
it good.

**`acute_notch`** (a block with a notch of 10 degrees). The ends of the extruded outline were
fans of triangles from the mean of the outline's corners, and that point lies in the notch:
two triangles of each fan lay folded back over the others, facing the other way (triangle
area 5.34468 where the body has 5.29669). With layers the mesher grew spikes of wall from the
folds, 0.27 m beyond the ends of the block, in release 2.0.0 (0.141 m2 in 100 faces) and now
(0.168 m2 in 192 faces). Their area made up for what the notch lost, and the case passed the
area test at -6.7 %. The generator now fans the ends from a point behind the notch's tip
(`extrude(..., centre=...)`); area and volume of the triangles are exact. On that surface:

| | cells | volume | body area | notch walls meshed (of 0.964) | wall check |
|---|---|---|---|---|---|
| no layers (release 2.0.0 = now) | 43 106 | -0.02 % | -4.3 % | | |
| layers, release 2.0.0 | 56 770 | -0.29 % | -14.1 % | 0.185 | |
| layers, now | 80 345 | -0.14 % | -10.0 % | 0.427 | 488 faces, 32 mm |

The notch closes where it is about one cell wide (faces 32 mm off the wall, half the width
there), and deeper in than in the release. That difference is the retreat alone: with
`retreatFromFailedColumns 0` the mesh is the release's (56 770 cells, -14.1 %). Its two rounds
refine the cells in the notch and do not move the wall check (200 faces and 32 mm, then 461,
then 488): 41 % more cells, the largest non-orthogonality 74.6 to 79.7 degrees and 5 to 89
faces over 70 degrees, for four points of area. It is the suite's known limit
"under-resolved acute notch", now counted as what it is: 54 of 56 on the layered paths.

Both cases have what they lacked: the notch a true surface, the sphere its exact volume and
wetted area. With those the sphere case is good on the snapped paths and on the cut paths
with layers, and fails on the cut paths without layers (area +198 %), in release 2.0.0 and
now. (Mended in the tenth round, below.)

### A round of the retreat that makes the wall worse is taken back

`cutCellMesher::nextLayerRetreat()` now keeps the wall check from before each round (faces
off a layered wall by more than 0.15 of the layers, and the farthest wall point) and compares
it with the check after the round. Worse on both counts, more than 3 times the faces plus 20
and more than twice the distance, and the round is undone: its places are dropped, the
refinements it added are removed (`cartesianMesh.C`), the mesh is made once more as before
the round, and no further round is made. Both counts, because either alone moves in good
rounds: more cells give more faces, and a round can trade many faces for one farther point.
All rounds on record (`rounds.py`; faces off a wall and the farthest point, then the number of
places handed to the next round):

| case | first pass | after round 1 | after round 2 |
|---|---|---|---|
| propeller, fine | 75, 4.8 mm, 9 | 11, 0.21 mm | |
| Rotor 37 coarse | 217, 0.50 mm, 11 | 186, 0.17 mm, 6 | 173, 0.064 mm |
| Rotor 37 published sizes | 335, 0.45 mm, 26 | 229, 0.45 mm, 6 | 203, 0.063 mm |
| the same with layers on the tip | 110, 0.45 mm, 31 | 137, 0.22 mm, 27 | 18, 0.063 mm |
| the same with the refinement sphere | 125, 0.46 mm, 36 | 131, 0.22 mm, 25 | 24, 0.065 mm |
| Rotor 37, blades through the casing | 288, 0.46 mm, 30 | 228, 0.63 mm, 19 | 286, 0.29 mm |
| `box_fans_in_blocks` | 48, 51 mm, 8 | 34, 6.3 mm | |
| `flat_plate_offset_layers` | 44, 4.2 mm, 6 | 26, 1.7 mm, 1 | 27, 0.94 mm |
| robustness `long_pipe` | 76, 7.1 mm, 2 | 76, 5.4 mm | |
| robustness `hole_in_surface` | 39, 36 mm, 9 | 19, 33 mm, 4 | 19, 33 mm |
| robustness `coincident_with_boundary` | 17, 32 mm, 4 | none | |
| robustness `thin_plate` | 16, 32 mm, 4 | none | |
| robustness `acute_notch` | 200, 32 mm, 65 | 461, 32 mm, 123 | 488, 32 mm |
| robustness `body_through_boundary`, before | 68, 19 mm, 36 | 1 454, 75 mm, 415 | 1 624, 109 mm |
| the same, now | 68, 19 mm, 36 | taken back: 68, 19 mm | |

Only the last case is over the limit, and the log message appears in no other run of the
regression or robustness suites or the six large meshes. With the round taken back the case
is the release's mesh again by checksum on both layered paths.

### Checks

Regression on OpenFOAM 13 and 14: all 35 cases identical to their goldens. The six large
meshes of the eighth round: identical by checksum. Robustness, layered paths: 54 of 56 good,
the two others the notch above; of the 56 runs, 52 are identical by checksum to the eighth
round's, the notch (other surface) and the sphere through the outlet (the release's mesh
again) are the four that differ. Settings test: 51 work, 27 no effect here, 19 have effect, 2
not covered. `check_nearest_many_leaves.sh` and `check_octree_proximity.sh` pass on both
versions.

### Left

- **Surfaces that cross each other untrimmed, cut cells without layers.** The pocket and the
  shell above, in release 2.0.0 as well; the suite shows it now. The side of a grid point has
  to come from all the surfaces round it (the winding number of each closed part, or the
  regions the octree already knows), not from the nearest triangle alone. (Tenth round: done
  for a flat boundary that is cut by its plane; the rest is listed there.)
- **A surface that folds back over itself** (pieces lying on one another, facing opposite
  ways): spikes of wall with layers, 0.27 m long on the old notch surface. Defective input,
  but the mesher says nothing and the mesh passes the mesh check. Reproducer outside the
  repository (`repro_folded_end_cap`).
- **The notch of 10 degrees with layers**: 10.0 % of the body's area missing where the same
  cells without layers lose 4.3 %. The layers close the notch where it is narrower than
  about a cell and a half; the retreat refines there for little (above).
- **The searches for triangles and edges in a box** still read the short list. No case so
  far has one over the limit; the log line says so if one does.
- **The guard has no case in the regression suite**; the robustness case covers it. (Not
  since the tenth round: that case no longer comes to the retreat.)

Scripts (not in the repository): `triprobe.py` (the nearest triangles to a point, one by one,
and a triangle's neighbours), `regions.py` (cell volume and wall area by region for the two
robustness cases), `rounds.py` (the wall check of every meshing round in a log).

## Tenth round (2026-12-07, evening): bodies that stick out through a flat boundary

The ninth round left the sphere through the outlet failing on the cut path without layers.
This round mends that for a flat boundary that is cut by its plane, finds on the way that the
orientation of such a body was a near coin toss, and adds three cases to the robustness suite.
Nothing of it touches a mesh without such a boundary.

### What the cut did

A flat boundary without layers is cut by its plane and kept out of the distance field
(`cutCell/exactFlatBoundaries`), but only with the whole surface on one side of the plane
(`cutSurfaceData.H`). A body through the boundary puts the surface on both sides, so the
boundary was an ordinary patch in the distance field, and there the side of a grid point is
the side of its nearest triangle: the pocket inside the body and the shell past the boundary
of the ninth round's table.

### The change

Such a boundary is now cut by its plane as well (`bodiesThrough` in `cutSurfaceData.H`), where
it is plain which piece of the surface is the enclosure:

1. the boundary's patch lies in one closed piece of the surface (the enclosure), all of it on
   one side of the plane, which is then the domain's side;
2. every other piece that reaches past the plane is closed and reaches back to the domain's
   side (a second enclosure past the plane does not reach back);
3. part of that body's surface lies inside the enclosure;
4. the enclosure holds at least twice the share of the body's surface that the body holds of
   the enclosure's.

The shares in 3 and 4 are taken at the centres of up to 400 triangles of each piece, weighted
by area, with the solid angle the other piece fills as seen from there (4 pi inside a closed
piece, nothing outside, whichever way its triangles face); once for each pair of pieces. Rule
4 tells the two readings of two closed pieces that cross apart. A sphere over a corner of a
box has 28 % of its surface inside the box, and the box 1.6 % of its surface inside the
sphere (none of the centres of its twelve triangles). A body with a flat
face that sticks out of a closed domain is the other way round: nearly all of it lies inside
the domain's piece. With neither clearly inside the other the boundary stays an ordinary
patch, as before.

The first version of the test had two other rules in place of 3 and 4, and the new cases broke
both. "A point of the body on the domain's side lies inside the enclosure" asked the first 64
points of the body on the domain's side of this plane: for a sphere over a corner those all lay
past another boundary, and only one of the three boundaries was recognised (wetted area
+446 %). "No point of the enclosure lies inside the body" was meant to tell enclosure from
body, and refuses a body with a corner of the domain inside it.

### The orientation of a body through a boundary

Each connected piece of the surface is turned to face the flow by a vote: grid points next to
it whose side the octree knows (a cube marked inside or outside), compared with the side its
triangles give. For a body that crosses the boundary the octree's marks are wrong inside the
body: its inside and the space past the boundary share cubes where the two surfaces cross, and
the octree takes the body's inside for flow. The votes inside the body then stand against the
votes outside it:

| case | votes for the right way, for the wrong way | outcome |
|---|---|---|
| sphere in a box (`sphere_plain`) | 3 518, 0 | right |
| sphere through one boundary | 1 036, 605 | right |
| three spheres through two boundaries | 3 088, 1 750 | right |
| sphere over an edge between two boundaries | 2 228, 2 322 | wrong |

Turned the wrong way, the sphere over the edge gave a mesh that passes the mesh check with no
face on the sphere at all, 2 281 wall faces up to 0.5 m from it and 3.8 % of the volume gone,
worse than release 2.0.0 (1.05 % gone). A body that rules 1 to 4 find is now oriented by its own
volume, its triangles facing out of it (`cutDistanceField.H`); the log says "(N closed bodies
that stick out through a flat boundary face out of themselves, whatever the octree says of
their inside)".

What is left of the octree's mistake: a grid point inside such a body and farther than three
cubes from its surface still takes the octree's side, flow. That makes a core of cells inside
the body, walled off from the flow by the points next to the surface, and it goes with the
other regions that are not joined to the main flow (378 cells for the sphere over an edge, 687
over a corner). Harmless so far, but it rests on that removal. (The eleventh round takes
those points out of the flow by the body's own winding number; no such core is made any more.)

### Results

Error of the volume and of the body's wetted area, and the mesher's wall check (boundary faces
with a point off the surface, the farthest point). Release 2.0.0 has no wall check.

| case | path | release 2.0.0 | now | wall check now |
|---|---|---|---|---|
| `body_through_boundary` | cut | +0.53 %, +198 % | +0.04 %, -1.9 % | 5 faces, 2.6 mm |
| | cut, 5 layers | +0.03 %, +2.5 % | +0.03 %, -1.7 % | none |
| `body_through_edge` | cut | -1.05 %, +672 % | +0.02 %, -1.2 % | 1 face, 1.0 mm |
| | cut, 5 layers | -0.03 %, +356 % | +0.02 %, -1.1 % | none |
| `body_through_corner` | cut | +0.20 %, +802 % | +0.01 %, -1.0 % | 3 faces, 1.1 mm |
| | cut, 5 layers | -0.01 %, +260 % | +0.01 %, -0.9 % | none |
| `bodies_through_boundaries` | cut | +0.60 %, +124 % | +0.10 %, -2.0 % | 15 faces, 2.0 mm |
| | cut, 5 layers | +0.25 %, +73 % | +0.09 %, -1.8 % | none |

The paths with `cutThinParts` give the same meshes as the two above, and the snapped paths
were good before and are unchanged (the same meshes as in the release). The exact numbers of
the three new cases are from `sphere_within_planes` in `tests/robustness/cases.py`: the part
of a sphere within one, two or three planes at right angles, by slices at right angles to x
(the slice a disc with one or two strips cut off; the sphere's area between two slices is r
dx times the angle of the rim that is left). It gives the closed forms for one plane to ten
digits, and for two and three planes agrees with a count of four million random points (volume
0.061273 against 0.061228 and 0.044215 against 0.044174, area 0.492044 against 0.492210 and
0.313951 against 0.313950).

### Checks

Regression on OpenFOAM 13 and 14: all cases identical to their goldens; no regression log has
the new line. The six large meshes: identical by checksum. Robustness, all six paths, 31
cases: 171 of 186 good (release 2.0.0: 157). Of the 168 runs of the 28 old cases, the 162 that
are not the sphere through the outlet are identical by checksum, on the two paths with offset
layers to the ninth round's and on the four other paths to release 2.0.0 (which also shows
that nothing since the release has changed a mesh of this suite on those four paths, that
sphere apart). The 15 runs that are not good are known limits, none of them good in the
release: parts thinner than a cell on the plain cut path (three refused by the mesher, one
with 90 % of the plate missing), the notch of 10 degrees, the star, the needle triangles, and
thin parts on the snapped path with layers. Settings test: 51 work, 27 no effect here, 19 have
effect, 2 not covered. Schema test passes.

New regression case `sphere_through_two_boundaries` (the sphere over an edge with coarser
cells and five layers, 29 953 cells, golden entries for both OpenFOAM versions): volume
+0.02 %, wetted area -1.5 %, no boundary face with a point off the surface; release 2.0.0 has
4.2 times the wetted area there and 166 faces over 70 degrees. The boundary audit of its mesh:
one boundary component (the input has two: the mesh joins sphere and box at the rim), no open
edge, no edge in more than two boundary faces; the areas it reports missing are the parts
that are meant to be missing (the sphere outside the domain, 56.5 % of its triangles' area,
and 4.4 % of each of the two boundaries inside the sphere). That mesh and the robustness
meshes of the four cases have no open cell, no patch that checkMesh calls multiply connected
by a shared edge, and no cell with a singular least-squares gradient (`opencell.py`,
`lsq2.py`).

Also looked at, because the question was asked: Rotor 37 "with the blades through the casing"
(`Rotor37_cfmesh.stl`). Its blades do not cross the casing untrimmed. The surface is one
connected piece, the blades' points lie at most 0.05 mm past the casing and the hub
(`through.py`, within the scatter of the casing's own points round its fitted radius), and the
mesh has no cell with its centre more than 0.07 mm past the casing (`beyond.py`). So that case
tests a trimmed junction at 40 degrees, not crossing surfaces.

### Left

- **A boundary that is not cut by its plane** (mended in the eleventh round, with less than
  the three things asked for here; the body that is open past the boundary is still left):
  a curved one (blades left sticking through a
  hub or casing), a flat wall with layers (a wheel through a ground that has layers),
  `exactFlatBoundaries no`, or a body that is open past the boundary. Pocket and shell as
  before; the sphere through the outlet with `exactFlatBoundaries no` and layers has 0.25 % too
  much volume and fails the mesh check (skewness 4.08). A rule for these needs three things.
  The side of a grid point next to a hidden part of the surface from the winding number of
  the whole surface (1 in the flow, another whole number in a pocket or a shell): the tree for
  it exists for seam points (`cutDistanceField.H`) and would have to move into the surface
  data, since the distance is asked again at points along grid edges (`rawSignedF`). The
  hidden triangles found first, so that nothing is asked elsewhere: where two triangles
  cross, and from there over the neighbours whose front is not in the flow. And the
  orientation of closed pieces from how they lie in each other instead of the octree's vote,
  for the reason above. The line where the surfaces cross would still be no edge of the
  surface, so its corner would be rounded at the cell size, and the layers' corner work would
  not see it.
- **The retreat's guard (ninth round) has no case that makes it act.** The sphere through the
  outlet does not come to the retreat any more, and with `exactFlatBoundaries no` its wall is
  off from the first pass (1 587 faces), so no round makes it worse.
- **The propeller's blade-root ends**: 18 faces more than 0.5 mm off in 17 places, the four
  largest (1.4 to 1.7 mm) one per blade at x = 0.777, radius 82 mm. There the blunt end of the
  blade flares into a notch above the hub, and the junction of blade and hub bends by 57
  degrees at a point under one wall face. That face (1825354 in `h3_propeller_fine`) has four
  feet, one on the hub and three on the convex rims of the notch 1.3 to 6 mm above it, and
  three of its edges have the corner under them: once the junction on one side of the bend,
  twice the junction on the other side, 0.7 mm apart, under the two edges at the foot that
  stands on the rim nearest the hub. The plan for a corner takes two points on it (`planFace`,
  refusal 2). Three would need a third piece, the small one between the two points on the
  same line, and a hub piece that runs to the bend. At that root end six faces are refused
  for this reason, five of them with a single point on the corner; in the whole mesh 33, with
  21 of refusal 9, 7 of 616 and 3 of 614. Finer cells make the faces smaller, not fewer (23
  in 16 places, up to 1.2 mm, with cells of 1.6 mm).
- **Rotor 37 with the blades through the casing**: 26 faces 0.10 to 0.27 mm off on the flow's
  side, in 6 places; 15 of them where the sliver of a blade (`blade_4`) meets the casing and a
  periodic plane together, near (0.2485 0.0436 0.0056).

Scripts (not in the repository): `bodyfar.py` (where the faces of a body's patch lie that are
not on the sphere, and the volume by slab), `beyond.py` (cells and faces past a wall of
revolution), `through.py` (how far blade patches reach past hub and casing), `cornershot.py`
(the surface with the faces of a corner dump), `edgeprobe.py` (the surface's edges near a
point with their angles).

## Eleventh round (2026-12-07, night): bodies through any boundary of a closed domain

The tenth round left the boundary that is not cut by its plane: a curved one, a flat wall with
layers, `exactFlatBoundaries no`. This round has the rule for it. It needs less than the tenth
round's "Left" asked for: no winding number of the whole surface and no search for hidden
triangles, only the question "is this point inside that closed piece", asked of two pieces.
Nothing of it touches a mesh whose surface has no two closed pieces that cross.

### What was wrong

Two things, both from the tenth round's list. The boundary is in the distance field, where the
side of a grid point is the side of its nearest triangle: past the boundary a point next to the
body is called flow by the body, and inside the body a point next to the boundary is called
flow by the boundary. And the octree takes the inside of a body that crosses the boundary for
flow, so the votes that orient the body are split.

A sphere of radius 0.3 with its centre 0.9 from the centre of a spherical far field of radius
1 (`body_through_curved_boundary`), release 2.0.0: both pieces turned (the log says "2 pieces
turned to face the domain": the sphere faces inwards), 2.51 % too much volume without layers,
26.6 % too much wetted area with five layers, on meshes that pass the mesh check. The same
with a far field of 2 736 triangles, in the tenth round's build: 834 boundary faces with a
point off the surface, the farthest 0.117 from it, and with layers the mesh check failed
(skewness 4.40).

### The rule

The domain is what lies inside the closed piece of the surface that encloses it and outside
every body (`cutDistanceField.H`, before the orientation; the pieces are the surface's
connected pieces).

- **The enclosing piece** is closed and either holds a flat boundary that is cut by its
  plane or faces inwards by the votes, and it has not been found to be a body itself.
- **A body through it** is another closed piece, without a boundary cut by its plane, whose
  bounding box meets the enclosing piece's, with part of its surface inside the enclosing
  piece and part outside, and for which the enclosing piece holds at least twice the share
  of the body's surface that the body holds of the enclosing piece's. That is rule 4 of the
  tenth round, which tells the two readings of two closed pieces that cross apart; here the
  areas are taken over every triangle, not a sample.
- A pair whose enclosing piece is itself a body of another pair is set aside (two bodies that
  overlap, one of them through the boundary: the votes turn a body through the boundary
  inwards as often as not, and it would pass for an enclosure of the second). The log counts
  such pairs.

What follows for such a body. It is oriented by its own volume, its triangles facing out of it
(as the tenth round did for a body through a flat boundary). It is a body for the test of the
overlapping bodies, with every triangle: a point next to the enclosing piece that lies inside
it is not in the flow. A point next to its own surface is not in the flow where it lies past
the enclosing piece (`pastEnclosure`). And a grid point far from every surface that lies
inside it is not in the flow either, which ends the core of cells the tenth round left to the
removal of regions. Past a flat boundary that is cut by its plane, and in it, nothing counts
as past the enclosing piece: the plane cuts there, and the surfaces continue through it.

The tenth round's bodies (through a flat boundary cut by its plane, found in
`cutSurfaceData.H`) are the same thing found earlier, and are kept in the same list
(`compEnclosure`, per piece the piece that encloses it).

### The winding number of one piece

"Inside the closed piece" is its winding number: the solid angle its triangles fill as seen
from the point, over 4 pi, 1 inside and 0 outside whichever way the triangles face
(`pieceWinding`). It is summed over a tree of the piece's triangles (`buildPieceWinding`:
split at the median along the longest side of the box of the centres, eight triangles to a
leaf); a group farther than four times its radius counts as one dipole, the sum of its area
vectors at its centre of area. The tree is built for the pieces that are asked, and kept only
for the bodies found and their enclosing pieces.

### Two things that went wrong on the way

**A centre in the plane of a triangle.** The first version asked whether a triangle's centre
lies inside the other piece. For a body that stands on a boundary with its foot in the
boundary's plane, the centres of the foot's triangles lie in the plane of a triangle of the
enclosing piece, and seen from a point in its plane a triangle's solid angle is plus or minus
2 pi by the sign of a zero: the winding number came out 0 for some of the foot and 1 for the
rest, and the body passed for one through the boundary. `small_hole_in_plate` then had
22 917 cells in place of 44 186 on the cut path, on a mesh the suite calls good (the case has
no exact volume); `coincident_with_boundary` was flagged too with the same mesh. Neither is a
case the rule was written for: they were found by comparing every run of the robustness suite
with the build before by checksum. Now each triangle is asked at two points, a
hundred-thousandth of the surface's size off it on either side, with the limits 0.75 and 0.25,
and it counts only where the two agree.

**A rule that no case could exercise.** A body that overlaps a body through the boundary was
to be taken for one too, on the thought that its votes would be split like the first one's.
They are not: in `bodies_chain_through_boundary` the second sphere has 933 votes to 0. The
octree's marks are wrong only inside a body that crosses the boundary itself. The rule was
taken out again; what is left of it is the pair that is set aside, above.

### The far end of a body as a patch of its own

A bar through the far field with its flat end named as a patch of its own (`bar_end`) broke
two things that the one-patch cases do not touch.

The flat end has the whole surface on one side, so it was a flat boundary to cut by its plane.
That put a cut plane on the body, a body with such a boundary is no candidate, and the bar was
not found: 1 557 boundary faces off the surface, the farthest 0.454 from it, 6.5 % of the
volume gone, on a mesh that passes the mesh check (release 2.0.0: the same volume). Such a
patch is now told by the piece it belongs to (`farEndOfBody` in `cutSurfaceData.H`: its piece
is closed and sticks out through another closed piece by the shares above, the other piece
does not lie within its bounds, and the patch itself lies past the other piece) and is not cut
by its plane.

And the mesher refuses a mesh in which an input wall has no faces
(`cartesianMeshGenerator::missingRequiredCutWall`), which the far end, rightly, has not.
Release 2.0.0 passed there only because the patch got faces of the shell it meshed round the
bar's far part (22 at the flat outlet, 41 at the curved far field). A patch of a body through
the boundary whose every triangle lies wholly past it (past one cut plane with its three
corners, or past the enclosing piece with its corners and its centre) is now excused
(`findRegionsPastBoundary`, handed over by `cutCellMesher::lastPatchesPastBoundary`); the log
names it. Only a patch of a body that is in the mesh: a sphere that lies outside the domain as
a whole is refused as before, past a flat outlet and outside a curved far field alike, and
`tests/regression/check_cut_wall_presence.py` passes. `cutCell/optionalWallPatches` stays for
those.

### Results

Error of the volume and of the body's wetted area, and the wall check (boundary faces with a
point off the surface, the farthest point). Five new robustness cases; "curved" is the
spherical far field of radius 1, "flat" the outlet of the box.

| case | path | release 2.0.0 | now | wall check now |
|---|---|---|---|---|
| `body_through_curved_boundary` | cut | +2.51 %, -6.8 % | -0.03 %, -2.7 % | 4 faces, 6.1 mm |
| | cut, 5 layers | -0.15 %, +26.6 % | -0.06 %, -9.1 % | 221 faces, 31 mm |
| `bar_through_curved_boundary` | cut | +2.28 %, -11.5 % | -0.08 %, -1.1 % | none |
| | cut, 5 layers | -0.22 %, +37.5 % | -0.08 %, -5.3 % | none |
| `bodies_chain_through_curved_boundary` | cut | +2.35 %, +47.5 % | -0.01 %, -3.1 % | 4 faces, 6.1 mm |
| | cut, 5 layers | -0.12 %, +8.5 % | -0.05 %, -7.2 % | 221 faces, 31 mm |
| `bodies_chain_through_boundary` (flat) | cut | -0.84 %, +321 % | +0.05 %, -2.6 % | 5 faces, 2.6 mm |
| | cut, 5 layers | +0.15 %, +205 % | +0.04 %, -2.7 % | none |
| `bar_through_boundary` (flat) | cut | +0.10 %, +25.3 % | +0.01 %, -0.6 % | none |
| | cut, 5 layers | +0.01 %, -0.8 % | +0.01 %, -1.0 % | none |

The two flat cases are found by the tenth round's rule; what this round adds to them is the
second sphere of the chain (it overlaps a body through the boundary) and the points far inside
the body. With `exactFlatBoundaries no`, where the flat boundaries stay in the distance field
and this round's rule finds the bodies:

| case | path | release 2.0.0 | now | wall check now |
|---|---|---|---|---|
| sphere through the outlet | cut | +0.26 % | +0.03 % | 36 faces, 15 mm |
| | cut, 5 layers | +0.13 % | +0.03 % | 32 faces, 17 mm |
| sphere over an edge | cut | +1.38 % | +0.02 % | 109 faces, 9.4 mm |
| | cut, 5 layers | +0.01 % | +0.02 % | 278 faces, 11 mm |

(Volume only; the tenth round's build failed the mesh check on the second line, skewness
4.08.) A wheel through a ground that has layers, two hand cases: the same mesh as before by
checksum in one, and in the other the same counts with coordinates that differ in the ninth
digit and no region removed.

### Checks

Regression on OpenFOAM 13 and 14: 37 of 37 identical to their goldens, the new case among
them. The six large meshes: identical by checksum, none of their logs has a new line.
Robustness, six paths, 36 cases: 195 of 216 good (release 2.0.0: 166, with 9 of the 30 new
runs good). All 186 runs of the 31 cases the suite had are identical by checksum to the tenth
round's. The 21 runs that are not good: the 15 known limits, and the two snapped paths of the
three cases at the curved far field (area 10 to 21 % short, the same meshes as in the release:
the snapped path does not come through this code). Settings test: 51 work, 27 no effect here,
19 have effect, 2 not covered, as before. Schema test passes.

New regression case `sphere_through_curved_boundary` (the first case of the table with five
layers and a far field of 528 triangles, 20 665 cells): volume -0.06 %, wetted area -6.9 %, 4
faces over 70 degrees. Release 2.0.0: 20 198 cells, wetted area +32.4 %, 17 faces over 70
degrees. Boundary audit of the two meshes: no edge in more than two boundary faces (release:
5), largest distance of a boundary face from the surface 30 mm on the far field and 22 mm on
the sphere (release: 31 and 37 mm). The mesh has no open cell, no patch that checkMesh calls
multiply connected by a shared edge and no cell with a singular least-squares gradient.

### Left

- **The crossing line is no edge of the surface.** Where a plane cuts, the corner between
  body and boundary is exact. Where the boundary is in the distance field, the corner is
  rounded at the cell size: wall points up to 6 to 9 mm off in cells of 0.045 to 0.05 at the
  spherical far field, 15 mm at a flat boundary with `exactFlatBoundaries no`. Layers end at
  the line in a ramp as high as they are: 221 faces off in the table's first case with layers
  (126 in the regression case, the farthest 29 mm), and the body's wetted area is 5 to 10 %
  short. A bar that meets the far field square has neither. What would mend it is the
  crossing line as a feature edge of the surface, which means cutting the triangles of both
  pieces along it: trimming, as a step on the surface before the octree. Not started. (The
  ramp was not the crossing's alone: the same sphere with its surface trimmed at the far
  field had it too, 59 faces up to 26 mm off. The twelfth round takes it away for both,
  without trimming.)
- **The snapped path** at a curved far field: area 10 to 21 % short, release the same.
- **A body larger than the domain, or one that holds most of the enclosing piece's surface**:
  a block of terrain under a box, a wing through the whole far field. The share rule reads
  the block as the enclosure, and the surface alone does not say otherwise (patch types are
  not known when the surface is read from an STL). A block under a box, hand case: volume
  12.51 for 5.6 without layers, the same mesh as in release 2.0.0.
- **The enclosing piece is still oriented by the votes**, and found by them. Its votes are
  wrong only where it runs through a body, and there on one of its two sides (the octree
  calls both sides flow): 1 044 of 24 919 in the first case of the table. So they cannot
  outvote the rest unless nearly the whole piece lies inside bodies, which is the case above.
- **A piece that lies wholly past a flat boundary** keeps the tenth round's rule from cutting
  that boundary by its plane (its rule 2), and a wall of that piece is refused as missing.
- **A body that is open past the boundary**, and pieces that are not closed, are no candidates.
- Carried over unchanged: the propeller's blade-root ends, the 26 faces of Rotor 37 with the
  blades through the casing, and the retreat's guard without a case (tenth round).

Scripts (not in the repository): `curvedreg.py` (volume, areas and faces off their sphere for
the sphere through the spherical far field), `robcmp.sh` (two robustness runs compared run by
run by the checksum of the mesh), `cmpmesh.py` (two meshes), `w1.sh` (hand cases with the
test build).

## Twelfth round (2026-12-07, night): layers that run into a wall without layers

The eleventh round left a ramp where the layers of a body run into a boundary that has none and
is not one plane: at the spherical far field the layers ended in a ring of wall as high as they
are (221 boundary faces off in `body_through_curved_boundary` with five layers, the farthest
31 mm). It was not the crossing's doing alone: the same sphere with its surface trimmed at the
far field, so that the line where the two meet is an edge of the surface, had it too (59 faces,
26 mm). This round takes it away without trimming. It acts where the layers' outer edge meets
a wall without layers that is not one flat region (`flatRegion`, which is cut by its plane and
needs none of it): a far field, a body without layers, the sides of a box given as one patch
(`blade_on_hub_seam`, whose floor has layers).

### What the cut did there

The cut surface is the boundary or the layers' outer edge, whichever is nearer. A cut line
across a grid face from a point of the outer edge to a point of the far field gets a junction
point: the point on the straight line where the nearer surface changes, moved to where the two
meet in the plane of the face (`junctionPoint` in `cutLinePoints.H`: the tangent planes of both
and the face's plane, a few steps). Where they meet outside the face, or where the line where
they meet runs along the face, the point stayed on the straight line, off both. The piece of the
cell's cut face on the far field's side of it is a face of the far field that stands off it,
with nothing under it, and the column of the outer edge beside it has its side open; and the
columns there had their hairs go down to the sphere, leaning out through the far field, or were
cut short. That is the ring.

### The change

1. **Hairs kept in the wall without layers** (`junctionFoot` in `cutLayerColumns.H`). A point of
   the outer edge that lies on such a wall keeps its hair in it, down to the line where the two
   walls meet, if the hair rises from the layered wall within `boundaryLayers/maxLayerSkewAngle`
   of its normal on the flow side (a concave junction). Not at a rim (the hair would lie along or
   behind the layered wall), not across a gap (the walls do not meet), not where the layers have
   thinned to nothing. The corner between the two walls is then filled with layer columns. Log:
   "N points of the layers' outer edge lie on a wall without layers that the layered wall runs
   into (a concave junction): their hairs are kept in that wall".
2. **Faces of the wall that reach onto the outer edge** become faces of the outer edge: their
   column goes down to the layered wall at the points of the outer edge and along the wall at
   the others. Taken only if every other point lies on that wall and can keep its hair in it;
   where it would cut off a face that lies on the wall otherwise, the face is split there. Log:
   "N faces of the layers' outer edge made where a face of a wall without layers reached from
   that wall onto the outer edge".
3. **The junction point on the line where the two meet, or on the wall.** Where that line passes
   outside the grid face, it mostly does so across an edge that is not cut: grid points near the
   surface are pushed off it by up to `snapFraction` of the local size, which draws the edges of
   their faces in. On the sphere 37 such points lay 0.1 to 6 mm outside faces of 45 mm. Within
   that distance the point is taken all the same, if the clipped face stays convex at its two
   cut points (34 of the 37). Otherwise it is brought back into the face, 0.95 of the way, and put
   onto the wall in the face's plane from there; otherwise onto the wall from the straight line.
   Log: "... junction points taken on the line where the two meet although it passes outside the
   grid face there ...".
4. **Two points of one cell made one.** The two junction points on the two cut lines that leave
   one cut point across two faces of one cell are made one point where the piece of the cell's
   cut face between them and the cut point has no area (the two within a twentieth of the cell
   size), is turned over (it faces the flow side of the surface the cut point lies on), or lies
   outside the cell (the line where the two meet passes outside both faces across the edge they
   share, which holds the cut point). The two cut lines to it are then one edge of the two faces,
   the cell closure drops the piece by itself, and the cell's cut face is a face of one surface.
   The point that stays is one on the line where the two meet, else one on the wall, else the
   one nearer the plane of its face. And two points taken outside their faces across the edge
   those faces share, on cut lines without a common cut point, have passed each other on that
   line and fold the cut face between them; both are found again without leaving their faces.

### What went wrong on the way

**Back into the face for all.** The first version brought every point that lay outside its face
back in and put it onto the wall there. The sphere was no better (66 faces off): such a point
stands 4 to 5 mm above the outer edge, and the small face of the outer edge between it and a
point on the meeting line stands so steeply that its column is turned over. Taking the point on
the meeting line outside the face (3 above) is what helped.

**One point twice in a cell's loop.** Two points of one cell on cut lines without a common cut
point cannot simply be made one: the point would come twice into the cell's cut loop, which the
cell closure (`cutCloseCells.H`) takes for a pinched cell and leaves out. Hence the second half of
4: they are found again inside their faces instead.

**The retreat at the ring.** A failed column in the first mesh starts a round with the layers
thinned towards it. At the ring that moves the outer edge and with it the junction points, and a
round can leave a worse place elsewhere on the ring: in the leaning bar untrimmed one failure of
the first mesh became, two rounds later, a cell of 42 mm that the final repair absorbed, a pit
47 mm deep. Mending the first mesh's failure (4, "outside the cell") took it away; the retreat
itself is unchanged.

### Results

Twelve variants: a sphere of radius 0.3 with its centre 0.8, 0.9, 1.0 and 1.1 from that of the
spherical far field of radius 1 (48 segments), a bar of radius 0.2 through it square (the
robustness case `bar_through_curved_boundary`) and one of radius 0.15 leaning 12 degrees; each
with the surface trimmed at the far field (t) and untrimmed (u). Cells 0.0896 and 0.0448 at the
walls, five layers on the body, 0.0045 first, ratio 1.2 (0.033 in all). Wall check (boundary
faces with a point off the surface, the farthest point), faces that lie on the surface but reach
from their patch onto another ("across"), and the points of the outer edge whose hairs are kept
in the far field; the round before in brackets:

| case | faces off | across | hairs kept |
|---|---|---|---|
| bar t | 0 (0) | 0 (40) | 40 |
| bar u | 0 (0) | 0 (40) | 40 |
| leaning bar t | 0 (33, 16 mm) | 0 (31) | 34 |
| leaning bar u | 0 (112, 31 mm) | 0 (44) | 36 |
| sphere at 0.9 t | 0 (59, 26 mm) | 0 (57) | 60 |
| sphere at 0.9 u | 18, 3.4 mm (221, 31 mm) | 0 (57) | 62 |
| sphere at 1.0 t | 0 (0) | 0 (86) | 55 |
| sphere at 1.0 u | 0 (204, 19 mm) | 0 (76) | 57 |
| sphere at 1.1 t | 38, 9.1 mm (104, 15 mm) | 22 (75) | 59 |
| sphere at 1.1 u | 16, 10 mm (179, 15 mm) | 13 (82) | 80 |
| sphere at 0.8 t | 390, 20 mm (555, 28 mm) | 0 (0) | 0 |
| sphere at 0.8 u | 240, 11 mm (677, 18 mm) | 0 (1) | 0 |

All pass checkMesh. The 18 faces of the sphere at 0.9 untrimmed are at points that release 2.0.0
has off too (2 282 faces there, up to 43 mm). At 0.8 the layers lean 49 degrees to the far field
at the ring, more than `maxLayerSkewAngle`: no hair is kept, and what is left is the rounded
corner of the crossing; the junction points (3 and 4) still help there, and the untrimmed sphere
needs no retreat round now (two before, 25 columns not kept). At 1.1 the two walls meet at 100
degrees (below).

### Checks

Regression on OpenFOAM 13 and 14: 35 of 37 identical to their goldens.
`sphere_through_curved_boundary`: wetted area -6.9 % to -4.4 % (the sphere as triangulated has
1.4 % less than the true one), volume -0.06 % to +0.005 %, wall check 126 faces off (29 mm) to
none; boundary audit, largest distance of a boundary face from the surface on the sphere and the
far field 22 and 30 mm to 4.6 and 5.8 mm (release 2.0.0: 37 and 31 mm, and five edges in more
than two boundary faces).
`blade_on_hub_seam`: the floor's layers end at the box's sides without the ramp they had there
(52 floor faces rising 0.62 mm up the sides, as in release 2.0.0); the sides' area -1.2 % to
-0.05 %, wall check 18 faces off (0.86 mm) and 55 across to none and 10; the floor's largest
distance in the audit 0.50 to 0.52 mm, at the box's corners (below), the sides' 0.67 mm to none.
Both goldens updated with `--accept-geometry` (a patch area moved by 2.7 and 1.2 %). Both meshes:
no edge in more than two boundary faces, no patch multiply connected by a shared edge, no open
cell, no cell with a singular least-squares gradient. The six large meshes are identical by
checksum: no layered wall there runs into a wall without layers that is not flat (the line of 1
is in none of their logs).
Robustness, six paths: 195 of 216 good, as in the round before, 210 runs identical by checksum.
The 6 that differ are the three cases at the spherical far field on the two paths with layers
(the triangle path within half a percent of the cut path): `body_through_curved_boundary`
volume -0.06 % to -0.01 %, wetted area -9.1 % to -2.5 %, wall check 221 faces (31 mm) to 18
(3.4 mm), across 57 to none; `bar_through_curved_boundary` area -5.3 % to -1.6 %, across 40 to
none (no face off before either); `bodies_chain_through_curved_boundary` area -7.2 % to -3.2 %,
221 faces off to 18. None of the six has an open cell, a shared edge or a cell with a singular
least-squares gradient. Settings test: 51 work, 27 no effect here, 19 have effect, 2 not
covered, as before. Schema test and `check_cut_wall_presence.py` pass.

New regression case `bar_leaning_through_curved_boundary` (the leaning bar untrimmed, 27 014
cells): the only one of the twelve that takes every part of the change, the redo of 4 included.
Volume -0.07 %, wetted area -1.5 %, no face off or across; audit 7.2 mm on the bar and 2.6 mm on
the far field (release 2.0.0: 33 and 22 mm; the round before: 16 and 32 mm).

### Left

- **A wide junction** (the sphere at 1.1, the walls meeting at 100 degrees at the ring): a grid
  edge can span the layers there with both ends in the solid, and the faces round it are cut
  without a point where the outer edge meets the far field: 38 and 16 faces off, up to 10 mm,
  22 and 13 across.
- **Layers that lean more than `maxLayerSkewAngle` to the wall they run into** (the sphere at
  0.8): no hair is kept, the corner stays rounded at the cell size.
- **The retreat at the ring**, unchanged: a round with thinned layers moves the junction points.
  At 1.1 the mesh still takes two rounds (7 and 4 columns not kept).
- **A corner of three walls**: a layered floor meeting two walls without layers, one of them a
  flat region cut by its plane and the other not (the box's corners in `blade_on_hub_seam`, whose
  sides are one patch of two planes). The point of the outer edge on the box's corner line lies
  on the flat region, so it keeps no hair in the other wall (1 asks for a point off flat
  regions); it counts as lying on a wall and is its own foot (the log's "4 points ... each is its
  own foot"). The corner column then has a hair of no length: every layer of it ends in that one
  point, 0.9 to 1.6 mm up the corner line, for layers of 0.62 mm, and the floor's faces there
  rise to it. Release 2.0.0 and the round before cut that corner off up to 2.3 mm (a grid
  point). It needs the hair along the corner line, down to the floor, and the outer edge's point
  at the layers' height on that line. A box with one patch per plane has no such corner.
- Carried over unchanged: the eleventh round's list (snapped path at a curved far field, a body
  larger than the domain, the orientation by votes, a piece wholly past a flat boundary, open
  bodies), the propeller's blade-root ends and the 26 faces of Rotor 37 with the blades through
  the casing.

Scripts (not in the repository): `mk_junc.py` (the twelve variants), `junc_run.sh` and
`junc_rep.py` (their runs and the table), `ring3.py` (faces off at the ring, by kind),
`jpoint.py` (one junction point, step by step), `corner_faces.py` and `cornercut.py` (the box's
corners), `leanbar_ref.py` (volume and area of the leaning bar).

## Thirteenth round (2026-12-08): no wall face off the surface through the layers

Two meshes of a user, a bar leaning through a spherical far field and a sphere, with the cells
0.06 at most and 0.02 at every boundary and 12 layers from 0.001 at ratio 1.2 (a stack 40 mm
thick, two cells), showed the wall of the mesh coming through the layers all over the body in
release 2.0.0: on the bar 1154 boundary faces with a point off the surface, the farthest 39 mm,
the whole stack. The twelfth round's build left 62 faces up to 4 mm on the bar. The retreat
thinned the layers to a tenth towards the places it was told of and stopped after two rounds;
what it was told of was a face of the outer edge without a column, a column the final repair
absorbed, and wall check faces off a layered wall by more than 0.15 of the layers' thickness.
So a face of the outer edge that still got no column stood a tenth of the layers high, and any
lump under 0.15 of the layers was left whatever put it there. This round makes the rounds go
on until the mesher's own wall check finds no face off the surface on or next to a layered
wall (`boundaryLayers/retreatClear`, new, on), and mends two faults of the cut that put wall
points off every surface, which no thinning of the layers can mend.

### The stress set

74 meshes, `stress_list.txt`: the twelve junction variants of the twelfth round as they are
(J0: five layers 0.033 thick, cells 0.09 and 0.045), with 12 layers from a twentieth of the
boundary cell at ratio 1.2 (J1: the user's settings, a stack of about two cells) and with 15
layers at ratio 1.2 and `targetLayerThickness` three boundary cells (J2); 18 regression cases
with the J1 and J2 layers (R1, R2: blades, wings, plates, fans in blocks, a propeller, the
shallow junctions, bodies through boundaries); the user's two meshes as they are (U). Each
meshed with two threads and a limit of 30 minutes, and measured against the whole input
surface (`offsurf.py`: a boundary face is off where a point of it lies farther from the
surface than a twentieth of the face's size). The same geometries without layers (P, the plain
cut) for what the cut alone does.

### The changes

1. **The cut point of a grid edge near its end** (`cutPosition` in `cutClipCells.H`). The
   crossing of an edge is found by regula falsi and bisection on the level set; a crossing
   found nearer an end than `tMin` (half `snapFraction`) was handed to the fallback for an edge
   whose crossing was not found: a golden section on the distance to the surface along the whole
   edge. That distance has more than one minimum along an edge that passes a corner or a second
   surface, and the section went to the wrong one: a cut point 9 mm off the far field (the
   crossing 4 mm from the far end of a grid edge of 45 mm, where the layers of a body end at the
   far field), a corner of the bar's wall 3.4 mm inside the bar (the crossing 0.6 mm from the
   near end of an edge of 15 mm). Neither is a fault of the layers, and the rounds thinned them
   there for nothing. Now a crossing found that near an end is taken `tMin` from the end, as near
   it as allowed, and the fallback starts from the best of 17 points along the edge and searches
   between that point's neighbours. On the bar the 3.2 mm dent went; on the sphere at 1.1 trimmed
   (J0) the 9.1 mm lump at the far field.
2. **The retreat goes on until nothing stands off** (`nextLayerRetreat` in `cutCellMesher.C`,
   the wall check in `cartesianMeshGeneratorFinalise.C`, `boundaryLayers/retreatClear`):
   - Every column the final repair absorbs counts, and every face of the outer edge without a
     column that stands off the wall by a twentieth of its size (before a tenth).
   - The wall check hands over every wall face off the surface by more than a twentieth of its
     size and of the layers' thickness (before 0.15 of the layers' thickness), also on a patch
     without layers next to a wall with them, noted at the nearest point of the layered wall.
   - A place that fails within the reach of a place thinned in a round before (its own radius
     and a cell) gets the layers thinned to a fiftieth within three quarters of a cell of it,
     growing back by `knifeEdgeSlope` beyond (`rtClear` in `cutSurfaceData.H`). So does a face
     without a column, or an absorbed column, lower than the layers thinned to a tenth: its lump
     is as high as the layers there, and a tenth cannot lower it. A lump of the wall check that
     low is thinned to a tenth first: it is as high as whatever puts the wall there, and that
     goes down with the layers.
   - Where the wall check finds a lump as high as before at a place the layers were thinned or
     taken down at, the layers do not put the wall there (the cut does: a seam, a corner the grid
     cuts off). They are given back there, and the place is remembered so that no later round
     thins them there again (log: "the layers are given back at N places where taking them away
     or thinning them did not move the wall").
   - A lump of the wall check higher than the layers asked for there (by a quarter) is no failure
     of the layers: a face without a column stands as high as the layers at most. Where the mesh
     before had no such lump and it stands within the reach of places the last round thinned the
     layers at towards lumps under half its height (their radius, the slope back to the full
     layers, half a cell), that thinning made it: the cut does not follow the layers into so narrow
     a dip. Those places are given back and remembered, and from then on no place is thinned at
     whose thinning would reach the lump; where the lump stays, every place within its reach is
     given back, of whichever round (log: "that thinning made them", "within reach of a lump that
     thinning the layers made"). Of two meshes the one with fewer such lumps is the better, before
     the count of faces off.
   - The rounds stop when the wall check finds nothing (log: "nothing stands off the surface on
     or near the walls with layers any more") or a round changed nothing, the same places noted
     after it as before (log: "the last round changed nothing on the walls"), up to
     `retreatFromFailedColumns`, now 6 by default (2 with `retreatClear no`) and up to 12. If the
     last mesh is worse than one before (more
     faces off farther than the layers are thick, or as many and more faces handed over, or as
     many and the farthest point farther), the best is made once more.
     A round that makes the wall far worse is taken back as before, with the bar raised to five
     times the faces and 200 more: a round that takes layers down can leave as many small faces
     off as it mends.
   - With the layers thinned to a fiftieth the retreat refines no cells at a place that fails
     again (it does at the thinnest places, as before).
   `retreatClear no` gives the retreat of the twelfth round.
3. **The cap of a layered wall in front of the wall** (`regionPlane` in `cutLinePoints.H`). The
   plane that stands in for the layers' outer edge near a point is the nearest point of the wall
   moved out by the layer thickness, along the way from that point to the point asked. A
   junction point of the outer edge and a wall without layers is found in steps from point to
   point, and a step can go behind the wall; the plane then lay behind the wall, as far as the
   layers are thick. The side is now taken from the pseudo-normal of the nearest feature, which
   faces the domain, and the plane is put in front of the wall. Measured on 71 of the stress
   meshes: 68 the same, three with 1 to 10 percent fewer faces off, the farthest point as far or
   nearer (the sphere at 0.8 trimmed with five and with 12 layers: 338 to 336 faces, 9.9 to
   9.6 mm, and 878 to 832; the NACA 0012 with a target thickness: 269 to 243).

### What went wrong on the way

**Taking the layers away.** The first versions took the layers away, none at all, where
thinning to a tenth had not helped: in a radius from the lump's height growing by doubling,
then by two cells, then 1.5 cells round each failure and one more each time it failed again,
every failure on the slope counted for the place. Every lump went on the junction variants, and
with them up to nine tenths of the layers round the ring where the body meets the far field
(coverage of the body, faces off and the farthest point):

| case | before | 1 | 2 | 3 | 4 | 5 | 6 |
|---|---|---|---|---|---|---|---|
| user's bar | 62, 4 mm, 95.0 % | 4, 0.64 mm, 39.1 % | 25, 0.77 mm, 90.1 % | 2, 0.64 mm, 92.7 % | 23, 3.4 mm, 93.7 % | 31, 2 mm, 93.7 % | 59, 3.2 mm, 94.9 % |
| sphere at 1.1 t, J0 | 38, 9.1 mm, 89.2 % | 0, 14.5 % | 0, 26.0 % | 0, 62.3 % | 0, 81.8 % | 0, 81.3 % | 42, 9.1 mm, 86.8 % |
| leaning bar u, J1 | 82, 45 mm, 92.3 % | 0, 75.7 % | 34, 1.1 mm, 69.1 % | 14, 2.4 mm, 79.9 % | 14, 2.9 mm, 82.5 % | 113, 8.9 mm, 88.0 % | 0, 90.1 % |
| sphere at 1.1 t, J1 | 118, 9.1 mm, 84.8 % | 0, 31.3 % | 10, 0.11 mm, 36.0 % | 0, 47.4 % | 26, 9 mm, 65.4 % | 61, 8.9 mm, 71.6 % | 66, 9.1 mm, 83.3 % |
| sphere at 1.1 u, J2 | 35, 2.3 mm, 96.0 % | 0, 9.5 % | 0, 28.7 % | 14, 0.62 mm, 38.0 % | 0, 83.0 % | 14, 0.77 mm, 82.8 % | 0, 96.1 % |
| sphere at 0.8 t, J0 | 390, 20 mm, 96.4 % | 18, 2.4 mm, 69.7 % | 50, 4.9 mm, 83.0 % | 24, 2.4 mm, 82.6 % | 11, 1.8 mm, 86.6 % | 171, 15 mm, 88.2 % | 364, 14 mm, 96.7 % |

(1: a radius doubling each time; 2: lumps over 0.15 of the layers only, the radius growing by
two cells; 3: lumps over a twentieth, 1.5 cells round each failure and one more each repeat;
4: three quarters of a cell round each failure, faces without a column and absorbed columns
counted, the places where it did not help given back; 5: the rounds stop on a clean mesh, the
best one made again; 6: a fiftieth instead of none.) Taken away three quarters of a cell round
each failure (4, 5), the ring then stood off the surface where the cut alone met it, up to
23 mm on cells of 45 mm, and the rounds went on after a clean mesh: without layers the cut
meets the wall itself, and along a junction with a wall without layers it stands off by up to a
cell where the columns stand on it. A fiftieth (6) keeps the columns and gives back the
coverage; what it left at the sphere at 1.1 (42 faces, 9.1 mm) was the cut point of change 1.

**Thinning a lump of the wall check to a fiftieth at once.** The first version of the "lower
than a tenth" rule took lumps of the wall check too. On the swept wing with the J2 layers (15
layers 75 mm thick in cells of 7.8 mm at the knife trailing edge) two such lumps 3.8 mm high
thinned to a fiftieth at once left the wall 2.7 mm beyond the edge (55 faces), where thinning
them to a tenth had left nothing off the surface; with the J1 layers 128 faces up to 1 mm. The
rule now takes faces without a column and absorbed columns only: both wings have no face off.

**Refining where the layers fail again.** Letting the retreat refine the cells at a place that
fails again also with `retreatClear` took the last lumps of 0.02 to 0.05 mm off two blade cases
(`blade_through_side_plane` with the J1 and J2 layers) and made the fans in blocks with the J1
layers run past the 30 minutes (the rounds were done at 3.8 mm, then the quality loop worked on
the refined cells), and the same with the J2 layers 22 minutes for 10. Left out.

**A check of the grid points' push.** Grid points near the surface are pushed off it by up to
`snapFraction` of the local size. A check that a push does not land where the cut's level set has
the other side (taking a shorter push, three quarters to none, where it does) was in the build
that found the cut point of change 1. Measured with and without on the whole set, it made two
lumps of its own (1.2 and 1.6 mm on the sphere at 0.9 and at 1.0 untrimmed, J0) and changed the
rest little. Left out.

**Lumps the thinning made, on a rotor.** Rotor 37 without a tip gap (layers on every wall, five
layers 0.45 mm thick in cells of 1 mm at the blades) came out worse than with the twelfth round's
build: 301 boundary faces off the surface, the farthest point 0.94 mm, against 286 and
0.29 mm. The strict wall check handed over lumps 0.03 mm high where the blade's
trailing edge runs towards the hub, the first round thinned the layers to a tenth towards them,
and the next mesh stood 0.94 mm off the surface right there, twice the layers' thickness and
nearly a cell: the thinning's dip is a cell wide, too narrow for the cut to follow. The lump
stayed through six rounds. The places that made it were small lumps, under a fifth of the
layers, which the rule "a lump as high as before at a place thinned at" never gives back; the
rounds after it thinned to a fiftieth next to the lump and gave that back, not the tenth that
made it; and a fiftieth thinned again next to it the round after made it anew. Three more such
lumps came in the rounds after (0.78, 0.93 and 0.58 mm). And the last three rounds made the same
mesh: faces without a column a fiftieth of the layers high at the leading edge, in cells of
0.125 mm, were thinned towards once more each round. With the rules above all four lumps went
in the round after each came, and the rounds stop on the first that changed nothing: 280
boundary faces off, the farthest point 0.31 mm (wall points more than 0.1 mm off: 6 at 3 places,
against 29 at 3 places with the twelfth round's build and 38 at 9 places before these rules),
after five rounds and one that changed nothing, in 2 min 12 s alone with 16 threads (the twelfth
round's build: 1 min 7 s, four passes).

**Leaving out a place thinned to a fiftieth at the same spot.** The first way to stop the
repeating rounds left out a face that fails where a round before thinned the layers to a
fiftieth within a quarter of a cell, or anywhere in such a place with the lump no higher than
0.03 of the layers. It changed five of the 74 stress meshes, one for the worse: the sphere at 1.0
untrimmed with the J2 layers went from none to 4 faces off up to 14 mm. There faces without a
column 2.6 to 31 mm high (a fiftieth of the layers is 2.7 mm) stood inside places thinned to a
fiftieth: the cut, in cells of 45 mm, did not follow the layers into the dip, and a fiftieth again
a little off the first widened the dip until it did. The rounds now stop when a round changed
nothing instead.

### Results

The 74 meshes: boundary faces off the surface, the farthest point and the share of the layered
walls the layers cover, in release 2.0.0, with the build before this round and now; the plain cut
of the same geometry without layers last:

| case | release 2.0.0 | before | now | without layers |
|---|---|---|---|---|
| user's leaning bar | 1154, 39 mm, 80.0 % | 62, 4 mm, 95.0 % | 29, 0.79 mm, 95.0 % | 83, 8.1 mm |
| user's sphere | 1973, 30 mm, 81.3 % | 0, 96.5 % | 0, 96.1 % | 98, 4.6 mm |
| leaning bar u, J1 | 101, 37 mm, 90.4 % | 82, 45 mm, 92.3 % | 0, 90.2 % | 42, 37 mm |
| sphere at 1.0 u, J1 | 2848, 46 mm, 79.5 % | 14, 4.1 mm, 95.0 % | 0, 95.2 % | 39, 20 mm |
| sphere at 1.1 u, J1 | 3149, 66 mm, 69.9 % | 51, 13 mm, 93.5 % | 0, 92.8 % | 0 |
| sphere at 1.1 t, J1 | 101, 29 mm, 96.4 % | 118, 9.1 mm, 84.8 % | 56, 2.6 mm, 84.7 % | 37, 14 mm |
| sphere at 0.8 t, J1 | 1217, 89 mm, 89.2 % | 950, 16 mm, 95.1 % | 832, 13 mm, 95.0 % | 44, 27 mm |
| propeller, J1 | 4589, 80 mm, 77.1 % | 1794, 21 mm, 87.9 % | 14, 0.36 mm, 92.4 % | 2383, 1.3 mm |
| propeller, J2 | 5752, 80 mm, 73.3 % | 5460, 30 mm, 79.1 % | 286, 6 mm, 87.4 % | |
| NACA 0012 to a target thickness, J1 | 1228, 23 mm, 45.9 % | 1112, 22 mm, 41.4 % | 243, 2.1 mm, 47.4 % | 0 |
| swept wing, J1 | 23, 4.5 mm, 98.7 % | 23, 4.5 mm, 98.8 % | 0, 98.6 % | 264, 5.5 mm |
| swept wing, J2 | 464, 49 mm, 92.4 % | 0, 98.4 % | 0, 98.4 % | |
| blade into a sharp corner, J2 | 99, 0.6 mm, 98.1 % | 99, 0.6 mm, 98.1 % | 0, 98.3 % | 93, 0.37 mm |
| blade on a hub seam, J2 | 1770, 9.6 mm, 50.6 % | 29, 0.076 mm, 97.5 % | 0, 97.7 % | 0 |
| fans in blocks, J1 | 5339, 102 mm, 67.1 % | 893, 14 mm, 96.7 % | 2449, 7.9 mm, 96.6 % | 124, 5.4 mm |
| fans in blocks, J2 | past 30 minutes | 688, 15 mm, 98.1 % | 2235, 8.2 mm, 97.1 % | |
| all 74: without a face off | 13 | 36 | 48 | |
| all 74: faces off, the farthest | 95 110, 474 mm | 19 146, 44.5 mm | 13 374, 14.4 mm | |
| all 74: meshing time | 2382 s and one past 30 min | 2257 s | 3382 s | |

(J1 and J2 as in the stress set above; t and u the twelfth round's trimmed and untrimmed surfaces.
The coverage is the layer report's for the first layered patch.) The rounds taken now: none on 30
meshes, one or two on 26, three to five on 14, all six on 4 (both fans in blocks; the sphere at 0.8
trimmed with the J2 layers and at 1.1 untrimmed with the J1 layers); before, with two
allowed, none on 37, one on 14, two on 23. Of the 26 meshes with a face still off, every face on a
mesh with more than one patch lies within one and a half cells of a line where two patches meet
(`offclass.py`); the meshes of one patch are the fans in blocks and the propellers. The mesh
quality is as before on all but the fans in blocks (below): on the other 72 the largest
non-orthogonality rises by 2.6 degrees at most (the flat plate with the J1 layers, 74.9 to 77.5)
and passes 80.5 degrees on none where it did not before but the blade on a hub seam with the J2
layers (80.0 to 81.1); their faces over 70 degrees go from 10 070 to 8657 in all.

### Checks

- **Regression** on OpenFOAM 13 and 14: 22 of the 39 cases are identical to their goldens. The 17
  others stay within the tolerances (volume 0.1 %, patch areas 1 %) with no failed mesh check, and
  their goldens are updated. The boundary audit of each against the build before and release
  2.0.0 (`aud13cmp.txt`, the largest distance of a face, sampled inside it, from its own patch and
  from any patch): on no patch of the 17 is a face farther from the surface than before. On 15
  every patch keeps both distances (to 0.001 mm), and the boundary keeps its components and its
  open and non-manifold edges. On `flat_plate_offset_layers` the plate's faces come from 2.98 to
  0.68 mm of the plate at most and the run-in's from 0.76 to 0.23 mm (release 9.1 and 0.29 mm),
  its largest non-orthogonality goes from 64.0 to 69.2 degrees; on `box_fans_in_blocks` the
  body's faces from 5.88 to 5.04 mm (release 51 mm), with 92 791 cells instead of 90 908, 95 open
  edges instead of 101 and 48 non-manifold instead of 49. `layer_rows_airfoil_cut_cells` (legacy
  layers, no retreat) gets three faces over 70 degrees at its sharp trailing edge, the largest 76.9
  degrees (67.8 before, 70.3 in release 2.0.0), the wall the same: meshed with the builds just
  before and just after change 1 (`attr13/`), it is change 1's doing. None of the 39 logs has the
  lines of a lump the thinning made or of a round that changed nothing, and the 17 meshes are the
  same by boundary audit with and without those two rules (`aud13r4cmp.txt`).
- **Robustness** on six paths (216 runs): the same verdicts as with the twelfth round's build, 195
  good (release 2.0.0: 166). 20 runs change, all on the cut paths, and by the wall check of their
  last pass none has the wall farther off but one: the hole in a surface with layers keeps 14
  faces off instead of 19, the farthest 33.6 mm instead of 32.6. The notch of 10 degrees with
  layers has 56 770 cells instead of 80 345 (the retreat refines no cells where it thins to a
  fiftieth), 5 faces over 70 degrees instead of 89 and 200 faces off instead of 488 (32 mm, as
  before, at the notch's tip); the thin plate with layers has its largest non-orthogonality 69.2
  degrees instead of 80.0, no face over 70 instead of 38; the plate coincident with a boundary 34
  faces off up to 21.7 mm instead of 17 up to 32.2 mm; the long pipe with layers 76 up to 2.8 mm
  instead of 76 up to 5.4 mm. With the final build 211 of the 213 runs that make a mesh are the
  same by checksum as without the rules for lumps the thinning made and for a round that changed
  nothing (`robcmp2.py`); the long pipe with layers, in both triangulations, stops a round earlier
  by the second rule: 76 faces off instead of 84, three meshing passes instead of five.
- **Settings** (`tests/settings/check_settings.py`, with the OpenFOAM 13 build): 51 work, 27 have
  no effect here, 19 have an effect, 2 are not covered, as with the twelfth round's build.
- **Missing walls**: `tests/regression/check_cut_wall_presence.py` passes with the final build.
- **The six large meshes**, the twelfth round's build against this round's (wall points more than
  0.1 mm off the wall patches, `offlist2.py`; meshing passes counted by the wall check):

  | mesh | cells | faces over 70 degrees | wall points off | passes |
  |---|---|---|---|---|
  | propeller, fine cells | 1 780 885, 1 781 561 | 2464, 2467 | 6 at 5 places, the same | 3, 3 |
  | Rotor 37, coarse | 1 028 378, 1 025 927 | 558, 562 | none, none | 4, 5 |
  | Rotor 37, published sizes | 1 277 604, 1 264 497 | 1616, 1706 | none, none | 4, 4 |
  | the same with tip layers | 1 399 628, 1 398 387 | 661, 649 | none, none | 4, 6 |
  | tip layers and a sphere at the trailing edge | 1 403 455, 1 401 043 | 688, 671 | none, none | 4, 5 |
  | Rotor 37 without a tip gap | 816 903, 805 252 | 1763, 1792 | 29 at 3 places, 6 at 3 | 4, 7 |

  The first five, and all 74 stress meshes, are the same by checksum with and without the rules
  for lumps the thinning made and for a round that changed nothing: of all the meshes here those
  rules change Rotor 37 without a tip gap and the long pipe of the robustness suite with layers
  only.
- **Meshing time**, each mesh alone on the machine with 16 threads (`time13.sh`): Rotor 37 with
  tip layers 4 min 8 s instead of 2 min 41 s (six passes instead of four), Rotor 37 without a tip
  gap 2 min 12 s instead of 1 min 7 s (seven instead of four), the same meshes as in the runs
  above. Times taken while other runs shared the machine say little: the same mesh of Rotor 37
  with tip layers, byte for byte, took 8 min 55 s in one such run and 11 min 40 s in another.
- **Topology** of meshes that use the new rules (the user's two, the leaning bar untrimmed with
  the J2 layers, the sphere at 0.8 trimmed with the J1 layers, the propeller and the fans in blocks
  with the J1 layers, `bar_leaning_thick_layers`, `box_fans_in_blocks`,
  `flat_plate_offset_layers`): no cell with a singular least-squares gradient (`lsq2.py`) and no
  open cell (`opencell.py`). Edges of the boundary not in exactly two boundary faces
  (`nmedge.py`): none on the user's meshes, the leaning bar, the flat plate and the thick-layer
  bar; on the propeller with the J1 layers none instead of 108, on the fans in blocks with them 188
  instead of 91, on the sphere at 0.8 twelve. Patches that the mesh check calls multiply connected
  (shared edge): on 5 of the 74 stress meshes instead of 7 (gone on three, new on the blade on a
  hub seam with the J1 layers); in the regression only `box_fans_in_blocks`, as before.

### Left

- **An acute wedge of flow at a junction.** Where a body meets a wall without layers at an acute
  angle on the flow side (the sphere at 0.8 and 0.9, 41 and 62 degrees; the leaning bar on its
  leaning side), the cut chamfers the wedge's tip at the cell size. That is the cut's doing, with
  or without layers: the same geometries without layers have fewer faces off but a farther point
  (the leaning bar untrimmed 42 faces up to 37 mm, the sphere at 0.8 trimmed 44 up to 27 mm, at
  0.9 79 up to 32 mm). With layers, the sphere at 0.8 keeps 241 to 1088 faces off up to 13.5 mm on
  cells of 45 mm, the sphere at 0.9 with the J2 layers 810 and 895 up to 6.6 mm, the leaning bar
  untrimmed with the J2 layers 468 up to 14.4 mm, the sphere of `sphere_through_curved_boundary`
  649 and 776 up to 7.2 mm, and the wide junction of the twelfth round (the sphere at 1.1 trimmed,
  101 degrees) 32 to 56 up to 2.7 mm. Every face that is still off on the junction variants is
  within one and a half cells of the line where the two walls meet.
- **The floor of a fiftieth.** Where the layers are thinned to a fiftieth and a face of the
  outer edge still gets no column, it stands a fiftieth of the layers off the surface (the
  user's bar: 0.79 mm for layers 40 mm thick, on faces of 20 mm). Thinner than that, the cut
  meets the wall itself, which is worse at junctions and sharp edges.
- **Very thick stacks.** A fiftieth of a stack eight cells thick is a sixth of a cell: the fans in
  blocks with the J1 and J2 layers keep 2449 and 2235 faces off up to 7.9 and 8.2 mm (layers 0.1
  and 0.15 m thick in cells of 12.5 mm, where a twentieth of the stack, the wall check's measure,
  is 5 and 7.5 mm: the rounds run out with 23 and 3 faces above it), and the J2 propeller (layers
  0.3 m thick) 286 faces at 6 mm, a fiftieth. Those meshes also have more faces over 70 degrees
  non-orthogonality where the layers are thinned (the fans in blocks with the J1 layers 918 faces
  up to 82 degrees before, now 1381 up to 87 degrees; with the J2 layers 883 up to 84 before, 1097
  up to 88 now), and the fans in blocks with the J1 layers 188 edges of the boundary in more than
  two faces instead of 91.
- **A sharp trailing edge after change 1.** Taking a crossing near the end of a grid edge at
  `tMin` from the end moves a cut point at the sharp trailing edge of
  `layer_rows_airfoil_cut_cells` (legacy layers): three faces over 70 degrees, the largest 76.9
  (67.8 before, 70.3 in release 2.0.0), the wall the same. Within the mesh check's limits, and not
  looked into further.
- **Meshing time.** A round is a whole meshing pass. The propeller with the J1 layers takes
  five rounds (5 to 18 minutes on two threads), the user's bar five (50 to 82 s).
- Carried over unchanged: the twelfth round's list (a wide junction, layers that lean more than
  `maxLayerSkewAngle` to the wall they run into, a corner of three walls) and those before it.

Scripts (not in the repository): `stress_make.py`, `stress_list.txt`, `plain_list.txt`,
`stress_run2.sh` and `stress_run3.sh` (the set, `SET=` for meshDict entries), `stress_sum.py`,
`offsurf.py`, `cmp3.py` and `final_table.py` (the tables), `offclass.py` (faces off at
junctions or elsewhere), `rounds.py` (the wall check of each round), `unpatch.py`, the
`patch_*.py` of each step, in the author's test folder (not part of the repository).

## Fourteenth round (2026-12-08, later): acute and wide junctions, a corner, the rounds

The thirteenth round left, besides the chamfer of an acute wedge of flow: the sphere at 0.8
through the far field (41 degrees on the flow side), where the layers lean more than
`maxLayerSkewAngle` to the far field, with 241 to 1088 faces off up to 13 mm; the sphere at 0.9
with the J2 layers (810 and 895 faces); the leaning bar untrimmed with the J2 layers (468 faces up
to 14 mm) and the sphere of `sphere_through_curved_boundary` with the J1 and J2 layers (649 and
776 faces up to 7.2 mm); the wide junction, the sphere at 1.1 trimmed (101 degrees), 32 to 56
faces up to 2.7 mm with only 83 to 89 % of the sphere covered; the rounds of the retreat that the
junction variants take (66 on the 38 junction and user meshes); the corner of `blade_on_hub_seam`,
where the column at each corner of the hub had no height; and, from before, the ends of the
propeller's blade roots and the faces off at the shroud of Rotor 37 without a tip gap. The same 74
stress meshes as in the thirteenth round, measured the same way, and variants of
`blade_on_hub_seam` for the corner.

### The changes

1. **A junction hair across a gap** (the hairs of the outer edge in `cutLayerColumns.H`). A point of
   the outer edge on a wall without layers that the layered wall runs into keeps its hair in that
   wall, down to the line where the two meet (twelfth round). Not where the nearest layered wall
   keeps clear of that wall (`keepClear`, the rule for walls that face each other across a gap):
   such a point was taken for one across a gap, its own foot. Where two walls meet at an acute
   angle they face each other across the wedge between them, which narrows to the line where they
   meet, and the gap rule holds there: every point of the outer edge on the far field near the ring
   was its own foot, the columns there had no height, and their wall faces stood off as a ramp all
   round the ring. Now the to and fro of `junctionFoot` decides: where the two walls meet below the
   point its hair is kept in the wall, gap rule or not; across a real gap they do not meet. The log
   line of junction hairs says how many lie on a wall the layers keep clear of elsewhere ("(N of
   them on a wall the layers keep clear of elsewhere, across a gap: the two walls meet below
   them)"). The leaning bar untrimmed with the J2 layers: 468 faces off up to 14 mm to 18 up to
   0.47 mm; the sphere at 0.9 with the J2 layers, trimmed and untrimmed, 895 and 810 faces to none.
2. **The lean of a junction hair** (`junctionFoot`). A hair kept in a wall without layers lies in
   that wall, so it leans from the layered wall's normal by as much as the two walls are from
   square: 9 to 12 degrees where they meet at 80 to 100 degrees, 49 where they meet at 41. It was
   taken only within `maxLayerSkewAngle` (45 degrees) of the normal, so at the sphere at 0.8 every
   hair was refused and the points were their own feet again. The limit is now 80 degrees, or
   `maxLayerSkewAngle` where that is larger (`CFMESH_JUNCTION_LEAN` sets another, for tests); a
   column whose layer cells would lean more than `maxLayerSkewAngle` is still made as one cell, as
   before. The to and fro between the two walls may take 400 turns instead of 40: each turn closes
   in by the square of the cosine of the angle between them, by 0.88 at 20 degrees. With change 1,
   the sphere at 0.8 trimmed, with the three layer settings: 336, 832 and 1088 faces off up to 9.6,
   13 and 13 mm to 16, 62 and 119 up to 0.67, 5.5 and 6 mm; untrimmed 241, 579 and 723 to none, 24
   and none; `sphere_through_curved_boundary` with the J1 and J2 layers 649 and 776 faces to 25 and
   20.
3. **A rim beside a wall that goes on under the layered one** (the rim test in
   `cutDistanceField.H`). An open edge of a layered wall whose nearest bare wall falls away behind
   it, and it behind that wall, is a sharp convex edge, a rim, and the layers thin to nothing
   before it (`rimClearCells`, eleventh round). Where the sphere at 1.1 and the far field are
   trimmed against each other, the far field goes on a little under the sphere's edge, in the solid
   and facing out of the flow, as near to the edge as the far field beside the sphere, which faces
   the flow. Taken with such a piece, six trim edges were rims, the layers thinned to nothing beside
   them, and the first pass left 28, 109 and 73 faces off up to 11 to 16 mm with the three layer
   settings (32, 56 and 55 up to 2.7 mm after the rounds). An edge is now a rim only if it is
   convex with every bare triangle as near as the nearest (log: "N open edges of a layered wall look
   like a sharp convex edge with the bare wall nearest to them but meet another bare wall there as
   closely that they do not ...: not taken for a rim"). The sphere at 1.1 trimmed: no face off with
   any of the three settings, the share of the sphere covered 88.9, 84.7 and 82.6 % to 97.8, 94.6
   and 93.3 %; with five layers no round of the retreat (two before), with the J1 layers four
   instead of two, none with changes 5 and 6.
4. **The corner of a layered floor, a flat boundary and a wall without layers that is not one
   plane** (`cornerFoot` in `cutLayerColumns.H`). In `blade_on_hub_seam` the hub has layers, the
   inlet and outlet are flat boundaries and the box's sides and top are one wall without layers. A
   point of the outer edge at a corner of the hub lies in the plane of the inlet or outlet and on
   the sides; a junction hair needs a point in no flat boundary, so it was its own foot: the corner
   column had no height, and the lowest point of the mesh on each of the four corner lines stood
   0.9 to 1.6 mm up them with the case's own layers, 8.5 to 9.1 mm with the J1 layers, 12.6 to
   12.8 mm (one 1.7 mm) with the J2 layers: the corner cut off. Now such a point's hair runs along
   the line where the plane and the wall meet, down to the layered wall: the foot is found by
   going to and fro between the three, and taken if the hair rises within the lean of change 2 and
   runs along that wall (its middle within a tenth of its length of it). Its levels lie on that
   line. Log: "N points of the layers' outer edge lie in a flat boundary and on a wall without
   layers that is not one plane: their hairs run along the line where the two meet, down to the
   layered wall". The mesh reaches all four corners of the hub with all three layer settings. On
   three variants of the case (the sides leaning in by 15 degrees; sides and top one curved wall
   that meets the hub at 120 degrees; the outlet leaning back by 16.7 degrees), each with the
   case's layers and the J1 and J2 layers, and on the case itself, the nearest point of the mesh to
   each corner of the hub was 0.7 to 3.3 mm off, now on it; the leaning sides with the J2 layers
   had 30 faces off up to 0.15 mm, now none.
5. **The side of a column in a wall its hairs are kept in** (`sideFaces`). Where the layers' join
   failed and a column is made of single faces, its side between two hairs kept in a wall without
   layers is part of that wall and was made as strips, one face per layer. Those at the top and the
   bottom of a cell as high as the whole stack lie far to the side of the cell's centre (skewness
   15 to 20), and the final repair took the cell into the wall: 3 of the 4 places the first pass of
   the sphere at 1.1 with the J1 layers could not keep. It is now one face with every point of the
   two hairs, as on the layered wall itself. First pass, without the retreat: the sphere at 1.1
   with the J1 layers, trimmed and untrimmed, 75 faces off to 24 each; the sphere at 0.8 trimmed
   with the J1 and J2 layers 267 and 207 to 226 and 143.
6. **The depth of a column at a junction, in the final repair** (`pitDepthOf` in
   `cutCellRepair.H`). A whole column counts as a large cell, removed only when nothing else mends
   it (thirteenth round); a cell is such a column when it reaches from its wall faces as far as
   the layers are thick (or twice the root of its wall area). A column at a junction has wall
   faces on the layered wall and on the wall its side lies in, and with all of them its normal and
   reach were taken across its side: 85 mm high, it counted as a pit 10 to 20 mm deep, and the
   final repair took it into the wall at 1.01 times a target, the sides of the columns round it
   left standing in the flow. Now only its faces on a layered wall count. First pass: the sphere
   at 1.1 with the J1 layers 24 faces to none, trimmed and untrimmed; untrimmed with the J2 layers
   143 to 78.

### What went wrong on the way

**Raising `maxLayerSkewAngle` instead.** With the thirteenth round's build and the angle at 60 or
75 degrees the sphere at 0.8 kept 240 to 1014 faces off, and the sphere at 0.9 with the J2 layers
and the leaning bar untrimmed with them all theirs (895, 810 and 468): their points were taken for
points across a gap (change 1) before the lean was looked at. With change 1 and the angle at 75 the
sphere at 0.8 came to 0 to 130 faces, much as with the limit of change 2 (0 to 119); but the angle
also bounds the lean of every layer cell, so the junction's limit is its own and the setting keeps
its meaning.

**A worse mesh after change 5.** The sphere at 0.8 trimmed with the J2 layers has a better first
pass with change 5 (207 faces off to 143), but the rounds after it end worse: 155 faces off instead
of 119, the farthest point the same 6 mm. Not looked into further; kept for what change 5 does
elsewhere.

### Results

The 74 meshes: boundary faces off the surface, the farthest point and the share of the layered wall
the layers cover, in release 2.0.0, with the thirteenth round's build and now; the plain cut of the
same geometry without layers last, for the meshes whose count of faces off changed:

| case | release 2.0.0 | before | now | without layers |
|---|---|---|---|---|
| sphere at 0.8 u, J0 | 1308, 74 mm, 71.2 % | 241, 7.4 mm, 97.9 % | 0, 97.7 % | 93, 18 mm |
| sphere at 0.8 u, J1 | 1627, 75 mm, 73.4 % | 579, 7.9 mm, 96.2 % | 24, 5.7 mm, 96.2 % | |
| sphere at 0.8 u, J2 | 1807, 120 mm, 72.8 % | 723, 7.9 mm, 96.3 % | 0, 95.3 % | |
| sphere at 0.8 t, J0 | 655, 28 mm, 94.4 % | 336, 9.6 mm, 96.6 % | 9, 0.84 mm, 95.4 % | 44, 27 mm |
| sphere at 0.8 t, J1 | 1217, 89 mm, 89.2 % | 832, 13 mm, 95.0 % | 61, 5.5 mm, 95.3 % | |
| sphere at 0.8 t, J2 | 1082, 33 mm, 89.4 % | 1088, 13 mm, 92.0 % | 155, 6 mm, 92.6 % | |
| sphere at 0.9 t, J2 | 834, 27 mm, 92.5 % | 895, 6.6 mm, 92.0 % | 0, 93.2 % | 79, 32 mm |
| sphere at 0.9 u, J2 | 4805, 130 mm, 67.5 % | 810, 5.7 mm, 95.9 % | 0, 95.2 % | 4, 6.1 mm |
| sphere at 1.1 t, J0 | 72, 33 mm, 79.9 % | 32, 1.7 mm, 88.9 % | 0, 97.8 % | 37, 14 mm |
| sphere at 1.1 t, J1 | 101, 29 mm, 96.4 % | 56, 2.6 mm, 84.7 % | 0, 95.7 % | |
| sphere at 1.1 t, J2 | 337, 130 mm, 85.6 % | 55, 2.7 mm, 82.6 % | 0, 94.8 % | |
| leaning bar u, J2 | 749, 43 mm, 86.0 % | 468, 14 mm, 94.5 % | 18, 0.47 mm, 94.9 % | 42, 37 mm |
| `sphere_through_curved_boundary`, J1 | 3226, 82 mm, 70.9 % | 649, 7.2 mm, 96.1 % | 25, 2.4 mm, 95.3 % | 60, 24 mm |
| `sphere_through_curved_boundary`, J2 | 4900, 82 mm, 68.7 % | 776, 6.4 mm, 95.4 % | 20, 3.3 mm, 96.3 % | |
| user's leaning bar | 1154, 39 mm, 80.0 % | 29, 0.79 mm, 95.0 % | 0, 95.0 % | 83, 8.1 mm |
| all 74: without a face off | 13 | 48 | 56 | |
| all 74: faces off, the farthest | 95 110, 474 mm | 13 374, 14.4 mm | 5667, 8.2 mm | |
| all 74: rounds of the retreat | | 122 | 90 | |
| all 74: meshing time | 2382 s and one past 30 min | 3382 s | 3156 s | |

(J0, J1, J2, t and u as in the thirteenth round. The farthest point of all, 8.2 mm, is on the fans
in blocks with the J2 layers, as before. The coverage rose on others too: the twisted wall with
the J2 layers 85.7 to 89.0 %, the leaning bar untrimmed with the J1 layers 90.2 to 92.8 %.) The
rounds the retreat takes, on the 38 junction and user meshes: 66 with the thirteenth round's
build, 57 with changes 1 and 2, 57 with 3 and 4, 45 with 5 and 39 with 6. The sphere at 1.1
trimmed and untrimmed with the J1 layers takes none instead of 2 and 6, the user's bar 2 instead
of 5, the sphere at 1.1 untrimmed with the J2 layers 1 instead of 3; the sphere at 0.8 untrimmed
with the J1 layers 6 instead of 4. Of all 74: none on 35 meshes (30 before), one or two on 29
(26), three to five on 7 (14), all six on 3 (4: both fans in blocks and that sphere). The faces
over 70 degrees of non-orthogonality go from 11 135 to 11 355 in all, on the 38 junction and user
meshes from 1474 to 1641, most where the layers now stand at the junction (the sphere at 1.1 with
the J1 layers 4 and 6 to 27 and 45, trimmed and untrimmed; the sphere at 0.8 untrimmed with the J2
layers 26 to 101); the largest non-orthogonality passes 80.5 degrees on one mesh more than before,
the sphere at 0.8 trimmed with the J1 layers (80.3 to 81.0).

### Checks

- **Regression** on OpenFOAM 13 and 14: 35 of the 39 cases are identical to their goldens. The 4
  others stay within the tolerances with no failed mesh check, and their goldens are updated
  (`aud14cmp.txt`, the boundary audit against the thirteenth round's final build and release
  2.0.0): `blade_on_hub_seam` has its floor's faces from 0.94 mm of the floor to none and the
  inlet, outlet and sides with their area (within 0.001 %; the floor 0.08 % short instead of 0.02
  %); `bar_leaning_thick_layers` keeps the same largest distances, and its retreat needs one round
  instead of two (the layers cover 92.8 % of the bar instead of 90.2, its readme says how);
  `bar_leaning_through_curved_boundary` and `sphere_through_curved_boundary` keep every distance
  and area, with 14 and 6 fewer boundary faces. Two new cases with golden entries for both
  versions: `sphere_acute_junction` (the sphere at 0.8 untrimmed with five layers: 241 faces off
  up to 7.4 mm before, none now) and `sphere_wide_junction_trimmed` (the sphere at 1.1 trimmed
  with five layers: 32 faces off up to 1.7 mm and 88.9 % covered before, none and 97.8 % now),
  both meshed by the regression as in the stress set.
- **Robustness** on six paths (216 runs): the same verdicts as with the thirteenth round's final
  build, 195 good. 209 of the 213 runs that make a mesh are the same by checksum (`robcmp2.py`);
  the other 4 are the sphere and the chain of two spheres through the curved far field on the two
  paths with layers, with 4 more cells each, the same volume and body area and, as before, no face
  off the surface.
- **Settings** (`tests/settings/check_settings.py`, with the OpenFOAM 13 build): 51 work, 27 have
  no effect here, 19 have an effect, 2 are not covered, as before.
- **Missing walls**: `tests/regression/check_cut_wall_presence.py` passes with the final build.
- **The six large meshes**, the thirteenth round's final build against this round's: four are the
  same by checksum (the fine propeller, Rotor 37 at the published sizes, with tip layers, with tip
  layers and a sphere at the trailing edge). Rotor 37 coarse has 1 025 932 cells instead of
  1 025 927 and 559 faces over 70 degrees instead of 562, Rotor 37 without a tip gap 805 253 instead
  of 805 252 and 1805 instead of 1792, its wall check at the end 278 faces off instead of 280; both
  have the same wall points more than 0.1 mm off the walls (none, and 6 at 3 places) and take as
  many meshing passes (5 and 7).
- **Topology**: no cell with a singular least-squares gradient (`lsq2.py`), no open cell
  (`opencell.py`), no edge of the boundary in more than two boundary faces (`nmedge.py`) and no
  patch the mesh check calls multiply connected on the six regression meshes that changed or are
  new. On the 46 stress meshes that use the new rules (the junction and user meshes, the hub seam,
  the sphere and the bar through the curved boundary and the twisted wall with the J1 and J2
  layers) and the ten corner variants, against their meshes before: no cell with a singular
  gradient and no open cell on any; edges of the boundary in more than two faces none new (the
  sphere at 0.8 trimmed with the J1 layers 12 to none, the leaning sides with the J2 layers 3 to
  none, the others as before); patches called multiply connected one fewer on each of those two.

### Left

- **An acute wedge of flow at a junction.** The sphere at 0.8 keeps faces off after the rounds:
  trimmed 9, 61 and 155 up to 0.84, 5.5 and 6 mm with the three layer settings, untrimmed 24 up to
  5.7 mm with the J1 layers. They lie at the far field, where the join of the layers fails with a
  negative worst face and a regular foot moved by a fan, and where columns merged in a chain are
  invalid (hairs 134 to 177 mm); and at the tip of the wedge the retreat thins the layers where the
  cut cannot follow them. The cut alone chamfers that tip at the cell size (the same geometry
  without layers 44 faces up to 27 mm trimmed, 93 up to 18 mm untrimmed).
- **The ends of the propeller's blade roots.** On the fine propeller 17 wall faces have their centre
  more than 0.5 mm from the blade, the largest 1.73, 1.51, 1.39 and 1.27 mm at the four root ends
  (x = 0.777), the same mesh as with the thirteenth round's build. There the junction of blade and
  hub bends 57 degrees under one face, and the plan of a corner face takes two points of it; a plan
  with three points (in `planFace`) was not tried.
- **Rotor 37 without a tip gap.** 12 boundary faces have their centre 0.10 to 0.27 mm from the walls
  on the flow side, at 4 places (and 4 on the solid side), all cut faces of `blade_2` and the shroud
  that reach across their junction where it is no edge of the surface; the thirteenth round's mesh
  has the same. (The 26 faces quoted for it since the tenth round were not measured again until
  now.)
- **More faces over 70 degrees** where the layers now stand at a junction (above), within the mesh
  check's limits.
- Carried over: the floor of a fiftieth, very thick stacks, the sharp trailing edge after the
  thirteenth round's change 1, and the meshing time of many rounds.

Scripts (not in the repository): `r14/patch_*.py` (each change), `r14/build_a.sh`, `r14/run_*.sh`,
`r14/mk_seamvar.py` and `r14/seamvar_list.txt` (the corner variants), `r14/cornerdist.py` (from each
corner of the hub to the mesh), `r14/nearfaces.py`, `r14/large_f.sh`, `audit14.sh` and
`aud14cmp.py`, `topo14.py`, `newcases14.sh`, `gold14.sh`, `verify_g14.sh`, in the author's test
folder (not part of the repository).
