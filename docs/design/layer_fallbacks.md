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

- Rotor 37, one place on every mesh (two on the coarse one), at 0.18485 0.03259 0.03733:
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
