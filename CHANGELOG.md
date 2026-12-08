# Changelog

## 2.1.0, 2026-12-08

Comparisons with "release 2.0.0" in the entries below and in `docs/design/layer_fallbacks.md`
were made, from its sixth round on, with the build installed on 2026-12-06: 2.0.0 plus the
sliver merge, the first entry below.

### Mesher

- Offset layers: the slivers the cut leaves at the layers' outer edge are merged. Where that
  edge crosses a grid cell near one of its corners, the cut leaves a tetrahedron or a wedge a
  hundredth to a thousandth of the cells beside it. checkMesh counts such faces only with
  `-allGeometry` (volume ratio under 0.01), and a flow solution can fail on them: a propeller
  at 4 million cells blew up at a blade root after 400 to 650 iterations. Once the layer
  columns stand, each cell outside the layers under `boundaryLayers/minOuterCellFraction`
  (new, default 0.05, 0 switches it off) of its largest neighbour outside the layers is
  merged with the neighbouring cell that gives the best merged cell. A cell under a fifth of
  that share merges whenever the result is valid and within the repair's targets, its face
  angles up to 85 degrees; a larger one only where the result is no worse than the two cells
  are, or within half the targets. No layer cell and no wall face is changed. Measured with
  and without: Rotor 37 (840 000 cells), faces with a volume ratio under 0.01 from 12 846 to
  901, largest non-orthogonality 82.6 to 80.0 degrees; the propeller above from 25 048 to
  385, and its flow now runs to a steady state (1 000 iterations, thrust and torque flat over the last 250); a small propeller from 1 553 to
  498, its faces over 70 degrees from 753 to 256; a sphere at 32 cells per diameter, faces
  over 70 degrees from 236 to none; a pipe along the grid, no merge at all. 31 cases with and
  without (9 regression cases, 12 variants of the propeller's layers, cell size and cut
  settings, 10 validation cases) all pass the mesh check; the wall is not moved (boundary
  audit unchanged). It adds a tenth to a fifth to the meshing time where there are thousands
  of such cells. Not mended: slivers in a crease between two walls, where no merge with a
  cell outside the layers is valid (26 cells on that propeller), and a layer stack far
  thinner than the grid (0.18 mm on 6 mm cells), which the mesher already warns about.
  The goldens of the nine offset-layer regression cases changed with it (volume and patch
  areas unchanged); with the setting at 0 they are as before.
- Final repair: a cell with one neighbour and one wall face has that face divided into
  triangles round its centre. The pyramid split off behind a small wall face is such a cell:
  all its sides border the cell it was split from, so a least-squares gradient has two
  directions there and its matrix is singular. Its determinant is rounding error, for about
  one such cell in five exactly zero, and OpenFOAM then stops with a floating-point exception
  before the first iteration (the Simulation tab uses least squares for incompressible flow).
  The propeller above had one such cell, a finer one 28, Rotor 37 with offset layers 10;
  checkMesh does not look for it. The triangles' centres give the missing directions
  (smallest over largest eigenvalue of the matrix 3e-17 before, 0.015 after); the cell and
  the wall keep their shape. The log line "Final repair: N cells with one neighbour and one
  wall face had that face divided" gives the count. Of the 29 regression cases only
  `propeller_offset_layers` has such a cell.
- Offset layers: lumps of wall as high as the layers (seen as the wall coming through the
  boundary layer) are mended, with no setting to choose. Such a lump is left where a column of
  layer cells is removed by the final repair ("absorbed into the wall"), or where a face of
  the layers' outer edge gets no column; a stack thicker than the cells, and layers that roll
  over an edge onto a wall without layers, make them. Three changes. The final repair counts
  a whole column as a large cell and removes it only when nothing else mends it; a cell
  that reaches as far from its wall faces as the layers are thick is such a column whatever
  the direction (the cell of a fan wrapped round a blade's leading edge stands on a small
  wall face at one end and is flat along that face's normal: removed, it left a lump 0.45 mm
  high across the edge). The rule
  that puts the feet of a face in one point is repeated for the faces it leaves with their
  feet in a line. And where a column still could not be built or kept, the place is noted
  and the mesh is made once more with the layers a tenth as thick there, growing back with
  the distance (`boundaryLayers/retreatFromFailedColumns`, new, up to 2 extra rounds by
  default, 0 switches it off; a round is made only while such a place is left). A place at
  a knife edge keeps half a cell of layers: thinner than that the cut cannot take the
  layers' outer edge round the knife and clips it (with a tenth there, a propeller tip came
  out 3 mm short beside a lump of 1.35 mm). The second round is for a place that appears
  where the thinned layers come back to full thickness, a millimetre along the same edge
  (Rotor 37, one place, 45 s). Measured with and without: a propeller with a stack of 4.8 mm
  on 3.1 mm cells, 8 lumps up to 4.87 mm to none (wall points more than 1 mm off the surface
  142 to 0, the largest offset 0.21 mm), 60 to 102 s. Near such a place the layers, the
  first cell included, are thinner than asked. Of the regression cases only
  `box_fans_in_blocks` changes (two columns were removed there: largest wall offset 51 to
  6.3 mm, area error +0.69 to +0.03 %).
- Offset layers: where a layered wall ends at a sharp convex edge with a wall that has no
  layers (the sides of a blade at a tip without layers), the layers thin to nothing and stop
  short of that edge (`boundaryLayers/rimClearCells`, new, default 1.75 cells; from there
  they grow by `knifeEdgeSlope` times the distance). Layers cannot end at such an edge at a
  height: their outer edge would have to turn the corner within less than a cell. Before,
  they rolled over the rim onto the bare wall and the cells beside the roll were removed by
  the final repair, about 1 100 of them along the tip rim of Rotor 37 (tip 15.8 % too
  large); thinned to a tenth at the rim instead, the last faces of the outer edge reached
  across the rim, were taken for wall where they stood, 45 micrometres off, and the sides of
  the last columns stood open: a band of steps along the whole rim. Now, where the layers
  have thinned to nothing the wall is cut like a wall without layers; a face with some
  points on the layers' outer edge and the rest on a wall is the end of the layers, and its
  column a wedge that closes on the wall; and no patch-junction points are made on cut lines
  that start or end on such a wall, so the rim is cut straight across (a bevel of up to a
  cell, as at every edge between walls without layers in a mesh with offset layers).
  Rotor 37 with a tip that has no layers, boundary faces with a point farther from the
  surface than a twentieth of their own size: 12 830 to 293 of 169 000 (coarse), 13 015 to
  274 of 205 000 (published sizes); cells removed by the cut repair 21 to none. Layers on
  the tip as well (`"blade_.*"`) remain the better recipe for the tip gap: they turn the
  rim, and the rim stays sharp.
- The mesher measures its own wall (`cutCell/wallCheck`, new, on). When the mesh is
  finished, every point of every boundary face is measured against the input surface, and
  the log says how many faces have a point farther off than a twentieth of the face's own
  size, the farthest point with its place, and the count by patch; faces that lie on the
  surface but reach across the junction of two walls are counted apart. checkMesh passes a
  mesh whose wall stands off the surface, and every cause so far was found by eye. With
  offset layers, each place where the wall stands off by more than 0.15 of the layer
  thickness is handed to the retreat, whatever put it there (`cutCell/wallCheckRetreat`,
  new, on). About a second on a mesh of 1.8 million cells.
- Offset layers at the corners of the domain (a wall, an inlet or outlet and a periodic
  side meeting): three causes of wall faces as high as the layers there are gone. Beyond a
  flat boundary that is cut exactly the layers are measured from the wall continued
  straight on, not round the edge where the wall stops, so their outer edge no longer
  slopes down to nothing in the cells astride the plane. A face of the outer edge is told
  by the wall nearest each of its points, not by a flat boundary the point happens to lie
  in. And a hair in two flat boundaries at once (inlet and periodic side over a hub) stays
  on the line where they meet; kept in the nearer one only, the corner column leaned 10 to
  20 micrometres out of the other plane and its side became wall. Rotor 37, places more
  than 0.1 mm off the walls: 21 to 2 on the coarse mesh, 8 to 1 with layers on the tip,
  4 to 1 at the published sizes (with the two entries above and the one below).
- Cut cells: where a sharp edge of the walls ends on a flat boundary that is cut exactly (a
  trailing edge that runs out through a side plane), the surface is continued past the plane
  as the two walls of that edge, each in its own plane, and the edge along its own line. It
  was continued as one plane, square to the normal at the edge's last vertex, which is a mean
  of the two walls: a flat wall across the wake. For the wall's own cut that did no harm
  as long as the normal lay between the two walls; with the layers continued past the plane
  (above) a swept wing between two side planes had the wall 20 mm off at its trailing edge
  after the first pass and 6 mm off in the final mesh, where 2.0.0 has 1.5 mm. That case
  now needs one pass and has no boundary face off the surface in the wall check (boundary
  audit: lower side 1.5 mm at most, as in 2.0.0; upper side 1.0 mm, 1.4 in 2.0.0). The log
  line "N flat boundaries are cut exactly" says how many such edge ends there are. Rotor 37
  has 12; its meshes do not change.
- Offset layers: where thinning cannot help, the retreat refines the cells instead
  (`boundaryLayers/retreatRefinement`, new, on). At a sharp convex edge the layers keep half
  a cell; a place that fails there with the layers that thin already gets its cells refined
  one level within three cells of it, in the same round. Rotor 37 with layers on every
  wall: two places on a leading edge 0.14 mm thick in 0.25 mm cells went from 0.125 mm off
  the wall to 0.063 mm, for 1.0 % more cells and no extra round. What that left on Rotor 37
  was one place (two on the coarse mesh), 0.27 mm off (0.40 mm coarse), where a blade runs
  out through a periodic side at 18 degrees a millimetre above the hub. It was taken for a
  matter of cell size (the blade is 0.27 mm thick there, in cells of 1 mm); it was not: the
  next entry.
- Offset layers: a layered wall that leaves through a flat boundary without layers at a
  shallow angle (a blade through a periodic side: Rotor 37, 18.9 degrees). Two changes, the
  second with a setting.
  The foot of a hair kept in a flat boundary now stands on the line where the wall meets
  that boundary. It was found by going to and fro between the wall and the plane, which
  closes in by the square of the cosine of the angle with each turn: at a right angle the
  first step is there, at 18 degrees twelve turns leave a third of the way, and the foot was
  then put into the plane where it stood, off the wall. Rotor 37 at the published sizes had
  247 such feet, the farthest 0.14 mm off the blade (0.3 of the layers); the wall face of
  every column at such a hair has that corner off the wall, the wall check handed the place
  to the retreat, and the thinned layers failed a cell further along in every round. The
  log says how many feet were moved ("N hairs kept in a flat boundary had their foot off
  the layered wall").
  And where the wall leans over the flow (the corner between wall and boundary is the acute
  one), a hair kept in the boundary runs 3.2 layer thicknesses to that line and leans 72
  degrees off the wall's normal, at any thickness: no layers fit in its column, and a thin
  layer cell that ends on the boundary at that angle fails the mesh check's skewness. Where
  the hair would lean more than `maxLayerSkewAngle`, it now stands square to the wall like
  every other, and one closing cell per face fills the wedge between the column's side, the
  boundary and the wall (`boundaryLayers/junctionCells`, new, on). Each closing cell is
  checked before it is built: it must be valid, its boundary faces must pass the mesh check's
  skewness, and its wall face must lie on the wall (over a curved wall that face is divided
  in up to three pieces along the wall). A hair whose closing cell fails stays in the
  boundary with the foot it had, so the worst outcome at any one hair is the mesh as it was.
  Where the wall leans away from the flow nothing changes. The price: along such a junction
  a strip of wall as wide as the layers' thickness over the tangent of the angle carries one
  cell instead of layers, and the closing cells are large faces on the flat boundary.
  Rotor 37, places more than 0.1 mm off the walls: 2 to none on the coarse mesh, 1 to none
  at the published sizes, with layers on the tip, and with a refinement sphere at the place;
  the farthest wall point is 0.065 mm off (120 to 167 hairs stand square, 122 to 170 closing
  cells, their faces at 32 to 34 degrees in the median and 79 at most; area error of the two
  blades that leave through the sides -0.45 to -0.38 % and -0.17 to -0.13 % coarse; no cell
  with a singular least-squares gradient). A flat wall leaving through an inlet at 5, 10,
  20, 30, 40, 44, 46 and 60 degrees, with fine cells, with one layer and with twelve layers
  3 mm thick, a twisted wall (14 to 51 degrees), a sphere through an inlet at 10 (two
  triangulations) and 20 degrees and a wheel cut by a floor at 20 and 35 degrees: 17 cases,
  all pass the mesh check with no wall point more than 0.1 mm off; release 2.0.0 leaves
  points 0.3 to 0.5 mm off in 13 of them and fails the mesh check with the thick layers
  (97 degrees, the wall 3 mm off). Three of the cases are new regression
  cases (`shallow_junction_flat_wall`, `shallow_junction_twisted_wall`,
  `shallow_junction_sphere`); the 30 others are identical to their goldens.
  Not covered: a body that meets, at a shallow angle, a floor without layers that shares its
  plane with a layered flat wall (a wheel on the slip floor beside a no-slip plate). Such a
  floor is not cut exactly, so the hairs there are not kept in it; the wall is 0.5 mm off in
  places (0.8 mm in 2.0.0), and the log's wall check says so.
- Offset layers: a wall face that ran straight across a sharp concave edge between two
  layered walls follows the edge now (`boundaryLayers/cornerCells`, new, on). Along most of
  such an edge - a blade on a hub without fillet, a shaft on a housing - the layers' outer
  edge is divided over it and the layer columns stand in the corner. Beside a sharp convex
  edge (the root of a blade's leading or trailing edge) and where no crossing is found it is
  not: a column there has points on both walls, and its wall face cuts the corner off, a
  skirt round the foot of each blade edge with the wall up to 0.38 mm inside the flow on
  Rotor 37 (layers 0.45 mm) and 1.7 mm on a propeller (layers 4.8 mm). Every point of such a
  face lies on the surface, so the count of wall points off the surface used in the entries
  above does not see them; they are counted here by the face's centre. Release 2.0.0 has
  them too (118 on Rotor 37 at the published sizes).
  The corner under such a face is now a cell of its own: the face becomes an inner face
  between the column's first cell and the corner cell, and the corner cell has one face on
  each wall, divided along the edge, each of the patch of its wall. Hairs and columns do not
  change. Each corner cell is measured before it is made: it must be valid, its boundary
  faces must pass the mesh check's skewness, its faces must lie on the wall, and the face
  towards the column may stand at most 75 degrees off the line between the two cell centres.
  Where it fails, the corner becomes part of the column's cell at the wall, measured the
  same way; where that fails too, the wall face stays as it was, so the worst outcome at any
  one face is the mesh as it was. One rule looks across faces: a corner whose boundary faces
  would meet another corner's along one edge of the wall, with a face that stays between the
  two, is not made either (the mesh check would call that patch multiply connected).
  Six further rules are for the ends of such a corner and for sharp ones. Where the corner
  leaves through a flat boundary (a periodic plane) the corner cell ends on the corner's
  point in that plane, with a face of that boundary; the closing cell of a shallow junction
  beside it (the entry above) follows the corner as well. A piece of the wall face without
  width (its points in one line: the feet on a blade's rim at a flat boundary, or on its
  leading edge next to the edge's foot) is no face, an edge next to it takes its points. A
  face with no room under it, in one plane with the end faces of the corners on its two
  sides, becomes a face inside the mesh. In a corner sharper than about 50 degrees the feet
  of a face stand closer to each other than to the corner: there the corner is looked for up
  to four edge lengths off, with the lines to it on the walls and the feet on its two walls.
  And a corner that is no cell alone, nor part of its column's cell, is one cell with the
  corner next to it where the two together pass.
  Wall faces with the centre more than 0.1 mm inside the flow, before and after: Rotor 37
  coarse 83 to none, at the published sizes 101 to none, with layers on the tip 83 to 4, with
  the refinement sphere 81 to 4 (86 to 124 faces follow the edge per mesh, none or one
  stays). Rotor 37 with the blades through the casing instead of a tip gap, where a blade
  meets the casing at about 40 degrees: 268 to 26 (388 follow, 24 stay). The propeller, faces
  more than 0.5 mm inside the flow: 38 to 18, and the five faces 1.6 mm off at the corner
  between shaft and housing are gone. All six meshes pass the mesh check with no open cell,
  no boundary edge in more than two boundary faces and no cell with a singular least-squares
  gradient; the largest non-orthogonality stays at the repair's ceiling of 80 degrees, there
  are 1 to 22 more faces over 70 degrees per mesh (of 558 to 2464), and the cell counts are
  within 0.5 %. In the boundary audit of Rotor 37 at the published sizes the largest distance
  of a wall face from the surface goes from 0.36 to 0.05 mm on the hub and from 0.30 to
  0.06 mm on a whole blade.
  Regression on OpenFOAM 13 and 14: 31 of 33 cases identical to their goldens. The two with
  such a junction change: `blade_on_hub_seam` (24 corner cells; faces across the junction
  more than 0.1 mm inside the flow 32 to 2, the farthest 1.01 to 0.32 mm; largest
  non-orthogonality 67.2 to 73.6 degrees; all wall faces now lie on the wall of their patch,
  10 did not, which moves the area error of the blade from -1.0 to -1.5 % and of the hub
  from -0.2 to +0.3 %) and `propeller_offset_layers` (9 faces follow the edge). Two cases
  are new: `blade_through_side_plane` (a blade on a floor through two side planes at 20
  degrees: no wall face more than 0.1 mm off, release 2.0.0 has 13, up to 0.48 mm) and
  `blade_leaning_sharp_corner` (a blade leaning over its floor at 40 degrees: 2 faces,
  release 2.0.0 has 71). Robustness: 54 of 56 runs good; the two others are the notch of 10
  degrees with layers, which this entry does not touch (see Tests below).
  What stays: on Rotor 37 with layers on the tip one place at the foot of a blade's leading
  edge, where neither cell is valid (4 faces of 0.11 to 0.15 mm); with the blades through
  the casing 26 faces in 6 places, 0.1 to 0.27 mm, 16 of them at two places where the layers
  themselves failed; on the propeller the eight ends of the blade roots, up to 1.7 mm, where
  the blade's blunt trailing edge fans out on the hub in shapes the size of a 3 mm cell
  (finer cells do not mend them: with cells of 1.6 mm round the roots there are 23 such
  faces in 16 places, up to 1.2 mm). A face that stands off the wall by under a
  tenth of the layers is left as it is. Not covered either: a sharp wedge under cells much
  coarser than the layers, where the faces bridge the corner further out than the corner
  search reaches (40 degrees, 2 mm cells, layers of 0.6 mm: 118 faces, 147 in release
  2.0.0).
- Surface search: the nearest triangle is found whatever the size of the search box. The
  search for the triangle nearest a point gathers the octree leaves in a box round the point
  and looks at the triangles in them. The gathering stops at 50 000 leaves and says nothing;
  the leaves after that number were not looked at. A grid point far from the surface in a
  coarse cell, beside a surface that is resolved with fine cells, has such a box, and was
  then given a triangle that is not the nearest and with it, at times, the wrong side. A
  propeller with cells of 3.1 mm on its blades and 1.6 mm round the blade roots has 89 such
  grid points in each pass; one of them, 0.19 m behind a blade in a 50 mm cell, was given a
  triangle on the blade's far side, 2.6 mm farther off than the nearest, and counted as
  solid. The mesh passed the mesh check with a spike of wall from the blade to that point:
  101 boundary faces with a point off the surface, the farthest 194 mm. Release 2.0.0 makes
  the same spike (a wall point 191 mm off). A search whose box reaches that number of leaves
  now goes down the octree instead, the nearest cube first, and leaves out only cubes that
  hold no triangle or lie farther off than the best triangle found so far, so it cannot
  miss one. Searches with smaller boxes run as they did, and a mesh without such a search
  does not change. That propeller now has 11 boundary faces with a point off the surface,
  the farthest 0.21 mm. With the environment variable `CFMESH_NEAREST_CHECK` set, every
  search down the tree is compared with all triangles of the surface: 178 searches, none
  gave another distance. The log line "Surface search: N searches of the surface so far held
  more than 50000 octree leaves in their box ..." gives the count. The propeller of the
  entry above (no fine cells at the roots) has 81 in each pass and the same mesh by checksum
  as before: there the short list happened to hold the nearest triangle. Rotor 37 has none.
  Regression on OpenFOAM 13 and 14: all 35 cases identical to their goldens; the six large
  meshes of the entry above are identical by checksum. New test
  `tests/regression/check_nearest_many_leaves.sh`, a compiled probe (a plate with a small
  triangle above each corner, 66 579 leaves with triangles; five kinds of search from 1.3 m
  off are compared with all triangles): it passes on both OpenFOAM versions, and a library
  of release 2.0.0 gives 5 wrong answers. Not changed: the searches for all triangles or
  all edges in a box read the same short list (the log line counts them; none in any case
  so far), and a run on several processors searches as before.
- Offset layers: a round of the retreat that makes the wall worse is taken back. The retreat
  (`retreatFromFailedColumns`, above) thins the layers where a column could not be kept and
  makes the mesh once more, which mends a place where the layers were the cause. Where the
  surface is the cause, thinner layers lay more of it bare. A sphere that sticks out
  through a flat boundary, the two surfaces left untrimmed (robustness case
  `body_through_boundary`), went from 68 faces off the layered wall with the farthest point
  19 mm off to 1 454 faces and 75 mm after the first round and 1 796 faces and 109 mm at the
  end of the second: cells inside the sphere and past the boundary, 1.1 % too much volume and 3.6
  times the body's area. Release 2.0.0, which has no retreat, is within 0.03 % there. The
  wall check of each round is now compared with the one before it. A round that leaves
  more than three times as many faces off a layered wall (and 20 more) with the farthest
  point more than twice as far off is undone: its places are dropped, the mesh is made once
  more as it was before the round, and no further round follows. The log says "Offset
  layers: thinning the layers made the wall worse: ...". That case is the release's mesh
  again, by checksum. No other case comes near the limit: in the six large meshes, the
  regression suite and the rest of the robustness suite no round leaves both more faces
  and a farther point, and the message appears in no other log (the nearest
  to it, Rotor 37 with the blades through the casing: 288 faces and 0.46 mm before, 228
  and 0.63 mm after the first round, 286 and 0.29 mm at the end). Regression identical on
  both versions, the six large meshes identical by checksum. The fault itself, the pocket
  and the shell that the cut makes at such a boundary, is mended by the next entry. Since
  then that case does not come to the retreat, and no case of the suites makes this guard
  act: the runs above are its record.
- Cut cells: a flat boundary that closed bodies stick out through is cut exactly by its
  plane. A flat boundary without layers is cut by its plane and kept out of the distance
  field when the whole surface lies on one side of it (`cutCell/exactFlatBoundaries`). A
  body that sticks out through the boundary, the two surfaces left as they are (a part
  through an outlet, a wheel through the ground, a model across its symmetry plane), puts
  the surface on both sides, and the boundary went into the distance field like a wall.
  There the side of a grid point goes by its nearest triangle, which is wrong on both
  sides of the boundary: inside the body a point nearer to the boundary than to the body's
  surface counts as flow, and so does a point past the boundary that is nearer to the
  body. A sphere of radius 0.3 with a cap 0.2 high past an outlet (robustness case
  `body_through_boundary`) came out of the cut path without layers with a pocket of cells
  inside the sphere and a shell round the cap, both joined to the flow where the surfaces
  cross: 0.53 % too much volume and three times the body's wetted area on a mesh that
  passes the mesh check, 875 boundary faces with a point off the surface, the farthest
  0.16 m. Release 2.0.0 does the same. Such a boundary is now cut by its plane too,
  where it is plain which piece of the surface is the enclosure: the boundary's patch lies
  in one closed piece, all of it on one side of the plane; every other piece that reaches
  past the plane is closed and reaches back; part of each such body's surface lies inside
  the enclosure; and the enclosure holds at least twice the share of the body's surface
  that the body holds of the enclosure's (a flat face of a body that sticks out of a
  closed domain is the other way round). The body alone then decides the sides, and the
  plane cuts off what lies past it. Such a body is also oriented by its own volume, its
  triangles facing out of it. The orientation of a piece is otherwise a vote of the grid
  points next to it whose side the octree knows, and the octree takes the inside of a
  body that crosses the boundary for flow, so the votes inside the body stand against
  those outside: 1 036 to 605 for that sphere, the right way, and 2 228 to 2 322 for a
  sphere over the edge between two boundaries, the wrong way, with walls 0.5 m from the
  sphere. Four robustness cases, cut cells without layers and then with five layers on
  the body, as error of the volume and of the body's wetted area (release 2.0.0 in
  brackets): a sphere through one boundary +0.04 %, -1.9 % (+0.53 %, +198 %) and +0.03 %,
  -1.7 % (+0.03 %, +2.5 %); over an edge +0.02 %, -1.2 % (-1.05 %, +672 %) and +0.02 %,
  -1.1 % (-0.03 %, +356 %); over a corner of the domain, the corner inside the sphere,
  +0.01 %, -1.0 % (+0.20 %, +802 %) and +0.01 %, -0.9 % (-0.01 %, +260 %); three spheres
  through two boundaries +0.10 %, -2.0 % (+0.60 %, +124 %) and +0.09 %, -1.8 % (+0.25 %,
  +73 %). The wall check finds at most 15 faces with a point off the surface without
  layers (the farthest 2.6 mm, at the rim where a body leaves) and none with layers. The
  log line "... flat boundaries are cut exactly by their plane" says how many have bodies
  through them. No case of the regression suite and none of the six large meshes has such
  a boundary: all identical (regression on OpenFOAM 13 and 14 by their goldens, the six
  meshes by checksum). Robustness suite on its six paths: 171 of 186 runs good (release
  2.0.0: 157); the 162 runs of the 27 other cases it had are identical by checksum, on the
  two paths with offset layers to the build before this entry and on the four others to
  release 2.0.0. A boundary that is not cut by its plane (a curved one, a flat wall with
  layers, `exactFlatBoundaries no`) is the subject of the next entry. Not covered: a body
  that is open past the boundary.
  New regression case `sphere_through_two_boundaries` (the sphere over an edge, five
  layers, 29 953 cells): within 0.02 % of the exact volume and 1.5 % of the wetted area, no
  boundary face with a point off the surface; release 2.0.0 gives it 4.2 times the wetted
  area and 166 faces over 70 degrees of non-orthogonality. Its mesh and those of the
  robustness cases have no open cell, no boundary edge in more than two boundary faces and
  no cell with a singular least-squares gradient.
- Cut cells: closed bodies that stick out through any boundary of a closed domain, the
  surfaces left untrimmed. The entry above needs a flat boundary that is cut by its plane.
  Through a curved boundary (a far field that is a sphere or a cylinder), a flat wall with
  layers, or any flat boundary with `exactFlatBoundaries no`, the boundary stays in the
  distance field and the same fault was left: pockets inside the body and a shell round
  its far part, joined to the flow where the surfaces cross. A sphere of radius 0.3 through
  a spherical far field of radius 1 (robustness case `body_through_curved_boundary`) came
  out of release 2.0.0 with 2.5 % too much volume without layers and 27 % too much wetted
  area with five layers, both on meshes that pass the mesh check.
  The rule is now one for every boundary: the domain is what lies inside the closed piece
  of the surface that encloses it and outside every body. The enclosing piece is a closed
  piece that holds a flat boundary cut by its plane, or that faces inwards by the votes of
  the grid points round it. A body through it is another closed piece with part of its
  surface inside that piece and part outside, where the enclosing piece holds at least
  twice the share of the body's surface that the body holds of the enclosing piece's (the
  test of the entry above, now for any two closed pieces that cross). Such a body is
  oriented by its own volume. A grid point next to its surface is in the flow only if it
  also lies inside the enclosing piece, a point next to the enclosing piece only if it
  lies outside the body; both are asked of the one piece's winding number (the solid angle
  its triangles fill, 1 inside and 0 outside whichever way they face), summed over a tree
  of the piece's triangles with far groups taken as one. Past a flat boundary that is cut
  by its plane the plane does the cutting, as before. The log says "N closed bodies stick
  out through the closed piece of the surface that encloses the domain ...".
  Inside or outside is asked on both sides of each triangle, a hundred-thousandth of the
  surface's size off it, and a triangle counts only where the two agree. Asked at the
  triangle's centre, a body that stands on a boundary with its foot in the boundary's plane
  (robustness cases `coincident_with_boundary` and `small_hole_in_plate`) passed for a body
  through it: from a point in the plane of a triangle that triangle's solid angle is plus
  or minus 2 pi by the sign of a zero. The second of those cases lost half its cells; only
  the comparison of every run of the suite by checksum showed it.
  Two rules for a body whose far part has a patch of its own (a bar through the far field
  with its end named apart). That flat end has the whole surface on one side, which made
  it a flat boundary to cut by: it is told by the body it belongs to and left alone (log:
  "... far end of a closed body that sticks out through the enclosing piece"). And a wall
  patch of such a body that lies wholly past the boundary is no missing wall: the mesher
  refuses a mesh in which an input wall has no faces, and release 2.0.0 passed here only
  because that patch got faces of the shell it meshed round the bar's far part. The log
  names such patches; a wall that lies outside the domain with its whole body is refused
  as before (`cutCell/optionalWallPatches` is for those).
  Five new robustness cases, cut cells without layers and then with five layers on the
  body, as error of the volume and of the body's wetted area (release 2.0.0 in brackets):
  a sphere through a spherical far field -0.03 %, -2.7 % (+2.51 %, -6.8 %) and -0.06 %,
  -9.1 % (-0.15 %, +26.6 %); a bar through it -0.08 %, -1.1 % (+2.28 %, -11.5 %) and
  -0.08 %, -5.3 % (-0.22 %, +37.5 %); a sphere through it with a second sphere overlapping
  the first inside the domain -0.01 %, -3.1 % (+2.35 %, +47.5 %) and -0.05 %, -7.2 %
  (-0.12 %, +8.5 %); the same two spheres at a flat outlet +0.05 %, -2.6 % (-0.84 %,
  +321 %) and +0.04 %, -2.7 % (+0.15 %, +205 %); a bar through a flat outlet +0.01 %,
  -0.6 % (+0.10 %, +25.3 %) and +0.01 %, -1.0 % (+0.01 %, -0.8 %). With
  `exactFlatBoundaries no` the sphere through the outlet of the entry above is within
  0.03 % of the volume without and with layers (release 2.0.0: +0.26 % and +0.13 %), the
  sphere over an edge within 0.02 % (release 2.0.0 without layers: 1.4 % too much, cells
  outside the box).
  What an untrimmed crossing costs where no plane cuts it: the line where the two surfaces
  cross is no edge of the surface, so the corner there is rounded at the cell size (wall
  points up to 9 mm off at the spherical far field and 15 mm at a flat boundary with
  `exactFlatBoundaries no`, in cells of 0.045 to 0.05), and layers ended there in a ramp as
  high as they are until the next entry (the body's wetted area 5 to 10 % short with five
  layers, 126 boundary faces with a point off the surface in the regression case below, the
  farthest 29 mm). The wall check in the log counts them. A flat boundary cut by its plane
  has neither; a curved one trimmed against the body had the ramp as well (the sphere above
  with its surface trimmed at the far field: 59 boundary faces up to 26 mm off).
  Not covered: a body that is larger than the domain or holds most of the enclosing piece's
  surface (a block of terrain under a box, a wing through the whole far field): which of
  two closed pieces encloses the domain cannot be told from the surface alone there, and
  the mesh is as wrong as in release 2.0.0. A body that is open past the boundary. The
  snapped path (no cut cells): at a curved far field its body area is 10 to 21 % short,
  as in the release.
  Regression on OpenFOAM 13 and 14: all 36 cases that were there are identical to their
  goldens; the new line is in the log of one of them, `sphere_through_two_boundaries`,
  whose body the entry above had found already. Robustness on six paths: 195 of 216
  runs good (release 2.0.0: 166); all 186 runs of the 31 cases the suite had are identical
  by checksum to the build before this entry. The six large meshes are identical by
  checksum. New regression case `sphere_through_curved_boundary` (that sphere with five
  layers, 20 665 cells): volume -0.06 %, wetted area -6.9 %, 4 faces over 70 degrees;
  release 2.0.0 gives it 32 % too much wetted area, 17 faces over 70 degrees and five
  boundary edges in more than two boundary faces. Its mesh and those of the new robustness
  cases have no open cell, no boundary edge in more than two boundary faces and no cell
  with a singular least-squares gradient.
- Offset layers: where a layered wall runs into a wall without layers that is not one flat
  region (a body through a curved far field, trimmed against it or not; the sides of a box
  given as one patch, round a floor with layers), the layers now end in that wall, not in a
  ramp as high as they are. A point of the layers' outer edge that lies on such a wall keeps
  its hair in it, down to the line where the two walls meet, where the hair rises within
  `boundaryLayers/maxLayerSkewAngle` of the layered wall's normal (log: "N points of the
  layers' outer edge lie on a wall without layers that the layered wall runs into (a concave
  junction): their hairs are kept in that wall"); a face of that wall that reached onto the
  outer edge becomes a face of the outer edge. In the cut, the point where the outer edge
  meets that wall goes onto the line where the two meet, also where that line passes just
  outside the grid face (within the distance grid points are pushed off the surface), else
  onto the wall; two such points of one cell are made one where the piece of the cell's cut
  face between them has no area, is turned over or lies outside the cell, and found again
  inside their faces where they have passed each other (log: "Cut cells: where the layers'
  outer edge meets a wall without layers: ..."). `CFMESH_NO_JUNCTION_HAIRS=1` gives the mesh
  of before. Details in `docs/design/layer_fallbacks.md`, twelfth round.
  Twelve variants, a sphere through a spherical far field at four depths and a bar through it
  square and leaning, each trimmed and untrimmed (cells 0.09 and 0.045, five layers 0.033
  thick): no boundary face with a point off the surface in seven of them (before 0, 0, 33,
  112, 59, 0 and 204 faces, up to 31 mm), and the faces that lie on the surface but reach
  from one patch onto the other (up to 86 per variant before) are gone in ten. The sphere at
  0.9 untrimmed has 18 faces up to 3.4 mm off (before 221 up to 31 mm), at points release
  2.0.0 has off too. Not covered: a junction where the two walls meet at 100 degrees (38 and
  16 faces up to 10 mm, before 104 and 179 up to 15 mm), layers that lean more than
  `maxLayerSkewAngle` to the wall they run into (390 and 240 faces up to 20 mm, before 555 and
  677 up to 28 mm), faults that come up where the layers are thinned and the mesh made again,
  and a corner where a layered floor meets two walls without layers, one of them a flat
  region: the corner column's hair has no length there and its layers end in one point up to
  1.6 mm up the corner line (cells of 4 mm, layers of 0.62 mm; release 2.0.0 cuts the corner
  off up to 2.3 mm).
  Regression on OpenFOAM 13 and 14: 35 of 37 cases identical; `sphere_through_curved_boundary`
  and `blade_on_hub_seam` differ, both better. The sphere's wetted area -6.9 % to -4.4 % (the
  sphere as triangulated has 1.4 % less than the true one), no face off the surface (before
  126, the farthest 29 mm), the largest distance of a boundary face from the surface 30 mm to
  6 mm; in `blade_on_hub_seam` the ramp of 52 floor faces 0.62 mm up the box's sides is gone
  and the sides have their area (-1.2 % to -0.05 %). The six large meshes are identical by
  checksum. Robustness on six paths: 195 of 216 runs good, as before, 210 of them identical by
  checksum; the 6 that differ are the three cases at the spherical far field on the two paths
  with layers, where the body's wetted area goes from -9.1 % (a sphere), -5.3 % (a bar) and
  -7.2 % (two spheres) to -2.5, -1.6 and -3.2 % (the triangle path within half a percent of
  it), and the faces off the surface from 221 (31 mm) to 18 (3.4 mm) for the two with
  spheres. Settings test as before (51 work, 27 no effect here, 19 have effect, 2 not
  covered); schema test passes. New regression case `bar_leaning_through_curved_boundary`
  (the leaning bar untrimmed, 27 014 cells, the variant that takes every part of the change):
  volume -0.07 %, wetted area -1.5 %, no face off the surface (before 112, the farthest
  31 mm; release 2.0.0 has a point 33 mm off). The three regression meshes and the six
  robustness meshes that changed have no open cell, no boundary edge in more than two
  boundary faces and no cell with a singular least-squares gradient.
- Cut cells: the refinement of thin parts (`cutCell/thinPartCells`) now acts on a surface
  read from an STL. It measured only patches of type wall; an STL carries no types, so
  nothing was refined, and a part thinner than the cells came out with holes on a mesh that
  passes every check. A patch that gets offset layers now counts as a wall, and a layered
  wall is refined where the part with its layers is under 1.5 times the asked number of
  cells (near edges, gaps and flat boundaries the layers are thinner than asked), and under
  2 times where its layers end, that is within that reach of a wall or flat boundary
  without layers. There a part of 1.6 cells still failed: a blade 0.72 mm thick in 1 mm
  cells left two pockets in the wall beside the periodic plane it passes through (the face
  of the layers' outer edge in the cell at the plane got no column), now none, for 1.4 to
  3.2 % more cells on Rotor 37. Asking 2 times everywhere made a propeller 67 % larger for
  no gain. Measured
  with and without on Rotor 37 from an STL with 2 mm cells on blades 0.7 to 1.5 mm thick:
  holes through the blades 6 to none, faces of the two periodic planes tilted at the blades
  0.14 and 0.21 % of their area to 0.003 and 0.015 %, blade faces tilted 5.0 and 2.4 % to
  0.18 and 0.14 %, 840 000 to 987 000 cells; at half those sizes (no holes before) 6 % more
  cells. A plate 0.03 thick in cells of 0.1 with three layers: area 29.6 % short to 0.45 %
  (new regression case `thin_plate_offset_layers_stl`). The robustness suite's layered paths
  go from 54 to 56 of 56 good. Not covered: walls of an STL that get no layers; the mesher
  still warns there, and the warning now says that with offset layers only smaller cells
  keep such a part (`cutCell/cutThinParts` does not act together with them).
- Final repair: a cell with one or two neighbours and no wall face is merged into the
  neighbour it has most faces with, if it is under a tenth of that neighbour and the faces
  it hands over stay within the angle limit. Like the cell with one neighbour and one wall
  face above, it gives a least-squares gradient two directions where it needs three. One
  such cell came up, a tetrahedron 0.02 mm across at the tip rim of Rotor 37 where the
  layers had been thinned (three faces on one cell, the fourth on another); no regression
  case has one. A line "cells with one or two neighbours and no wall face were merged"
  gives the count, and says so if one could not be merged.
- Offset layers: the retreat goes on until no wall face stands off the surface on or next to a
  wall with layers (`boundaryLayers/retreatClear`, new, on). It thinned the layers to a tenth
  towards the places it was told of (a face of the outer edge without a column, a column the
  final repair absorbed, a wall face off a layered wall by more than 0.15 of the layers'
  thickness) and stopped after two rounds: a face that still got no column stood a tenth of
  the layers high, and lumps under 0.15 of the layers were left whatever put them there. Now
  every absorbed column counts, and every face without a column or wall face that stands off
  the surface by a twentieth of its size (a wall face also by a twentieth of the layers'
  thickness), also on a patch without layers next to a layered wall. A place that fails next to
  one thinned in a round before, or a face without a column lower than thinning to a tenth
  reaches, gets the layers thinned to a fiftieth within three quarters of a cell; where thinning
  did not move the wall the layers are given back; where thinning made a lump higher than the
  layers themselves (the cut does not follow the layers into a dip narrower than the cells), the
  thinning that made it is given back and none is done within its reach again; the rounds stop
  when the wall check finds nothing or a round changed nothing, and the best mesh is made once
  more if the last one is worse (one with lumps higher than the layers never counts as better
  than one without).
  `boundaryLayers/retreatFromFailedColumns` now allows 6 rounds by default (2 with
  `retreatClear no`, which gives the retreat of before) and up to 12. Log: "they are thinned to
  a fiftieth there", "the layers are given back at N places", "that thinning made them", "the
  last round changed nothing on the walls", "nothing stands off the surface on or near the walls
  with layers any more". Details in `docs/design/layer_fallbacks.md`, thirteenth round.
  A user's bar leaning through a spherical far field, 12 layers 40 mm thick in cells of 20 mm:
  release 2.0.0 has 1154 boundary faces off the surface, the farthest point 39 mm (the whole
  stack); before 62 up to 4 mm; now 29 up to 0.79 mm, a fiftieth of the layers. The user's
  sphere with the same settings: 1973 faces up to 30 mm in the release, none now (none before).
  On 74 stress meshes (the twelfth round's junction variants with three layer settings, 18
  regression cases with stacks of two and three boundary cells, the user's two): 48 without a
  face off (before 36, release 2.0.0 13), 13 374 faces off in all (19 146; 95 110), the farthest
  point 14.4 mm (44.5 mm; 474 mm), the meshing time 1.5 times that before. Rotor 37 without a
  tip gap (layers 0.45 mm thick in cells of 1 mm at the blades): 280 boundary faces off, the
  farthest point 0.31 mm (before 286, 0.29 mm; without the rule for lumps the thinning made, 301
  up to 0.94 mm, a lump twice the layers high where they were thinned). Every face still off
  on a mesh with more than one patch lies within one and a half cells of a junction of two walls,
  where the cut chamfers an acute wedge of flow (the same geometries without layers have a point
  up to 37 mm off). Not covered: that chamfer; stacks many cells thick, where a fiftieth is a
  good part of a cell (fans in blocks with layers 8 and 12 cells thick: 2449 and 2235 faces off
  up to 7.9 and 8.2 mm, against 893 and 688 up to 14 and 15 mm before, and more faces over 70
  degrees non-orthogonality, the largest 87 and 88 degrees against 82 and 84); the meshing time
  where many rounds are needed (a propeller with layers two cells thick: five rounds, 5 to 18
  minutes on two threads).
  Checks of this entry and the two below: regression on OpenFOAM 13 and 14, 22 of 39 cases
  identical to their goldens; the 17 others stay within the volume and area tolerances with no
  failed check, and in the boundary audit no patch of theirs has a face farther from the surface
  than before: 15 are the same, `flat_plate_offset_layers` comes from 2.98 to 0.68 mm at most on
  the plate (its largest non-orthogonality 64.0 to 69.2 degrees) and `box_fans_in_blocks` from 5.9
  to 5.0 mm with 2 % more cells. `layer_rows_airfoil_cut_cells` gets three faces over 70 degrees
  at its sharp trailing edge, the largest 76.9 (67.8 before, 70.3 in release 2.0.0), from the cut
  point of the entry below. Robustness on six paths: the same verdicts, 195 of 216 runs good; of
  the 20 runs that change none has the wall farther off but the hole in a surface with layers (14
  faces up to 33.6 mm against 19 up to 32.6 mm), and the notch of 10 degrees with layers has 29 %
  fewer cells (the retreat refines none where it thins to a fiftieth) and 5 faces over 70 degrees
  against 89. Settings check as before (51 work, 27 no effect here, 19 have an effect, 2 not
  covered); `check_cut_wall_presence.py` passes. The six large meshes: no wall point more than
  0.1 mm off on the four Rotor 37 meshes with a tip gap and 6 at 5 places on the fine propeller,
  as before; up to 1 % fewer cells; faces over 70 degrees from 2.5 % fewer to 5.6 % more (Rotor 37
  at the published sizes, 1616 to 1706); one or two more meshing passes on three of them. Alone
  with 16 threads, Rotor 37 with tip layers takes 4:08 instead of 2:41, without a tip gap 2:12
  instead of 1:07. No open cell and no cell with a singular least-squares gradient on nine meshes
  that use the new rules; edges of the boundary in more than two faces: none on the user's two,
  none instead of 108 on the propeller with 12 layers, 188 instead of 91 on the fans in blocks with
  them. Of all these meshes, the rules for lumps the thinning made and for a round that changed
  nothing change only Rotor 37 without a tip gap and the long pipe of the robustness suite with
  layers (76 faces off instead of 84, three meshing passes instead of five).
- Cut cells: a crossing of a grid edge found nearer one of its ends than half `snapFraction` is
  taken that far from the end, as near the crossing as allowed. It went to the fallback for an
  edge whose crossing was not found, a golden section on the distance to the surface along the
  whole edge, which can end at the wrong one of two minima: a cut point 9 mm off the far field
  where the layers of a body end at it (the crossing 4 mm from the end of a grid edge of 45 mm),
  a corner of a bar's wall 3.4 mm inside the bar (the crossing 0.6 mm from the end of an edge of
  15 mm). The fallback now starts from the best of 17 points along the edge. The log line "N edge
  cuts kept away from the edge ends" counts both.
- Offset layers: the plane that stands in for the layers' outer edge near a point lies in front
  of the wall also where the point lies behind it (a step of the search for the point where the
  outer edge meets a wall without layers can go behind the wall, and the plane then lay behind
  the wall as far as the layers are thick). On 71 stress meshes 68 the same, three with 1 to 10
  percent fewer faces off the surface, the farthest point as far or nearer.
- Offset layers: where a layered wall meets a wall without layers that is not one flat region at
  an acute angle on the flow side (a body through a curved far field: 41 and 62 degrees in the
  cases below), the layers end in that wall as at a wider junction. A point of their outer edge on
  that wall keeps its hair in it, down to the line where the two walls meet, also where the walls
  face each other across the wedge of flow between them: the rule for walls that face each other
  across a gap took each such point for its own foot, the columns there had no height, and their
  wall faces stood off the surface as a ramp round the junction. Such a hair may lean up to 80
  degrees from the layered wall's normal (before up to `maxLayerSkewAngle`, 45 by default; it lies
  in the other wall, so it leans as far as the two walls are from square, 49 degrees where they
  meet at 41; `CFMESH_JUNCTION_LEAN` sets another limit, for tests). Log: "(N of them on a wall the
  layers keep clear of elsewhere, across a gap: the two walls meet below them)". A sphere through a
  spherical far field at 41 degrees, untrimmed, with five layers, 12 layers two cells thick and 15
  layers three cells thick: 241, 579 and 723 boundary faces off the surface up to 7.9 mm to none,
  24 up to 5.7 mm and none (release 2.0.0: 1308 to 1807 faces, up to 120 mm); the same trimmed 336,
  832 and 1088 up to 13 mm to 9, 61 and 155 up to 6 mm; at 62 degrees with the thickest layers 895
  and 810 faces to none; the bar leaning through the far field with them 468 up to 14 mm to 18 up
  to 0.47 mm; `sphere_through_curved_boundary` with the two thicker stacks 649 and 776 to 25 and
  20. Details in `docs/design/layer_fallbacks.md`, fourteenth round.
- Offset layers: an open edge of a layered wall counts as a sharp convex edge, before which the
  layers thin to nothing (`rimClearCells`), only if it is one with every bare wall as near as the
  nearest. Where a body and a curved far field are trimmed against each other, the far field can
  go on a little under the body's edge, in the solid, as near to it as the far field beside the
  body, and with that piece the edge looked convex. A sphere trimmed to a spherical far field that
  it meets at 101 degrees had six trim edges taken for rims and its layers thinned to nothing
  beside them: 32, 56 and 55 faces off up to 2.7 mm with the three stacks above, the layers
  covering 83 to 89 % of the sphere; now none, 95 to 98 %. Log: "N open edges of a layered wall
  look like a sharp convex edge ...: not taken for a rim".
- Offset layers: at a corner where a layered floor meets a flat boundary and a wall without layers
  that is not one plane (in `blade_on_hub_seam` the hub at the inlet and outlet, the box's sides
  and top being one patch), the corner column's hair runs along the line where that plane and that
  wall meet, down to the floor. It was its own foot: the column had no height, its layers ended in
  one point up the corner line (0.9 to 1.6 mm up in `blade_on_hub_seam`, 8.5 to 12.8 mm with
  stacks two and three cells thick) and the floor's faces rose to it. Now the mesh reaches each
  corner, also with the sides leaning in, sides and top one curved wall, or the outlet leaning back
  (variants of the case, each with three stacks). Log: "N points of the layers' outer edge lie in a
  flat boundary and on a wall without layers that is not one plane ...".
- Offset layers: fewer rounds of the retreat at junctions. Where the layers of a column fail to
  join and it is made of single faces, its side in a wall without layers that its hairs are kept
  in is now one face, as on the layered wall; as strips, one per layer, those at the top and
  bottom of a cell as high as the stack lay far to the side of its centre (skewness 15 to 20), and
  the final repair took the cell into the wall. And the final repair measures how deep a cell
  reaches from its wall faces on a layered wall only: a column at a junction, measured across its
  side as well, counted as a pit 10 to 20 mm deep for 85 mm and was taken into the wall. The 38
  junction and user meshes of the stress set take 39 rounds instead of 57 with the three entries
  above alone (66 before them); the user's bar leaning through a far field (12 layers 40 mm thick)
  2 instead of 5, with no face off instead of 29 up to 0.79 mm; the sphere at 101 degrees with 12
  layers, trimmed and untrimmed, none instead of 2 and 6. Worse: the sphere at 41 degrees trimmed
  with 15 layers, 155 faces off instead of 119 (the farthest point the same 6 mm).
  Checks of these four entries: regression on OpenFOAM 13 and 14, 35 of 39 cases identical to
  their goldens; the four others within the tolerances with no failed check, their goldens
  updated: in `blade_on_hub_seam` the floor's faces from 0.94 mm off the floor to none,
  `bar_leaning_thick_layers` one round of the retreat instead of two (92.8 % of the bar covered
  instead of 90.2), `bar_leaning_through_curved_boundary` and `sphere_through_curved_boundary` the
  same distances and areas with a few boundary faces fewer. On the 74 stress meshes 56 without a
  face off (before 48, release 2.0.0 13), 5667 faces off in all (13 374; 95 110), the farthest
  point 8.2 mm (14.4; 474), 90 rounds of the retreat (122); faces over 70 degrees
  non-orthogonality 11 355 instead of 11 135 (1641 instead of 1474 on the junction and user
  meshes, where the layers now stand at the junction), the largest over 80.5 degrees on one mesh
  more (81.0). Robustness on six paths: the same verdicts, 195 of 216 runs good, 209 of the 213
  meshes the same by checksum (the other 4: two cases at the curved far field with layers, 4 cells
  more, the same areas). Settings check as before (51 work, 27 no effect here, 19 have an effect,
  2 not covered); `check_cut_wall_presence.py` passes. The six large meshes: four the same by
  checksum, Rotor 37 coarse and without a tip gap within a few cells and with the same wall points
  off. No open cell, no cell with a singular least-squares gradient and no boundary edge in more
  than two faces on the regression meshes that changed or are new; on the stress meshes that use
  the new rules none new.

### Tests

- New regression case `bar_leaning_thick_layers`, with golden entries for both OpenFOAM
  versions: the leaning bar of `bar_leaning_through_curved_boundary` with 12 layers two cells
  thick, the variant of the stress set that the retreat of `retreatClear` takes from 82 faces
  off the surface (45 mm) to none in two rounds (its `readme.txt`).

- Robustness suite, `acute_notch`: the surface of the case was not the notch it describes.
  The ends of the extruded outline were fans of triangles from the mean of the outline's
  corners, a point that lies in the notch itself, so two triangles of each end lay folded
  over the others, facing the other way (triangle area 5.345 for a body of 5.297). With
  offset layers the mesher made spikes of wall 0.27 m long from those folds, release 2.0.0
  as well, and their area hid what the notch itself lost: the case counted as good with 6.7 %
  of the body's area missing. The ends are now fanned from a point behind the notch's tip
  (the triangles give the body's area and volume exactly). On the mended surface the notch
  with layers has 10.0 % of the body's area missing, just over the suite's limit of 10 %
  (release 2.0.0: 14.1 %); without layers 4.3 %, the same mesh as in the release. An acute
  notch that the cells do not resolve is one of the suite's known limits
  (docs/DEVELOPMENT.md). So the layered paths stand at 54 of 56 good where entries above
  that were written with the folded surface say 56; all 52 other runs are identical by
  checksum to those before the surface search and the retreat changed.
- Robustness suite, `body_through_boundary`: the case has its exact volume and wetted area
  now (the sphere without its cap past the outlet). It had none, so nothing was measured,
  and a mesh with 1.1 % too much volume and 3.6 times the body's area counted as good (the
  retreat entry above). With the numbers the cut paths without layers failed on the area
  (+198 %; release 2.0.0 the same), which the entry on bodies through a flat boundary
  above mends.
- Robustness suite, three new cases with bodies through flat boundaries, the surfaces left
  untrimmed: `body_through_edge` (a sphere over the edge between two boundaries),
  `body_through_corner` (over a corner of the domain, the corner inside the sphere) and
  `bodies_through_boundaries` (two spheres through one boundary and one through another).
  Their exact volumes and wetted areas come from `sphere_within_planes` in `cases.py`, by
  slices: it gives the closed form for one plane to ten digits and agrees with a count of
  four million random points for two and three planes. The suite now has 31 cases, 186
  runs on its six paths: 171 good, release 2.0.0 157. The 15 others are known limits
  (docs/DEVELOPMENT.md), none of them good in the release either.
- Robustness suite, five more cases with bodies through a boundary, the surfaces left
  untrimmed: `body_through_curved_boundary` (a sphere through a spherical far field),
  `bar_through_curved_boundary` and `bar_through_boundary` (a round bar with flat ends
  through the far field and through a flat outlet), `bodies_chain_through_boundary` and
  `bodies_chain_through_curved_boundary` (a sphere through the boundary and a second one
  that overlaps it inside the domain). The exact volumes and areas are closed forms (caps
  and lenses of spheres, a cylinder under a sphere), with the far field's volume taken
  from its own triangles. The suite has 36 cases, 216 runs: 195
  good, release 2.0.0 166. Of the 21 others, 15 are the known limits above and 6 are the
  snapped paths of the three cases at the curved far field (body area 10 to 21 % short,
  the same meshes as in the release).
- New regression case `sphere_through_curved_boundary`, with golden entries for both
  OpenFOAM versions (the entry on bodies through any boundary above).
- The regression test of the missing-wall refusal (`check_cut_wall_presence.py`) passes
  unchanged; that the far end of a body through the boundary is excused and a body wholly
  outside the domain is not was checked on four hand cases (a bar through a flat outlet
  and through a spherical far field with its end as a patch of its own; a sphere past the
  outlet and one outside the far field).
- New regression cases `sphere_acute_junction` and `sphere_wide_junction_trimmed`, with golden
  entries for both OpenFOAM versions: the sphere through a spherical far field at 41 degrees,
  untrimmed, and at 101 degrees, trimmed, each with five layers (the first two entries on
  junctions above; their `readme.txt`). The goldens of `bar_leaning_thick_layers`,
  `bar_leaning_through_curved_boundary`, `blade_on_hub_seam` and `sphere_through_curved_boundary`
  are updated for the entries on junctions and the corner above (volume and patch areas within
  the tolerances), and the readmes of the first and third say what changed.

## 2.0.0 (first release of Tessera), 2026-12-04

The first release of this repository. It continues cfMesh-OpenFOAM13 1.0.0 (a port of cfMesh to
OpenFOAM Foundation 13) under a new name, with a new history. What changed since that port, by
part. Items marked *experimental* are new in this release and may change; the guide
(docs/GUIDE.md) gives the measurements and the limits of everything listed.

### Last changes before the release

- Simulation tab, "Accurate" accuracy: the velocity is now solved with the LUST scheme
  (`bounded Gauss LUST limited`) in place of linearUpwind. On a cut-cell mesh linearUpwind
  made total-pressure loss outside the boundary layer where the cell size steps; on a NACA
  0012 section at 10 degrees the drag fell from 0.0183 to 0.0140 (measured 0.0117), and
  with more cells outside the layers round the leading edge to 0.0122. On a body-fitted grid
  the two schemes give the same drag. "Balanced", the default, is unchanged. The guide's
  solver section says how to set up a drag calculation and where it stops being reliable
  (near and after stall).
- Simulation tab, monitors: the force (Fx, Fy, Fz) and moment (Mx, My, Mz) on the chosen
  walls are plotted in newtons, with a moment chart; drag, lift and their coefficients are
  now optional (a setup that already monitored forces keeps them). **Add a monitor** adds
  any number of further ones: the force and moment on a part of its own with its own moment
  point, a value on patches or in a region (average, smallest, largest or integral of
  pressure, temperature or speed; in the fluid or in a solid of a conjugate heat transfer
  case), and a value at a point. Wall y+ is plotted for each wall at every saved result.
  The charts fit their axis to the settled part of the run, and **Export CSV** saves every
  history at full length. See [the GUI guide](gui/README.md).
- Cut cells: a grid point whose nearest surface point lies on an open seam (an edge
  that one triangle uses, where two patches meet without sharing their points) takes
  its side from the winding number of the whole surface. It used to go by the seam
  triangle's own normal, which does not tell the sides apart there. On Rotor 37 a
  grid point inside the blade root counted as flow: the cut left a pocket of cells
  inside the blade, sheet layers grew into it and the mesh check failed there.
  Rotor 37 with cut cells and the Constraint planner now passes in one quality pass
  (5 minutes; before: failed after two, 13 minutes), with Legacy enhanced in two.
  See [Cut cells](docs/MESHDICT.md#cut-cells-experimental).

- Cut cells with sheet layers on a flat boundary: a sharp edge of a wall that ends on
  that boundary (the corners of a blade standing on a floor) is recovered down to
  the boundary. The flat boundary is cut exactly by its plane; in the cell where the
  edge ends, the wall face had the edge's point above and none in the plane, and came
  out as one face folded round the edge, overhanging the floor. With sheet layers
  (Legacy enhanced, Constraint planner) on both wall and floor the layer sheet stood
  on that face: 28 cells stayed inside out and the mesh failed 4 checks. The edge's
  foot is now put into the wall face and the floor's face, and the wall face is
  divided along the edge; that case passes in one pass. Flat boundaries without
  layers (periodic sides, symmetry planes, inlets) are cut as before.

- Quality loop: a last resort before it gives up. When no face above the target can be
  refined at its own size, a face that checkMesh rejects (a validity error, or
  skewness above 4) and that is much smaller than the cells around it (a piece of a
  layer stack or of a cut cell) is refined at the size of the octree cell it lies in. The loop sizes a refinement by the face's own
  longest edge; where half of that was under the smallest allowed cell for every
  face, it stopped with "remaining faces are at the minimum refinement cell size" and
  kept a failing mesh at cells it could still refine (Rotor 37, cut cells with Legacy
  enhanced: 5 validity errors at the trailing edge; passes on the second pass now).
  A pass in which the loop can refine anything goes as before, and so does a mesh
  that checkMesh accepts. See [the quality loop](docs/MESHDICT.md).

- Gap fill on a snapped mesh: the log warns when the gap came out closed ("gapFill
  ...: WARNING: the mesh has ... % of the area of ... that faces the gap"). With 3 or
  4 cells asked across the Rotor 37 tip gap the snapped mesh passed `checkMesh` with
  90 % of the blade tip missing, and nothing said so; with 5 or 6 it keeps the tip.
  The layer preview warns when a snapped case asks for under 5 cells across a gap.
  See [Gap fill](docs/MESHDICT.md#gap-fill-a-set-number-of-cells-across-a-narrow-gap).

- Offset layers accept `targetLayerThickness`: the stack of `nLayers` is built that
  thick. With a first cell height the growth ratio is found; all layered patches
  share the largest such ratio. See [Offset layers](docs/MESHDICT.md#offset-layers).

- GUI, Setup, Boundary layers: a wall that takes its layers from a pattern entry
  such as `"blade_.*"` is shown as ticked, names the entry, and follows "Number of
  layers". Walls with another number of layers are listed with a button that gives
  all the same number. The layer preview warns when Legacy enhanced or Constraint
  planner is chosen on a passage with periodic sides and no patch roles.

- The gap cell count (`gap_clearance.py --cells`) selects only the faces near the
  gap lines: 0.75 GB instead of 8.7 GB on a 1.3 million cell rotor mesh, same result.

- Set `cutCell/maxWallRepairDistance` in metres to limit how far wall faces
  exposed by cut-cell repair may sit from the source wall. Zero keeps the
  existing behaviour. Large merge searches under this limit share the OpenMP
  team. A case can also require boundary connectivity and tip-clearance
  checks. The Quality tab shows the measurements behind a rejection.
  See [boundary fidelity and acceptance](docs/BOUNDARY_AUDIT.md#limit-wall-displacement-during-cut-cell-repair).

- At a change in octree resolution, cut-cell repair now considers a wall
  cell's parent cube as well as its neighbours before sacrificing the wall
  face. This prevents a fine cell from leaving a cell-sized protrusion when
  a split can repair it.

- Ordinary cut cells now recover sharp edges by default, including before
  Constraint Planner and Legacy Enhanced layers. Set `recoverSharpEdges false;`
  in `cutCell` to reproduce the previous behaviour. Offset layers retain their
  own cutting method.

- Use the process's CPU allocation for the GUI thread selector and the
  single-node scaling runner, including allocations larger than 64 cores.

- Add opt-in cut-cell refinement for a named closed wall. It can recover missing
  bodies and pinched vertices, checks the rebuilt wall against the input in
  both directions, and preserves the polygons of unrelated boundaries.
  See the [qualification notes](docs/MESHER_QUALIFICATION.md#automatic-recovery-for-a-named-closed-wall).

- Keep the thin-cut edge origin valid when adding the first intersection grows the
  point array. A cut mesh that loses every face of a declared wall now names the
  missing input wall and refuses the run, or retains a previous complete pass.
  Intentional omissions can be listed in `cutCell/optionalWallPatches`.

- Recover excessive skewness on eligible snapped meshes through interior changes while
  preserving the ordered boundary polygons. Face and point selections must survive
  remapping. The reader supports polyhedral cells with more than 255 faces.
- Restore the best relaxed layer-untangling state only after a repeatable quality
  comparison when the stored and recomputed counts differ. Untyped imported STL
  and OBJ regions start as generic patches. Native boundary types are retained.
- Reuse the boundary-point map while evaluating folded layer columns. This removes
  repeated whole-boundary scans during a read-only stage.
- Compare source and written whole-boundary component counts in the fidelity audit.
  The optional component-count check detects extra disconnected shells in a completed
  mesh. See [the boundary audit guide](docs/BOUNDARY_AUDIT.md#detached-boundary-components).
- Clear previous quality reports on a rerun, record failed check processes, and show
  total meshing time including final repair. Reused validation-archive scratch
  folders preserve previous files and an archive must contain a result to pass.

### Platform

- Builds against OpenFOAM Foundation 13 and 14 from one source tree (`OPENFOAM_VERSION=14
  ./build.sh`); each build records the OpenFOAM it was made with and the run scripts use that one.
- Nothing is built into the OpenFOAM installation or the OpenFOAM user directory; builds, cases
  and add-on libraries live in the repository folder.
- Threaded stages and coloured repair batches for large meshes (meshes are not bit-identical
  across thread counts: the regression meshes are made single-threaded).

### Mesher

- Restore explicit symmetry planes from the input surface before evaluating mesh quality, including
  intersecting and renamed patches. The opening fidelity tool measures planar inlet and outlet
  outlines, area and displacement against the input.
- Rotational periodic setup verifies coverage on each face on both sides before installing the
  OpenFOAM couple. A designed residual wall requires an explicit partial-coverage request.

- Quality loop, on by default: the mesh is measured with checkMesh's formulas, repaired locally
  (skewness smoothing, face splits at sharp edges, face-tet repair, folded-column splits) and
  refined where faces stay above the skewness target; the best pass is kept, a pass that repeats
  the same mesh ends the loop.
- Gap fill: a set number of cells across a narrow gap between two patches.
- Layers of Legacy enhanced and Constraint planner from more than one row of wall cells
  (`boundaryLayers/layerCellRows`, 1 by default): the finished layer sheet is made thicker before
  it is split, up to half of that many rows, with every touched cell checked. *experimental*
- The layer split of those two methods leaves a layer cell whole where a cell cut from it would be
  turned inside out, and is made again, in place of failing or leaving the layers unsplit.
- Layer requests that cannot be met (far too many layers, a growth ratio of 3, a stack larger than
  the domain, layers on every patch with cut cells) are cut back before meshing, with a message
  that says what was asked and what is made; `tests/whatif` measures that they cost about the time
  of a sensible request.
- Cut cells (`cutCell { enabled true; }`): the cells crossed by the surface are clipped instead of
  snapped, with a repair stage that removes the faces checkMesh would reject; tiny cut cells are
  merged; wall parts thinner than a cell are refined by themselves; flat boundaries can be cut
  exactly by their own plane (on by default); optional cutting against the triangles for thin
  parts and sharp edges (`cutThinParts`, `recoverSharpEdges`, off by default); small faces on a
  sliding interface can be united (`uniteSmallFacesOn`).
- Flat boundaries stay flat with cut cells and offset layers: the grid is shifted off flat
  boundaries, edges between patches and corners where three surfaces meet are recovered.
- Cell size per patch, with a minimum for automatic refinement.
- The mesher warns, in its log and in the GUI's run panel, about parts missing from the mesh,
  regions removed, layer faces without a column and cells too coarse for the layers.
- The 2D mesher (`cartesian2DMesh`) is a choice in the GUI (*experimental*); it continues layers
  onto a patch in the same plane.
- No diagnostic files are written into the case folder; per-item diagnostics only with
  `verboseLog true`. Research switches that no case used were removed with their code.

### Boundary layers

- Methods: `legacyEnhanced`, `constraintPlanner` (layers end properly where walls meet and at
  periodic planes, with `patchRoles` naming blade, hub, shroud, periodic and inlet/outlet patches),
  `offsetLayers` (layers of the asked first cell, ratio and number between the cut and the wall)
  and `legacy` (the layer code of the original cfMesh, unchanged).
- Optional `boundaryLayers.localLayerRepair` preserves eligible columns when the ordinary
  3D sheet split fails. Whole cells and split neighbours share conforming side faces.
  The run summary identifies the selection kept on the written mesh.
- Layer refinement that rolls back instead of aborting; a layer preview before the run and a
  layer report (share of wall with layers, first cell, ratio, jump to the cell above) after it.
- Offset layers: gap-limited columns, fans round sharp edges along the grid, layers thinned
  towards sharp convex edges, the wall follows sharp concave corners.

### GUI

- A local web app (localhost only, no requests to outside sites) with a 3D view: open or create
  cases from a geometry file, browse folders of cases, a settings editor generated from the
  settings schema with help for every setting, refinement shapes edited in 3D, runs with a live
  log, a Stop button and an out-of-memory stop, failed-check inspection.
- Pre-processor tab: name faces and patches by picking, rename and merge patches, units, far
  field, repair, plane cut, bodies (split, copies along a line or round an axis, unite, subtract,
  intersect), another geometry file.
- Solver and Results tabs (below); meshing part by part (Parts...).
- Browser self-tests of the tabs (`tests/gui/run_selftest.py`).

### Solver setup and runs

- An OpenFOAM case from the mesh in physical units: flow types incompressible, compressible,
  with energy, supersonic (density-based) and two fluids with a free surface; turbulence models;
  a boundary type per patch; numerics chosen from the mesh quality (non-orthogonal correctors,
  gradient scheme and limiter); monitors of forces, pressures, temperatures and mass flow.
- Runs with live residuals, forces and mass balance, serial or parallel; a steady run ends when
  its monitored values are steady; optional larger pseudo-time step after the start.
- Rotating frame (with the energy term OpenFOAM's frame leaves out and a wall that stands still
  in the frame); sliding mesh from two meshed cases (constant speed, rocking to and fro, or turned
  by the flow); conjugate heat transfer with a solid wall built face to face on the fluid's walls.
- Motion: prescribed motion of a body given by its walls, any distance, with meshes made anew
  along the way; a rigid body moved by the flow with up to six degrees of freedom, mass properties
  from the shape and a density, global or body-fixed axes, springs and dampers, and a new mesh made
  by itself before the stretched mesh gives out.
- *Experimental:* two fluids with a free surface (VOF) on OpenFOAM's incompressibleVoF, with fill
  level and placed regions of either fluid, contact angle, the volume of fluid 1 and the
  interface Courant number in the run monitor, and the free surface in the Results tab.
- Results: coloured surfaces, plane cuts, iso-surfaces (Q and lambda-2 vortices), streamlines,
  vector arrows, line plots, surface reports, saved times played through and recorded as a video.

### Solver add-ons (compiled OpenFOAM libraries, `tools/solver/openfoam`)

- `rotatingFrameWork` and `MRFstationaryWall` for the pressure-based solver in a rotating frame.
- `shockFluidMRF`: OpenFOAM's density-based solver with a rotating frame, a total-conditions inlet
  and a two-stage time step.
- *Experimental:* `densityFluid`, a density-based solver with upwind face fluxes (AUSM+-up, HLLC,
  Roe with an entropy fix and a cure for the carbuncle) beside the central one, and implicit steps
  with a smooth (Venkatakrishnan) reconstruction and an automatic Courant number between a lowest
  and a highest value.
- Corrected rigid-body movers for OpenFOAM 14 and 13 (`placedSixDoFRigidBodyMotion`), a
  rigid-body solver whose free directions turn with the body (`bodyFixedNewmark`) and the mesh
  velocity on the walls of a body with a prescribed motion (`prescribedBodyVelocity`).

### Assistant

- An optional chat in the GUI that works through the same tools as the GUI (also an MCP server
  for Claude Code or Codex): read-only by default; with write access, after you agree, it makes
  cases, applies pre-processor operations, changes and writes solver setups and starts or stops
  runs. Nothing about it is saved.

### Tools

- Mesh export for Fluent, STAR-CCM+ / pro-STAR, VTK, EnSight and SU2, with an SU2 checker.
- Reports on a finished mesh: layer coverage by wall area, surface fidelity, planarity of flat
  boundaries, checkMesh problems by region, wall stand-off.
- `tip_gap.py`: a tip clearance for a periodic turbomachinery passage.

### Tests and validation

- Regression suite with golden mesh hashes per OpenFOAM version (22 cases, including the eight
  cfMesh tutorials), which also guards each mesh's volume and patch areas.
- Edge-case suite: 28 generated geometries on six mesher paths, judged by checkMesh and by volume
  and wetted area.
- Settings schema check, settings measurements, solver setup matrix, and file-level and solver
  tests for sliding mesh, conjugate heat transfer, motion, parts, the density-based solver and VOF.
- Validation cases with references (`tests/validation/cases`) and a runner; results are published
  separately. The guide lists what passes and what does not.

### Known limitations

See the README's "Known limitations" and the guide. In short: snapped layers cannot be sized for
the flow; a cut-cell rotor without layers under a sliding mesh is not recommended; AUSM+-up with
first-order states has a small jump at sonic points in expansions; VOF is transient only and
leaves out the cases listed in the guide; OpenFOAM 13 and 14 have no overset meshes; Rotor 37 has
not been compared with flow data.
