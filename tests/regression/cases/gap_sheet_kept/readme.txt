A sheet without thickness: two layers of triangles that face away from each other, cells of
4 mm.

Why it is here: it looks like the contact of two parts (gap_parts_matching), but both of its
sides are walls of the flow, so it must not be taken for a closed gap. Neither cut cells nor a
snapped mesh can keep a wall without thickness, and the mesher has to say so. The sheet is a wall
(defaultType in renameBoundary), so the mesher stops with exit code 2 and "Input wall sheet has no
faces in the cut mesh"; no mesh is kept. With offset layers the verdict is FAIL(wall-missing).
Until 2026-12-23 the mesh got PASS; until 2026-12-24 defaultType without defaultName was passed
over, the sheet was no wall, and the verdict was FAIL(wall-missing) here as well.
The surface was written by a small script that is not in the repository.
