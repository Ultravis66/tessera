A step with two blocks on it, one of them beside the outer boundary with a gap of one to two cells between, cells
0.03; snapped, legacyEnhanced layers.

Why it is here: the mesh closes the gap in one place, with a face that has each of its points on a wall and its
middle 0.84 cells off both. checkMesh passes and so do the checks of the walls, as each looks for points off the
surface. The shape check has to find it (REVIEW(shape)); with cells half the size the gap stays open and it must
find nothing. Made by a small generator script (seed 5407) that is not part of the repository.
