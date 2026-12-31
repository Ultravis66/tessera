A block on a floor, 0.033 from the outer boundary, in cells of 0.1 (0.05 on the floor); cut cells without layers.

Why it is here: the slot between block and boundary, a third of a cell wide, is not in the mesh. The boundary is
no wall, so narrowGaps neither refines nor seals the slot, and nothing said that it is gone. The shape check has to
(REVIEW(shape)). Made by a small generator script (seed 8664) that is not part of the repository.
