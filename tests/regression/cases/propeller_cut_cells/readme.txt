The propeller of propeller_offset_layers with cut cells and no boundary layers.
About 460 000 cells; one minute on four threads.

Why it is here: the blades are 1 to 4 mm thick and the cells on them 6.25 mm, so 3.6 % of
the wall area lies on a part thinner than a cell, which the cut cannot follow. The mesher
refines such parts by itself (cutCell/thinPartCells 1, thinPartLevels 2). No other regression
case has a thin wall without layers, so none exercises that refinement. Without it this mesh
has 219 000 cells, 2.2 % of the blade area tilted more than 30 degrees and the blade area
2.1 % short; with it 0.6 % and 0.45 %. The mesh must pass checkMesh.
