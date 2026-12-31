A plate a tenth of a cell thick, tilted against the grid, and no finer cells asked for at it. A mesh without the plate
passes checkMesh. The mesher has to notice that wall is missing: the thin-part refinement stops at two levels, where the
plate is still under half a cell, and the cut has to follow both its sides through one cell. Snapped cells have no cell
inside the plate to tell its two sides apart by. In every mesh the plate has its own area, 0.516, and the domain 1.438.
