The layer matrix's airfoil slab (NACA 0012 with a sharp trailing edge between two symmetry planes, wall
cells 15.6 mm down to 3.9 mm at the nose), cut cells, layers of the legacy-enhanced method: 5 layers,
ratio 1.3, first cell at most 3.1 mm, with boundaryLayers/layerCellRows 3.

Why it is here: the legacy-family methods make one sheet of cells at most half the shortest wall edge
thick, on a cut-cell mesh a tenth to a fifth of a cell. With layerCellRows the finished sheet is made
thicker before it is split (its inner side moves along the wall's normal, the rows behind are pressed
together, every touched cell is checked). On this case the stack goes from 0.19 to 0.55 wall cells.
Covers: hairs ending on the symmetry planes (they move within the plane), cell sizes changing along
the wall, the trailing edge where the sheet ends. Must pass checkMesh.
Made with tests/layers_matrix (shape naca_te, --rows 3).
