The layer matrix's rotated cube (every face and edge oblique to the grid, wall cells 25 mm) on the
snapped mesh, layers of the constraint planner: 5 layers, ratio 1.3, first cell at most 5 mm, with
boundaryLayers/layerCellRows 3.

Why it is here: on a snapped mesh along an oblique wall the layer sheet's inner side is a staircase and
the cells behind it have most of their corners on it. Growing every hair to the same height pressed
those cells flat (91 failed the step's own check, 14 rounds of giving way); the hairs of a
neighbourhood now grow by the same amount. Stack 0.35 to 0.74 of the one asked for. Also covers the
layer split leaving a layer cell whole where a cell cut from it would be turned inside out.
Must pass checkMesh. Made with tests/layers_matrix (shape cube_rotated, --rows 3).
