The case bar_leaning_thick_layers (a bar of radius 0.15 leaving a spherical domain through the
sphere 12 degrees from its normal, 12 offset layers from 0.00224 at ratio 1.2, two cells of 0.0448
in all) with boundaryLayers/gradualRetraction 3.

Why it is here: the gradual retraction of the first cell (the twenty-first round of
docs/design/layer_fallbacks.md). Round the ring where the bar leaves the far field the layers fail
at many columns. Without the option those columns are one cell from the wall to the layers' outer
edge beside columns whose first cell is 0.00224 high. With ratio 3, 333 columns beside a cell
without layers, or beside a column whose first cell takes several layers, take their first layers
together (1,297 layers joined), so that no first cell is more than 3 times as high as the one
beside it. Columns made as one cell without layers 109 -> 53 (48 of them pinched at the wall),
faces above 70 degrees 87 -> 12, max non-orthogonality 78.1 -> 77.6, cells 30,392 -> 29,772; no
face stands off the surface. The case bar_leaning_thick_layers itself is unchanged (option off).
