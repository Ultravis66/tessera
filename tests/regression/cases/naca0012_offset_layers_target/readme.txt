The geometry and sizes of naca0012_offset_layers (NACA 0012 turned 8 degrees in a thin slab),
with the offset layers asked for by their total thickness: 8 layers, 8 mm thick on both sides
(boundaryLayers targetLayerThickness with boundaryLayerArchitecture offsetLayers).

Why it is here: it pins what a total thickness means for offset layers. The upper side also
gives a first cell height (0.4 mm), the lower side does not:
  - the lower side keeps thicknessRatio 1.3, which gives its first cell (0.335 mm);
  - the upper side alone would need ratio 1.22 to reach 8 mm from 0.4 mm, but all layered
    patches share the largest ratio (their columns meet layer by layer), so it takes 1.3 as
    well and its first cell (0.335 mm) stays below the height given.
The log states this per patch ("Offset layers: patch upper_6: total thickness 0.008 asked: 8
layers at ratio 1.3 from a first cell of 0.000335..."). The mesh must pass checkMesh.
