# meshDict settings reference

Generated from `schema/meshDict.schema.yaml` by `tools/schema/make_reference.py`;
do not edit by hand. 274 settings. `<name>` stands for a patch or object name.
For how the settings work together, see [MESHDICT.md](MESHDICT.md).

## Geometry

| Setting | Type | Units | Default | Meaning |
|---|---|---|---|---|
| `geometryPreprocessing` | dict |  |  | Clean the input surface first (weld near points, report small features). |
| `surfaceFile` | word |  |  | Surface geometry file, relative to the case folder. |
| `geometryPreprocessing/active` | bool |  |  | Switch the surface preprocessing on (off unless this is true). |
| `geometryPreprocessing/autoScaleWithCellSize` | bool |  |  | Limit the weld tolerance to minFeatureToCellRatio x minCellSize. |
| `geometryPreprocessing/minFeatureToCellRatio` | scalar |  |  | Feature size, relative to minCellSize, used by autoScaleWithCellSize. |
| `geometryPreprocessing/reportOnly` | bool |  |  | Only report what would be changed. |
| `geometryPreprocessing/selectiveWeld` | bool |  |  | Weld only where it does not merge distinct features. |
| `geometryPreprocessing/weldNearPoints` | bool |  |  | Merge surface points closer than weldTolerance. |
| `geometryPreprocessing/weldTolerance` | scalar | m |  | Distance below which surface points are merged. |
| `geometryPreprocessing/writeDiagnostics` | bool |  |  | Not implemented - accepted, but nothing is written. |

## Mesh size

| Setting | Type | Units | Default | Meaning |
|---|---|---|---|---|
| `anisotropicSources` | dict |  |  | Anisotropic scaling regions (cells stretched in chosen directions). |
| `boundaryCellSize` | scalar | m |  | Cell size at the whole surface. |
| `boundaryCellSizeRefinementThickness` | scalar | m |  | Distance from the surface over which boundaryCellSize is kept. |
| `checkForGluedMesh` | bool |  | False | Look for mesh regions glued to the rest only through points or edges. |
| `decomposePolyhedraIntoTetsAndPyrs` | bool |  | False | Split polyhedral template cells into tetrahedra and pyramids. |
| `enforceGeometryConstraints` | bool |  | False | Final optimisation enforces the optimiser's geometry constraints. |
| `keepCellsIntersectingBoundary` | bool |  | False | Keep the cells cut by the surface instead of removing them. |
| `keepCellsIntersectingPatches` | dict |  |  | Patches where cells cut by the surface are kept. |
| `maxCellSize` | scalar | m |  | Largest cell size; cells away from refinement have this size. |
| `minCellSize` | scalar | m |  | Smallest size for automatic refinement near surface detail. |
| `nonManifoldMeshing` | bool |  | False | Allow meshing of non-manifold surfaces. |
| `patchCellSize` | dict |  |  | Older form of per-patch cell size (prefer localRefinement). |
| `removeCellsIntersectingPatches` | dict |  |  | Patches where cells cut by the surface are removed. |
| `subsetCellSize` | dict |  |  | Older form of per-subset cell size (prefer localRefinement). |

## Refinement

| Setting | Type | Units | Default | Meaning |
|---|---|---|---|---|
| `edgeMeshRefinement` | dict |  |  | Refinement near edges given in separate files. |
| `gapFill` | dict |  |  | Fill narrow gaps between two patches with a set number of cells (tip clearance, seals). |
| `localRefinement` | dict |  |  | Refinement per surface patch or subset. |
| `narrowGaps` | dict |  |  | Gaps between walls that are too narrow for the cells asked for. The mesher finds them itself, and refines or seals them. |
| `objectRefinements` | dict |  |  | Refinement inside geometric shapes (box, sphere, cone, line, hollow cone). |
| `surfaceMeshRefinement` | dict |  |  | Refinement near additional surfaces given in separate files. |
| `anisotropicSources/<name>/centre` | vector | m |  | Box centre. |
| `anisotropicSources/<name>/lengthX` | scalar | m |  | Box size along x. |
| `anisotropicSources/<name>/lengthY` | scalar | m |  | Box size along y. |
| `anisotropicSources/<name>/lengthZ` | scalar | m |  | Box size along z. |
| `anisotropicSources/<name>/normal` | vector |  |  | Normal of the scaling plane. |
| `anisotropicSources/<name>/origin` | vector | m |  | A point on the scaling plane. |
| `anisotropicSources/<name>/scaleX` | scalar |  |  | Scaling factor along x inside the box. |
| `anisotropicSources/<name>/scaleY` | scalar |  |  | Scaling factor along y inside the box. |
| `anisotropicSources/<name>/scaleZ` | scalar |  |  | Scaling factor along z inside the box. |
| `anisotropicSources/<name>/scalingDistance` | scalar | m |  | Distance from the plane over which scaling applies. |
| `anisotropicSources/<name>/scalingFactor` | scalar |  |  | Scaling factor normal to the plane. |
| `anisotropicSources/<name>/type` | enum |  |  | Kind of anisotropic source. Choices: `box`, `plane`. |
| `edgeMeshRefinement/<name>/additionalRefinementLevels` | label |  |  | Refinement levels beyond maxCellSize near the edges. |
| `edgeMeshRefinement/<name>/cellSize` | scalar | m |  | Cell size near the edges. |
| `edgeMeshRefinement/<name>/edgeFile` | word |  |  | Edge file (.eMesh, .vtk) that drives the refinement. |
| `edgeMeshRefinement/<name>/refinementThickness` | scalar | m |  | Distance from the edges over which the refinement is kept. |
| `gapFill/<name>/cellsAcrossGap` | label |  | 6 | Cells from one patch to the other, boundary-layer cells included. |
| `gapFill/<name>/layersInGap` | bool |  | False | Keep one boundary-layer sheet on the first patch in the gap (exact count) instead of no layers. |
| `gapFill/<name>/maxGap` | scalar | m | -1 | Fill only where the patches are closer than this (default 3 x the narrowest gap). |
| `gapFill/<name>/patches` | wordList |  |  | The two patches facing each other across the gap; the first keeps its boundary layer. |
| `localRefinement/<name>/additionalRefinementLevels` | label |  |  | Refinement levels beyond maxCellSize (each level halves the size). |
| `localRefinement/<name>/cellSize` | scalar | m |  | Target cell size at this patch (the largest cell allowed there). |
| `localRefinement/<name>/minCellSize` | scalar | m |  | Smallest cell automatic refinement may make at this patch. |
| `localRefinement/<name>/refinementThickness` | scalar | m |  | Distance from the patch over which the refinement is kept. |
| `narrowGaps/cellsAcross` | scalar | cells | 2 (snapped: 4) | Cells to fit across the gaps that are refined. |
| `narrowGaps/maxAddedCells` | scalar |  | 0.5 | Limit on the cells the gaps may add, as a share of the cells along the walls. |
| `narrowGaps/maxLevels` | label |  | 4 | Most times the cells in a gap may be halved, from the size asked for on the wall. |
| `narrowGaps/narrowerThan` | scalar | cells | 1 (snapped: 3) | Gaps narrower than this many cells get smaller ones; 0 switches that off. |
| `narrowGaps/neverSeal` | wordList |  | () | Patches whose gaps are never sealed (names or expressions). |
| `narrowGaps/seal` | bool |  | true | Fill the gaps that are still narrower than sealNarrowerThan cells. The geometry file is not changed. |
| `narrowGaps/sealBelow` | scalar | m | 0 | Also seal every gap narrower than this width, whatever the cells. |
| `narrowGaps/sealNarrowerThan` | scalar | cells | 1 (snapped: 3) | Gaps narrower than this many cells are sealed, after the finer cells are given out. |
| `objectRefinements/<name>/additionalRefinementLevels` | label |  |  | Refinement levels beyond maxCellSize inside the object. |
| `objectRefinements/<name>/cellSize` | scalar | m |  | Cell size inside the object. |
| `objectRefinements/<name>/centre` | vector | m |  | Centre of a box or sphere. |
| `objectRefinements/<name>/lengthX` | scalar | m |  | Box size along x. |
| `objectRefinements/<name>/lengthY` | scalar | m |  | Box size along y. |
| `objectRefinements/<name>/lengthZ` | scalar | m |  | Box size along z. |
| `objectRefinements/<name>/p0` | vector | m |  | First end point (cone, hollow cone, line). |
| `objectRefinements/<name>/p1` | vector | m |  | Second end point (cone, hollow cone, line). |
| `objectRefinements/<name>/radius` | scalar | m |  | Sphere radius. |
| `objectRefinements/<name>/radius0` | scalar | m |  | Cone radius at p0. |
| `objectRefinements/<name>/radius0_Inner` | scalar | m |  | Hollow cone inner radius at p0. |
| `objectRefinements/<name>/radius0_Outer` | scalar | m |  | Hollow cone outer radius at p0. |
| `objectRefinements/<name>/radius1` | scalar | m |  | Cone radius at p1. |
| `objectRefinements/<name>/radius1_Inner` | scalar | m |  | Hollow cone inner radius at p1. |
| `objectRefinements/<name>/radius1_Outer` | scalar | m |  | Hollow cone outer radius at p1. |
| `objectRefinements/<name>/refinementThickness` | scalar | m |  | Extra distance outside the object that is also refined. |
| `objectRefinements/<name>/type` | enum |  |  | Shape of the refinement object. Choices: `box`, `sphere`, `cone`, `hollowCone`, `line`. |
| `patchCellSize/<name>/cellSize` | scalar | m |  | Cell size at this patch. |
| `subsetCellSize/<name>/cellSize` | scalar | m |  | Cell size at this surface subset. |
| `surfaceMeshRefinement/<name>/additionalRefinementLevels` | label |  |  | Refinement levels beyond maxCellSize near the surface. |
| `surfaceMeshRefinement/<name>/cellSize` | scalar | m |  | Cell size near the surface. |
| `surfaceMeshRefinement/<name>/refinementThickness` | scalar | m |  | Distance from the surface over which the refinement is kept. |
| `surfaceMeshRefinement/<name>/surfaceFile` | word |  |  | Surface file that drives the refinement. |

## Boundary layers

| Setting | Type | Units | Default | Meaning |
|---|---|---|---|---|
| `boundaryLayers` | dict |  |  | Boundary-layer (prism layer) settings. |
| `boundaryLayers/boundaryLayerArchitecture` | enum |  | legacyEnhanced | Which boundary-layer method to use. Choices: `legacy`, `legacyEnhanced`, `constraintPlanner`, `offsetLayers`. |
| `boundaryLayers/cappedFirstLayerGrowth` | enum |  | remainder | What happens where maxFirstLayerThickness limits the first layer. Choices: `remainder`, `stretch`. |
| `boundaryLayers/cfmitchV52aFrontCensus` | bool |  | False | Count prospective sheet columns that cannot reach the planned depth. |
| `boundaryLayers/compareSheetRecovery` | bool |  | False | Try one recovery on the best failing sheet and retain it only if quality improves and wall checks hold. |
| `boundaryLayers/concaveEdgeAngle` | scalar | degrees | 60 | Offset layers only, with followConcaveEdges - a concave edge between two layered walls counts as sharp when the walls' normals are this far apart or more. |
| `boundaryLayers/concaveSeamReach` | scalar |  | 0.3 | Offset layers only, with followConcaveEdges - the open rim of a layered wall that ends on another layered wall without sharing its points (a blade standing on a hub whose triangles do not match the blade's) is followed as a concave edge when the other wall lies within this share of the layer thickness (or of the cell size there, if that is smaller) of the rim. |
| `boundaryLayers/constraintPlanner` | dict |  |  | Settings of the constraint-planner layer method. |
| `boundaryLayers/continueOntoCoplanarPatches` | bool |  | True | 2D mesher only - a patch with fewer layers that lies in the plane of a patch with layers takes the same layers, on to the next corner. |
| `boundaryLayers/cornerCells` | bool |  | True | Offset layers only - a wall face that runs straight across a sharp concave edge between two layered walls (a blade on a hub, a shaft on a housing), with points on both walls, gets the corner under it as a cell of its own, so that the wall follows the edge. |
| `boundaryLayers/excludedPatches` | wordList |  |  | Patches that get no boundary layers (stock cfMesh option; implemented as a single layer). |
| `boundaryLayers/followConcaveEdges` | bool |  | True | Offset layers only - at a sharp concave edge between two layered walls (a step, a junction without fillet) the layers run into the corner and the mesh's wall follows both walls up to the edge. |
| `boundaryLayers/footSmoothingMaxTurn` | scalar |  | 0.3 | Offset layers only - evening out moves a column's foot at most this share of the column's height away from the nearest wall point. |
| `boundaryLayers/footSmoothingSweeps` | label |  | 20 | Offset layers only - how many sweeps spread the wall ends of the layer columns evenly over the wall. 0 puts each on the nearest wall point. |
| `boundaryLayers/gradualRetraction` | scalar |  | 0 | Offset layers only - a column that cannot hold its thin first layers joins only those into its first cell and keeps the layers above, and the columns round a tall first cell step down to it, no first cell more than this many times as high as the one beside it. 0 (off) or 1.5 and more; 3 is a good value. |
| `boundaryLayers/joinFailedColumns` | bool |  | True | Offset layers only - a face of the layers' outer edge under which neither layers nor one cell fit is built as one cell together with a face next to it, so the wall never stays at the outer edge; a cell without layers whose wall face would be skewed is treated the same way. |
| `boundaryLayers/junctionCells` | bool |  | True | Offset layers only - where a layered wall leaves through a flat boundary without layers (a periodic side, an inlet) at a shallow angle, leaning over the flow, the layers stand square to the wall up to the boundary and one closing cell per face fills the wedge between them, the boundary and the wall. |
| `boundaryLayers/knifeEdgeAngle` | scalar | degrees | 70 | Offset layers only - a convex edge between two layered walls counts as sharp (knifeEdgeFans, knifeEdgeThickness) when the walls' normals are this far apart or more. |
| `boundaryLayers/knifeEdgeFanSideFraction` | scalar |  | 0.5 | *(experimental)* Offset layers with knifeEdgeFansOblique only - a column right beside a fan in blocks that stands on less than this share of a grid face joins the column behind it (away from the fan). The fan's side cuts narrow pieces off the grid faces next to it; a column on such a piece divides the edge differently from the fan's blocks, and the face between the two is steep. |
| `boundaryLayers/knifeEdgeFans` | bool |  | True | Offset layers only - a fan of wedge-shaped columns round every sharp convex edge of the layered walls that runs along a grid direction (a trailing edge, the corners of a blunt base). |
| `boundaryLayers/knifeEdgeFansFrom` | scalar | cells | 1.2 | *(experimental)* Offset layers only, with knifeEdgeFansOblique - a sharp edge that does not run along the grid gets a fan in blocks where the layers are at least this many cell sizes thick (on average along the line). |
| `boundaryLayers/knifeEdgeFansOblique` | bool |  | False | *(experimental)* Offset layers only - fans in blocks round sharp convex edges that do not run along the grid (a swept trailing edge, a blade's edges, the rim of a lens), where the layers are thick against the cells. |
| `boundaryLayers/knifeEdgePartFraction` | scalar |  | 0 | *(experimental)* On a layer retry, end the stack before the sharp edge where a grid-aligned wedge fan failed (0 disables this). |
| `boundaryLayers/knifeEdgeSlope` | scalar |  | 0.5 | *(experimental)* Offset layers only, with knifeEdgeThickness - the layer thickness grows by this much per distance from the sharp edge. |
| `boundaryLayers/knifeEdgeThickness` | scalar |  | 0 | *(experimental)* Offset layers only - thin the layers towards every sharp convex edge, down to this many cell sizes at the edge (0 - only where knifeEdgeThinFrom says so). |
| `boundaryLayers/knifeEdgeThinFrom` | scalar |  | 2 | Offset layers only - where the layers are more than this many cells thick at a sharp convex edge they thin to one cell at the edge (0 - never). |
| `boundaryLayers/layerCellRows` | label |  | 1 | Local background-cell rows available for wall-normal stack adjustment in 3D Legacy enhanced and Constraint planner. |
| `boundaryLayers/layerFallback` | bool |  | True | With cut cells, refine a small group of unresolved wall faces once. With offset layers, try ending layers at damaged places after retreat runs out. Go on with the next layer method when one leaves cells that are not valid. |
| `boundaryLayers/localLayerRepair` | bool |  | False | Retry a rejected sheet split on conforming prism columns. |
| `boundaryLayers/maxFirstLayerThickness` | scalar | m |  | Upper limit on the first cell at the split. Offset layers uses it as the nominal first height. |
| `boundaryLayers/maxGapFraction` | scalar |  | 0.3333 | The largest share of a gap between two facing walls that the layers of each wall may take. |
| `boundaryLayers/maxLayerSkewAngle` | scalar |  | 45 | Offset layers only - a column whose layer cells would lean more than this (degrees) is made as one cell without layers. |
| `boundaryLayers/minColumnAreaFraction` | scalar |  | 0.1 | Offset layers only - a column standing on less than this share of a grid cell's face is merged into a neighbouring column. |
| `boundaryLayers/minOuterCellFraction` | scalar |  | 0.05 | Offset layers only - a cell outside the layers that the cut left under this share of its largest neighbour is merged with a neighbouring cell. |
| `boundaryLayers/nLayers` | label |  | 0 | Number of layers on EVERY patch (0 = none); patches can override it. |
| `boundaryLayers/openFailedColumns` | bool |  | False | *(experimental)* Offset layers only - where neither layers nor one cell fit under a face of the layers' outer edge, the grid cell above it takes the space down to the wall, instead of the face staying a wall face. |
| `boundaryLayers/optimisationParameters` | dict |  |  | Parameters of the layer optimisation (optimiseLayer). |
| `boundaryLayers/optimiseLayer` | bool |  |  | Smooth the layer thickness and normals after generation. |
| `boundaryLayers/optimiseLayerBuffer` | bool |  | False | With optimiseLayer, protect a buffer layer during the layer optimisation (stock cfMesh behaviour). |
| `boundaryLayers/outerEdgeFacesByPoints` | bool |  | True | Offset layers only - a face whose points all lie on the layers' outer edge is a face of that edge and gets a column, also where its centre lies nearer the wall than the outer edge (a face across a thin edge). |
| `boundaryLayers/patchBoundaryLayers` | dict |  |  | Per-patch overrides of the layer settings. |
| `boundaryLayers/patchRoles` | dict |  |  | Which patches are blade, hub, shroud, periodic or inlet/outlet - for rotor and stator cases. |
| `boundaryLayers/postBLSnap` | bool |  |  | Re-project drifted wall points onto the surface before the layers are split. |
| `boundaryLayers/postBLSnapTolerance` | scalar | m | 1e-06 | Distance from the surface above which a point is re-projected. |
| `boundaryLayers/preserveFirstLayer` | bool |  | False | Offset layers only. Try to preserve first-cell height by compressing or ending outer layers locally. |
| `boundaryLayers/repairBudget` | scalar |  | 1.5 | Offset layers - how much work the rounds that mend the layers, the stages that give them up in places and the further quality passes may cost, counted in whole meshes of 16 million cells or more (a smaller mesh gets more of them, up to sixteen times as many); once it is used up the mesh with the soundest wall is kept and written (0 - no limit). |
| `boundaryLayers/repairLayerRows` | bool |  |  | Try moving interior rows of a sheet together to improve face decomposition before committing cells. |
| `boundaryLayers/retreatClear` | bool |  | True | Offset layers only, with retreatFromFailedColumns - every place where the layers could not be kept, and every wall face the wall check finds off the surface on or next to a wall with layers, is handed to the retreat; where thinning the layers to a tenth does not clear a place they are thinned to a fiftieth there, and the rounds go on until nothing stands off. |
| `boundaryLayers/retreatFromFailedColumns` | label |  | 6 | Offset layers only - where a column of layer cells could not be built or kept, or the wall check finds the wall off the surface, the mesh is made once more with the layers thinned towards that place, so that no lump of wall as high as the layers is left there. The value is how many such extra rounds are allowed. |
| `boundaryLayers/retreatOneCellBelow` | scalar |  | 0 | Offset layers only, with retreatFromFailedColumns - a column whose stack the retreat has thinned to no more than this many times the first layer asked for is made as one cell, not all the layers squeezed into that height (0, the default - the layers are kept however thin, and the log counts such columns). |
| `boundaryLayers/retreatRefinement` | bool |  | True | Offset layers only, with retreatFromFailedColumns - at a sharp convex edge where the layers are already as thin as the cells allow, a place where they could not be kept gets its cells refined one level, since thinning gains nothing there. |
| `boundaryLayers/rimClearCells` | scalar |  | 1.75 | Offset layers only - where a wall with layers meets a wall without them at a sharp convex edge (the side of a blade at a tip without layers), the layers thin to nothing and stop this many cells short of the edge. |
| `boundaryLayers/rimOneCellBelow` | scalar |  | 0.1 | Offset layers - where the layers thin to nothing beside a wall without layers (a rim, a wall that goes on bare), or were thinned further than this where they could not be kept, a stack under this share of the thickness asked for is made as one cell instead of all the layers squeezed into that height (0 - the layers are kept to the end). |
| `boundaryLayers/tallLayerColumn` | scalar |  | 3 | Offset layers only - a column of a stack at least this many grid cells thick keeps its layers where a shorter one would be made as one cell (0 - never). |
| `boundaryLayers/taperToBareWall` | bool |  | True | Offset layers - where a wall with layers goes on as a wall without them with no sharp edge between the two (a blade root running out into a hub without layers, a hub going on as a shaft), the layers thin to nothing before that line, as they do before a sharp rim. |
| `boundaryLayers/targetLayerThickness` | scalar | m | 0 | Requested wall-normal distance from the wall to the outer face of the entire layer stack in 3D Legacy enhanced, Constraint planner and Offset layers. |
| `boundaryLayers/terminationPatches` | wordList |  |  | Patches where layers on neighbouring walls must end. |
| `boundaryLayers/thicknessRatio` | scalar |  |  | Growth ratio between neighbouring layers. |
| `boundaryLayers/untangleLayers` | bool |  |  | Allow the final untangling to move layer points. |
| `boundaryLayers/constraintPlanner/heightPlanner` | dict |  |  | Smooths planned layer heights between neighbouring wall points before the layers are built. |
| `boundaryLayers/constraintPlanner/maxLayerStep` | label |  | 2 | Largest allowed change in layer count between neighbouring faces of a patch. |
| `boundaryLayers/constraintPlanner/neutralProjectionFloor` | scalar |  | 0 | Lower limit on layer height where layered and layer-free patches meet (fraction; 0 = off). |
| `boundaryLayers/constraintPlanner/heightPlanner/enabled` | bool |  | False | Turn the height planner on. |
| `boundaryLayers/constraintPlanner/heightPlanner/iterations` | label |  | 1 | Number of height-planner iterations. |
| `boundaryLayers/constraintPlanner/heightPlanner/maxEdgeRatio` | scalar |  | 1.5 | Largest allowed height ratio between the two ends of a wall edge. |
| `boundaryLayers/constraintPlanner/heightPlanner/maxMoveFraction` | scalar |  | 0.05 | Largest height change per point and iteration, as a fraction of its height. |
| `boundaryLayers/optimisationParameters/featureSizeFactor` | scalar |  | 0.3 | Layer thickness limit relative to the local feature size. |
| `boundaryLayers/optimisationParameters/maxNumIterations` | label |  | 5 | Iterations of the layer optimisation. |
| `boundaryLayers/optimisationParameters/maxThicknessIterations` | label |  | 100 | Iteration limit of the thickness adjustment. |
| `boundaryLayers/optimisationParameters/minThicknessFraction` | scalar |  | 0.0001 | Smallest allowed layer thickness, relative to the requested thickness. |
| `boundaryLayers/optimisationParameters/nSmoothNormals` | label |  | 5 | Smoothing iterations for the layer normals. |
| `boundaryLayers/optimisationParameters/reCalculateNormals` | bool |  | True | Recompute layer normals during optimisation. |
| `boundaryLayers/optimisationParameters/recalculateNormals` | bool |  | True | The same switch as reCalculateNormals (either spelling works). |
| `boundaryLayers/optimisationParameters/relFlatnessTol` | scalar |  |  | Tolerance for splitting non-planar layer base faces into triangles. |
| `boundaryLayers/optimisationParameters/relThicknessTol` | scalar |  | 0.15 | Allowed relative thickness variation between neighbouring layer points. |
| `boundaryLayers/patchBoundaryLayers/<name>/allowDiscontinuity` | bool |  | False | Let the layer count on this patch differ from its neighbours'. |
| `boundaryLayers/patchBoundaryLayers/<name>/maxFirstLayerThickness` | scalar | m |  | Upper limit on the first cell at the split on this patch. Offset layers uses it as the nominal first height. |
| `boundaryLayers/patchBoundaryLayers/<name>/nLayers` | label |  |  | Number of layers on this patch (0 = none). |
| `boundaryLayers/patchBoundaryLayers/<name>/targetLayerThickness` | scalar | m |  | Override the global wall-normal stack thickness for this patch, in metres. |
| `boundaryLayers/patchBoundaryLayers/<name>/thicknessRatio` | scalar |  |  | Nominal growth ratio on this patch. A physical target paired with a first-cell cap determines the ratio instead. |
| `boundaryLayers/patchRoles/blade` | wordList |  |  | Blade patches (walls that meet hub and shroud). |
| `boundaryLayers/patchRoles/hub` | wordList |  |  | Hub patches. |
| `boundaryLayers/patchRoles/inletOutlet` | wordList |  |  | Inlet, outlet and far-field patches (for junction handling; it does not remove layers). |
| `boundaryLayers/patchRoles/periodic` | wordList |  |  | Periodic patches; layers end at them. |
| `boundaryLayers/patchRoles/shroud` | wordList |  |  | Shroud (casing) patches. |
| `boundaryLayers/patchRoles/wall` | wordList |  |  | Wall patches (get layers). |

## Patches

| Setting | Type | Units | Default | Meaning |
|---|---|---|---|---|
| `renameBoundary` | dict |  |  | Rename patches and set their types in the final mesh. |
| `renameBoundary/defaultName` | word |  |  | Name for patches not listed in newPatchNames. |
| `renameBoundary/defaultType` | word |  |  | Type for patches not listed in newPatchNames. |
| `renameBoundary/newPatchNames` | dict |  |  | One sub-dictionary per original patch name with newName and type. |
| `renameBoundary/newPatchNames/<name>/newName` | word |  |  | New name of this patch. |
| `renameBoundary/newPatchNames/<name>/type` | enum |  |  | OpenFOAM patch type of this patch. Choices: `patch`, `wall`, `symmetryPlane`, `symmetry`, `empty`, `cyclic`, `wedge`. |

## Quality

| Setting | Type | Units | Default | Meaning |
|---|---|---|---|---|
| `meshQuality` | dict |  |  | Quality targets and the repair loop (on by default). |
| `moveStrandedEdgeVertices` | bool |  | True | Snapped meshes - a boundary vertex on the edge between two patches that the projection left in the air is moved onto that edge. |
| `protectNarrowPatches` | bool |  | True | Refine small, connected narrow source patches before snapping. |
| `verboseLog` | bool |  | False | Write the per-item diagnostics to the log (one line per cell, point, edge or repair candidate). |
| `meshQuality/enabled` | bool |  | True | Run the quality loop (on by default). |
| `meshQuality/faceTetPasses` | label |  | 0 | Passes that may be made only to clear faces failing the tetrahedron decomposition (0 = none). |
| `meshQuality/maxAcceptableSkewness` | scalar |  | 3.8 | Passes at or above this skewness count as failing (checkMesh fails at 4). |
| `meshQuality/maxRefinementPasses` | label |  | 4 | Local refinement passes after the first (0 = one pass only). |
| `meshQuality/minRefinementCellSize` | scalar | m | readScalar(meshDict.lookup("maxCellSize"))/256.0 | The loop never refines below this cell size (default maxCellSize/256, or a quarter of the smallest cellSize asked for if that is less). With the default, a cut mesh that still fails there gets cells up to two levels finer at the failing places alone; a size given here is never gone below. |
| `meshQuality/targetMaxSkewness` | scalar |  | 3.5 | Skewness target; checkMesh fails at 4. |
| `meshQuality/validityGate` | bool |  | True | Repair the kept mesh locally when it still fails regular checkMesh. |

## Experimental

| Setting | Type | Units | Default | Meaning |
|---|---|---|---|---|
| `boundaryLayers/autoDetectBoundaryJunctions` | bool |  | False | *(experimental)* Find layer/layer and layer/no-layer junctions from the layer counts, not from patch lists. |
| `boundaryLayers/blSharpEdgeAngleDeg` | scalar | deg | 75 | *(experimental)* Edge angle above which a wall edge counts as sharp for layer handling. |
| `boundaryLayers/blblCornerAcuteThreshold` | scalar |  | 0.3 | *(experimental)* Normal dot product below which a layer/layer corner counts as acute. |
| `boundaryLayers/blblFeatureAngleDeg` | scalar | deg | 40 | *(experimental)* Angle between two layered patches above which their junction gets the junction ramp. |
| `boundaryLayers/cfmitchV10KCrossPatchLayerSync` | bool |  | False | *(experimental)* Synchronise layer counts across patch junctions (V10K). |
| `boundaryLayers/cfmitchV11BProbeNormalRejected` | bool |  | False | *(experimental)* Diagnostic - test periodic fans rejected by the normal check, without staging them. |
| `boundaryLayers/cfmitchV11CCommitProvenNormalRejected` | bool |  | False | *(experimental)* Merge normal-rejected periodic fans when the full virtual proof succeeds (V11C). |
| `boundaryLayers/cfmitchV52bApplyFrontCaps` | bool |  | False | *(experimental)* Limit column depth on a fresh split using safe depths from front inspection. |
| `boundaryLayers/cfmitchV57QuadFanEscape` | bool |  | False | *(experimental)* Replace invalid layer quads by four triangles around the face centre (V5.7). |
| `boundaryLayers/cfmitchV8NeutralSeamBackoff` | bool |  |  | *(experimental)* Reduce layers next to neutral (e.g. periodic) seams (V8). |
| `boundaryLayers/cfmitchV8NeutralSeamMaxLayers` | label |  | 5 | *(experimental)* Most layers next to neutral seams with cfmitchV8NeutralSeamBackoff. |
| `boundaryLayers/cfmitchV9MergePeriodicFaceFans` | bool |  | False | *(experimental)* Merge fan-split faces on periodic patches back into one face (V9). |
| `boundaryLayers/contactLineSmootherIterations` | label |  | 2 | *(experimental)* Iterations of the contact-line height smoother. |
| `boundaryLayers/contactLineSmootherMaxMoveFraction` | scalar |  | 0.5 | *(experimental)* Largest height change per iteration (fraction). |
| `boundaryLayers/contactLineSmootherMinCollapse` | scalar |  | 0.35 | *(experimental)* Smallest height scale the smoother may impose. |
| `boundaryLayers/detectGaps` | bool |  |  | *(experimental)* Detect narrow gaps between patches (e.g. blade tip and casing) and reduce layers there. |
| `boundaryLayers/gapLoserRing1MaxLayers` | label |  | 1 | *(experimental)* Most layers in ring 1 around gap points on the side that gives way. |
| `boundaryLayers/gapLoserRing1Suppress` | bool |  | True | *(experimental)* Suppress layers entirely in ring 1 of the side that gives way. |
| `boundaryLayers/gapPatchPairs` | patchPairList |  |  | *(experimental)* Patch pairs checked for gaps, e.g. ((blade_1 shroud) (blade_2 shroud)). |
| `boundaryLayers/gapThreshold` | scalar | m |  | *(experimental)* Gaps narrower than this count as gaps. |
| `boundaryLayers/heightFirstQualityRepair` | bool |  | False | *(experimental)* Try reducing heights near failing points in automatic sheet recovery. |
| `boundaryLayers/heightFirstRing1Scale` | scalar |  | 0.85 | *(experimental)* Height scale in ring 1 around failing points. |
| `boundaryLayers/heightFirstRing2Scale` | scalar |  | 0.95 | *(experimental)* Height scale in ring 2 around failing points. |
| `boundaryLayers/heightFirstSeedScale` | scalar |  | 0.75 | *(experimental)* Height scale at the failing points. |
| `boundaryLayers/layerScaleRing3` | scalar |  | 0.75 | *(experimental)* Layer-height scale in ring 3 of the junction ramp. |
| `boundaryLayers/layerScaleRing4` | scalar |  | 0.6 | *(experimental)* Layer-height scale in ring 4 of the junction ramp. |
| `boundaryLayers/periodicNeutralTaperFloor` | scalar |  | 0.0 | *(experimental)* Smallest layer-height scale where layers taper towards a periodic patch. |
| `boundaryLayers/postOptimizerReprojPasses` | label |  | 5 | *(experimental)* Passes of the limited re-projection after the optimiser. Runs only where this or postOptimizerReprojStepFraction is written; the points go back to the wall without it. |
| `boundaryLayers/postOptimizerReprojStepFraction` | scalar |  | 0.02 | *(experimental)* Fraction of the distance to the surface moved per pass. |
| `boundaryLayers/preRefBLAutoRepair` | bool |  | False | *(experimental)* Try a second split on the restored sheet when the first produces bad pyramids with known parent faces. |
| `boundaryLayers/tripleJunctionFaceRingExclusion` | bool |  | False | *(experimental)* Exclude layers on the ring of faces around blade/hub/shroud triple junctions. |
| `boundaryLayers/tripleJunctionNeutralPatches` | wordList |  |  | *(experimental)* Neutral patches (e.g. periodic) at triple junctions (legacy list; ignored in auto mode). |
| `boundaryLayers/tripleJunctionProtectedRing0Scale` | scalar |  | 1.0 | *(experimental)* Layer-height scale at protected triple-junction points. |
| `boundaryLayers/tripleJunctionSuppressPatches` | wordList |  |  | *(experimental)* Patches whose layers give way at triple junctions (legacy list; ignored in auto mode). |
| `boundaryLayers/tripleJunctionWallPatches` | wordList |  |  | *(experimental)* Wall patches of the triple junctions (legacy list; ignored when autoDetectBoundaryJunctions is on). |
| `boundaryLayers/useContactLineHeightSmoother` | bool |  | False | *(experimental)* Smooth layer heights along contact lines (settings below). |
| `boundaryLayers/useContactLinePolicy` | bool |  | False | *(experimental)* Apply the contact-line policy where layered and layer-free patches meet. |
| `boundaryLayers/useHardBLBLCapCells` | bool |  | False | *(experimental)* Build cap cells where two layered walls meet (layer/layer junction cells). |
| `boundaryLayers/useHardBLBLCapVertexInsertion` | bool |  | False | *(experimental)* Insert vertices in layer/layer cap cells (requires useHardBLBLReducedCells). |
| `boundaryLayers/useHardBLBLReducedCells` | bool |  | False | *(experimental)* Use reduced-topology cells at layer/layer junctions (needed for vertex insertion). |

## Advanced

| Setting | Type | Units | Default | Meaning |
|---|---|---|---|---|
| `workflowControls` | dict |  |  | Stop at a named meshing step or resume a saved workflow. |
| `workflowControls/restartFromLatestStep` | bool |  | False | Read the saved workflow state and continue from its latest completed step. |
| `workflowControls/stopAfter` | word |  |  | Stop and write workflow state after the named step. |

## Cut cells

| Setting | Type | Units | Default | Meaning |
|---|---|---|---|---|
| `cutCell` | dict |  |  | Cut-cell boundary - the cells crossed by the surface are clipped by it instead of snapped onto it. |
| `rootBoxShift` | scalar |  | 0.3333 with cut cells or offset layers, else 0 | Move the grid by this fraction of the largest cell size, so no grid plane lies in a flat boundary. |
| `cutCell/absorbFraction` | scalar |  | 0.25 | A bad wall cell smaller than this fraction of its largest neighbour may be absorbed into the wall when merging and point moves fail. |
| `cutCell/absorbInvalidFraction` | scalar |  | 1.0 | The same limit for an inverted cell (which fails checkMesh whatever else is done). |
| `cutCell/absorbLayerColumns` | bool |  | False | Offset layers - allow the last repair to remove a cell that stands on a layered wall and is as tall as its layers. |
| `cutCell/allowIsolatedWallOffsets` | bool |  | False | Allow a warning for up to eight isolated offsets on flat walls only, with all cell checks unchanged. |
| `cutCell/cutThinParts` | bool |  | False | A grid edge that passes through a part thinner than the cell is cut twice, where it enters and where it leaves, and the faces the part crosses are cut in two. |
| `cutCell/dropFraction` | scalar |  | 0.1 | Invalid cut cells smaller than this fraction of their largest neighbour may be dropped. |
| `cutCell/enabled` | bool |  | False | Clip cells at the surface. With offset layers it is on unless written as no; then the mesh is snapped. |
| `cutCell/exactFlatBoundaries` | bool |  | True | Flat boundaries (inlet, outlet, periodic side, symmetry plane, a side of a box) are cut by their own plane instead of through the distance field. |
| `cutCell/finalAbsorbFraction` | scalar |  | 4.0 | In the final repair, a wall cell that would fail checkMesh may be absorbed into the wall up to this many times its largest neighbour's volume. |
| `cutCell/finalMoveFraction` | scalar |  | 0.3 | In the final repair, interior points may move up to this fraction of their longest edge (every move is checked against checkMesh's formulas). |
| `cutCell/finalRepair` | bool |  | True | Run the same local repair on the finished mesh (after the boundary layers and quality loop). |
| `cutCell/finalRepairKeepWallClosed` | bool |  | False | Keep the wall a closed surface when the final repair absorbs cells (checkMesh does not require it). |
| `cutCell/keepDisconnectedRegions` | bool |  | False | Keep cells that no face joins to the main flow region. By default only the largest connected flow region is meshed. |
| `cutCell/maxWallRepairDistance` | scalar | m | 0 | Maximum sampled distance from a newly exposed repair face to its own input surface. Zero uses the usual quality-based repair. |
| `cutCell/minCellVolumeFraction` | scalar |  | 0.2 with cut cells and no boundary layers; else 0 (off) | Merge cut cells smaller than this fraction of the grid cell they were cut from. |
| `cutCell/optimiseVolume` | bool |  |  | Smooth the interior of a cut mesh while holding boundary points fixed. Offset layers bypass this step. |
| `cutCell/optionalWallPatches` | wordList |  | () | Input region names of walls that may legitimately lie outside the retained fluid. |
| `cutCell/recoverClosedWall` | word |  | omitted | Name one complete input wall region whose closed bodies must survive cutting. |
| `cutCell/recoverSharpEdges` | bool |  | True | Cut lines follow the surface triangles round sharp edges, inside one patch as well as between patches, and a cell that wraps round a sharp edge is split in two along it. |
| `cutCell/recoveryMaxDistance` | scalar |  | omitted | Maximum sampled distance in case length units for accepting a refined wall. |
| `cutCell/repairGroupMerges` | bool |  | True | Allow the repair to merge three or more cells (agglomeration). |
| `cutCell/repairMaxAspectRatio` | scalar |  | 900 | Repair target - cells above this aspect ratio are merged with a neighbour (checkMesh fails above 1000). |
| `cutCell/repairMaxNonOrtho` | scalar |  | 80 | Repair target - faces above this non-orthogonality (degrees) are repaired (checkMesh fails at 90). |
| `cutCell/repairMaxSkewness` | scalar |  | 3.5 | Repair target - faces above this skewness are repaired (checkMesh fails above 4). |
| `cutCell/repairMoves` | bool |  | True | Allow the repair to move grid points that are not on the surface. |
| `cutCell/repairRounds` | int |  | 30 | Rounds of the local repair. |
| `cutCell/slideLayersAtEndPlanes` | bool |  | True | With cut cells, where a boundary-layer step would cross a flat end plane (inlet, outlet, periodic), slide the layer point into the plane instead of collapsing the step to zero height. Without it layer subdivision is rejected on Rotor37 and the wall keeps one thick layer. |
| `cutCell/snapFraction` | scalar |  | 0.2 | Grid points closer to the surface than this times the local cell size are pushed off it to that distance. |
| `cutCell/splitAtPatchJunctions` | bool |  | True | Recover the sharp edges between patches (off - the cut chamfers them by up to a cell). |
| `cutCell/thinPartCells` | scalar |  | 1 | Where two wall sheets face each other across fewer cells than this, the surface is refined there. 0 switches it off. |
| `cutCell/thinPartLevels` | label |  | 2 (snapped: 0) | The most levels the thin-part refinement adds (each level halves the cells). 0 switches it off. Snapped meshes use it only where you write it. |
| `cutCell/uniteFacePieces` | bool |  | False | *(experimental)* Final repair - before anything else, an internal face above target is united with the pieces beside it (between the same two cells, in one plane, sharing an edge). |
| `cutCell/uniteSmallFaceAngle` | scalar |  | 30 | With uniteSmallFacesOn - a small face is united only with a face of its cell within this angle of it (degrees), so a barrel face is never united with an end face. |
| `cutCell/uniteSmallFaceFraction` | scalar |  | 0.25 | With uniteSmallFacesOn - a face is small when it has less than this share of the area its cell has on the patch. |
| `cutCell/uniteSmallFacesOn` | wordList |  |  | Cut cells only - on the patches named (names or patterns), a cell's small boundary faces are united with a larger face of the same cell and patch before the final repair. A curved surface given as flat facets cuts a cell's boundary into strips along the facets' edges, and at a rim the pieces are tilted against each other; on a sliding interface (a non-conformal couple) such small faces are covered badly by the faces of the other side. |
| `cutCell/wallCheck` | bool |  | True | Cut cells only - when the mesh is finished, the mesher measures how far every boundary face stands from the input surface and says so in the log. |
| `cutCell/wallCheckRetreat` | bool |  | True | Offset layers only - every place where the wall check finds the wall off the surface by more than a twentieth of the face's size and of the layers' thickness (0.15 of the layers' thickness with boundaryLayers/retreatClear no) is handed to boundaryLayers/retreatFromFailedColumns, whatever put it there. |

## General

| Setting | Type | Units | Default | Meaning |
|---|---|---|---|---|
| `featureAngle` | scalar | deg | 45 | Snapped meshes of a surface that names no sharp edges (an STL) follow the edges that turn by more than this. 0 switches it off. |
| `joinFacetIslands` | bool |  | true | Pieces of a wall between sharp edges that are narrower than the cells are meshed as part of the wall beside them. |
| `joinRaggedPatches` | bool |  | true | Patches of one wall whose border runs to and fro through the cells are meshed as one wall. Each gets its name back at the end. |
| `trimCrossingParts` | bool |  | true | Where closed parts of the surface run through each other, a snapped mesh is made on their outside alone. |
