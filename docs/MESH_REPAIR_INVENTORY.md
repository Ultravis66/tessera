# Mesh repair and prevention inventory

Source baseline `841aff7` on `mesher/robust-walls`, 21 December 2026. This is a wiring audit of the 3D Cartesian mesher. Changes marked **New** follow that baseline. Measurements below come from linked runs and predate those changes unless stated otherwise. They cover selected settings and cases.

**Start with the failing check.** A distorted internal face, an absent patch and a wall too far from the source need different interventions. The retained pass can have hundreds of successful local changes and still fail the independent written-mesh test. Check **Quality → Written mesh**, **Repair history**, the retained pass and the wall and layer reports together.

| Observation | First place to look | What this can change |
|---|---|---|
| Missing part, thin rim, open seam or layer stack wider than a gap | [Geometry and sizing](#geometry-and-sizing) | Input topology, feature resolution and available space before extrusion |
| Bad points during extrusion, lost layers, excessive first height | [Sheet layers](#sheet-layers) or [offset layers](#offset-layers) | Layer count, displacement, transition layout and fallback |
| Dents, slivers, disconnected cells or bad wall fit on a cut | [Cut cells](#cut-cells) | Which cut pieces survive, where the wall is protected or rebuilt |
| Inverted cells, skew, decomposition failures, pinches | [Common quality repairs](#common-quality-repairs) | Automatic local changes, then limited remeshing |
| A repair ran with no gain, or the expected option did nothing | [Selection and limits](#selection-and-limits) and [inactive paths](#inactive-paths-and-diagnostics) | Identify the first missing prerequisite or rejection before adding another algorithm |

[Read the measured results and proposed experiments](WALL_FIDELITY.md). This inventory covers the **260** paths in the settings reference, which use **235** distinct key names. Several keys recur in different dictionaries. The controls are grouped by the decision they affect. Some automation has no setting.

## Paths and controls

Choose **Snapped** or **Cut cell** at the top of Setup, then the boundary-layer method. See the [path selector][ui-path], [field filters][ui-controls], [schema][schema] and [generator dispatch][dispatch]. The schema describes dictionary input. A visible entry or a nonzero trial counter alone cannot establish that a change survived.

| Choice | Snapped | Cut cell | Actual execution |
|---|---|---|---|
| No layers requested | Yes | Yes | The base mesher and quality pass can still repair the volume. |
| `legacy` | Yes | Fatal configuration error | Original cfMesh generation, optimisation, projection and splitting. Bypasses the enhanced generator finalisation. The executable still owns the outer quality loop. |
| `legacyEnhanced` | Yes | Yes | Sheet generation, checks and splitting. Default if `boundaryLayers/boundaryLayerArchitecture` is omitted. |
| `constraintPlanner` | Yes | Yes | Enhanced sheets plus planning. GUI starting choice when setting up layers from scratch. |
| `offsetLayers` | Forces Cut cell | Yes | Cut the outside of the stack and build back to the wall. Bypasses sheet generation, sheet optimisation and the sheet splitter. |

`cutCell/enabled` defaults to off. Selecting offset layers activates cut cells even with an explicit false. Switching to an incompatible path in the GUI substitutes Legacy enhanced and shows the change before saving. Settings can remain in the dictionary while inactive. A 2D run uses a separate generator.

In the tables, **Auto** means code invoked when eligible, without a separate repair switch. **Setup** includes **Other settings**, its expandable advanced groups and named patch tables. For a named dictionary, add the named entry before editing its children. **X** means Experimental. **File** identifies a setting to supply in `system/meshDict` when a corresponding editor is absent. **Tool** and **test** identify separate executables or diagnostics. Defaults are for omitted entries, with conditional values called out. For units, allowed values and per-entry reader locations see the [full settings reference][reference].

## Geometry and sizing

| Path and access | Controls and defaults | Effect and constraints |
|---|---|---|
| Both, GUI | Geometry preparation, Remove and heal, Close gap, Fill corner, chamfer or blend | Explicit edits to the input geometry. Check adjoining patches and re-export the intended surface. The normal mesh repair loop does not authorize these design changes. |
| Both, GUI | Check geometry and layer fit | [Preflight][geom] checks topology, creases and thin features. Screens for roughly three cells across a cut gap or five across a snapped gap. Up to 2,048 sampled triangles, 32,768 ray queries, a 48 MiB source and 600,000 triangles. Advisory only. |
| Both, Auto | [Conform surface edges][conform] | Subdivide compatible open-edge chains on one input patch at existing points. Requires opposite winding and protects marked edges. No vertex motion. `geometryPreprocessing/reportOnly` suppresses this step even when preprocessing is inactive. |
| Both, Auto | [Seams between patches][conform] | Where two patches meet along a straight line and only one has points on it, those points are put into the edges of the other. No vertex motion. Suppressed by `reportOnly` as well. |
| Both, Setup | `geometryPreprocessing` defaults to `active=off`, `reportOnly=off`, `weldNearPoints=on`, `selectiveWeld=off` | [Surface cleanup][preprocess] runs only if enabled. Report first. Ordinary welding merges near duplicates. Selective welding screens pairs using patch and layer context. Welding can close real thin features. |
| Both, Setup | `weldTolerance=0.0001`, `autoScaleWithCellSize=off`, `minFeatureToCellRatio=0.20`, `writeDiagnostics=off` under the same block | Optional cap is the ratio times `minCellSize` or, if omitted, `maxCellSize`. The VTK diagnostic writer is a stub. |
| Both, Setup | `surfaceFile` and `maxCellSize` required. `boundaryCellSize`, `boundaryCellSizeRefinementThickness` and `minCellSize` unset | [Octree sizing][octree] controls absolute resolution and transition bands. Very small wall spacing does not itself refine a missing rim. `rootBoxShift` defaults to about 1/3 on a cut and 0 on snapped. It changes grid alignment. |
| Both, Setup or File | `localRefinement`, `patchCellSize`, `subsetCellSize`, `objectRefinements`, `surfaceMeshRefinement`, `edgeMeshRefinement` empty | Local patches, legacy patch/subset sizes, volumes, auxiliary surfaces or edges. Use `cellSize` or `additionalRefinementLevels` and `refinementThickness` where supported. A per-patch `minCellSize` needs a global minimum. Auxiliary files use `surfaceFile` or `edgeFile`. |
| Both, Setup | `objectRefinements` and `anisotropicSources` empty | Box, sphere, cylinder, cone, hollow cone or line refinement. Anisotropic box or plane stretching changes the coordinate system. The [shape editor][shapes] exposes shape-specific dimensions. Closed-wall recovery excludes anisotropy and some source-distance guards require physical coordinates. |
| Both, Setup or File | `gapFill/<name>/patches` required for a named pair, `cellsAcrossGap=6`, `maxGap=-1`, `layersInGap=off` | [Gap fill][gap] controls local sizing and whether layers continue into the gap. Check the resulting clearance and retained patch area. The separate experimental layer detector below changes layer treatment. |
| Both, Setup | `keepCellsIntersectingBoundary=off`, `keepCellsIntersectingPatches` and `removeCellsIntersectingPatches` empty, `checkForGluedMesh=off` | Background-cell inclusion, exclusion and glued-cell checks. Cut forces retention of boundary-intersecting cells before cutting. |
| Both, Setup | `decomposePolyhedraIntoTetsAndPyrs=off`, `nonManifoldMeshing=off` | Template decomposition and handling input with multiply incident surfaces. These are construction choices. The independent written boundary checks still apply. |
| Both, Setup | `renameBoundary` with `defaultName`, `defaultType`, `newPatchNames/<name>/newName` and `type` optional | [Patch mapping][rename] carries layer information through actual output renames. A destination merging layered and unlayered inputs cannot identify the original layer policy per face. Inspect type, area, continuity and coverage. |

For shape definitions the applicable fields are `type`, `centre`, `lengthX`, `lengthY`, `lengthZ`, `p0`, `p1`, `radius`, `radius0`, `radius1`, `radius0_Inner`, `radius0_Outer`, `radius1_Inner` and `radius1_Outer`. Stretching uses `scaleX`, `scaleY`, `scaleZ` or plane `origin`, `normal`, `scalingDistance` and `scalingFactor`. The geometry supplies the dimensions.

### Protecting narrow features

| Path and access | Action | Limits and verification |
|---|---|---|
| Snapped, Setup → Other settings → Quality → more advanced settings | **New** root [`protectNarrowPatches=on`][narrow] (**Protect narrow snapped patches**). Add up to two levels of `localRefinement` in memory before building the octree | The [preflight][geom] flags estimated widths before the native planner checks eligibility. Non-MPI. Each patch must be connected by edges, have at most 4,096 triangles, span at least four target cells and have estimated width (area / longest axis span) below 0.75 cell. Respects `minCellSize` and explicit patch sizes. Skips anisotropy, legacy `patchCellSize` or non-dictionary local settings. Estimated cost limits of 4,096 per patch and 32,768 overall are screening proxies. |
| Snapped, Auto | **New** [independent wall check][snapped-check] and [named-patch check][narrow], even with protection off | Non-MPI. Combine renamed pieces. Flag mesh/source area ratios outside 0.5–2 with `REVIEW(snapped-patches)`. See **Quality → Snapped surface** for the worst patch and bounding-box extent loss. Incomplete data or unresolved wall damage can force review. A passing ratio can hide gaps in a patch. |
| Both, Setup → Refinement | **New** [bidirectional gap sampling](GAP_PRESERVATION.md) under `gapFill`. Opposing triangles only. Exclude touching, coincident and tangential pairs | Without `maxGap` search within `maxCellSize`, then refine widths below three times the minimum eligible gap. An explicit cutoff uses strict inequality. One name works for sizing. Give the sides distinct names for directional layer treatment and independent measurements. Sampling can miss small overlaps and does not check for an intervening solid. |
| Both, Auto with named gap | Snapped credits one unsplit sheet per wall requesting layers with `layersInGap=off`. When enabled, the first side can keep a split sheet. A triangle meeting a side without layers can gain one extra grid level to account for early termination. Bare cut cells rely on grid resolution. Offset layers credit requested rows while reserving at least two grid cells | See **Quality → Gap resolution**. Check successful walks **and** the fraction reaching the far wall in `log.gapFill` and `run_summary.json`. Compare clearances with [gap_clearance.py][gap-check]. Separately, global `minCellSize` enables non-MPI proximity sizing without targeting a specific count. |

## Snapped surfaces

| Access | Repair or control | Scope |
|---|---|---|
| Auto | **New** [planar T junction](../source/meshLibrary/utilities/surfaceTools/meshSurfaceMapper/meshSurfaceMapperCornersAndEdges.C#L949) | Match coincident planes meeting a perpendicular side at a source corner with the same three labels, allowing distant rectilinear bends in the neighbours. Existing move bounds and reversal checks apply. |
| Setup | **New** [`joinFacetIslands=on`](../source/meshLibrary/cartesianMesh/cartesianMeshGenerator/facetIslands.H) | Pieces between marked edges narrower than 0.75 cell join the neighbour of the same patch with the longest blunt border. Edges over 60 degrees stay, except round slivers under 0.1 cell. Non-MPI, off for plain `legacy`. Without layers and with sheet layers. The count is `facetIslandsJoined`. |
| Setup | **New** [`joinRaggedPatches=on`](../source/meshLibrary/cartesianMesh/cartesianMeshGenerator/raggedPatches.H) | Patches of one wall with the same type and the same layer settings are meshed as one where their border is smooth and runs to and fro through the cells. Each wall face gets the name of its patch back at the end. Non-MPI, not with `anisotropicSources`, off for plain `legacy`. Without layers and with sheet layers. The count is `raggedBordersJoined`. |
| Auto | [Surface topology][surface] | Iterate irregular connection repair, removal of unmappable cells and disconnected group checks. Improve boundaries sharing two edges before projection. |
| Auto | Patch assignment, projection, second patch extraction, edge and corner mapping, surface optimisation | The snapped path moves the extracted boundary onto the input. Cut cells skip these projection stages. Check small feature and named patch loss explicitly. |
| Setup | `moveStrandedEdgeVertices=on`, `enforceGeometryConstraints=off` | Edge correction and stronger optimisation constraints. Stronger constraints can leave fewer free points for untangling. |
| Auto | [Enhanced optimisation][optimise] | Lock protected points, optimise the surface and volume, improve poor faces, check re-projection, validate face flips and try untangling. A dirty baseline or unsafe state can suppress a later move or split. [Legacy][legacy] has its own sequence. |
| Setup, snapped sheet | `boundaryLayers/optimiseLayer=off`, `optimiseLayerBuffer=off`, `untangleLayers=on` | [Layer optimiser][optimiser] needs smoothing enabled for its optional special-mode buffer subdivision. The caller must allow a buffer. Check rollback messages. The cut-sheet volume branch returns before these smoothing steps. |
| Setup, conditional | `boundaryLayers/optimisationParameters` defaults to `nSmoothNormals=5`, `recalculateNormals=on`, `featureSizeFactor=0.3`, `relThicknessTol=0.15`, `maxNumIterations=5`, `minThicknessFraction=0.0001`, `maxThicknessIterations=100` | [Layer settings][smooth] also accept `reCalculateNormals` as a fallback spelling. [Base triangulation][flat] reads `relFlatnessTol=0.5` separately. |
| X, enhanced snapped | `boundaryLayers/postOptimizerReprojPasses=5`, `postOptimizerReprojStepFraction=0.02`, used only where one of them is written | Incremental post-optimiser projection on eligible points. `backToWall.H` runs in every case and has done the work before. The separate optional pre-split snap is listed below. |

### Shared by all combinations

Cut cells with {no layers, `offsetLayers`, `constraintPlanner`, `legacyEnhanced`}; snapped with {no layers, `offsetLayers`, `constraintPlanner`, `legacyEnhanced`}. Not with plain `legacy`.

**New** Offset layers on a snapped mesh (`cutCell { enabled no; }`) are made as the constraint planner makes them on walls with a total thickness. The rows for snapped meshes with `constraintPlanner` hold for them, and the rows for `offsetLayers` do not.

| Access | Repair or control | Cut cells | Snapped |
|---|---|---|---|
| Auto | **New** Wall damage is mended by moving points back onto the surface, `mendDamagedWalls` | yes | yes, up to four rounds, and points between two patches go to the line where these meet. Then, before the layers are split, all points of a damaged place at once, with the cells beside them made valid again by small moves of their points (`settleWall`, `cellPolish.H`) |
| Auto | **New** `legacyEnhanced` goes on as `constraintPlanner` when finer cells, or leaving layers out at a few faces, left no fewer cells that are not valid, before the search ends without a valid mesh, and at once above a million cells with more than four such faces or a skewness above the limit (`layerFallback=on`) | `legacyEnhanced` | `legacyEnhanced` |
| Auto | **New** The planner, and `legacyEnhanced` after it, hand over to the offset layers when the best mesh would still be rejected, or its walls touch (below a million cells). The first cell is the one asked for, or as high as the sheet's was on that patch; walls that ask for fewer layers get as many as the others, in a stack as thick as asked. The better mesh is kept (`layerFallback=on`, and at least one `maxRefinementPasses`) | planner, `legacyEnhanced` | no |
| Auto | **New** Sheet layers are left out near damaged or missing wall, at most twice in one run (`layerFallback=on`) | planner, `legacyEnhanced` | planner, `legacyEnhanced` |
| Auto | **New** Sheet layers are left out where `checkMesh` rejects a face, at most four times and only while that helps (`layerFallback=on`); with cut cells before finer cells are tried, if every cell was valid before the layers went in | planner, `legacyEnhanced` | planner, `legacyEnhanced` |
| Auto | **New** A layer cell that is turned inside out, or of which a sheet would be, is not divided | planner, `legacyEnhanced`, offset | one of which a sheet would be turned inside out, or have a face on the wrong side or skewed above the aim; found before the split, without `preRefBLAutoRepair` |
| Auto | **New** Up to 1,000 cells that come out of the split with an error, or a face skewed above the aim, are mended by small moves of their points before the split is made again (`polishCells`) | no | planner, `legacyEnhanced`, offset, without `preRefBLAutoRepair` |
| Auto | **New** The final repair takes out at the wall only what leaves no dent. Other cells follow where faces `checkMesh` would reject are left, if that leaves fewer wrong places (`layerFallback=on`) | none, planner, `legacyEnhanced`; offset layers have their own rounds | nothing is taken out at the wall there |
| Auto | **New** Wall points slide on their patches in the first round of untangling, `wallPoints.H`. Those that left the wall in the later ones go back onto it, all the way or not at all, `backToWall.H`; what had to stay off is tried again just before the mesh is written, one by one with its layers, `columnsToWall.H` | the wall is locked there | yes |
| Auto | **New** Repair of the mesh and its wall before the layers, `repairBeforeLayers` | planner, `legacyEnhanced` | the snapped path has its own optimisation there |
| Auto | **New** Rejected cells mended inside each pass, `repairSnappedCells`. Faces above the skewness aimed at first, then those left above the limit | the final repair does this | yes |
| Auto | **New** No further mesh after one that passes when the next has more than four faces that are not valid, nor for 1,000 or more wall faces off the surface (unless a whole patch is missing) | no: cut cells mend such places in windows | yes |
| Auto | **New** Missing wall and lost patches, `missingWall.H`, then finer cells at the place, a quarter of the size at a time | yes | yes |
| Auto | **New** A patch with no face in the mesh, or next to none: finer cells along its border with the patches that are there (`borderOfEmptyPatches`) | yes | yes |
| Auto | **New** Walls that touch in a point or along an edge, `closePinches`: the small cell between them goes to the wall | yes | yes |
| Auto | **New** A wall face that looks into its own cell, because one of its points stands out, `flattenWallSpikes`: that point goes back between its neighbours on the wall, if every cell round it is valid then | yes | yes |
| Auto | **New** Faces get the patch they lie on, or are divided between two, `facesToTheirPatches` | flat patches in one plane | yes |
| Auto | **New** Folded wall points are joined, `wallFolds.H` | no | yes |
| Setup | **New** `trimCrossingParts=on`, `featureAngle=45` | not needed | yes |
| Auto | **New** Points drawn to sharp edges and into narrow corners, `sharpEnds.H`, with the reason in the log where cells do not fit | no | yes |

## Cut cells

These keys live under `cutCell`. The [cut constructor][cut] and [cut stages][cut-stages] operate before the sheet or final repair. A bad cut may already have been merged or removed by the time a later stage sees it.

| Access and path | Controls and defaults | Effect and limits |
|---|---|---|
| Setup, cut | `snapFraction=0.2`, `exactFlatBoundaries=on`, `splitAtPatchJunctions=on` | Merge close intersections, respect planes and split cuts at patch junctions. This local snapping of intersection points stays within the cut-cell path. |
| Setup, cut | `recoverSharpEdges=on` except offset defaults off, `cutThinParts=off`, `thinPartCells=1`, `thinPartLevels=2` | Recover features and refine thin regions where applicable. Two-ended thin cuts act on every wall; with offset layers where the edge meets their outer edge. Wall faces that lie on each other at the rim of a thin part are opened. They are switched on for another mesh where the wall check finds wall missing, or holes, on such walls (`boundaryLayers/layerFallback no` prevents it). A mesh with offset layers, over 200,000 cells and with at most 256 such places is not made again for that: its rounds keep them. Sharp-edge recovery with offset layers acts on the walls that have none, and on everything where no patch takes layers. Offset has its own taper and fan treatment. An explicit sharp-edge flag can still affect the point-merge policy. |
| Auto, cut with offset layers | **New** Thin strips without their layers: `thinPartCells` and `thinPartLevels` count a layered part with both its layers, so it is seldom thin. Where a mesh left out wall on such a strip, the cells are refined one level a round: round the place, and along the strip up to 10 cells to each side where it is thin with the layers left now | Needs a place of missing wall within two cells of the strip; half a local cell counts there while the cells can still be halved and the layers are at most five of the finer cells thick. Not wherever the layers are thinned: that damaged sound wall beside the finer cells on 3 of 15 struts through a duct. Not from end to end: the trailing edge of the CRM-HL wing is a metre long, and four wall faces far from the place could not be mended any more. At most `thinPartLevels` finer than the wall's own cells, never under `minRefinementCellSize`. `thinPartLevels=0` turns it off. |
| Setup, cut | `keepDisconnectedRegions=off`, `optionalWallPatches=()` | Keep separate fluid regions or exempt intentionally absent wall regions from the required-patch check. A missing required cut wall can reject a pass. Use the actual patch mapping. |
| Setup, cut | `repairRounds=30`, `repairMaxSkewness=3.5`, `repairMaxNonOrtho=80` degrees, `repairMaxAspectRatio=900` | [Local cut repair][cut-repair] scores a proposed change and nearby cells. These are local targets. Separate pass ranking and written checks apply. |
| Setup, cut | `repairMoves=on`, `repairGroupMerges=on` | Try point moves, face or cell combinations and three-cell merges. Point motion and grouped merges can be suppressed independently. |
| Setup, cut | `dropFraction=0.1`, `absorbFraction=0.25`, `absorbInvalidFraction=1` | Limits relative to a large neighbour for dropping small invalid cells or absorbing wall cells, including inverted ones. Absorption can create dents. A keep-wall retry restricts it. |
| Auto, cut | **New** A failing cell that wraps round a sharp edge is cut in two along the edge, by a face through points it already has | Tried before absorption, only where no merge, move or face union passes. The halves must be valid and better than the cell. Counted as "cells that wrap round a sharp edge". |
| Auto, cut | **New** Two points closer than 0.15 of the smallest cell on a failing face are joined | Only where nothing above passes. Not off a patch that the point lies on, nor where two faces would come to lie on one another. Counted as "pairs of points". |
| Auto, cut | **New** A cell whose faces hang together in more than one body becomes one cell for each | Before the first repair. A body without volume, or a hollow inside another, is left as it is. |
| Auto, cut | **New** A repair region of more than 300,000 cells is worked on in blocks of about 50,000, one per thread, up to six times with shifted borders. With 800 to 15,000 cells to mend, all regions of a mesh of 300,000 cells are, in blocks with at most 250 of them (or 5,000 cells) | Cells at a block's border stay as they are in that round. The blocks do not depend on the number of threads. |
| Setup, cut | `minCellVolumeFraction=0.2` only for explicit cut with **no** `boundaryLayers` entry. Otherwise 0 | [Template policy][dispatch] merges undersized cut cells relative to their grid cell. Even an empty layer dictionary changes the default. A global increase can erase useful column bases. |
| Setup, cut sheet | `optimiseVolume` defaults on if there are layered patches, `slideLayersAtEndPlanes=on` | [Interior-only smoother][optimise] locks boundary points and stops on stagnation. Sheet extrusion can slide endpoints along flat end planes. Offset bypasses both calls. |
| Setup, cut | `finalRepair=on`, `finalMoveFraction=0.3`, `finalAbsorbFraction=4`, `finalRepairKeepWallClosed=off` | [Final repair][cut-final] reevaluates moves, combinations, flat patches, pockets and cells with too few neighbours. The invalid-cell absorption allowance changes for this stage. The manifold guard is optional during absorption. Written edge and point checks remain mandatory. |
| Setup, cut | `uniteSmallFacesOn` unset, `uniteSmallFaceFraction=0.25`, `uniteSmallFaceAngle=30` degrees | Combine small wall pieces only on matching output patches, subject to fraction and angle tests. |
| X, cut | `uniteFacePieces=off` | Try to reunite pieces of an interface between the same cells before the general final repair. |
| Setup, offset | `absorbLayerColumns=off` | Protect full columns against absorption. Enabling this relaxes protection and can remove useful near-wall resolution. |
| Setup, cut | `maxWallRepairDistance=0` | A positive physical distance checks newly exposed wall faces against their own source patch. Missing correspondence can block removal. Zero retains the normal policy including extra protection on large offset jobs. |
| Setup, cut | `wallCheck=on`, `wallCheckRetreat=on` for active offset stacks | [Wall audit][wall] compares vertices to source surfaces and local grid size. Its body-wall damage test includes a half-cell nearest-surface limit and a one-cell body limit, with numerical and footprint floors. The stricter layer retreat trigger also uses stack thickness. Neither certifies every source point lies inside the first cell. |
| Auto, cut with `wallCheck=on` | **New** Missing wall, `missingWall.H`: from points on the input walls and their sharp edges to the nearest boundary face of the mesh | The wall audit above goes from the mesh to the surface, so wall that the mesh leaves out does not show there. Counts places farther than one local cell from any boundary face, on a thin strip that can still be refined half a cell, with samples along every edge of its triangles. With offset layers, or on a mesh large enough for windows, they are damaged places and the rounds go on for them. What is left is `wallMissingPlaces` and `wallMissingCells` in `run_summary.json` and a warning, not a failure. **Holes** through a thin part are a failure, `wallHoles`: at least three samples within about a cell of each other where the flow is on the straight way through the part, or one half a cell from the wall. Smaller notches do not count, nor the triangles that close a sealed gap at its end (`narrowGaps::sealing::cap`). |
| Auto, cut and snapped, 3D | **New** Shape, `shapeCheck.H`: the mesh that is written against the whole input surface, both ways, on every patch | It changes nothing. Counts the places where the middle of a boundary face is more than 0.8 of a cell off the surface, or a point of the surface is more than one cell from any boundary face although a cell of flow fits in front of it. A cell is the size asked for on the patch or in a refinement zone. Gaps sealed on purpose, walls in another body or beyond the domain, sheets, open surfaces and pockets that the mesh leaves out do not count. The result is `wallShape` in `run_summary.json`, and `REVIEW(shape)` for a mesh that passed everything else. |
| Auto, cut and snapped | **New** Large input triangles that face a gap in part, `narrowGaps::divide`: divided there before the octree is made | The width of a gap is held per triangle. A piece stays whole once all of it asks for the same: the same size of cell, or none that fits. A triangle no higher than a cell is divided along its length alone. No point of the surface moves. |
| Auto, cut with `wallCheck=on` | **New** Dents, `wallDents.H`: where every damaged wall face of a mesh is off by one local cell at most, their points move back onto the input surface, then the wall is measured again | A point moves 100, 80, 60 or 40 % of the way, the most at which every cell round it is valid with at least a tenth of its volume, and skewness, non-orthogonality and weight are within `repairMaxSkewness`, `repairMaxNonOrtho` and 0.02 or no worse than before. Points of any boundary that is not a wall stay. All or none: if a damaged face is left, the points go back and the rounds go on as without this. |
| Setup, cut | `allowIsolatedWallOffsets=off` | [Optional acceptance allowance][allowance], whole mesh with wall checks. Up to eight verified flat-wall exceptions, at most 0.75 local cells each, combined area at most 0.01% per patch and at most four within four cells. Other defects, creases and sensitive sites can disqualify it. Reports every exception. **This changes the wall decision without moving geometry.** |
| Setup, cut | `recoverClosedWall` unset, `recoveryMaxDistance` requires a positive physical tolerance | [Closed-shell recovery][closed] compares named components and retries affected boxes up to three times within size and cost guards. Requires quality enabled, original coordinates, complete workflow and a valid input shell. Preserves unrelated boundaries. Excludes sheet comparison. |
| Auto, cut without offset | `boundaryLayers/layerFallback=on` | [Fallback loop][loop] can retry a missing thin part with two-ended cuts and edge recovery, keep wall cells for up to 100 damaged faces, or request one refinement for up to 256 wall faces. Open seams, missing locations, refinement limits and existing settings restrict these retries. |

## Layer requests

The following tables use keys relative to `boundaryLayers` unless another parent is given. Inspect both the requested stack and the measured first height, full-count area and uncovered area.

| Setup control | Effective default and scope |
|---|---|
| `nLayers` and `patchBoundaryLayers/<name>/nLayers` | No layers requested by default. The GUI suggests five when enabling layers. Patches inherit global settings unless overridden. Check the [patch selection][layers] for global requests, excluded patches and output types. An active sheet can still contain a single unsplit row. |
| `thicknessRatio` and `maxFirstLayerThickness` | [Sheet splitter][split] defaults to ratio 1 and no finite first-cell cap. Offset defaults to 1.2 and needs a physical first height or a target from which to derive it. The GUI suggests 1.2. Patch overrides are available for both. |
| `targetLayerThickness=0` globally or per patch | Physical total thickness in enhanced sheets, planner or offset. A target plus a first-height cap determines growth. Offset [sizing][cut] resolves compatible growth across active patches and requires consistent active counts and ratios. Zero clears an inherited target. |
| `layerCellRows=1`, `cappedFirstLayerGrowth=remainder` | [Sheet rows][rows] can borrow background rows to accommodate depth. Omission with a physical target allows automatic support. An explicit count must be positive. `stretch` adjusts growth instead of leaving excess thickness to the final interval. |
| `patchBoundaryLayers/<name>/allowDiscontinuity=off`, `excludedPatches` and `terminationPatches` empty | Allow differing split counts, omit named patches from sheet treatment, or mark layer terminations. Applicability depends on builder. Offset cannot use discontinuity to bypass its common count rule. |
| `patchRoles` empty | [Named roles][roles] include `blade`, `hub`, `shroud`, `wall`, `periodic` and `inletOutlet`. Supply real names for the role-aware junction and periodic routines. These labels do not make a patch periodic in the solver. |

## Sheet layers

`legacyEnhanced` and `constraintPlanner` on both paths reach the sheet code. The [safe generator][safe] snapshots state, tries crease splitting and extrusion, retries some bad-point failures with local suppression or cut-cell removal, can restore and retry without the split, then can finish without layers. A missing required layer result goes to review. The [split driver][sheet] also has automatic whole-cell retention, plain split, quality checks, provenance-based retries and rollback. These early exits explain why turning on a later switch can produce identical files.

| Access | Key and default | What actually runs |
|---|---|---|
| Setup | `postBLSnap=off`, `postBLSnapTolerance=1e-6` | [Optional projection][presnap] before splitting, when untangling and re-projection left a safe state. Protects layer interfaces. The optimiser can also read the tolerance. |
| Setup, planner | `constraintPlanner/maxLayerStep=2`, `neutralProjectionFloor=0` | Limit changes across neighbouring columns and optionally set a floor on the neutral-side projection. Zero disables the floor. |
| Setup, planner | `constraintPlanner/heightPlanner` defaults to `enabled=off`, `iterations=1`, `maxEdgeRatio=1.5` and `maxMoveFraction=0.05` | [Pre-cell planning][planner] can change initial heights before splitting. Selecting the planner alone leaves the extra height optimiser off. |
| Setup | `localLayerRepair=off` | Replan eligible prism columns after earlier split fallbacks. Serial mesh only. Hard errors or unacceptable skew at the late gate cause a rebuild without this option. |
| Setup | `cfmitchV52aFrontCensus=off`, `repairLayerRows` inherits effective census if absent | [Front and row repair][front] inspect the front and optionally move interior rows jointly. Old files with a census or direct caps may implicitly repair rows. The GUI pins the original row behaviour when changing a census. Set `repairLayerRows=off` and leave caps off for observation alone. |
| X | `cfmitchV52bApplyFrontCaps=off`, `cfmitchV57QuadFanEscape=off` | Caps force the census and can limit split depth. The separate fan escape replaces eligible bad quads with four triangles, serial mesh only, at most 2,048 applications. |
| Setup shortcut and X | `preRefBLAutoRepair=off`, `heightFirstQualityRepair=off`, `compareSheetRecovery=off` | **Sheet recovery → Automatic retry** enables the two-pass plan. **Height first** also tries local compression. A new GUI selection enables the regular **Compare sheet recovery** setting. Previously saved direct settings retain their original semantics. |
| X | `heightFirstSeedScale=0.75`, `heightFirstRing1Scale=0.85`, `heightFirstRing2Scale=0.95` | Require both the automatic and height switches. Recovery requires an intact pre-split snapshot, a bad pyramid and a traceable seed. The height flag alone has no effect. |
| X | `detectGaps=off`, `gapPatchPairs` empty, `gapThreshold=0.0005` | Preserve the source-distance contact check even if the original volume closes the gap. Resolve competing layers. The separate `gapFill` layer cap requires a walk through the fluid. `gapLoserRing1Suppress=on` and `gapLoserRing1MaxLayers=1` control the losing side when gap points exist. |
| X | `autoDetectBoundaryJunctions=off`, `tripleJunctionSuppressPatches`, `tripleJunctionWallPatches` and `tripleJunctionNeutralPatches` empty | Use nominated sets or derive junctions from actual layered incidence. Automatic mode uses the old sets only for a parity audit. |
| X | `blSharpEdgeAngleDeg=75`, `blblFeatureAngleDeg=40`, `blblCornerAcuteThreshold=0.3`, `tripleJunctionFaceRingExclusion=off`, `tripleJunctionProtectedRing0Scale=1`, `layerScaleRing3=0.75`, `layerScaleRing4=0.6` | [Sheet junction policy][junction] identifies sharp or acute corners and controls protection and height reduction in adjacent rings. |
| X | `useContactLinePolicy=off`, `useContactLineHeightSmoother=off`, `contactLineSmootherIterations=2`, `contactLineSmootherMaxMoveFraction=0.5`, `contactLineSmootherMinCollapse=0.35` | Contact-line handling and bounded height smoothing where the sheet meets another boundary. |
| X | `useHardBLBLCapCells=off`, `useHardBLBLReducedCells=off`, `useHardBLBLCapVertexInsertion=off` | Create caps at a hard layer junction. Reduced topology needs cap cells. Insertion needs both previous switches. |
| X | `cfmitchV8NeutralSeamBackoff=off`, `cfmitchV8NeutralSeamMaxLayers=5`, `periodicNeutralTaperFloor=0` | Reduce counts near neutral seams and control the periodic taper. Requires corresponding junctions. |
| X, planner | `cfmitchV10KCrossPatchLayerSync=off` | Cross-patch count synchronisation requires planner mode and a normal split, excluding the special buffer pass. |
| X, enhanced finalisation | `cfmitchV9MergePeriodicFaceFans=off`, `cfmitchV11BProbeNormalRejected=off`, `cfmitchV11CCommitProvenNormalRejected=off` | [Periodic merge][periodic] requires the V9 switch and named periodic roles, serial mesh only. V11B probes normal-rejected candidates. V11C can commit those that pass the additional proof. Neither independently starts the merge. |

**Comparison safeguards.** The [driver][sheet-compare] first builds the standard split. It can spend one remaining quality pass on a failing sheet under 200,000 cells. It requires a complete non-MPI run, usable wall profile, no unresolved wall damage or missing part, no active remesh windows and measured walls on cuts. A direct retry without comparison bypasses some early child checks. A compared candidate must improve a failure criterion while maintaining hard quality, coverage, full counts, first-height cap compliance and interpolation safeguards. Guards include 0.05% domain volume, 2% patch face counts, 0.5% sheet area and ±5% on positive first-height P05, median and P95. The previous written best stays if the candidate loses.

## Offset layers

These `boundaryLayers` keys apply to cuts with `offsetLayers`. Read the [offset settings][offset], [column builder][columns], [fans][fans] and [retreat driver][loop] together. Retraction can gain valid cells while losing the first height or layer area that the flow calculation needs.

| Access | Controls and defaults | Effect and limits |
|---|---|---|
| Setup | `maxGapFraction=1/3`, `maxLayerSkewAngle=45` degrees, `minColumnAreaFraction=0.1`, `minOuterCellFraction=0.05` | Limit gap consumption and rail lean. Avoid narrow columns and sliver outer cells. `maxGapFraction` lies in [0, 1) and the outer fraction in [0, 0.5]. |
| Setup | `footSmoothingSweeps=20`, `footSmoothingMaxTurn=0.3` | Smooth the layer bases subject to local limits before constructing cells. |
| Setup | `followConcaveEdges=on`, `concaveEdgeAngle=60` degrees, `concaveSeamReach=0.3`, `cornerCells=on` | Follow eligible concave junctions, including close unshared rims. Adapt corner cells where a wall face crosses the edge. |
| Setup | `junctionCells=on`, `outerEdgeFacesByPoints=on` | Adapt the approach to flat end boundaries and classify outer faces by points. Special columns can be ineligible for ordinary row changes. |
| Setup | `knifeEdgeAngle=70` degrees, `knifeEdgeFans=on`, `knifeEdgeThinFrom=2` | Fan wedges at grid-aligned sharp convex edges. Thin deep stacks locally. Zero disables the automatic depth trigger. |
| X | `knifeEdgeThickness=0`, `knifeEdgeSlope=0.5`, `knifeEdgePartFraction=0` | Specify rim thickness in local cells and its growth. A positive part fraction can end a failed fan early on retry. Requires a positive slope. |
| X | `knifeEdgeFansOblique=off`, `knifeEdgeFansFrom=1.2`, `knifeEdgeFanSideFraction=0.5` | Oblique block fans require fans enabled. Thresholds control sufficient depth and how small adjacent bases join. |
| Setup | `taperToBareWall=on`, `rimClearCells=1.75`, `rimOneCellBelow=0.1`, `tallLayerColumn=3` | Taper toward an adjoining bare wall. A short stack can become one cell. Deep columns get additional protection. |
| Auto and Setup | `joinFailedColumns=on` | Check the proposed bands, side panels, orientation and visibility before committing. Try combining failed neighbours. Depending on geometry a column can collapse, become a single cell or trigger retreat. |
| X | `openFailedColumns=off` | Can expose cells that subsequently require removal. Check lost patch area before considering this as a fallback. |
| Setup | `preserveFirstLayer=off` | [Outer-row partitioning][preserve] tries to keep the first spacing while merging damaged outer bands. Requires 3–62 rows and eligible single columns. Special wedges, groups or squeezed columns can bypass it. Neighbour grading and validity still apply. |
| Setup | `gradualRetraction=0`, `retreatOneCellBelow=0` | Zero disables each. A grading ratio of at least 1.5 can merge the **lowest** rows to smooth first-height jumps. The second setting allows one-cell collapse relative to the requested first height. These can reduce resolution. |
| Setup | `retreatClear=on`, `retreatFromFailedColumns=6` when clear, otherwise 2, `retreatRefinement=on` | Rebuild with thinner layers around failed sites and optionally refine difficult sharp edges. Valid round count 0–12. Zero disables this retreat. |
| Setup | `layerFallback=on` | After thinning, trial sharp-edge treatment, keeping wall cells, and successively wider local bare patches. The engine can recover the sounder earlier wall. A later, tightly guarded one-off junction taper is also possible. |
| Setup | `repairBudget=1.5` | Offset only. Charge whole meshes, windows and assembly in whole-mesh equivalents. The progress counter restarts when damaged faces halve. Overall ceiling is eight times the allowance. The allowance is multiplied by 16 up to a million cells, and by less for larger meshes: 16 million divided by the number of cells, down to once at 16 million. Zero removes this budget, while other limits remain. |
| Auto | [Windows and splice][splice] | From 200,000 cells by default, local windows can avoid a whole rebuild. Reassemble, renumber and recheck, or remake the whole mesh. Up to four whole returns after windows per pass. [Octree reuse][readiness] requires matching effective settings, including taper and retreat inputs. More than 4,096 relevant locations disable reuse. Columns whose feet are moved last of all (at most three tries): the places without harm keep their piece of the window, and the next try has a window round the others alone. After a whole mesh put together from windows, the next stage's window has only the places new in it. |
| Auto, large mesh with offset layers | **New** Places for the next window besides displaced wall: parts of the wall that touch along an edge or in a point, missing wall, cells checkMesh rejects, faces at or above `maxAcceptableSkewness` | Before, touching parts were searched only under a million cells, and skewed faces only from checkMesh's 4. |

## Common quality repairs

The [executable][quality-run] invokes these stages on both paths with `meshQuality/enabled=on`. They are automatic and conditional. There is no independent GUI switch for every local operator. The tables separate the initial construction work above from the shared pass. The [actual sequence][finish] remeasures after changes. Many later routines require maximum skewness below 4, local unprotected addressing, a source mapping or a serial mesh. Serial mesh here allows an OpenMP team inside a stage. From 200,000 cells the [closing local repairs][finish] run on the cells round the faces that fail (three rings, whole layer columns, two more rings), taken out of the mesh and put back; places where walls touch and symmetry planes are looked at in the whole mesh afterwards. If the rim of that part comes back changed, they run again on the whole mesh.

| Stage in order | Operations already implemented | Main restrictions or evidence |
|---|---|---|
| Smooth and split | [Reduce skewness][quality], split folded layer columns in skew mode, repair invalid face triangulations, then split folds in decomposition mode | Up to three initial face-repair rounds. A large grid can stop the early rounds when improvement is small. Layer-aware splits and free interior moves protect adjacent cells. |
| Place of a rejected face, cut meshes | **New** A face that checkMesh rejects and that is smaller than twice the smallest size asks for finer cells at the size of the octree cell it lies in, in every pass | Before, such a place was passed over as long as any other could be refined. Snapped meshes keep the earlier order. |
| Last resort at the smallest size | **New** Where a cut mesh still fails checkMesh, or up to 256 wall faces are displaced, and every such place is at the smallest size, those places alone get cells up to two levels finer | Default size only: a `minRefinementCellSize` that is given is kept to. The best pass is kept, so a finer pass that is worse costs time only. |
| Finish the cut and project | Repeat late cut repair, constrain symmetry planes, try broader face splitting, then handle isolated remaining faces | A candidate must pass local checks. The written native test still evaluates the resulting polygons. |
| Warped caps and local topology | Relax warped internal caps with fixed boundary points. [Divide faces, join cells, collapse short edges][topology] and try connected groups | Uses actual changed centres and surrounding geometry. Group joins can reach eight cells. A wall has no second fluid cell to absorb into. |
| Whole stacks and neighbours | [Rebuild through the row stack][stacks], recover fan caps and subdivided panels, rebuild adjacent columns, combine pairs, retile side panels, optimise remaining faces | Requires recoverable connectivity and acceptable end transitions. Conflicting proposals reserve cells. |
| Connectivity and lost rows | Separate disconnected fluid sectors meeting on a boundary edge. Restore compatible collapsed columns, combining outer bands where needed | A failed edge or point anywhere in the written domain still triggers review. |
| Irregular regions | Fit groups of unstructured panels, move interior or constrained wall points, rebalance adjacent cells, change diagonals, join cells, slide or thicken locally | Inspect `irregular*`, `balancedPanels`, `slideFits`, `panelFlips` and `thickenedFaces`. A valid replacement can change wall resolution. |
| Symmetry and seams | Straighten rows, project to fitted source symmetry planes, weld resulting seams, remove flat triangles and redundant straight-edge vertices | Some seam fixes require a preceding exact projection. Projection can create a new zero-length edge, so the mesh is checked again. |
| Cavity refill | [Repartition the existing shell][refill]. Try alternate dividers, pyramids, tetrahedra, multi-cell groups and indirect neighbours | Bounded search, 60,000 total refill trials with a separate multi-cell allowance up to 48,000. Preserves protected selections and shell interfaces. |
| Constrained surface and volume | [Centre clearance][clearance], coupled interior fits, wall splits, projected surface rings, source creases and facet centres, provisional joint wall and internal splits, first-row regrowth | [Joint trials][joint] recompute volume centres, can move up to 30 interior points and touch 120 cells. The joint search has a 12,000-trial ceiling. Many surface candidates fail before volume fitting. |
| Regional and hybrid | [Regional bands][regional] rebuild neighbouring stacks, including eligible unequal counts. Core-side transitions use pyramids and tetrahedra | Regional search stops at 6,000 trials or 8,000 visits. Hybrid limits rise in phases to 32,000 trials. Neither can freely change an unrelated cavity boundary. |
| Wall-volume regeneration | Replace one footprint and its volume through the bands. Rebuild a [shared edge][pairs] across pairs, then [two connected edges][triples] across three columns. Split caps and staggered layer counts are supported | Single-wall trial ceiling 12,000. Separate queues admit up to 2,048 pair and 4,096 triple candidates. Trial counts can greatly exceed pair counts. |
| Variable-length wall fronts | [Follow connected same-patch paths][variable] through split panels and buried failures. Fit one or two projected points per shared edge and propagate the subdivisions through the layers | Baseline searches open paths of 2–12 columns, up to 1,024 shorter and 1,024 longer paths, up to three common stops. Preserves the outline and limits wall-centre spacing to 80–120%. Branches, closed loops and incompatible stop heights can block a fit. |
| Unequal stops, Auto | **New** [transition cell](LAYER_TRANSITIONS.md) after common stops fail. End the divider inside one column and join the lower sectors to an unsplit cap. Retain the perimeter, reciprocal panels and axial intervals | One interior column may end one band later along one seam. The volume change in each transition cell must stay within 10% and wall-normal spacing within 20%. Missing panels, branches, closed paths, protected seams, multiple jumps and patch changes remain outside this plan. |
| Interior volume regeneration | [Repack interior cavities][core] through moved or split dividers, two interior poles, alternative sweeps and bridge tetrahedra | Groups of 2–12 cells, at most 128 incidences and bounded candidate batches. This requires a suitable shell and compatible exterior panels. |
| End against the core, Auto | **New** [terminal cells](LAYER_TRANSITIONS.md#where-the-layer-ends-at-an-irregular-cell) can receive the common panel even if they have no opposite ring. | Variable fronts only when no structured stop is available. Require an exact cap, a unique reciprocal writable exit and all existing shell checks. |
| Publish and reassess | Commit non-overlapping accepted replacements in stable order. Recompute topology and quality before ranking. | Pair, triple and variable-front results are included in wall-volume totals. Multi-cell refills are included in refill totals. Adding these counters together double-counts work. |

See the retained `passes[].quality.reconstruction` in [run_summary.json][summary] and the [Quality renderer][ui-quality]. The selected pass can differ from the last attempt. An inspected site can fail the eligibility screen without generating a trial. A locally repaired face count can also include a face that later moves or fails another test.

## Selection and limits

| Path and access | [Quality settings][settings] or automatic action | Limits and consequences |
|---|---|---|
| Both, Setup | `meshQuality/enabled=on` | Turning this off bypasses the common quality loop and its retries. Construction safeguards and independent written checks still run where applicable. |
| Both, Setup | `targetMaxSkewness=3.5`, `maxAcceptableSkewness=max(3.8,target)` | Aim for the target. At or above the smaller of the configured limit and 4, the pass enters the failing skew tier. A skew pass does not establish valid face decomposition. |
| Both, Setup | `maxRefinementPasses=4`, `minRefinementCellSize` calculated | Up to four additional refinement passes after pass zero. Default floor is the smaller of `maxCellSize/256` and one quarter of the smallest positive direct size among `maxCellSize`, `boundaryCellSize` and `cellSize` entries in local or object refinement. Near an open seam a separate floor of three times the gap can apply. |
| Both, Auto | [Cluster skew, validity, wall and small residual sites][retry]. Ask for half local cell size | Nominal radii in cell widths are 3 normally, 2 on an eligible first isolated snapped or offset failure, 4 near contact, 5 for a wider retry. Clusters can enlarge them. If every request falls below the floor, a hard failure smaller than half an octree cell can retry at grid scale. |
| Both, Auto | [Retry residual face decomposition][residual] | Sites normally require 1–32 failed faces. Fewer than one million cells, retained layers, no competing skew sites, validity errors or damaged walls, acceptable skew and unresolved failures in the best pass. Up to four such retries subject to pass and budget limits. Distributed damage can suppress further retries. |
| Both, Auto | Small residual or connectivity retries | A wider retry can help with up to four remaining failures. A changed patch tessellation on a tie can earn another trial below 200,000 cells. Small boundary contact sets can also generate sites. Cut offset layers can try local junction taper below 200,000 cells. Repeated or stalled attempts normally stop. |
| Both, Auto | [Rank passes and keep the best][ranking] | Compare admissible passes by validity, zero wall damage, passing skew, error and damage measures, retained layers, clean boundary links where compared, zero face failures, remaining links, skew tier, off-target skew, face failures, low weights and skew. Fewer failed faces alone cannot displace a pass with stronger higher-priority results. |
| Snapped, Setup | `validityGate=on` | [After selection][gate], try local repair for hard errors or failing skew. Disable absorption and dropping. Keep boundary faces fixed in the skew-only rescue. Reject displaced symmetry points. The validity rescue can finish with a small non-MPI interior fit. Face decomposition alone cannot trigger this gate. After a late repair the measured boundary is compared exactly. A change invalidates the saved surface measurement and requires review. |
| Both, Setup or File | `workflowControls/restartFromLatestStep=off`, `stopAfter` unset, root `verboseLog=off` | Restarted or partial workflows can suppress retries or comparisons. Use a complete run for acceptance. Verbose logging changes observability. |
| Both, GUI → Quality | [Review local refinement][manual] on a selected group, locate by point, optionally request a finer trial | Requires current `REVIEW(face-tets)`, 3–100,000 failures and a connected cluster containing a boundary failure and at least two internal failures. At least one internal face must fail both tests. Span must be at most twice the square root of the largest failed boundary face area. Use one or two levels within the size floor and a radius of twelve fine cells. Preview, save a copy, remesh and compare the sphere, twice its radius and the whole result. |

### Independent acceptance

| Path and access | Evidence | Consequence |
|---|---|---|
| Both, GUI runner | [Ordinary checkMesh and optional boundary policy][runner]. Configure `system/boundaryAcceptance.json` for whole-boundary connectivity, optional per-patch connectivity, and/or [gap requirements][policy] | Check components, new opens or non-manifold edges and mapping. Use `connectivity=off` or turn it on with `includePatchConnectivity=on` by default. Named `gaps` require `source` and `opposing` and default to `minCells=1`, `minWidthRatio=0.5` and `minAreaPct=100`. Select connectivity, gaps or both. A policy failure blocks acceptance. Check `boundary_acceptance.json`. |
| Both, GUI runner | [Native face test][native] on the written mesh, including triangles around the face centre and the existence of a common legal base for the incident cells. Check boundary edge incidence, orientation and disconnected vertex fans | Review `faceTetFailures.csv`, `boundaryEdgeFailures.csv` and `boundaryPointFailures.csv`. Ordinary checkMesh can pass a face that fails a stricter decomposition or a wall that misses the input surface. |
| Both, GUI → Quality | **New** [failed face groups](../tools/summary/mesh_repair.py) | A group joins all failed faces connected by shared cells. Shows totals for groups containing only internal failures, only boundary failures or both. Available for 1–100,000 failures. These counts are diagnostic. |
| Both, GUI runner | [Verdict and solver launch checks][verdict] | Missing checks, unmeasured or damaged walls, missing patches or requested layers, unaccounted wall exceptions, failing skew, face or connectivity failures and contradictory extended results can block acceptance. Low interpolation weight is tracked separately. A stale or unresolved managed mesh blocks a normal solver launch. Imported meshes have a separate path. |
| Both, GUI solver | [Check startup][startup] on a fresh, steady, single-fluid incompressible case. **Use potential-flow initialisation** selects the existing potential-flow initialization | Advisory. A uniform-start near-wall flux ratio of 25% is a provisional prompt. Eligible MRF setups also prompt a comparison. The stationary approximation measured 38.22% on one VP1304 mesh. [The startup experiments](VP1304_STARTUP.md) used smaller cuts. Initialization cannot cure invalid cells or establish CFD convergence. |

## Inactive paths and diagnostics

| Status | Setting, path or tool | What actually happens |
|---|---|---|
| Different generator | `continueOntoCoplanarPatches=on` | The reader is on the 2D path. It cannot make a missing 3D layer appear. |
| Stub | `geometryPreprocessing/writeDiagnostics=off` | The VTK output branch is unfinished. Inspect the preprocessing log. |
| Conditional | Sheet `optimiseLayer`, `postBLSnap`, `untangleLayers`, `detectGaps` and `cfmitchV8*` | Several fields can remain visible or saved outside their active path. Offset generation skips sheets. The cut optimizer exits before enhanced snapped work. Legacy exits before enhanced finalisation. A parent control or required input can disable an experimental child. |
| Forced off | [`enableBlblJunctionLayerCountRamp`][ramp], [`v10gEnabled`][old] | These source flags are false. No editor can activate those historical branches in this build. |
| Rolled back | [`enableRung2TJSmoother`][rung] | The old hook reports its rollback. It does not run that smoothing pass. |
| Forced off | [`useBisectionBacktracking`][bisection], [`decomposeOwnerCells`][owner] | These local alternatives are disabled. The latter concerns the two-edge boundary check. Shared topology repair still runs. |
| Standalone tool | [meshRepair][existing] | Rewrites an existing mesh in place using cut final repair. Use a disposable case. This is separate from GUI local refinement and the automatic snapped gate. |
| Tests and offline screens | [Refill fixtures][fixture], [join screen][joins], [cavity diagnosis][diagnose], [wall traces][trace], [offset checks][offset-tests] | Exercise constructed cases, inspect failures or evaluate hypothetical moves. A successful fixture or feasible centre does not change a production mesh. |
| Measurements | [Boundary audit][audit], [surface fidelity][fidelity], [layer report][layer-report], [gap counts][gap-count], [stack audit][stack-audit], [wall standoff][standoff], [repair progress][progress] | Reports and diagnostic inputs. Only the active runner and configured acceptance policy determine which findings block a run. |

### Developer overrides

These are process environment variables used in source, separate from GUI case settings. Keep them unset when comparing normal production runs.

| Area | Override and scope |
|---|---|
| Offset retreat | `CFMESH_RETREAT_WINDOWS` defaults to 200,000 cells, nonpositive disables windows. `CFMESH_WINDOW_RIM` defaults to 1.5. `CFMESH_WINDOW_REMAKE` forces a remake instead of splice. |
| Partition and timing experiments | `CFMESH_REPAIR_WHOLE`, `CFMESH_REPAIR_ALL_ROUNDS`, `CFMESH_REPAIR_ONE_PART`, `CFMESH_REPAIR_SERIAL`, `CFMESH_QUALITY_CACHE=0`, `CFMESH_THREADED_STAGES` alter partition, evaluation or reuse. These can invalidate timing comparisons. |
| Geometry experiments | `CFMESH_SEAM_WINDING=0` and `CFMESH_SIDE_WINDING=0` disable particular cut sign checks. `CFMESH_NO_JUNCTION_HAIRS` disables a junction adaptation. `CFMESH_JUNCTION_LEAN` defaults to 80 degrees. |
| Diagnostics | `CFMESH_TIMINGS`, `CFMESH_TRACE_STACKS`, `CFMESH_REPAIR_REPORTS` (default 12), `CFMESH_REPAIR_ROUNDS`, `CFMESH_REPAIR_CHECK_AHEAD` and `CFMESH_REPAIR_CHECK_QUIET` control tracing, reporting or verification. More reported trials cannot increase the acceptance budget. |

## Experiments still worth trying

The [connected-edge study][triples] reduced the aggregate strict failures from 4,044 to 4,040. The [variable-front study][variable] reduced that to 4,039. All nine meshes passed ordinary checks, but only two had no native face failures. The following are proposals beyond the current implementations, ranked by evidence from those runs. No improvement is assumed.

1. **Fill a protected cavity with several independently placed interior vertices.** On VP1304, 1,601 of 2,153 failing faces were internal. The [join and panel reports](vp1304-failure-sites.csv) show that **1,535** of those internal failures touch a boundary cell. Start with a fixed wall and allow multiple independently placed interior dividers in its adjacent volume. None of 1,542 simple owner-neighbour joins survived the offline safeguards. Take small failed cavities that exhausted divider and two-pole trials. Generate compatible tetrahedra or pyramids around multiple free interior vertices. Select a set that covers each fixed exterior face once and pairs each internal face exactly twice. Reject overlap, lost volume, degraded wall spacing or new failures on the surrounding cells. Measure repaired clusters per second and new failures outside each cluster.
2. **Track source coverage through each snap and try alternative patch assignments before accepting lost area.** Rotor 37 lost 16.51% on `blade_1` and 23.51% on `blade_4`. Both would remain inside a factor-of-two area screen. Measure uncovered source area and directional distances to the intended patch. Reassign candidate boundary faces under crease and connectivity constraints, or roll back the affected local projection. Compare losses, extra cells and strict failures against narrow-patch sizing alone.
3. **Plan several transitions jointly on a connected graph of columns.** Record sites still blocked by multiple incompatible heights after the one-band fallback. Search combinations of allowed seam stops with a fixed perimeter. Rebuild adjoining transition cells together, then verify reciprocal panels and axial coverage. The blade-foot trace justifies trying this only where incompatible stops are the measured blocker.

A separate VP1304 wall screen found 148 of 552 boundary failures incompatible with a fixed polygon and spacing constraints, with 124 inconclusive. A core-only fill cannot repair every wall failure. Compare the retained result with unchanged settings, including patch coverage, first height, geometry error, native failures, elapsed time and thread count. The [repair trials](REPAIR_TRIALS.md) provide additional controls.


[allowance]: ../source/meshLibrary/cartesianMesh/cartesianMeshGenerator/isolatedWallOffsets.H
[audit]: ../tools/summary/boundary_audit.py
[bisection]: ../source/meshLibrary/utilities/surfaceTools/meshSurfaceMapper/meshSurfaceMapperMapVertices.C#L569
[clearance]: ../source/meshLibrary/cartesianMesh/cartesianMeshGenerator/centreClearance.H
[closed]: ../source/meshLibrary/cartesianMesh/cartesianMeshGenerator/cartesianMeshGeneratorClosedWall.C
[columns]: ../source/meshLibrary/utilities/cutCell/cutLayerColumns.H
[conform]: ../source/meshLibrary/cartesianMesh/cartesianMeshGenerator/conformSurfaceEdges.H
[core]: ../source/meshLibrary/cartesianMesh/cartesianMeshGenerator/cartesianMeshGeneratorStacks.C#L2111
[cut]: ../source/meshLibrary/utilities/cutCell/cutCellMesher.C
[cut-final]: ../source/meshLibrary/utilities/cutCell/cutCellFinalRepair.H
[cut-repair]: ../source/meshLibrary/utilities/cutCell/cutCellRepair.H
[cut-stages]: ../source/meshLibrary/utilities/cutCell/cutCellStages.H
[diagnose]: ../tests/tools/diagnose_cavity.py
[dispatch]: ../source/meshLibrary/cartesianMesh/cartesianMeshGenerator/cartesianMeshGenerator.C#L114
[existing]: ../source/executables/meshRepair/meshRepair.C
[fans]: ../source/meshLibrary/utilities/cutCell/cutLayerFans.H
[fidelity]: ../tools/summary/surface_fidelity.py
[finish]: ../source/meshLibrary/cartesianMesh/cartesianMeshGenerator/cartesianMeshGeneratorQuality.C#L3490
[fixture]: ../tests/tools/check_cavity_refill.sh
[flat]: ../source/meshLibrary/utilities/boundaryLayers/triangulateNonPlanarBaseFaces/triangulateNonPlanarBaseFaces.C
[front]: ../source/meshLibrary/utilities/boundaryLayers/refineBoundaryLayers/refineBoundaryLayersCells.C#L3948
[gap]: ../source/meshLibrary/utilities/gapFill/gapFill.C
[gap-check]: ../tools/summary/gap_clearance.py
[gap-count]: ../tools/summary/gap_count.py
[gate]: ../source/executables/cartesianMesh/cartesianMesh.C#L1855
[geom]: ../tools/summary/geometry_preflight.py
[joins]: ../tests/tools/screen_cell_joins.py
[joint]: CAVITY_REFILL.md
[junction]: ../source/meshLibrary/utilities/boundaryLayers/boundaryLayers/boundaryLayers.C#L910
[layer-report]: ../tools/summary/layer_report.py
[layers]: ../source/meshLibrary/cartesianMesh/cartesianMeshGenerator/cartesianMeshGeneratorBoundaryLayers.C#L829
[legacy]: ../source/meshLibrary/cartesianMesh/cartesianMeshGenerator/cartesianMeshGeneratorLegacyLayers.C
[loop]: ../source/executables/cartesianMesh/cartesianMesh.C#L683
[manual]: ../tools/summary/mesh_repair.py
[narrow]: ../source/meshLibrary/cartesianMesh/cartesianMeshGenerator/snappedPatchFidelity.H#L106
[native]: ../source/executables/meshFaceTets/meshFaceTets.C
[octree]: ../source/meshLibrary/utilities/octrees/meshOctree/meshOctreeCreator/meshOctreeCreatorCreateOctreeBoxes.C
[offset]: ../source/meshLibrary/utilities/cutCell/cutCellMesher.C#L417
[offset-tests]: ../tests/tools/check_wall_offsets.sh
[old]: ../source/meshLibrary/cartesianMesh/cartesianMeshGenerator/cartesianMeshGeneratorRefineBoundaryLayers.C#L4847
[optimise]: ../source/meshLibrary/cartesianMesh/cartesianMeshGenerator/cartesianMeshGeneratorOptimise.C
[optimiser]: ../source/meshLibrary/utilities/smoothers/geometry/meshOptimizer/optimizeMeshFV.C#L572
[owner]: ../source/meshLibrary/utilities/smoothers/topology/checkBoundaryFacesSharingTwoEdges/checkBoundaryFacesSharingTwoEdges.C#L567
[pairs]: SHARED_EDGE_REPAIR.md
[periodic]: ../source/meshLibrary/cartesianMesh/cartesianMeshGenerator/cartesianMeshGeneratorFinalise.C#L1150
[planner]: ../source/meshLibrary/cartesianMesh/cartesianMeshGenerator/cartesianMeshGeneratorBoundaryLayers.C#L953
[policy]: ../tools/summary/boundary_acceptance.py
[preprocess]: ../source/meshLibrary/cartesianMesh/cartesianMeshGenerator/cartesianMeshGenerator.C#L435
[preserve]: ../source/meshLibrary/utilities/cutCell/cutLayerColumns.H#L4261
[presnap]: ../source/meshLibrary/cartesianMesh/cartesianMeshGenerator/cartesianMeshGeneratorSurface.C#L268
[progress]: ../tools/summary/repair_progress.py
[quality]: ../source/meshLibrary/cartesianMesh/cartesianMeshGenerator/cartesianMeshGeneratorQuality.C
[quality-run]: ../source/executables/cartesianMesh/cartesianMesh.C#L1113
[ramp]: ../source/meshLibrary/utilities/boundaryLayers/refineBoundaryLayers/refineBoundaryLayersFunctions.C#L495
[ranking]: ../source/executables/cartesianMesh/cartesianMesh.C#L1487
[readiness]: MESH_READINESS.md
[reference]: MESHDICT_REFERENCE.md
[refill]: ../source/meshLibrary/cartesianMesh/cartesianMeshGenerator/cartesianMeshGeneratorStacks.C#L4381
[regional]: ../source/meshLibrary/cartesianMesh/cartesianMeshGenerator/cartesianMeshGeneratorStacks.C#L1870
[rename]: ../source/meshLibrary/cartesianMesh/cartesianMeshGenerator/cartesianMeshGenerator.C#L54
[residual]: ../source/executables/cartesianMesh/cartesianMesh.C#L1692
[retry]: ../source/executables/cartesianMesh/cartesianMesh.C#L221
[roles]: ../source/meshLibrary/utilities/boundaryLayers/BLRepairPlan/PatchRoleMap.H
[rows]: ../source/meshLibrary/utilities/boundaryLayers/layerCellRows/layerCellRows.C
[rung]: ../source/meshLibrary/cartesianMesh/cartesianMeshGenerator/cartesianMeshGeneratorOptimise.C#L1221
[runner]: ../tests/tools/run_mesher.sh
[safe]: ../source/meshLibrary/cartesianMesh/cartesianMeshGenerator/cartesianMeshGeneratorQuality.C#L290
[schema]: ../schema/meshDict.schema.yaml
[settings]: ../source/meshLibrary/utilities/meshQualitySettings/meshQualitySettings.H
[shapes]: ../gui/static/app.js#L2703
[sheet]: ../source/meshLibrary/cartesianMesh/cartesianMeshGenerator/cartesianMeshGeneratorRefineBoundaryLayers.C
[sheet-compare]: ../source/executables/cartesianMesh/cartesianMesh.C#L1460
[smooth]: ../source/meshLibrary/utilities/smoothers/geometry/meshOptimizer/boundaryLayerOptimisation/boundaryLayerOptimisation.C
[snapped-check]: ../source/meshLibrary/cartesianMesh/cartesianMeshGenerator/cartesianMeshGeneratorFinalise.C#L721
[splice]: ../source/meshLibrary/utilities/cutCell/cutCellSplice.H
[split]: ../source/meshLibrary/utilities/boundaryLayers/refineBoundaryLayers/refineBoundaryLayers.C
[stack-audit]: ../tools/summary/layer_stack_audit.py
[stacks]: ../source/meshLibrary/cartesianMesh/cartesianMeshGenerator/cartesianMeshGeneratorStacks.C
[standoff]: ../tools/summary/wall_standoff.py
[startup]: ../tools/solver/startup.py
[summary]: ../source/meshLibrary/utilities/runSummary/runSummary.C
[surface]: ../source/meshLibrary/cartesianMesh/cartesianMeshGenerator/cartesianMeshGeneratorSurface.C#L71
[topology]: ../source/meshLibrary/cartesianMesh/cartesianMeshGenerator/cartesianMeshGeneratorTopology.C
[trace]: ../tests/tools/trace_wall_offsets.py
[triples]: CONNECTED_EDGE_REPAIR.md
[ui-controls]: ../gui/static/app.js#L1940
[ui-path]: ../gui/static/app.js#L2346
[ui-quality]: ../gui/static/app.js#L965
[variable]: VARIABLE_LAYER_REPAIR.md
[verdict]: ../tools/summary/mesh_verdict.py
[wall]: ../source/meshLibrary/cartesianMesh/cartesianMeshGenerator/cartesianMeshGeneratorFinalise.C#L442
