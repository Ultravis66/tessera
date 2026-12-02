# Architecture

This repository is cfMesh (Franjo Juretic, Creative Fields) ported to OpenFOAM 13 and 14,
with improvements for difficult geometry such as turbomachinery passages. The executable
is `cartesianMesh`; the work happens in `libmeshLibrary`.

## Layout

```
source/
  executables/
    cartesianMesh/             main(): the quality loop around the generator
    cartesian2DMesh/           writes a planar mesh with empty front and back patches
    meshRepair/                the cut-cell repair on an existing mesh
    meshQualityFields/         OpenFOAM's per-cell quality measures (for the GUI)
    meshDebug/                 probes of single faces and cells (for the GUI)
  meshLibrary/
    cartesianMesh/             cartesian mesher: octree -> template mesh -> generator
    cartesian2DMesh/           generator used by the 2D executable
    tetMesh/ voronoiMesh/      other cfMesh generators in the library
    utilities/                 everything the meshers share, see below
schema/                        every meshDict setting (type, default, tier, help)
gui/                           browser GUI and its server
tools/                         summary reports, schema tools, assistant tools
tests/                         regression suite (mesh hashes), schema check, run_mesher.sh
docs/                          guides and design notes
```

## The cartesianMesh pipeline

`cartesianMeshGenerator::generateMesh()` (in `cartesianMeshGenerator.C`) is a short list of
workflow steps; each step's code lives in the file named in the table. Each step is a
`workflowControls` step, so a run can stop or restart at any of them, and its wall time is
logged ("Step X took N s").

| Step (workflow name) | Member function(s) | File |
|---|---|---|
| templateGeneration | `createCartesianMesh`; with cut cells, `cutCellMesher::cut` clips the cells at the surface and the next four steps are skipped. With the `offsetLayers` layer method the cut runs at the layers' outer edge and the same function extrudes the layer cells back to the wall, so the three layer steps below are skipped too | `cartesianMeshGeneratorSurface.C`, `utilities/cutCell` |
| surfaceTopology | `surfacePreparation` | `cartesianMeshGeneratorSurface.C` |
| patchAssignment | `extractPatches` | `cartesianMeshGeneratorSurface.C` |
| surfaceProjection | `mapMeshToSurface`, `extractPatches` | `cartesianMeshGeneratorSurface.C` |
| edgeExtraction | `edgeExtractionStep` (transition detection, `mapEdgesAndCorners`, `optimiseMeshSurface`) | `cartesianMeshGeneratorSurface.C` |
| boundaryLayerGeneration | `generateBoundaryLayersSafely` (retries, `generateBoundaryLayers`) | `cartesianMeshGeneratorQuality.C`, `cartesianMeshGeneratorBoundaryLayers.C` |
| meshOptimisation | `meshOptimisationStep` (`optimiseFinalMesh`) | `cartesianMeshGeneratorOptimise.C` |
| boundaryLayerRefinement | `boundaryLayerRefinementStep` (`snapSurfaceBeforeBLRefinement`, `refBoundaryLayers`) | `cartesianMeshGeneratorRefineBoundaryLayers.C` |
| (always) | `finaliseMesh`: final validation, periodic face-fan merge, `renumberMesh`, `replaceBoundaries`, the cut-cell repair gate (`cutCellMesher::finalRepair`), closing reports | `cartesianMeshGeneratorFinalise.C` |

With `boundaryLayerArchitecture legacy` the three layer steps and the last row are replaced
by the original cfMesh functions (`legacyGenerateBoundaryLayers`,
`legacyOptimiseFinalMesh`, `legacyRefBoundaryLayers`, then renumber and rename only) in
`cartesianMeshGeneratorLegacyLayers.C`; none of the fork's layer guards run.

`offsetLayers` requires the cut path. The cut computes the layer front from distances to
the layered walls, clips the Cartesian core to that front, and builds columns from the
resulting cap faces. A snapped offset implementation would need a separate core builder
that snaps to a representation of this same front and supplies cap faces with wall-patch
and feature associations for extrusion. It would have to preserve front transitions at
sharp edges, patch junctions and narrow gaps.

Construction (reading meshDict and the surface, the octree) is in
`cartesianMeshGenerator.C`. Quality helpers shared by several stages are in
`cartesianMeshGeneratorHelpers.H`.

### Quality loop (meshQuality in meshDict)

`executables/cartesianMesh/cartesianMesh.C` runs the generator, then per pass the targeted
repairs below, ranks the pass (layers kept > regular checkMesh errors > skewness under 4 >
face-tet failures > skewness), and refines locally around faces still above the target.
Every repair is a transaction: it is undone (or the offending part left out) if any
validity measure gets worse, and it evaluates only the cells it touches.

| Repair | What it fixes | Where |
|---|---|---|
| `reduceSkewness` (`skewnessSmoother`) | skewed faces, isolated inverted pyramids: point moves | `cartesianMeshGeneratorQuality.C`, `utilities/smoothers/geometry/skewnessSmoother` |
| `splitFacesAtSharpEdges` (`sharpEdgeFaceSplitter`) | layer cells across sharp convex creases (before layers) | `cartesianMeshGeneratorQuality.C`, `utilities/surfaceTools/sharpEdgeFaceSplitter` |
| `repairFaceTets` | face-tet failures on warped faces: triangle fans | `cartesianMeshGeneratorQuality.C` |
| `splitFoldedColumns` (`cellReplacer`) | thin layer cells bent along a fold: prism split | `cartesianMeshGeneratorQuality.C`, `utilities/meshes/cellReplacer` |
| `splitFoldedColumns(target, skewMode=true)` | skewed faces next to layer columns (blade/hub junctions): prism split along the diagonal that lowers local skewness | `cartesianMeshGeneratorQuality.C` |

With cut cells, the repair gate runs once more after these repairs, before the pass is
measured (`cartesianMeshGenerator::cutCellFinalRepair`).

On a snapped mesh, the executable can reopen the best pass once for the final
validity gate. The skewness-only branch in `cutCellFinalRepair.H` restricts
changes to interior topology and verifies every ordered boundary polygon.
`cutCellWriteMesh.H` maps selected faces before changing the mesh.
The normal runner then checks the written mesh with OpenFOAM. The
[developer guide](DEVELOPMENT.md#checking-a-snapped-skewness-rescue) covers
refusal conditions and how to reproduce the same-run boundary comparison.

Boundary-layer refinement is transactional: a recovery snapshot is taken before refinement,
and a rejected refinement rolls back to it instead of aborting.

## Utilities

| Directory | What it does |
|---|---|
| `octrees/` | surface octree, refinement, octree addressing |
| `meshes/` | `polyMeshGen` mesh storage, modifiers, checks (`polyMeshGenChecks`) |
| `surfaceTools/` | mesh surface engine, mapping vertices to the input surface, edge/corner extraction |
| `boundaryLayers/` | layer insertion (`boundaryLayers`), refinement (`refineBoundaryLayers`), detection, junction classification (`BLRepairPlan`), height planning |
| `boundaryLayers/legacy/` | the layer classes of original cfMesh (upstream commit 071ab75), unchanged except that class names carry the prefix `legacy` and two lines are adapted (marked `(fork)`): the method `boundaryLayerArchitecture legacy`. Do not edit the logic; driven by `cartesianMeshGeneratorLegacyLayers.C`, which repeats the original step order |
| `smoothers/` | volume and surface optimisers, untangling, BL optimisation |
| `cutCell/` | cut-cell boundary (`cutCellMesher`): clipping, and the repair that makes the result pass checkMesh |
| `gapFill/` | measures narrow gaps between patch pairs and sets the refinement and layer caps for a cell count across them (called from `cartesianMeshGeneratorBoundaryLayers.C`) |
| `meshQualitySettings/`, `runSummary/` | the quality loop's settings, and the run summary written at the end |
| `triSurfaceTools/` | operations on the input surface (feature edges, curvature, patch tools) |
| `decomposeCells/`, `faceDecomposition/` | split non-standard cells and faces |
| `checkMeshDict/` | validates meshDict |
| `workflowControls/` | step bookkeeping for restartable runs |

## Geometry agnosticism

The mesher never recognises patches by name. Special handling (endwalls, blades, periodic
transitions, flow inlets/outlets) is driven by the `patchRoles` map in meshDict, see
[MESHDICT.md](MESHDICT.md). A geometry that declares no roles gets the generic behaviour.
