# Physical boundary-layer height

In a 3D Cartesian case, select Constraint Planner or Legacy Enhanced and enter the total thickness in metres. Use at least two layers. In a mesh dictionary, set `targetLayerThickness` inside `boundaryLayers` or in a named wall's `patchBoundaryLayers` entry. A patch value of zero opts out. A saved `layerCellRows` value takes precedence over automatic backing depth. Clear that field for automatic sizing.

The mesher moves the outside of the wall-adjacent cell sheet and then subdivides it. Its ability to grow a shallow sheet depends on the cells behind the wall. The new target can also contract a sheet that starts too thick. Where there is enough room, the specified layer count and an optional first-cell cap determine the geometric progression. Clearance, cell validity, shared edges and local repair can limit the final thickness.

The automatic method allows more backing cells on smooth open walls and reduces the allowed reach where neighbouring wall normals diverge. Narrow planar end caps can use a steeper interior transition where they adjoin other targeted walls. The shared rim retains its taper. These choices apply by geometry and do not depend on patch names.

## Measured examples

- A flat plate with two surface resolutions requested five layers totalling 4 mm. On the snapped four-row fixture, the conventional coarse region reached 8.92 mm and the finer region reached 4.00 mm. With the physical request both medians reached 4.00 mm. At least 95.1% of the entire wall had all five layers and a total within 10%.
- On a wing in a sphere, the 3 mm request used 20 layers and a 0.1 mm first-cell cap. On OpenFOAM 14 with cut cells and Constraint Planner, 2,624 matched upper and lower surface locations crossed 20 opposite cell faces in both meshes. The twentieth crossing was within 10% of the target at 41.4% of locations with conventional sizing and 97.2% with the physical target.
- The 34.29 mm stack is more demanding. On the cut wing with 12 backing rows, a matched test of the planar-cap change raised the measured full-stack median on the tip from 10.15 to 22.68 mm. At least 20 mm inward from the rim, the median rose from 12.97 to 30.08 mm. A small number of very short stacks remained near the rim, and repaired columns can be unidentified.
- On Rotor 37 the cut Constraint Planner configuration reverted to the unsplit sheet in both the conventional and initial physical-target tests. Ordinary mesh validity alone cannot establish that a requested stack was produced.

These figures describe the individual experiments. Use the exact binary receipts for comparisons across versions or combinations of the changes. For a finished case, run `tools/summary/layer_stack_audit.py` with the wall name and examine the requested-count coverage, first and total normal heights and unresolved area. See [wall-normal measurements](LAYER_STACK_AUDIT.md).

## Regression limits found during the investigation

With the snapped core, a 3 mm, three-row wing trial on the initial fixed-row implementation produced 123 skew faces and failed ordinary checkMesh. Their centres were all 1.10–2.65 mm downstream of the trailing edge. The corresponding conventional case passed. The trial spent 204 seconds on three quality attempts against 39 seconds on the conventional case. Improvements measured on the cut core cannot be assumed on the snapped core.

On the cut Rotor 37 input, the conventional and initial target runs reject the same prospective prism parent in the retained pass. The parent has three candidate opposite faces. The mesher rejects its structural assumptions and restores the unsplit sheet over the entire mesh. This is separate from the intentional gap-fill cells at the shroud. Use the kept-pass layer outcome when assessing a successful ordinary check.

## Wing smoothness and boundary fidelity

On the 3 mm OpenFOAM 14 Constraint Planner cut-wing pair with three backing rows, 2,347 pairs of neighbouring chordwise sampling boxes had a ray through 20 opposing cell faces at both endpoints in both meshes. The 95th percentile of the absolute difference in twentieth-exit depth decreased from 1.449 to 0.105 mm. For 2,359 spanwise pairs it decreased from 0.593 to 0.036 mm. The jittered sampling boxes each span 1/48 of the chord and 1/32 of the span. These statistics describe the measured skin sites. They do not provide a whole-wall coverage guarantee.

In a separate automatic-reach experiment on the snapped wing, retaining the backing cells at an acute trailing edge and tapering the following ring restored an ordinary mesh-quality pass. The remaining 555 faces above 70 degrees and five failed extended checks limit its use. The whole-wall audit verified a complete 3 mm stack within 10% on 65.1% of the upper skin, 63.8% of the lower skin and 39.0% of the tip in the one-ring trial.

Automatic-reach cut-wing tests found a local geometric regression at the positive-span trailing-edge tip. Eight named tip vertices extended more than 0.1 mm beyond the CAD end plane on the 3 mm case. The largest offset was 1.112 mm against a coplanar conventional tip. Both meshes also had skin vertices outside the design span. A wall-to-CAD check by patch is necessary alongside ordinary mesh validity and layer height.

The Rotor 37 structural trials are separate from the wall-height implementation. Retaining ambiguous parent cells and removing consecutive duplicate point labels on derived polygons allowed subdivision to finish. After four quality passes the retained mesh still failed ordinary checkMesh on a blade-tip face with skewness 5.676. This trial took 840 seconds on 16 cores and is unsuitable as a production fix.

## Local recovery at a collapsed layer junction

Two Foundation 14 trials used the cut Rotor 37 input, Constraint Planner and a five-layer physical target of 0.452155 mm total thickness with a 0.05 mm first cell. Each ran one mesh quality pass on 16 physical cores. The prospective prism check identified 280 parents with more than one intact opposite face. The replan restored the pre-split mesh and capped 4,105 neighbouring wall faces at one layer, using the same retry and conformity checks as the normal splitter.

The rebuilt children passed their closure audit. The whole-mesh audit then rejected the same 14 unsplit recipient cells seen in the earlier parent-retention experiment. The next cap set resolved the initial group and exposed one remaining recipient. Successive replans moved that failure to six different cells along the hub–blade junction. Each of those recipients had 13 faces, including two replacement faces with repeated point labels and zero polygon area. One representative recipient spanned 0.148 × 0.451 × 0.491 mm. Removing adjacent repeated labels leaves distinct indices at only two geometric positions on each collapsed face.

| Maximum local retries | Boundary-layer refinement | Mesher elapsed | Written result |
| ---: | ---: | ---: | --- |
| 4 | 20.84 s | 160.57 s | `PASS-LAYERS-UNSPLIT` |
| 8 | 29.11 s | 168.46 s | `PASS-LAYERS-UNSPLIT` |

The corresponding first-pass refinement on the selected build took 14.54 s. Both trials restored the unsplit sheet, passed regular `checkMesh` on that sheet, and failed five extended categories. Recovery therefore remains experimental. A future trial needs to identify the collapsed shared-edge and face dependencies before splitting, build a conforming transition from the original mesh, and verify the orientation and volume of both the new children and their recipients. Layer count and physical thickness must be measured on the written mesh alongside regular and extended quality.

## Preserving a renamed planar wall

The cut-wing fixture combines the two physical ends into one named tip patch before final repair. The area-weighted face normals of the two ends point in opposite directions. Testing their sum made the patch look nonplanar and allowed the repair to absorb a cell into the trailing corner. The first pass with all final repair disabled kept the tip on its design plane and produced 50 native validity errors.

The selected implementation resolves physical layer requests before the boundary renamer runs. It carries the exact old-to-new patch map through renaming and tests each edge-connected piece of a targeted wall with the existing planar-wall tolerances. The repair protects the named patch when all of its pieces pass. Curved pieces retain the existing repair options.

On the 3 mm cut wing with OpenFOAM 14 and Constraint Planner, the repaired tip moved from a worst excursion of 1.112 mm to less than 0.000001 mm. Ordinary checkMesh passed in one meshing attempt, with 399 faces over 70 degrees. The whole-wall fractions verified to have 20 cells within 10% of target were 74.93% upper, 73.58% lower and 19.90% tip. The result took 98.94 seconds on 16 physical cores versus 94.72 seconds before this change. Five extended categories still failed.

On the 3 mm snapped wing the tapered backing ring passed ordinary checkMesh on both Foundation versions with a maximum skewness of 3.685 using Constraint Planner. The Legacy Enhanced input already failed with one skew face at 4.117 in its conventional configuration on both versions. The OpenFOAM 14 taper increased that to seven faces at 4.827. Retain the ordinary quality result alongside the thickness measurement when comparing settings.

## Qualification on OpenFOAM 13 and 14

The two clean native builds at `ff9d066b` each ran 22 physical-target or explicit-row cases on 16 physical cores. Per version, 17 passed ordinary `checkMesh` with subdivision retained, three failed ordinary checks and two wrote an unsplit sheet. All 44 runs had two to six failed categories under `checkMesh -allGeometry -allTopology`. For each of the 32 targeted runs whose conventional comparator passed with retained layers, the target also passed. The thick snapped wing with Legacy Enhanced changed from an ordinary failure to a pass on both versions.

| Wing in sphere | Conventional | Physical target on the clean builds |
| --- | --- | --- |
| 3 mm, cut, Constraint Planner | 41.5% of 2,615 matched skin stations within 10% | 98.2%, ordinary pass |
| 3 mm, snapped, Constraint Planner | 3.5% of 2,701 matched stations | 96.3%, ordinary pass |
| 3 mm, cut, Legacy Enhanced | 41.2% of 2,743 matched stations | 97.5%, ordinary pass |
| 3 mm, snapped, Legacy Enhanced | One highly skew face, maximum 4.117 | Seven highly skew faces, maximum 4.827, ordinary failure |
| 34.29 mm, cut, both methods | 10.6–10.8 mm median on upper and lower skins | 34.29 mm skin median, 18.2 mm tip median, ordinary pass |

At each matched skin station, a normal ray crossed 20 opposing cell faces in both meshes. A separate whole-wall audit on the 3 mm cut wing verified the requested 20 layers and total within 10% over 73.6% of the lower skin and 74.9% of the upper skin with Constraint Planner, or 76.7% and 78.4% with Legacy Enhanced on OpenFOAM 14. Conservative verified coverage of the tip was 19.9% and 42.6% respectively. On the 34.29 mm cut wing, a tip part reached the aspect-ratio limit at 19 layers. The two planners verified at least 65.8% of each whole skin at that thickness.

The cut Constraint Planner propeller requested 3.7122 mm in four layers. Its median increased from 2.494 to 3.711 mm. The verified whole-wall share within 10% increased from 1.4% to 73.5% on OpenFOAM 14. All eight propeller combinations of version, layer method and cut selection passed ordinary checks. The Rotor 37 cut inputs rolled back in both architectures on both versions. Their snapped counterparts failed skewness. These outcomes limit the configurations for which the physical request can be used.

The 3 mm snapped Constraint Planner wing kept its first mesh after trying two worse refinements at the trailing edge. On OpenFOAM 14 the normal three attempts took 169.82 seconds. With the existing `meshQuality.maxRefinementPasses` set to zero specifically for this experiment, the single pass took 47.54 seconds on 16 cores, 50.80 on eight and 58.93 on four. All three passed ordinary checks. The 16-core single pass retained the same cell count, peak skewness and whole-wall coverage to one decimal place, with 101 fewer internal faces. In the targeted cut Legacy Enhanced propeller, the first attempt contained three validity errors on OpenFOAM 13 and the second cleared them. Keep the quality loop enabled for general use.

Across the 36 primary runs with the new setting omitted, all native routes and ordinary or retained-layer outcomes matched the prior control. A one-cell difference on each version of the conventional Legacy Enhanced cut rotor was investigated. For OpenFOAM 14, all five indexed mesh payloads matched an earlier same-version archive. A fresh run with the exact archived OpenFOAM 13 library, identical dictionary and 16-core placement also reproduced the selected OpenFOAM 13 mesh byte for byte. The reference meshes had already dropped the requested layer subdivision.

## Shared edges and compatibility fixtures

Of 32 patch-order comparisons on the two clean builds, 30 passed. Both failures involved cut-cell Constraint Planner joining a four-layer patch to a six-layer patch. Six interior locations along the shared edge were measured. Depending on the run, a location near either end exposed four advancing splits on the six-layer side, while the central locations consistently exposed six. Two extra forward/reverse pairs per OpenFOAM version reproduced the failure; repeating the same surface and dictionary could change which location fell short. All the individual meshes passed ordinary `checkMesh`. The count-planner logs also show differences in the faces limited by local quality repair. The experiments establish a repeatability and count limit on this mixed-count seam. They do not isolate the particular parallel operation responsible. Treat this combination as experimental.

The 68 stock and supplemental runs matched the ordinary or retained-layer status of their earlier 16-core controls. There were 58 passes and 10 pre-existing failures. The airfoil disk, pipe and shock tube passed on both versions. Across those 68 and the 36 primary conventional runs, 84 written meshes had identical indexed payloads, two matched after vertex relabelling, and 16 had identical indexed topology with a maximum point displacement of 8.72 nanometres or less. The two remaining rotor cases reproduced conventional mesh payloads as described above. Each regular regression ran singly on 16 physical cores; the focused scaling diagnostics ran separately.
