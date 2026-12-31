# Preserving narrow gaps

Give the two sides of a critical clearance distinct patch names. In **Refinement**,
add a `gapFill` entry for those names. For example, this asks for six cells
across a slot on either the snapped or cut-cell path.

```foam
gapFill
{
    slot
    {
        patches        (floor lid);
        cellsAcrossGap 6;
    }
}
```

Specify `maxGap` in surface coordinates to limit the search to a known range.
Choose it a little **above** the widest clearance of interest. The measurement
must be strictly below the cutoff. Without `maxGap`, the octree searches within
`maxCellSize` and refines measured widths smaller than three times the smallest
eligible width. If one patch pair spans two very different clearances, give
each clearance its own pair or set an explicit cutoff.

## What the mesher measures

Both paths use `gapFill::resolve` in `meshOctreeCreator` before constructing the
volume mesh. Each eligible source triangle samples from its centre to the
nearest facing triangle on the other side. The search runs in both directions
and also recognises FMS pieces such as `lid_7` for `lid`.

The named search skips the triangle itself, touching vertices, common creases,
coincident sheets and purely tangential returns. The line of sight must lie
within 45° of the source normal axis and 60° of the receiving normal axis.
The normal axes must be within 60° of each other. Winding may differ between
surfaces. These tests apply per triangle pair, so a shared edge in one area
does not disqualify an entire pair of patches.

The search uses the same bounding-box tree as cut-cell thin-part refinement.
A broad casing triangle occupies one tree entry even when it spans many fine
cells. Each OpenMP worker writes only its own triangles' distances. Both paths
reject a requested level outside the integer octree coordinate range.

**Limits.** The distance is a local sample. A small overlap between large
triangles can be missed. The search does not check whether a third part lies
between the two patches or whether the measured interval contains fluid.
A single patch can be searched against itself for octree refinement, but
separate side names are needed for directional layer control and independent
clearance checks. Very small valid widths can still be expensive because the
requested size applies across whole source triangles.

## How the paths differ

| Path | How the cell count is allocated |
| --- | --- |
| Snapped | The grid accounts for a possible lost row on each side during extraction. Only a patch requesting layers contributes an unsplit sheet. With `layersInGap true`, the first patch can keep a split sheet up to its requested layer count. |
| Cut cells | The grid supplies the count for a bare gap. |
| Cut cells with offset layers | The requested rows on layered walls contribute to the total. The grid supplies at least two cells in the remaining space. `boundaryLayers/maxGapFraction` defaults to one third per layered wall. |

Snapped extraction normally discards surface-intersecting cells. This can
cost a full row per wall when a wall lies on a grid plane. The sizing rule
adds two grid rows before extraction unless `keepCellsIntersectingBoundary`
or `nonManifoldMeshing` retains those cells.

For snapped `gapFill`, layer suppression walks from each wall face through
connected cells to the other wall. A transverse exit, a shared vertex or
an intervening boundary cannot seed suppression. The same check gates split
caps. Identical patch names skip both layer actions. An explicit `maxGap`
bounds the walks. A successful walk depends on having a connected passage
before layer insertion. An explicit `detectGaps` pair still uses distance
to the named source patch for collision protection, including contact.
Using only the passage walk for that purpose removed 230 protection points
in the first Rotor 37 pass and reduced the final `blade_4` area by another
6%. Restoring contact detection recovered the earlier mesh exactly.

With `layersInGap` on, a split sheet can terminate where an unlayered
third patch meets the clearance. The mesher checks shared source vertices
and adds up to one level to affected gap triangles when a single sheet
would require more grid rows. In a coarsely triangulated slot this can
refine the entire passage, increasing cost and limiting the room for
grading. Compare the achieved layer spacing and coverage after meshing.

The grid uses discrete octree levels. Wall position, merging, layer retraction
and whether sheets actually exist affect the count on the written mesh.
For snapped clearances, start at five or six cells across. A smaller request
can leave inadequate room for a blade tip.

### Existing safeguards without a named gap

- Both methods can use automatic proximity refinement when `minCellSize` is
  set. The non-MPI octree pass looks for distinct face or edge groups near
  a cell. It does not target a specific number of cells across a slot.
- Cut cells also check facing wall sheets with `cutCell/thinPartCells`
  (default 1) and `cutCell/thinPartLevels` (default 2 extra levels). This
  applies to wall patches and patches receiving offset layers. A plain STL
  does not supply wall types, so the types in `renameBoundary` count there. A
  gap between two walls that only `renameBoundary` names is left to
  `narrowGaps`.
- Offset layers look for opposing **distinct** patches and can thin locally
  under `maxGapFraction`. That can reduce the first layer height.
- Snapped `boundaryLayers/detectGaps` requires `gapPatchPairs`. It is a layer
  conflict control and does not set the number of cells across a gap.

## Verification

Check the mesher's `gapFill` line for the measured width range and the number
of refined triangles. Open **Quality → Gap resolution**. `log.gapFill` and `run_summary.json`
also record the written cell counts. A path with more cells than the target
is over-resolved. A missed path is separate from a successful path with too
few cells. Use **View first miss** when available to locate an unresolved
walk. The display warns about missed paths and short counts. It does not veto
an otherwise acceptable result. Set explicit gap requirements in
`system/boundaryAcceptance.json` to enforce critical clearances as part of
the independent boundary check. Inspect the fraction of walks reaching the opposite wall
as well as the counts on successful walks. A lost patch can leave no walks.

To compare the written clearance against the source and count connected cells,
run the following on a completed case. Use `--mesh-source` and
`--mesh-opposing` when the written patch names differ.

```sh
python3 tools/summary/gap_clearance.py <case> floor lid --cells
```

Inspect the matched area, missing area by cause, the ratio of written to
source width and the fraction inverted or closed. This independent tool
samples from the first patch and uses nearest points. For a patch with a
tangential return, choose the opposite, uncluttered patch as the first side.

## Focused checks

```sh
TESSERA_GAP_THREADS=32 tests/tools/check_gap_preservation.sh <build-directory>
python3 tests/tools/gap_preservation/case.py <new-snapped-case>
python3 tests/tools/gap_preservation/case.py <new-cut-case> --cut
python3 tests/tools/gap_preservation/case.py <new-layered-case> --split
python3 tests/gui/check_wall_fidelity.py --build <build-directory> --threads 32
```

The first command tests the native geometry queries without meshing. It
compares serial and parallel distances for 1,024 slots, then checks an
angled same-patch slot, explicit cutoffs and the existing signed thickness
test. Six hand-specified cells exercise a two-row passage, a shared wedge,
a transverse exit and a blocked path. The three case commands prepare small source inputs. The last test
drives a temporary GUI with Playwright and checks the written results.
Set `TESSERA_GAP_BENCH=1` on the native test to check 65,536 slots
and print the median source-query time over five repetitions.

Each GUI case has a 1/16 clearance and a flat return touching the floor. A
nearest-distance search alone measures 1/96 along that return and sets the
automatic cutoff to 1/32, excluding the real clearance. The expected source
width is **0.0625**, the cutoff **0.1875**, and four triangles should be
selected. At a base size of 0.125, both sizing rules add four levels for
this particular slot. On the snapped path this gives eight nominal rows
before the two intersected rows are removed. The old snapped sizing rule
reserved two absent sheets, then lost two more rows during extraction.

## Development measurements

The OpenFOAM 14 slot experiments used the GUI with a six-cell target.
Counts below target exclude paths that ended elsewhere. The first two rows
predate the geometry filter in the final counter. All rows passed the
regular checks. The two bare targets and the new split case produced the
same five raw mesh files at 1 and 32 threads.

| Configuration | Cells | Reached / launched | Below six | Range on reached paths |
|---|---:|---:|---:|---:|
| Previous snapped | 22,952 | 1,772 / 1,786 | 234 | minimum 2 |
| Previous cut cell | 27,931 | 3,449 / 3,449 | 79 | minimum 1 |
| Snapped, bare | 11,160 | 1,772 / 1,772 | 0 | 6 |
| Cut cell, bare | 19,223 | 2,135 / 2,143 | 0 | 8–17 |
| Snapped split, before end correction | 2,347 | 409 / 410 | 71 | 4–7 |
| Snapped split, after end correction | 15,281 | 1,769 / 1,772 | 0 | 8 |

The cut-cell slot has nine cells on 2,125 successful paths. Eight walks
could not find their next crossing. Three layered snapped walks reach
the side patch. The table describes coverage of measured paths. No
conclusion about clearance on missing paths follows from these counts.

### Thread and version checks

The three final GUI configurations also ran at 32 threads on OpenFOAM 13.
Their cell counts, gap distributions and missed locations matched OpenFOAM
14. A second GUI comparison read the point arrays, face offsets and indices,
owner and neighbour lists, cell volumes and patch definitions from the written
files. Hashes of those values matched across the versions. Header differences
prevented a byte match on the full files.

The native five-run median for source measurements on 65,536 slots went
from 69.80 to 38.19 ms on OpenFOAM 13 and from 68.54 to 37.70 ms on
OpenFOAM 14 going from one to 32 threads. This is roughly a 1.8× speedup
on the source query. Whole-mesh time on the small GUI cases was lower
with a single thread. On OpenFOAM 14 the bare snapped case took 0.99 s
at one and 1.30 s at 32. The cut case took 0.72 and 0.81 s. The split
snapped case took 1.13 and 1.64 s. These individual times exclude the
independent written-mesh checks. Thread startup and synchronization matter
on problems of this size.

The `meshDebug -gapCells` path now builds cell addressing before parallel
ray walks. It skips the full mesh skew, non-orthogonality and decomposition
passes when only gap information is requested. The GUI's separate native
checks still run. The gap report records the first failed walk and its
location. A missed ray is an unresolved measurement and needs inspection
before treating the gap as protected.
