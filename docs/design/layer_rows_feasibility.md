# Layers thicker than one cell row for legacy enhanced and the constraint planner: feasibility

Asked 2026-11-27: can these two layer methods take their layers from more than the first row of
wall cells, with a setting for how many rows (1, 2, 3, ...)? This note says how the methods make
their layers today, what "more rows" needs, whether it works for each of the two, and what it
costs. No code was changed for it.

## How the layers are made today

Both methods use the same step (`boundaryLayers::createNewVertex`): every wall point p gets a
second point inside the mesh at

    newP = p - dist * normal,      dist = 0.5 * (shortest wall edge at p) * layerScale

and the cells that used p now use newP. The layer is the sheet between p and newP; it is split
afterwards into the layers asked for (number, ratio, first-cell cap). So:

- the whole stack is at most **half the shortest edge of the wall faces at the point**; the
  thickness asked for is not used at this step at all;
- on a cut-cell mesh the wall faces have short edges wherever the cut clips a cell's corner, so
  the stack is thinner still (NACA 0012, cells 15.6 mm: 2.7 mm made of 9.5 asked; on the
  snapped mesh the same request gives about 0.4 of the cell);
- `layerScale` (0 to 1) takes the layer down towards edges where it ends, in gaps and at
  junctions. The constraint planner differs from legacy enhanced only in how it plans these
  heights (limits on the step between neighbours, its own treatment of seams and junctions);
  the point is placed by the same code.

Nothing behind the first row of cells moves. That is the whole reason for the limit: newP may
not pass the next mesh point.

## What "more rows" needs

To put newP farther in than the first row allows, the mesh points behind it have to make room:

1. **Target height per wall point**: the stack asked for on the patch, times `layerScale`,
   limited to a share (say half) of the band of `rows` cell rows it may take.
2. **Move the mesh points in that band inwards** before the layer points are made: a point at
   wall distance s inside a band of depth R is moved along the wall normal of its nearest wall
   point by `height * (1 - s/R)`. The rows are squeezed, the first row by the most; with the
   height at half the band no cell loses more than half its thickness. The nearest wall point
   and distance come from the octree, as the gap detection already does.
3. **Make the layer points with the target height** in place of the half-edge rule, and split
   the sheet as today.
4. **Check and give way**: where a squeezed cell would turn bad (a corner, a refinement step
   close to the wall, two walls' bands meeting) the height at that point is cut back to
   today's value. The roll-back that both methods already have for failed heights can carry
   this.

A setting `boundaryLayers/layerCellRows` (1 = today, and every mesh made today stays the same
cell for cell) would then let the stack take up to about half of 2, 3, ... rows.

## Per method

**Legacy enhanced: feasible.** Its height is a local rule, so replacing "half the shortest
edge" by "the target, as far as the band allows" is a contained change in one function, plus
the new point-moving step. The risky places are the ones the method already treats specially:
concave corners between two layered walls (two bands meet: start with today's height there
and a ramp to it), periodic and symmetry planes (points must stay in the plane: move them
within it), and gaps (the gap rule must cap the band as it caps the height).

**Constraint planner: feasible, and the better fit.** It already solves for heights that
change gradually from point to point and respects limits per point. The band's allowance is one
more upper limit in that plan, and the gradual change is exactly what the squeezed rows need
where the allowance drops (towards corners, gaps and refinement steps). Its special seam and
junction treatments work on the layer sheet itself, not on the cells behind it, so they are not
affected by where the sheet's inner side lies.

**Original cfMesh ("legacy"): not touched.** It stays as the reference.

**With cut cells** the gain is largest: the short clipped edges stop limiting the height (the
clipped cells move as a whole), which is what makes those layers a fifth of what was asked
today.

## What it does not do

- It does not make these methods follow a sharp trailing edge on a snapped mesh (the layers
  still fold there: use cut cells), nor fit layers into a gap narrower than the stack (see
  the gap rule).
- It will not be as exact as offset layers, which build the stack to the asked first cell,
  ratio and number everywhere. Here the first cell follows from the height that fits.
- Squeezed rows change the cells next to the layers (ratio of the last layer to the first
  cell row gets better, the rows themselves get flatter).

## Cost and order

- Work: about three to five days including the gates. The layer code of these two methods is
  55 000 lines with many special cases; the change itself is small, finding and guarding every
  place that assumes "the sheet lies inside the first row" is the work.
- Gates: with `layerCellRows 1` every regression hash of the legacy-family cases must stay as
  it is; then the layer matrix (tests/layers_matrix) for rows 2 and 3 on every shape, cut cells
  on and off, with the stack made against asked as the measure.
- Order: legacy enhanced first (smaller change, shows whether the squeezed rows hold up), then
  the planner's allowance.
- Before it: both methods still fail on Rotor 37 with default settings (zero-height layer cells
  in the tip gap, see the task list). Thicker layers do not help there; that has to work first.

## Without changing the mesher

For these two methods the only way to a thicker stack today is larger wall cells, which is
rarely what the surface needs. A set-up helper cannot give more than that; what it can do is say
before meshing what the method will make ("asked 9.5 mm; with these wall cells about 3 mm") and
point to offset layers when the first cell height matters.

## Built (2026-11-28): `boundaryLayers/layerCellRows`

Both methods got it, through one step they share, and not by the route sketched above. Nothing
in the layer generator was changed. The sheet is made as before; the new step
(`layerCellRows`, called right before the split) makes the finished one-cell sheet thicker by
moving points only:

- the hairs' tips move along the wall's normal (the hairs themselves lean, each differently,
  once the mesh has been smoothed: growing along them gave a ragged sheet);
- the hairs of a neighbourhood all grow by the same amount, the one that takes their mean
  height to the height wanted (growing each to the same height pressed the cells behind a
  snapped oblique wall flat: the sheet's inner side is a staircase there);
- the height wanted is the stack asked for, at most half of N rows of the cells behind the
  sheet, times the layer generator's own scale at that wall point (ends of layers, gaps,
  junctions); the growth changes along the wall by a slope of at most 0.3;
- a point behind the sheet takes the share (top of the band - its height)/(top - sheet) of
  the growth, from its three nearest hair ends; points on flat boundary patches move within
  their plane, other boundary points stay and hold the points next to them;
- every cell that a moved point belongs to is checked (volume at least 0.3 of before, no
  face-centre tetrahedron turned); the hairs at a failing cell are halved and the step is
  repeated.

With one row the step only shortens hairs at cells that came turned inside out, where that
mends them. `legacy` and offset layers never reach it.

Measured (layer matrix, asked stack 1.81 wall cells, 3 rows; made/asked before -> after):
airfoil slab cut 0.09 -> 0.37, snapped 0.19 -> 0.40; tip gap cut 0.085 -> 0.22, snapped
0.34 -> 0.60; slot cut 0.21 -> 0.29, snapped 0.39 -> 0.61; rotated cube cut 0.24 -> 0.68,
snapped 0.35 -> 0.73. No row worse than the baseline. Propeller (cut cells, 8 layers): stack
0.77 -> 2.43 mm with 3 rows, the step from the last layer to the first cell outside 8.9 -> 2.7.

## The layer split on poor surfaces (same day)

The propeller and Rotor 37 with five layers did not mesh with these two methods and cut cells,
with or without rows. Five faults, each mended:

1. A cell the split leaves whole that touches itself along an edge (four of its faces meet
   there: a cut cell pinched by the surface) made the whole split be thrown away.
2. A layer cell whose hairs lean across each other is sound as a whole, but the thin cells
   cut from it are turned inside out. The split now looks at its own new points, and the
   mesher makes it again from the mesh as it was with such cells left whole.
3. The same for cells that come out of the split with a negative volume or a face on the
   wrong side (propeller: 273 layer cells of 118 000), and for a split rejected because a
   few cells came out not closed. If leaving more cells whole makes the split fail, the last
   split that was valid is made again and kept; if none was, the split is made as it always
   was. With `preRefBLAutoRepair` (its own two-pass repair) all of this stands aside.
4. The cut-cell final repair did not count an open cell (a small face folded over between
   two cells), so it never merged the pair; it does now. It also stops when the faces
   checkMesh rejects have not become fewer for ten rounds (it ran 103 rounds twice).
5. A wall face above checkMesh's skewness limit may get a pyramid cell of its own down to a
   thousandth of its cell (a hundredth elsewhere).

Results (16 threads): propeller legacy enhanced 1 row, was layers unsplit on 71 % of the
rotor with two open cells, now passes, 8 layers on 99.9 %, 4 min; constraint planner with 3
rows passes, 3 min. Rotor 37 with cut cells and five layers (failed before: the sheet was too
thin to split), legacy enhanced with 2 rows: passes, 1.37 M cells, five layers on 99.4 to
99.8 % of the blades.

Not done: hairs that end on a boundary that is not flat stay as they are (the sheet stays
thin beside a curved wall without layers); a periodic pair is not kept point-matched; no
setting per patch yet; the 2D mesher does not have the step.
