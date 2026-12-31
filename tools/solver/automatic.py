# SPDX-License-Identifier: GPL-3.0-or-later
"""Values the solver set-up works out by itself where the person leaves them on automatic: the relaxation of the
acceleration of a body the flow moves, the longest time step surface tension allows, and what counts as steady.

Advice only: a mesh that cannot be read gives None (or the usual value), never an error."""
import math
import re
import sys
from pathlib import Path

import numpy as np

_CACHE = {}
FLAT = ('empty', 'wedge')               # the two sides of a mesh one cell thick


def _said(what, error):
    """A failure that only costs an automatic value: one line in the log of the program, so that it is not lost."""
    print('automatic values: %s: %s: %s' % (what, type(error).__name__, error), file=sys.stderr, flush=True)


def _cached(case, what, make):
    """make() once per state of the mesh files (a form is drawn at every change of a field)."""
    pm = Path(case) / 'constant' / 'polyMesh'
    try:
        stamp = tuple((f.stat().st_mtime_ns, f.stat().st_size) for f in (pm / 'points', pm / 'faces', pm / 'boundary'))
    except OSError:
        return None
    key = (str(pm.resolve()), what)
    if key in _CACHE and _CACHE[key][0] == stamp:
        return _CACHE[key][1]
    here = str(Path(__file__).resolve().parents[1] / 'summary')
    if here not in sys.path:
        sys.path.insert(0, here)
    try:
        value = make(pm)
    except Exception as e:                           # noqa: BLE001  (advice only)
        _said('%s of %s' % (what, case), e)
        value = None
    if len(_CACHE) > 16:
        _CACHE.clear()
    _CACHE[key] = (stamp, value)
    return value


# ------------------------------------------------- a body moved by the flow --
RELAX_USUAL = 0.9


def body_box(case, patches):
    """What the added mass is judged by, from the walls of the body in the mesh: {'size': its lengths along x, y, z,
    'shadow': the areas it shows along x, y, z, 'through': the direction in which it goes right through a mesh one cell
    thick or a slab (its ends are not walls there), or None}."""
    def make(pm):
        from layer_report import read_patches
        from surface_fidelity import read_list, read_faces_flat
        P = np.asarray(read_list(pm / 'points', 'points'), float)
        off, lab = read_faces_flat(pm / 'faces')
        shadow, lo, hi = np.zeros(3), np.full(3, np.inf), np.full(3, -np.inf)
        for q in read_patches(pm / 'boundary'):
            if q['name'] not in patches or not q['n']:
                continue
            o = off[q['start']:q['start'] + q['n'] + 1]
            l, at = lab[o[0]:o[-1]], o[:-1] - o[0]
            n = np.diff(o)
            face = np.repeat(np.arange(len(n)), n)
            middle = np.add.reduceat(P[l], at) / n[:, None]
            after = np.arange(len(l)) + 1
            after[o[1:] - o[0] - 1] = at             # the next corner round the same face
            r = P[l] - middle[face]
            area = 0.5 * np.add.reduceat(np.cross(r, r[after]), at)
            shadow += 0.5 * np.abs(area).sum(0)      # (each direction is seen from both sides)
            lo, hi = np.minimum(lo, P[l].min(0)), np.maximum(hi, P[l].max(0))
        size = hi - lo
        if not np.all(np.isfinite(size)) or not np.all(size > 0):
            return None
        k = int(np.argmin(shadow / np.prod(size) * size))        # shadow over the side of its box
        ends = shadow[k] / (np.prod(size) / size[k])
        return {'size': [float(x) for x in size], 'shadow': [float(x) for x in shadow], 'through': k if ends < 0.02 else None}
    return _cached(case, ('body', tuple(sorted(patches))), make)


def added_mass(box, rho, k, gap=None):
    """About the mass of fluid (kg) that has to move along with a body that moves in direction k: that of a cylinder of
    fluid as wide as the body, less what flows round the ends of a short one. Exact for a long circular cylinder and a
    long plate, up to twice too much for a sphere: then the corrections are merely a little smaller than they could be. In a
    narrow vessel the fluid has to flow back past the body and more of it moves: (R^2 + r^2) / (R^2 - r^2) for a cylinder of
    radius r in a round vessel of radius R = r + gap (gap: to the nearest other boundary); three times at most, as a wall on
    one side alone does not do more than about double it."""
    others = [i for i in range(3) if i != k]
    if box['through'] == k:
        return 0.0
    if box['through'] is not None:
        width, ends = next(box['size'][i] for i in others if i != box['through']), 1.0
    else:
        width, length = sorted(box['size'][i] for i in others)
        ends = length / (length + width)
    closed = 1.0
    if gap:
        r, R = 0.5 * width, 0.5 * width + gap
        closed = min(3.0, (R * R + r * r) / (R * R - r * r))
    return rho * math.pi / 4.0 * box['shadow'][k] * width * ends * closed


# the share of the added mass that a correction inside a time step feels: the step moves the body by 1/4 of a change of its
# acceleration x dt^2 (Newmark), so the speed of its walls changes by half of what the acceleration alone would give, or less
FELT = 0.5


def body_relaxation(ctx):
    """{'value': the accelerationRelaxation to be written, 'auto': what automatic gives, 'ratio': added mass over the
    mass of the body in the free direction where it is largest (None: not known)} for a body moved by the flow.

    A light body in a dense fluid: the fluid's force holds -(added mass) x (acceleration), so with a factor f a correction
    leaves 1 - f (1 + FELT x added mass / mass) of the error before it; f = 1 / (1 + ...) takes it out at once, and above
    twice that the corrections grow. 0.9 (the usual value) is the most that is taken. Measured on a cylinder on a spring in
    a filled vessel (added mass / mass 0.83; 2026-12-29): with 0.9 each correction left -0.37 of the error, with 0.67 -0.01."""
    ph, ratio = ctx.ph, None
    if ctx.body and float(ph.get('bodyMass', 0) or 0) > 0:
        box = body_box(ctx.case, list(ph.get('bodyPatches', [])))
        axes = np.array(ph.get('bodyAxesMatrix') if ph.get('bodyAxesMatrix') is not None else np.eye(3), float)
        free = [i for i, n in enumerate(('bodyFreeX', 'bodyFreeY', 'bodyFreeZ')) if ph.get(n, True)]
        if box and free:
            # (free along an axis of its own: every direction of the model it can move in counts)
            along = {k for i in free for k in range(3) if abs(axes[k, i]) > 0.1}
            from setup import body_gap
            try:
                gap = (body_gap(ctx.case, list(ph['bodyPatches'])) or {}).get('gap')
            except Exception as e:                   # noqa: BLE001  (advice only)
                _said('the gap round the body in %s' % ctx.case, e)
                gap = None
            ratio = max(added_mass(box, ctx.rho, k, gap) for k in along) / float(ph['bodyMass'])
    auto = RELAX_USUAL if ratio is None else min(RELAX_USUAL, float('%.2g' % (1.0 / (1.0 + FELT * ratio))))
    given = float(ph.get('bodyRelax', 0) or 0)
    return {'value': given if given > 0 else auto, 'auto': auto, 'ratio': ratio}


# --------------------------------------------- two fluids: the surface tension --
STEP_SHARE = 0.5                        # of the longest step surface tension allows


WHOLE_SHARE = 0.05                      # a size of the mesher's grid counts when this share of all cells has it


def cell_sizes(case):
    """(small, whole): two sizes (m) of the cells: the edge of a cube with their volume, in a mesh one cell thick of a square
    with the area of their flat side. small: of the small cells. The smallest 2 % are left out (slivers of cut cells); the free
    surface moves, and it is where the mesh is fine. whole: of the finest cells of the mesher's grid that no wall has cut (the
    largest cell size of the meshDict, halved so many times), or None. None where the mesh cannot be read."""
    def make(pm):
        from layer_report import Mesh
        m = Mesh(str(pm.parent.parent))
        flat = np.zeros(m.nCells)
        for q in m.patches:
            if q['type'] in FLAT:
                f = slice(q['start'], q['start'] + q['n'])
                flat += np.bincount(m.own[f], m.fMag[f], m.nCells)
        size = np.sort(np.sqrt(0.5 * flat) if np.all(flat > 0) else np.cbrt(np.abs(m.cVol)))
        small = float(size[int(0.02 * (len(size) - 1))])
        whole = None
        try:
            import foamdict
            h = float(foamdict.load(pm.parent.parent / 'system' / 'meshDict')['maxCellSize'])
            grid = [h / 2 ** k for k in range(20)] if h > 0 else []
            whole = min((q for q in grid if np.count_nonzero(np.abs(size - q) < 0.002 * q) >= WHOLE_SHARE * len(size)), default=None)
        except (OSError, KeyError, ValueError, TypeError):
            pass                                    # (a mesh from elsewhere has no such grid)
        return (small, whole) if small else None
    return _cached(case, 'cell sizes', make)


def small_cell(case):
    """The size (m) of the small cells of the mesh, or None (cell_sizes)."""
    sizes = cell_sizes(case)
    return sizes[0] if sizes else None


def tensions(ctx):
    """[(surface tension, density of the one fluid + density of the other)] of each pair of fluids that has a tension; for
    every flow with a free surface (two fluids, compressible, three and more)."""
    from physics import vof_surface as surface
    return surface.tensions(ctx) if surface.free_surface(ctx) else []


def capillary_step(ctx):
    """The longest time step (s) surface tension allows on this mesh, or None (no tension, no mesh): it is taken
    explicitly, so the shortest wave the cells can carry must not cross a cell in one step (Brackbill, Kothe and Zemach
    1992): sqrt((rho1 + rho2) h^3 / (4 pi sigma)). Of several fluids the pair that allows least counts."""
    pairs = tensions(ctx)
    h = small_cell(ctx.case) if pairs else None
    if h:
        from physics import ask
        h = min(h, ask(ctx, 'smallest_cell') or h)  # (cells refined on the way, at the surface of all places)
    return min(math.sqrt(rho * h ** 3 / (4 * math.pi * sigma)) for sigma, rho in pairs) if h else None


def longest_step(ctx):
    """The time step that is not to be passed with a free surface (controlDict maxDeltaT), or None."""
    run = ctx.m['run']
    how = run.get('surfaceStep', 'tension')
    if not run.get('adjustTimeStep', True) or how == 'free' or not tensions(ctx) and how == 'tension':
        return None
    if how == 'given':
        return float(run.get('maxDeltaT', 0) or 0) or None
    t = capillary_step(ctx)
    return float('%.2g' % (STEP_SHARE * t)) if t else None


# ----------------------------------------------------------- when a run is steady --
STEADY_USUAL = (300, 0.05)              # iterations, percent


def cells_across(case):
    """About how many cells the domain is across: the square root of their number in a mesh one cell thick, else the cube
    root. None where there is no mesh."""
    from setup import counted_cells, read_patches
    n = counted_cells(case)
    if not n:
        return None
    return n ** (0.5 if any(q['type'] in FLAT for q in read_patches(case)) else 1.0 / 3.0)


def steady_test(case, model):
    """(iterations, percent) of the steady stop: what the person gave, or automatic (0).

    A run that steps each cell in its own time (local time stepping) carries a change on by about one Courant number of a
    cell per iteration, so a shock on its way across the mesh takes (cells across) / (Courant number) iterations or more. On
    a Mach 5 wedge (144 cells across, Courant number 0.2) the average pressure on the ramp changed by less than 0.05 % over
    300 iterations, and the run ended as converged, with the shock at 19.4 degrees on its way to 24.3 (2026-12-29). Over 1.5
    crossings the same test ends after the shock has come to rest, on two meshes, cut and snapped, with two fluxes. A much
    smaller percentage does not do it: the limiters keep the pressure moving by about 0.01 %, and the run never ends."""
    run, n, ph = model['run'], model['numerics'], model['physics']
    window, band = int(float(run.get('steadyWindow', 0) or 0)), float(run.get('steadyBand', 0) or 0)
    supersonic = ph.get('flow') == 'supersonic'
    if window <= 0:
        window = STEADY_USUAL[0]
        if supersonic or ph.get('time') == 'pseudo':
            co = float(n.get('pseudoCo', 0.5) or 0.5)
            if supersonic and n.get('densityStepping') == 'implicit':
                co = float(n.get('cflStart', 5.0) or 5.0)
            across = cells_across(case)
            if across and co > 0:
                window = min(5000, max(window, int(math.ceil(1.5 * across / co / 100.0)) * 100))
    if band <= 0:
        band = 0.03 if supersonic else STEADY_USUAL[1]
    return max(window, 20), band
