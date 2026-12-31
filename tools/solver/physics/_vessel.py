# SPDX-License-Identifier: GPL-3.0-or-later
"""What the kinds of flow with a start level share: how high the vessel is, and a cut that stands upright in it."""
import sys
from pathlib import Path

import setup as S

_SEEN = {}


def measures(ctx):
    """The lowest and the highest point of the mesh against gravity and its box, or None. Kept until the mesh changes."""
    f = ctx.case / 'constant' / 'polyMesh' / 'points'
    try:
        up = tuple(S.vof_up(ctx))
        key = (str(f), f.stat().st_mtime_ns, up)
        if key not in _SEEN:
            import numpy as np
            here = str(Path(S.__file__).resolve().parents[1] / 'summary')
            if here not in sys.path:
                sys.path.insert(0, here)
            from surface_fidelity import read_list
            x = np.asarray(read_list(f, 'points'), float).reshape(-1, 3)
            h = x @ np.array(up)
            _SEEN.clear()
            _SEEN[key] = (float(h.min()), float(h.max()), x.min(0).tolist(), x.max(0).tolist())
        return _SEEN[key]
    except Exception:                       # noqa: BLE001  (only for a warning and a first guess)
        return None


def heights(ctx):
    """The lowest and the highest point of the mesh against gravity, or None."""
    m = measures(ctx)
    return m and m[:2]


def full(ctx, level):
    """Is the vessel filled to its top (but for a fiftieth of its height)?"""
    h = heights(ctx)
    return bool(h) and level >= h[1] - 0.02 * (h[1] - h[0])


def upright_cut(ctx):
    """Where a new snapshot is cut: upright through the middle of the vessel (across its thin way when it is flat)."""
    m = measures(ctx)
    if not m:
        return {}
    up = S.vof_up(ctx)
    level = [i for i in range(3) if abs(up[i]) < 0.5]
    across = min(level, key=lambda i: round(m[3][i] - m[2][i], 9))
    return {'cutOrigin': [float('%.4g' % (0.5 * (a + b))) for a, b in zip(m[2], m[3])], 'cutNormal': [float(i == across) for i in range(3)]}


def level_warning(ctx, level, path, add):
    """A level outside the vessel: nothing, or everything, starts below it."""
    h = heights(ctx)
    if h and level <= h[0]:
        add('warning', path, 'the level (%g m) is at or below the bottom of the vessel (%.4g m): nothing is below the level initially' % (level, h[0]))
    elif h and level >= h[1]:
        add('warning', path, 'the level (%g m) is at or above the top of the vessel (%.4g m): the whole vessel is below the level initially' % (level, h[1]))
