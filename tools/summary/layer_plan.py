#!/usr/bin/env python3
# SPDX-License-Identifier: GPL-3.0-or-later
"""What the boundary-layer settings will give, before the mesher runs.

plan(md, patches, bounds) takes the meshDict (a dict), the wall cell size and type of every
patch and the geometry's bounding box, and returns per layered patch the first layer height,
growth ratio, stack thickness and the jump to the cell above the layers, with warnings where a
setting will not do what it seems to ask for. The numbers follow the layer methods as measured
(tests/settings/check_settings.py):

  legacy, legacyEnhanced, constraintPlanner
      one sheet of cells about LEGACY_STACK x the wall cell thick is split into nLayers with
      thicknessRatio; maxFirstLayerThickness is an upper limit on the first layer only.
  offsetLayers
      first layer = maxFirstLayerThickness exactly, then thicknessRatio; the stack is
      whatever that adds up to. With targetLayerThickness the stack is that thick: the
      ratio follows from the first layer height (or, without one, the first layer from
      thicknessRatio), one ratio for all layered patches (offset_common_ratio).
"""
import math
import re
import shlex
from pathlib import Path

LEGACY_STACK = 0.75        # stack thickness / wall cell size: 0.70 to 0.82 measured
LEGACY = ('legacy', 'legacyEnhanced', 'constraintPlanner')


def _num(v):
    try:
        return float(v)
    except (TypeError, ValueError):
        return None


def geometric(h1, r, n):
    return [h1 * r ** i for i in range(n)]


def first_for_stack(H, r, n):
    return H / n if abs(r - 1) < 1e-9 else H * (r - 1) / (r ** n - 1)


def ratio_to_fill(h1, H, n, lo=1.0):
    """r with h1 (r^n - 1)/(r - 1) = H."""
    target = H / h1
    if n < 2 or target <= n:
        return max(lo, 1.0)
    hi = max(2.0, lo)
    for _ in range(60):
        if (hi ** n - 1) / (hi - 1) >= target:
            break
        hi *= 2
    for _ in range(80):
        mid = 0.5 * (lo + hi)
        s = (mid ** n - 1) / (mid - 1) if mid > 1 + 1e-12 else n
        lo, hi = (mid, hi) if s < target else (lo, mid)
    return 0.5 * (lo + hi)


def layers_to_fill(h1, H, r):
    """Layers needed for h1 at ratio r to reach thickness H."""
    if h1 >= H:
        return 1
    if abs(r - 1) < 1e-9:
        return int(math.ceil(H / h1))
    return int(math.ceil(math.log(1 + H * (r - 1) / h1) / math.log(r)))


def request(md):
    """Global layer settings and the per-patch overrides."""
    bl = md.get('boundaryLayers') if isinstance(md.get('boundaryLayers'), dict) else {}
    glob = {'nLayers': int(_num(bl.get('nLayers')) or 0), 'thicknessRatio': _num(bl.get('thicknessRatio')) or 1.0,
            'maxFirstLayerThickness': _num(bl.get('maxFirstLayerThickness')),
            'targetLayerThickness': _num(bl.get('targetLayerThickness')),
            'method': str(bl.get('boundaryLayerArchitecture', 'legacyEnhanced')),
            'rows': int(_num(bl.get('layerCellRows')) or 1),
            'hasRowBudget': bl.get('layerCellRows') is not None,
            'capped': str(bl.get('cappedFirstLayerGrowth', 'remainder'))}
    per = {str(k).strip('"'): v for k, v in (bl.get('patchBoundaryLayers') or {}).items() if isinstance(v, dict)} \
        if isinstance(bl.get('patchBoundaryLayers'), dict) else {}
    excluded = [str(x) for x in (bl.get('excludedPatches') or [])] if isinstance(bl.get('excludedPatches'), list) else []
    return glob, per, excluded


def mesher_scope(log, patches):
    """Prefer the application that wrote the mesh. An empty physical patch alone is inconclusive."""
    if log.is_file():
        with log.open(errors='replace') as stream:
            for index, line in enumerate(stream):
                if index > 160:
                    break
                match = re.match(r'^\s*Exec\s*:\s*(.+)', line)
                if not match:
                    continue
                try:
                    name = Path(shlex.split(match[1])[0]).name
                except (ValueError, IndexError):
                    name = None
                supported = name in ('cartesianMesh', 'cartesian2DMesh')
                return {'mesher': name if supported else None, 'source': 'native-exec',
                        'executable': name}
    empty = any(p['type'] == 'empty' and p['n'] for p in patches)
    return {'mesher': 'cartesian2DMesh' if empty else 'cartesianMesh',
            'source': 'boundary-type-fallback', 'executable': None}


def patch_matches(pattern, name):
    pattern = str(pattern).strip('"')
    if pattern == name:
        return True
    try:
        return re.fullmatch(pattern, name) is not None
    except re.error:
        return False


def request_for(name, glob, per, excluded, mesher='cartesianMesh'):
    r = dict(glob)
    r['source'] = 'global' if glob['nLayers'] > 0 else None
    sheet = mesher == 'cartesianMesh' and glob['method'] in ('legacyEnhanced', 'constraintPlanner')
    if sheet and any(patch_matches(pattern, name) for pattern in excluded):
        r['nLayers'], r['source'] = 0, 'excluded'
    for key, v in per.items():
        if not patch_matches(key, name):
            continue
        for k in ('nLayers', 'thicknessRatio', 'maxFirstLayerThickness', 'targetLayerThickness'):
            if v.get(k) is not None:
                r[k] = _num(v[k])
                if k == 'nLayers':
                    r['source'] = 'patch'
    if not sheet and any(x == name for x in excluded):
        r['nLayers'], r['source'] = 0, 'excluded'
    r['nLayers'] = int(r['nLayers'] or 0)
    r['thicknessRatio'] = float(r['thicknessRatio'] or 1.0)
    return r


def normal_target(requested, mesher):
    """Physical stack depth for a patch the selected native mesher can split."""
    target = requested.get('targetLayerThickness') or 0.0
    if target <= 0 or mesher != 'cartesianMesh':
        return None
    if requested['nLayers'] >= 2 and requested['method'] in ('legacyEnhanced', 'constraintPlanner'):
        return target
    # Offset layers builds the stack to the asked thickness (one layer included)
    if requested['nLayers'] >= 1 and requested['method'] == 'offsetLayers':
        return target
    return None


def offset_common_ratio(requests, mesher='cartesianMesh'):
    """Offset layers with a total thickness asked: the growth ratio all layered patches share.

    The columns of two patches meet layer by layer, so the ratio is one number. With a first
    cell height the ratio that reaches the thickness from it is found per patch and the largest
    is used (every first cell is then at or below its limit); without one thicknessRatio stays.
    None when no patch asks for a total thickness (cutCellMesher::readLayers does the same).
    """
    ratio = 0.0
    for q in requests:
        target = normal_target(q, mesher)
        if q['method'] != 'offsetLayers' or not target:
            continue
        cap = q.get('maxFirstLayerThickness')
        ratio = max(ratio, ratio_to_fill(cap, target, q['nLayers']) if cap and cap > 0 else max(q['thicknessRatio'], 1.0))
    return ratio or None


def plan_patch(req, size, mesher='cartesianMesh'):
    """Expected layers on one patch whose wall cells are `size` large."""
    n, r, cap, method = req['nLayers'], req['thicknessRatio'], req['maxFirstLayerThickness'], req['method']
    out = {'nLayers': n, 'thicknessRatio': r, 'maxFirstLayerThickness': cap, 'method': method, 'wallCell': size, 'notes': [], 'warnings': []}
    target = normal_target(req, mesher)
    common = req.get('offsetRatio') if method == 'offsetLayers' else None
    if method == 'offsetLayers' and common:
        # a total thickness is asked on this patch or on another layered one
        r = common
        if target:
            first = first_for_stack(target, r, n)
            out.update(targetLayerThickness=target, offsetTarget=True)
            if cap and cap > 0 and first < cap * 0.999:
                out['notes'].append('The first layer (%.3g) is below the height given (%.3g): all layered patches share one growth ratio, set by the patch that needs the largest.' % (first, cap))
        elif cap:
            first = cap
            out['notes'].append('No total thickness is asked on this patch: it keeps its first layer height and takes the growth ratio shared by the layered patches (%.4g).' % r)
        else:
            out['warnings'].append('Offset layers needs a first layer height (maxFirstLayerThickness) or a total thickness on this patch: without one no layers are made here.')
            out['none'] = True
            return out
        hs = geometric(first, r, n)
        out.update(exact=True, capped=bool(cap and cap > 0), ratio=r)
        stack = sum(hs)
        if size > 1.5 * stack:
            out['warnings'].append('The wall cells here (%.3g) are larger than the whole layer stack (%.3g). Offset layers needs wall cells no larger than '
                                   'about the stack: give this patch a cell size of %.3g or less, or ask for a thicker stack.' % (size, stack, stack))
    elif target and method != 'offsetLayers':
        if cap and cap > 0:
            r = ratio_to_fill(cap, target, n)
        first = first_for_stack(target, r, n)
        hs = geometric(first, r, n)
        stack = target
        out.update(targetLayerThickness=target, nominalTarget=True, exact=False,
                   capped=bool(cap and cap > 0), ratio=r)
        out['notes'].append('The target is measured perpendicular to the wall. Cell-row reach, clearance and mesh quality can reduce the achieved height.')
        auto_reach = not req.get('hasRowBudget', False)
        rows = 24 if auto_reach else max(1, req.get('rows', 1))
        out['automaticTargetReach'] = auto_reach
        if auto_reach:
            out['notes'].append('The backing depth follows the physical target and local mesh. Expansion uses up to half of 24 local cell rows on gently turning walls. The ceiling tapers to 12 rows where the wall normal turns strongly over the target depth. Enter a row count to choose the backing depth yourself.')
        if size and size > 0 and 0.5 * rows * size < target:
            out['notes'].append('At the nominal wall cell size the row limit gives an estimated expansion depth of %.3g m. The mesher uses the cells behind each wall point. An existing deeper sheet can already reach the target.' % (0.5 * rows * size))
    elif method == 'offsetLayers':
        if not cap:
            out['warnings'].append('Offset layers needs a first layer height (maxFirstLayerThickness) on this patch: without it no layers are made here.')
            out['none'] = True
            return out
        hs = geometric(cap, r, n)
        out.update(exact=True, capped=False, ratio=r)
        stack = sum(hs)
        if size > 1.5 * stack:
            out['warnings'].append('The wall cells here (%.3g) are larger than the whole layer stack (%.3g). Offset layers needs wall cells no larger than '
                                   'about the stack: give this patch a cell size of %.3g or less, or ask for a thicker stack.' % (size, stack, stack))
    else:
        H = LEGACY_STACK * size
        natural = first_for_stack(H, r, n)
        out['exact'] = False
        if cap and cap < natural * 0.999 and n > 1:
            out['capped'] = True
            if req.get('capped') == 'stretch':
                rr = min(ratio_to_fill(cap, H, n, r), max(2.0, r))
                hs = geometric(cap, rr, n)
                rest = H - sum(hs[:-1])
                if rest > hs[-1] * 1.001:
                    hs[-1] = rest
                out['ratio'] = rr
                out['notes'].append('The first-layer limit applies, so the growth ratio is raised from %.3g to %.3g to fill the layer sheet (cappedFirstLayerGrowth stretch).' % (r, rr))
            else:
                hs = geometric(cap, r, n - 1)
                last = H - sum(hs)
                hs.append(last)
                out['ratio'] = r
                jump = last / hs[-2]
                if jump > 2.0:
                    need = layers_to_fill(cap, H, r)
                    out['warnings'].append(
                        'The first-layer limit (%.3g) is smaller than what %d layers at ratio %.3g give here (%.3g), so the last layer takes the rest of the '
                        'sheet and is %.0f times thicker than the one below it. Ways out: set "capped first layer growth" to stretch (the ratio becomes %.2f), '
                        'use about %d layers, or use Offset layers.' % (cap, n, r, natural, jump, min(ratio_to_fill(cap, H, n, r), max(2.0, r)), need))
        else:
            out['capped'] = False
            hs = geometric(natural, r, n)
            out['ratio'] = r
            if cap:
                out['notes'].append('maxFirstLayerThickness (%.3g) has no effect here: it is an upper limit, and the first layer comes out at about %.3g anyway.' % (cap, natural))
        if method in ('legacyEnhanced', 'constraintPlanner') and mesher == 'cartesianMesh' and req.get('rows', 1) > 1:
            out['notes'].append('This estimate uses one row. The mesher can draw on up to %d rows where clearance and quality permit.' % req['rows'])
        else:
            out['notes'].append('The estimate uses %.0f %% of the wall cell (%.3g m). Local mesh size and geometry affect the written thickness.' % (100 * LEGACY_STACK, size))
        stack = sum(hs)
    out['first'], out['last'], out['stack'] = hs[0], hs[-1], stack
    out['heights'] = hs
    inner = max((hs[i + 1] / hs[i] for i in range(len(hs) - 1)), default=1.0)
    out['maxJumpInside'] = inner
    out['jumpOut'] = size / hs[-1] if hs[-1] > 0 else None
    out['firstAspect'] = size / hs[0] if hs[0] > 0 else None
    if out['jumpOut'] and out['jumpOut'] > 4.0 and method == 'offsetLayers':
        out['warnings'].append('The cell above the layers is about %.0f times thicker than the last layer (%.3g against %.3g): add layers or raise the ratio so the stack ends nearer the cell size.'
                               % (out['jumpOut'], size, hs[-1]))
    if out['firstAspect'] and out['firstAspect'] > 2000:
        out['notes'].append('First-layer cells are about %.0f times wider than they are high.' % out['firstAspect'])
    return out


def periodic_passage_warning(md, patches, res, mesher='cartesianMesh'):
    """Layers that are split from one sheet of cells (Legacy enhanced, Constraint planner) on a passage with
    periodic sides and no patch roles: measured on the Rotor 37 sector with its tip gap, 2026-12-03 (with the
    open-seam and quality-loop fixes of that day)."""
    if mesher != 'cartesianMesh' or res['method'] not in ('legacyEnhanced', 'constraintPlanner') or not res['patches']:
        return None
    bl = md.get('boundaryLayers') if isinstance(md.get('boundaryLayers'), dict) else {}
    roles = bl.get('patchRoles') if isinstance(bl.get('patchRoles'), dict) else {}
    if roles.get('periodic'):
        return None
    sides = sorted(name for name, p in patches.items()
                   if p.get('type') != 'wall' and name not in res['patches'] and re.search('period|cyclic', name, re.I))
    if len(sides) < 2:
        return None
    method = 'Constraint planner' if res['method'] == 'constraintPlanner' else 'Legacy enhanced'
    cut = md.get('cutCell') if isinstance(md.get('cutCell'), dict) else {}
    if str(cut.get('enabled', 'false')).lower() in ('true', 'yes', 'on', '1'):
        effect = ('With cut cells %s layers pass the mesh check on Rotor 37 (the Constraint planner in one quality pass of '
                  '5 minutes, Legacy enhanced in two), but the stack reaches 0.2 to 0.3 mm of the 1 mm asked on blades and '
                  'casing, and a trailing edge thinner than the cells comes out in pieces unless "cut thin parts" and '
                  '"recover sharp edges" are on.' % method)
        tail = ''
    else:
        effect = ('%s layers fail where the layered walls meet such sides unless boundaryLayers/patchRoles and the '
                  'Rotor 37 passage settings are given (Rotor 37: the mesh check fails after 12 minutes).' % method)
        tail = (' With the passage settings (Guide: "A rotor or stator passage with periodic sides") the snapped mesh also needs '
                '5 or more cells asked across a tip gap (gapFill/cellsAcrossGap; 6 is the default): with 3 or 4 it passes the '
                'mesh check on Rotor 37 with most of the blade tip missing.')
    return ('This looks like a passage with periodic sides (%s). %s Offset layers with cut cells and '
            '"exact flat boundaries" meshes it in a few minutes, with the whole stack, and keeps a tip gap.%s' % (', '.join(sides), effect, tail))


def narrow_gap_warning(md, mesher='cartesianMesh'):
    """gapFill with few cells across on a snapped mesh: the gap can close (Rotor 37 sector, 2026-12-03: blade tip
    lost with 3 and 4 cells asked across the 0.36 mm tip gap, kept with 5 and 6; a flat gap between a block and a
    lid kept its faces with 3)."""
    gaps = md.get('gapFill') if isinstance(md.get('gapFill'), dict) else {}
    cut = md.get('cutCell') if isinstance(md.get('cutCell'), dict) else {}
    if mesher != 'cartesianMesh' or str(cut.get('enabled', 'false')).lower() in ('true', 'yes', 'on', '1'):
        return None
    few = sorted('%s (%d)' % (name, int(_num(g.get('cellsAcrossGap')) or 6)) for name, g in gaps.items()
                 if isinstance(g, dict) and (_num(g.get('cellsAcrossGap')) or 6) < 5)
    if not few:
        return None
    return ('gapFill asks for under 5 cells across a gap: %s. A snapped mesh can close a narrow gap with so few (Rotor 37: with 3 '
            'and 4 the mesh passed the mesh check with most of the blade tip missing, with 5 and 6 it kept the tip). The log '
            'says "the gap is closed" when that happens. Ask for 6, or use cut cells, which follow a gap with 3.' % ', '.join(few))


def plan(md, patches, bounds=None, mesher='cartesianMesh'):
    """patches: {name: {'size': wall cell size, 'type': 'wall' | 'patch' | ...}}; bounds: [[lo], [hi]]."""
    glob, per, excluded = request(md)
    res = {'method': glob['method'], 'patches': {}, 'warnings': [], 'notes': []}
    not_walls = []
    requests = {name: request_for(name, glob, per, excluded, mesher) for name in patches}
    common = offset_common_ratio([q for q in requests.values() if q['nLayers'] > 0], mesher)
    for name, p in patches.items():
        req = requests[name]
        if req['nLayers'] <= 0:
            continue
        req['offsetRatio'] = common
        one = plan_patch(req, p['size'], mesher)
        one['source'] = req['source']
        one['type'] = p.get('type')
        res['patches'][name] = one
        if req['source'] == 'global' and p.get('type') not in (None, 'wall'):
            not_walls.append(name)
    if not_walls:
        res['warnings'].append({'patch': None, 'message':
            'nLayers is set for every patch, so layers will also be made on %s, which %s not a wall. Layers there usually spoil the mesh. '
            'Set the layers per patch (the Patches table, or patchBoundaryLayers), or list these under excludedPatches.'
            % (', '.join(not_walls), 'is' if len(not_walls) == 1 else 'are')})
    if glob['method'] == 'offsetLayers' and mesher == 'cartesianMesh':
        # the columns of two layered patches meet layer by layer: one count and one ratio for all
        # (cutCellMesher::readLayers stops the run otherwise)
        def groups(key):
            by = {}
            for name, one in res['patches'].items():
                by.setdefault(one[key], []).append(name)
            return sorted(by.items(), key=lambda kv: (-len(kv[1]), kv[0]))

        def say(by, unit):
            return '; '.join('%s on %s' % (unit % value, ', '.join(names)) for value, names in by)

        counts = groups('nLayers')
        if len(counts) > 1:
            res['warnings'].append({'patch': None, 'message':
                'Offset layers needs the same number of layers on every layered patch, and the mesher stops at once without it. '
                'Asked now: %s. Give them all the same number (a patch pattern such as "blade_.*" also sets patches that are not listed by name).'
                % say(counts, '%d layers')})
        elif not common:
            ratios = groups('thicknessRatio')
            if len(ratios) > 1:
                res['warnings'].append({'patch': None, 'message':
                    'Offset layers needs the same growth ratio on every layered patch, and the mesher stops at once without it. '
                    'Asked now: %s. Give them all the same ratio, or set a total thickness: the mesher then finds one ratio for all.'
                    % say(ratios, 'ratio %.4g')})
    passage = periodic_passage_warning(md, patches, res, mesher)
    if passage:
        res['warnings'].append({'patch': None, 'message': passage})
    gap = narrow_gap_warning(md, mesher)
    if gap:
        res['warnings'].append({'patch': None, 'message': gap})
    for name, one in res['patches'].items():
        for w in one['warnings']:
            res['warnings'].append({'patch': name, 'message': w})
    # a thin domain: the mesher needs about four cells across it
    maxc = _num(md.get('maxCellSize'))
    if bounds and maxc:
        ext = [bounds[1][i] - bounds[0][i] for i in range(3)]
        bnd = _num(md.get('boundaryCellSize'))
        bulk = maxc
        if bnd and bnd < maxc:
            k = 0
            while maxc / 2 ** k > bnd * (1 + 1e-9) and k < 40:
                k += 1
            bulk = maxc / 2 ** k
        i = min(range(3), key=lambda k: ext[k])
        if ext[i] > 0 and ext[i] / bulk < 3.5:
            res['warnings'].append({'patch': None, 'message':
                'The geometry is only %.3g thick along %s, which is %.1f cells of size %.3g. The mesher needs about four cells across the thinnest '
                'direction: use a maxCellSize of %.3g or less.' % (ext[i], 'xyz'[i], ext[i] / bulk, bulk, ext[i] / 4)})
    return res
