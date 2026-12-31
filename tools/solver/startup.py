# SPDX-License-Identifier: GPL-3.0-or-later
"""Read-only, on-demand check of the flow a fresh GUI start would impose.

The stationary flux diagnostic follows tests/solver/vp1304_piece/probe.py.
It measures uniform U before any SIMPLE correction. It is advisory only.
See docs/VP1304_STARTUP.md for the two supporting experiments and limitations.
"""
import math
import mmap
from pathlib import Path
import re
import sys

import numpy as np

if __package__:
    from . import run, setup
else:
    import run
    import setup

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / 'summary'))
from layer_report import polygon_geometry, read_labels, read_patches  # noqa: E402
from surface_fidelity import read_list, read_faces_flat, _counts_before  # noqa: E402


# A suggestion to compare starts, never a stability or mesh acceptance limit.
PROVISIONAL_RATIO = 0.25
_BLOCK = 2 * 1024**2
_MAX_TEXT = 16 * 1024**2
_MAX_BOUNDARY = 4_000_000
_MAX_CELL = 32_000_000


class Unsupported(ValueError):
    pass


def _header(path):
    with path.open('rb') as f:
        head = f.read(16384)
    match = re.search(rb'FoamFile\s*\{([^}]*)\}', head)
    if not match:
        raise ValueError('Missing mesh header')
    header = match[1]
    body = re.search(rb'(\d+)\s*\(', head[match.end():])
    if not body:
        raise ValueError('Missing mesh list')
    binary = bool(re.search(rb'\bformat\s+binary\s*;', header))
    if not binary and path.stat().st_size > _MAX_TEXT:
        raise Unsupported('Large text meshes require the binary mesh reader.')
    if binary and b'MSB' in header:
        raise Unsupported('The mesh uses a different byte order.')
    return header, binary, int(body[1]), match.end()+body.end()


def _mapped(path, dtype, n, offset, width=1):
    if n < 0 or offset + n*width*np.dtype(dtype).itemsize >= path.stat().st_size:
        raise ValueError('Truncated mesh list')
    shape = (n,) if width == 1 else (n, width)
    return np.memmap(path, dtype=dtype, mode='r', shape=shape, offset=offset) if n else np.empty(shape, dtype)


def _data(path):
    header, binary, n, offset = _header(path)
    if path.name == 'points':
        if binary:
            return _mapped(path, '<f4' if b'scalar=32' in header else '<f8', n, offset, 3)
        data = read_list(path, 'points')
    elif binary:
        return _mapped(path, '<i8' if b'label=64' in header else '<i4', n, offset)
    else:
        data = read_labels(path)
    if len(data) != n:
        raise ValueError('Wrong mesh list size')
    return data


def _release(*arrays):
    # The mapping is read-only. Release resident pages as we advance, including
    # sparse point lookups on meshes too large to keep in the GUI's working set.
    for a in arrays:
        if isinstance(a, np.memmap) and hasattr(mmap, 'MADV_DONTNEED'):
            a._mmap.madvise(mmap.MADV_DONTNEED)


def _face_blocks(path, nfaces, internal):
    """Yield start face, label counts, first label offsets, label view, stride.

    The mesher writes binary faceList records with a text vertex count and raw
    labels. subsetMesh often writes faceCompactList instead. Keep only a block
    of framing data and gather the vertex labels of the requested faces later.
    """
    header, binary, n, offset = _header(path)
    compact = b'faceCompactList' in header
    if n != nfaces + int(compact):
        raise ValueError('Wrong face count')
    dtype = np.dtype('<i8' if b'label=64' in header else '<i4')
    width = dtype.itemsize
    if not binary or compact:
        if binary:
            off = _mapped(path, dtype, n, offset)
            pos = offset + width*n
            with path.open('rb') as f:
                f.seek(pos)
                other = re.search(rb'(\d+)\s*\(', f.read(128))
            if not other:
                raise ValueError('Missing compact labels')
            labels = _mapped(path, dtype, int(other[1]), pos+other.end())
        else:
            off, labels = read_faces_flat(path)
        if len(off) != nfaces+1 or off[0] or off[-1] != len(labels):
            raise ValueError('Wrong compact face offsets')
        for i in range(0, internal, 100000):
            part = off[i:min(i+100000, internal)+1].astype(np.int64)
            if part[0] < 0 or part[-1] > len(labels):
                raise ValueError('Bad face offset')
            yield i, np.diff(part), part[:-1], labels, 1
            _release(off, labels)
        return

    i = 0
    with path.open('rb') as f:
        while i < internal:
            f.seek(offset)
            raw = f.read(_BLOCK)
            b = np.frombuffer(raw, np.uint8)
            # Match the same framing as surface_fidelity.read_faces_flat.
            # Never interpret '(' or ')' bytes in point indices as separators.
            opens = np.flatnonzero(b == 40)
            opens = opens[opens >= 3]
            opens = opens[(b[opens-1] == 10) & (b[opens-2] >= 48) & (b[opens-2] <= 57)
                          & ((b[opens-3] == 10) | ((b[opens-3] >= 48) & (b[opens-3] <= 57)))]
            k, ok, digits = _counts_before(b, opens-1)
            ends = opens + 1 + k*width
            # Carry any record crossing a block boundary into the next read.
            count = len(ends) - int(bool(len(ends)) and ends[-1] >= len(b))
            if count <= 0:
                raise Unsupported('Cannot stream these binary face records.')
            opens, ends, k = opens[:count], ends[:count], k[:count]
            gaps = opens[1:] - digits[1:count] - ends[:-1]
            if (opens[0] > 8 or not ok[:count].all() or (ends >= len(b)).any()
                    or not (b[ends] == 41).all() or (gaps < 2).any() or (gaps > 6).any()):
                raise Unsupported('Unrecognized binary face framing.')
            # Labels may start at any byte alignment in a faceList.
            labels = np.ndarray((len(raw)-width+1,), dtype=dtype, buffer=raw, strides=(1,))
            take = min(internal-i, count)
            yield i, k[:take], opens[:take]+1, labels, width
            offset += int(ends[-1])+1
            i += take


def _selected(pm, wall_names, own, nei):
    patches = read_patches(pm / 'boundary')
    if not patches:
        raise ValueError('Missing boundary')
    internal = cursor = patches[0]['start']
    if internal < 0 or len(nei) not in (internal, len(own)):
        raise ValueError('Wrong neighbour count')
    if len(own)-internal > _MAX_BOUNDARY:
        raise Unsupported('Too many boundary faces for the interactive check.')
    # cfMesh may pad neighbour with -1 for every boundary face.
    if len(nei) > internal and (nei[internal:] != -1).any():
        raise ValueError('Invalid boundary neighbours')
    mask = np.zeros(len(own)-internal, bool)
    for patch in patches:
        if cursor != patch['start'] or patch['n'] < 0:
            raise ValueError('Unexpected patch addressing')
        cursor += patch['n']
        if patch['name'] in wall_names:
            mask[patch['start']-internal:cursor-internal] = True
    if cursor != len(own):
        raise ValueError('Missing boundary faces')
    wall = own[internal:]
    if len(wall) and (wall.min() < 0 or wall.max() >= len(own)):
        raise ValueError('Bad boundary owner')
    cells = np.setdiff1d(wall[mask], wall[~mask])
    if len(cells) and cells[-1] >= _MAX_CELL:
        raise Unsupported('Cell addressing exceeds the interactive memory budget.')
    return internal, cells


def measure(case, walls, velocity):
    """Sum signed and absolute internal fluxes on cells touching only selected walls."""
    pm = Path(case) / 'constant/polyMesh'
    own, nei = _data(pm / 'owner'), _data(pm / 'neighbour')
    internal, cells = _selected(pm, set(walls), own, nei)
    if not len(cells):
        return 0, None
    points = _data(pm / 'points')
    # Compact accumulators, one int32 lookup per cell up to the last wall
    # owner. Higher labels clip to the sentinel, never to a selected cell.
    slot = np.full(int(cells[-1])+2, -1, np.int32)
    slot[cells] = np.arange(len(cells), dtype=np.int32)
    net, throughput = np.zeros((2, len(cells)))
    for i, size, start, labels, stride in _face_blocks(pm / 'faces', len(own), internal):
        j = i+len(size)
        if (size < 3).any() or (size > 65536).any():
            raise ValueError('Unsupported face size')
        a, b = own[i:j], nei[i:j]
        if min(a.min(), b.min()) < 0 or max(a.max(), b.max()) >= len(own):
            raise ValueError('Bad internal cell label')
        a, b = np.take(slot, a, mode='clip'), np.take(slot, b, mode='clip')
        keep = np.flatnonzero((a >= 0) | (b >= 0))
        # Limit polygon_geometry's fan arrays even for very large polygons.
        counts = np.cumsum(size[keep])
        first = 0
        while first < len(keep):
            limit = 131072 + (counts[first-1] if first else 0)
            stop = np.searchsorted(counts, limit, side='right')
            subset = keep[first:stop]
            lens = size[subset]
            off = np.r_[0, np.cumsum(lens)]
            pos = np.repeat(start[subset]-stride*off[:-1], lens) + stride*np.arange(off[-1])
            idx = labels[pos]
            if idx.min() < 0 or idx.max() >= len(points):
                raise ValueError('Bad point label')
            _, area = polygon_geometry(points, off, idx, 0, len(lens))
            phi = np.einsum('ij,j->i', area, velocity)
            for addr, flux in ((a[subset], phi), (b[subset], -phi)):
                valid = addr >= 0
                np.add.at(net, addr[valid], flux[valid])
                np.add.at(throughput, addr[valid], abs(flux[valid]))
            first = stop
        _release(own, nei, points)
    mismatch, total = float(abs(net).sum()), float(throughput.sum())
    if not math.isfinite(mismatch) or not math.isfinite(total):
        raise ValueError('Non-finite flux')
    return len(cells), dict(netAbs_m3s=mismatch, throughput_m3s=total,
                            ratio=mismatch/total if total > 0 else None)


def preflight(case, model, fresh=False):
    """Return JSON-ready evidence for the proposed run, without writing the case.

    fresh=True describes the GUI's explicit fresh start. It never clears results.
    Consult the effective setup because GUI Run rewrites the time-zero fields.
    """
    case = Path(case)
    result = dict(recommendPotential=False, wallCells=0, uniform=None, stationaryApproximation=False,
                  velocity=None, provisionalRatio=PROVISIONAL_RATIO, wallPatches=[])

    def report(reason, message, status='skipped', recommend=False):
        if result['stationaryApproximation']:
            message += ' For MRF this is a stationary approximation that omits rotation.'
        if recommend:
            message += ' Consider "Start from a potential-flow solution" for a fresh run and monitor the speed history.'
        return dict(result, status=status, reason=reason, message=message, recommendPotential=recommend)

    try:
        ph, ini = model['physics'], model['initial']
        if ph['flow'] != 'incompressible' or ph['time'] != 'steady':
            return report('physics', 'This comparison applies to steady, single-fluid incompressible flow.')
        if ph.get('bodyMotion') or (ph.get('rotation') and ph.get('rotationMethod', 'frame') != 'frame'):
            return report('motion', 'A moving mesh needs its own starting-field assessment.')
        if run.multi_region(case):
            return report('multiRegion', 'This comparison needs one fluid region.')
        if not fresh and any(float(t) != 0 for t in run.time_dirs(case)):
            return report('restart', 'Continuing the saved solution bypasses the uniform start.')
        if ini.get('fromCase'):
            return report('fromCase', 'The starting field comes from another case.')
        if ini.get('potentialFlow'):
            return report('potentialFlow', 'The potential-flow start is already selected.')
        if set(model.get('manualFiles', ())) & {
                '0/U', '0/phi', '0/p', 'system/controlDict', 'constant/MRFProperties', 'constant/dynamicMeshDict'}:
            return report('manual', 'Manually managed files can override the starting flow.')
        if any((case / '0' / name).exists() for name in ('phi', 'phi.gz')):
            return report('existingPhi', 'An existing time-zero face flux can override uniform velocity. Check 0/phi first.')
        if not (case / 'constant/polyMesh/boundary').is_file():
            return report('mesh', 'A mesh is needed for the startup check.', 'unavailable')
        plan = setup.stage_plan(case, model)
        if plan:
            model = setup.stage_model(model, plan[0], 0)
        ctx = setup.Ctx(case, model)
        velocity = [float(x) for x in model['initial']['U']]
        if len(velocity) != 3 or not all(map(math.isfinite, velocity)):
            raise ValueError('Invalid starting velocity')
        result['velocity'] = velocity
        if not any(velocity):
            return report('atRest', 'The proposed field starts at rest. There is no uniform flux to compare.')
        roles, walls = set(), []
        imposed_flow = False
        for patch in ctx.patches:
            if not patch['faces']:
                continue
            role = ctx.role(patch)
            roles.add(role)
            if role in ('velocityInlet', 'massFlowInlet', 'farField'):
                b = setup.bvalues(ctx, patch)
                if role == 'massFlowInlet':
                    imposed_flow |= float(b['massFlow']) > 0
                elif role == 'velocityInlet' and b['specify'] == 'normal':
                    imposed_flow |= float(b['speed']) > 0
                else:
                    imposed_flow |= setup.mag(b['velocity']) > 0
            if role == 'wall':
                # Use the solver writer, including a frame wall's fallback when
                # rotation is off. Never classify a slip wall from patch type.
                bc = setup.field_bc(ctx, 'U', patch, {'U': velocity})
                if bc['type'] in ('noSlip', 'MRFnoSlip'):
                    walls.append(patch['name'])
        if 'unassigned' in roles:
            return report('unassigned', 'Assign all boundary conditions before checking the starting flow.')
        if not walls:
            return report('walls', 'No stationary or rotating-frame no-slip walls are assigned.')
        if not imposed_flow or not roles.intersection({'farField', 'pressureOutlet'}):
            return report('boundaries', 'The check needs an imposed inlet and pressure outlet, or a far field.')
        result.update(stationaryApproximation=ctx.rotating, wallPatches=walls)
    except (OSError, ValueError, KeyError, TypeError, ArithmeticError, setup.SetupError):
        return report('setup', 'Check the solver setup and patch assignments before estimating startup flux.', 'unavailable')

    try:
        with np.errstate(over='raise', invalid='raise'):
            cells, values = measure(case, walls, velocity)
    except Unsupported:
        return report('format', 'The mesh layout exceeds the interactive reader limits.', 'unavailable', ctx.rotating)
    except (OSError, ValueError, ArithmeticError, IndexError, TypeError, MemoryError, AttributeError):
        return report('mesh', 'Could not read the complete mesh. Check the mesh files and retry.', 'unavailable')
    result.update(wallCells=cells, uniform=values)
    if not cells:
        return report('wallCells', 'No wall cells remain after excluding cells on other boundaries.',
                      'unavailable', ctx.rotating)
    if values['ratio'] is None:
        return report('throughput', 'There is no internal through-flux to normalize at these walls.',
                      'unavailable', ctx.rotating)
    ratio = values['ratio']
    message = (f'Uniform-start flux imbalance is {ratio:.2%} over {cells:,} wall cells. '
               f'The {PROVISIONAL_RATIO:.0%} comparison level is provisional, based on two VP1304 cuts. '
               'It cannot predict convergence.')
    if ratio >= PROVISIONAL_RATIO:
        return report('imbalance', message, 'advisory', True)
    if ctx.rotating:
        return report('mrf', message + ' On both VP1304 cuts the potential-flow start reduced speed spikes.',
                      'advisory', True)
    return report('uniform', message, 'measured')
