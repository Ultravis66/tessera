#!/usr/bin/env python3
# SPDX-License-Identifier: GPL-3.0-or-later
"""One decision for the runner and GUI. A PASS belongs to a particular written mesh."""
import csv
import gzip
import hashlib
import json
import math
from pathlib import Path
import re
import sys


def mesh_files(case):
    folder = Path(case) / 'constant/polyMesh'
    for name in ('points', 'faces', 'owner', 'neighbour', 'boundary'):
        f = folder / name
        yield f if f.is_file() else f.with_suffix('.gz')


def signature(case):
    """The files on disk. Cheap, and enough while nobody has touched them."""
    result = {}
    for f in mesh_files(case):
        st = f.stat()
        result[f.name] = [st.st_size, st.st_mtime_ns, st.st_ino]
    return result


_digests = {}       # (path, size, time, inode) -> digest: a large mesh is read once for each state of its files


def digest(f):
    st = f.stat()
    key = (str(f), st.st_size, st.st_mtime_ns, st.st_ino)
    if key not in _digests:
        h = hashlib.blake2b(digest_size=20)
        with f.open('rb') as stream:
            for block in iter(lambda: stream.read(1 << 22), b''):
                h.update(block)
        if len(_digests) > 2000:
            _digests.clear()
        _digests[key] = h.hexdigest()
    return _digests[key]


def patch_ranges(f):
    """The patches as the mesh has them: name, faces, first face. Their types follow from the roles
    chosen for the simulation, which writes them here, and are no part of the geometry."""
    text = gzip.decompress(f.read_bytes()) if f.suffix == '.gz' else f.read_bytes()
    text = re.sub(r'/\*.*?\*/|//[^\n]*', '', text.decode(errors='replace'), flags=re.S)
    found = []
    for name, body in re.findall(r'([^\s{}();]+)\s*\{([^{}]*)\}', text):
        n, start = (re.search(r'\b%s\s+(\d+)\s*;' % k, body) for k in ('nFaces', 'startFace'))
        # (an empty one of the type internal is added for load balancing, tools/solver/physics/refine.py: no part of the mesh)
        if n and start and not (int(n[1]) == 0 and re.search(r'\btype\s+internal\s*;', body)):
            found.append([name, int(n[1]), int(start[1])])
    return found or digest(f)


def contents(case):
    """What the mesh files hold: the same for a copy, or after a patch was given another type."""
    return {f.name: patch_ranges(f) if f.stem == 'boundary' else [f.stat().st_size, digest(f)]
            for f in mesh_files(case)}


def same_mesh(case, acceptance):
    """Whether the mesh on disk is the one the checks were made on. Only files whose size, time or
    inode differ from the record are read."""
    files = signature(case)
    recorded = acceptance['meshFiles']
    if files == recorded:
        return True
    kept = acceptance.get('meshContents')
    if not kept or set(kept) != set(files):
        return False
    for f in mesh_files(case):
        if files[f.name] == recorded.get(f.name):
            continue
        if f.stem == 'boundary':
            if patch_ranges(f) != kept[f.name]:
                return False
        elif files[f.name][0] != kept[f.name][0] or digest(f) != kept[f.name][1]:
            return False
    return True


def _labels(f):
    """The bytes of a label list, without the header and its notes, and the bytes of one label (0: text).
    Faces on the boundary may be listed with a neighbour of -1 or not at all."""
    text = gzip.decompress(f.read_bytes()) if f.suffix == '.gz' else f.read_bytes()
    body = text.index(b'}')
    start = text.index(b'(', body) + 1
    size = 0
    if re.search(rb'format\s+binary', text[:body]):
        size = int((re.search(rb'label=(\d+)', text[:body]) or [0, 32])[1]) // 8
        end = start + size * int(re.search(rb'(\d+)\s*\($', text[body:start])[1])
        if text[end:end + 1] != b')':
            raise ValueError('not a label list')
        while end > start and text[end - size:end] == b'\xff' * size:
            end -= size
        return text[start:end], size
    end = text.rindex(b')')
    while True:
        while end > start and text[end - 1] in b' \r\n\t':
            end -= 1
        if end - 2 < start or text[end - 2:end] != b'-1':
            return text[start:end].strip(), size
        end -= 2


def _same_labels(a, b):
    # as bytes: a list of 45 million numbers would take gigabytes
    (a, sa), (b, sb) = _labels(a), _labels(b)
    return sa == sb and (a == b or (not sa and max(len(a), len(b)) < 1 << 26 and a.split() == b.split()))


def carry_checks(source, target):
    """A tool wrote the mesh of source again in target, with other patch names or list headers (a solid
    region added behind a wall). The checks hold there too when points, faces, cells and patch ranges
    are the same; they are recorded for the new files then. Returns whether they were."""
    source, target = Path(source), Path(target)
    report = target / 'run_summary.json'
    try:
        if launch_problem(source):
            return False
        summary = json.loads(report.read_text())
        a, b = ({f.stem.split('.')[0]: f for f in mesh_files(c)} for c in (source, target))
        ranges = [patch_ranges(m['boundary']) for m in (a, b)]
        same = (all(isinstance(r, list) for r in ranges) and all(digest(a[k]) == digest(b[k]) for k in ('points', 'faces'))
                and all(_same_labels(a[k], b[k]) for k in ('owner', 'neighbour'))
                and [p[1:] for p in ranges[0]] == [p[1:] for p in ranges[1]])
        if not same:
            return False
        summary['acceptance'].update(meshFiles=signature(target), meshContents=contents(target))
        report.write_text(json.dumps(summary, indent=1))
    except (OSError, ValueError, KeyError, TypeError):
        return False
    return True


def boundary_edges(case, text):
    matches = re.findall(r'^Final boundary edges: (\d+) defects of (\d+)$', text, re.M)
    if len(matches) != 1:
        raise ValueError('Missing boundary edge check')
    defects, total = map(int, matches[0])
    if not total or defects > total:
        raise ValueError('Invalid boundary edge count')
    stats = dict(total=total, defects=defects, open=0, shared=0, misoriented=0)
    last = (-1, -1)
    with (case / 'boundaryEdgeFailures.csv').open() as stream:
        reader = csv.DictReader(stream)
        if reader.fieldnames != 'pointA pointB x y z faces balance firstFace lastFace firstPatch lastPatch'.split():
            raise ValueError('Incomplete boundary edge report')
        for row in reader:
            edge = int(row['pointA']), int(row['pointB'])
            n, balance = int(row['faces']), int(row['balance'])
            xyz = [float(row[k]) for k in ('x', 'y', 'z')]
            if (not 0 <= edge[0] <= edge[1] or edge <= last or n < 1 or abs(balance) > n
                    or (n - balance) % 2 or (n == 2 and balance == 0)
                    or not all(math.isfinite(x) for x in xyz)
                    or not 0 <= int(row['firstFace']) <= int(row['lastFace'])
                    or not row['firstPatch'] or not row['lastPatch']):
                raise ValueError('Invalid boundary edge')
            last = edge
            stats['open' if n == 1 else 'shared' if n > 2 else 'misoriented'] += 1
            if 'first' not in stats:
                stats['first'] = xyz
    if sum(stats[k] for k in ('open', 'shared', 'misoriented')) != defects:
        raise ValueError('Incomplete boundary edge report')
    return stats


def boundary_points(case, text, edges):
    matches = re.findall(r'^Final boundary points: (\d+) pinched of (\d+), (\d+) at defective edges$', text, re.M)
    if len(matches) != 1:
        raise ValueError('Missing boundary point check')
    defects, total, skipped = map(int, matches[0])
    if (not total or defects + skipped > total or bool(skipped) != bool(edges['defects'])
            or skipped > 2 * edges['defects'] or total > 2 * edges['total']):
        raise ValueError('Invalid boundary point count')
    stats = dict(total=total, defects=defects, atBadEdges=skipped)
    last, count = -1, 0
    with (case / 'boundaryPointFailures.csv').open() as stream:
        reader = csv.DictReader(stream)
        if reader.fieldnames != 'point x y z rings'.split():
            raise ValueError('Incomplete boundary point report')
        for row in reader:
            node, rings = int(row['point']), int(row['rings'])
            xyz = [float(row[k]) for k in 'xyz']
            if node <= last or rings < 2 or not all(math.isfinite(v) for v in xyz):
                raise ValueError('Invalid boundary point')
            if not count:
                stats['first'] = xyz
            last = node
            count += 1
    if count != defects:
        raise ValueError('Incomplete boundary point report')
    return stats


def squashed_faces(case, text):
    """Faces narrower than a millionth of their length. None: a check from before they were looked for."""
    matches = re.findall(r'^Final face shapes: (\d+) squashed to a line of (\d+), (\d+) on the boundary$', text, re.M)
    if not matches:
        return None
    count, total, boundary = map(int, matches[0])
    if len(matches) != 1 or not total or not boundary <= count <= total:
        raise ValueError('Invalid count of squashed faces')
    stats = dict(total=total, faces=count, boundary=boundary, patches={})
    last, found = -1, dict(internal=0, boundary=0)
    with (case / 'squashedFaces.csv').open() as stream:
        reader = csv.DictReader(stream)
        if reader.fieldnames != 'face owner neighbour patch x y z area length'.split():
            raise ValueError('Incomplete report of squashed faces')
        for row in reader:
            face, xyz = int(row['face']), [float(row[k]) for k in 'xyz']
            if not last < face < total or not all(map(math.isfinite, xyz)) or not row['patch']:
                raise ValueError('Invalid squashed face')
            last = face
            found['internal' if int(row['neighbour']) >= 0 else 'boundary'] += 1
            stats['patches'][row['patch']] = stats['patches'].get(row['patch'], 0) + 1
            # (one on the boundary is the one to show: the flow solver takes its wall terms along its direction)
            if 'first' not in stats or (stats['firstPatch'] == 'internal' and int(row['neighbour']) < 0):
                stats.update(first=xyz, firstPatch=row['patch'])
    if found != dict(internal=count - boundary, boundary=boundary):
        raise ValueError('Incomplete report of squashed faces')
    return stats


def squashed_warning(stats):
    """What the user is told about such faces. They hold no mesh back."""
    if not stats or not stats['faces']:
        return None
    n, wall = stats['faces'], stats['boundary']
    which = '%s face%s of the mesh %s' % (format(n, ','), '' if n == 1 else 's', 'is' if n == 1 else 'are')
    where = ('inside the flow' if not wall else 'on %s' % ', '.join('%s (%s)' % (p, format(k, ',')) for p, k in stats['patches'].items()
                                                                     if p != 'internal'))
    return dict(stage='Mesh check', text=(
        '%s squashed to a line, with no area: %s, the first at (%s) m. checkMesh does not report this. No flow or force '
        'passes through such a face, but its direction is rounding error. If a run diverges, look there first.'
        % (which, where, ' '.join('%.6g' % x for x in stats['first']))))


def diagnostic(case, cells):
    text = (case / 'log.meshFaceTets').read_text(errors='replace')
    match = re.search(r'^Final face tets: (\d+) faces, (\d+) affected cells of (\d+)$', text, re.M)
    if not match or int(match[3]) != cells:
        raise ValueError('Missing final check or inconsistent cell count')
    n, affected = int(match[1]), int(match[2])
    patches = {}
    count = fan = base = 0
    last = -1
    with (case / 'faceTetFailures.csv').open() as f:
        reader = csv.DictReader(f)
        if not reader.fieldnames or reader.fieldnames[-2:] != ['centreFailure', 'baseFailure']:
            raise ValueError('Incomplete face report')
        for row in reader:
            face = int(row['face'])
            if face <= last or face < 0:
                raise ValueError('Invalid face order')
            last = face
            xyz = [float(row[k]) for k in ('x', 'y', 'z')]
            area = float(row['area'])
            if not all(math.isfinite(x) for x in xyz) or not math.isfinite(area) or area < 0:
                raise ValueError('Invalid face geometry')
            if row['centreFailure'] not in ('0', '1') or row['baseFailure'] not in ('0', '1'):
                raise ValueError('Invalid diagnostic flags')
            count += 1
            fan += int(row['centreFailure'])
            base += int(row['baseFailure'])
            patch = patches.setdefault(row['patch'], dict(faces=0, area=0.0,
                first=xyz))
            patch['faces'] += 1
            patch['area'] += area
    if count != n or affected > min(cells, 2*n) or (n > 0) != (affected > 0):
        raise ValueError('Incomplete face report')
    edges = boundary_edges(case, text)
    out = dict(faceTets=n, affectedCells=affected, centreFailures=fan, baseFailures=base, patches=patches,
               boundaryEdges=edges, boundaryPoints=boundary_points(case, text, edges))
    squashed = squashed_faces(case, text)
    if squashed is not None:
        out['squashedFaces'] = squashed
    return out


def offsets_accounted_for(count, entries):
    """Keep the reported patch, coordinates and magnitude with each warning."""
    if not count:
        return not entries
    if not isinstance(entries, list) or not 1 <= len(entries) <= 8 or len(entries) != count:
        return False
    return all(isinstance(a['patch'], str) and a['patch'] and len(a['at']) == 3
               and all(math.isfinite(x) for x in a['at']) and 0 < a['cells'] <= 0.75
               and math.isfinite(a['metres']) and a['metres'] > 0 for a in entries)


def snapped_problem(s):
    """A first-pass collapse can survive ordinary checks and all volume comparisons."""
    if 'snappedMeasuredFaces' not in s:
        return None  # cut path or an older summary
    if (not s['snappedMeasuredFaces'] or not s.get('snappedPatchCount')
            or any(s.get(k) is None for k in ('snappedWallUnmeasured', 'snappedWallDamagedFaces',
                                                'snappedPatchReviews'))):
        return 'REVIEW(incomplete)'
    if s['snappedPatchReviews']:
        return 'REVIEW(snapped-patches)'
    if s['snappedWallUnmeasured'] or s['snappedWallDamagedFaces'] or s.get('snappedMissingPlaces'):
        return 'REVIEW(snapped-wall)'
    return None


def closed_passages(s):
    """Gaps that flow goes through and that were sealed because no cells fit. Not held back when the
    user wrote narrowGaps/seal: then they are meant to be closed."""
    return (s.get('sealedPassages') or 0) > 0 and s.get('sealAskedFor') != 1


def off_shape(s):
    """The mesher's own measure of the finished mesh against its surface (shapeCheck.H): the record where a wall stands
    about a cell off, or a piece of wall with open flow before it is not in the mesh; else None. (None too for a
    summary from before it was looked for, and where it could not be measured.)"""
    found = s.get('wallShape')
    if not isinstance(found, dict) or found.get('measured') is not True or not found.get('places'):
        return None
    return found


def shape_warning(s):
    """What the user is told about it, and what to do. It holds no mesh back."""
    found = off_shape(s)
    if not found:
        return None
    n = int(found['places'])
    worst = found['list'][0]
    patches = []
    for place in found['list']:
        patches += [p for p in place['patches'] if p not in patches]
    named = ', '.join(patches[:6]) + (' and others' if len(patches) > 6 else '')
    what = ('the wall is not in the mesh within %.1f cells (%.3g m) of its place' if worst['kind'] == 'missing' else
            'a face of the mesh stands %.1f cells (%.3g m) off the geometry') % (worst['cells'], worst['metres'])
    return dict(stage='Shape', text=(
        'The mesh does not follow the geometry in %s place%s. The worst: %s, on %s at (%s) m. A gap there is closed, a thin '
        'part has lost its edge or a part is left out, most often because the cells are too large. Look at the place, use finer '
        'cells on %s and run again: a gap needs 4 to 5 cells across it, a thin part cells no larger than its thickness. '
        'Where the flow through that place does not matter, the mesh can be run as it is.'
        % (format(n, ','), '' if n == 1 else 's', what, ' and '.join(worst['patches'][:2]),
           ' '.join('%.6g' % x for x in worst['at']), named)))


def skew_only_failure(text):
    """Permit a diagnostic on a completed skew failure with intact addressing and geometry."""
    expected = ('Boundary definition OK.', 'Cell to face addressing OK.', 'Point usage OK.',
                'Upper triangular ordering OK.', 'Face vertices OK.', 'Face area magnitudes OK.',
                'Cell volumes OK.', 'Non-orthogonality check OK.', 'Face pyramids OK.')
    if not all(text.count(item) == 1 for item in expected):
        return False
    if ('FOAM FATAL' in text or text.count('***') != 1 or text.count('Failed ') != 1
            or not re.search(r'\nFailed 1 mesh checks\.\s+End\s*\Z', text)):
        return False
    cells = re.findall(r'^\s*cells:\s+(\d+)\s*$', text, re.M)
    match = re.search(r'^\s*\*\*\*Max skewness = ([0-9.]+(?:[eE][+-]?\d+)?), '
                      r'[1-9]\d* highly skew faces detected', text, re.M)
    if len(cells) != 1 or not int(cells[0]) or not match:
        return False
    try:
        skew = float(match[1])
    except ValueError:
        return False
    return math.isfinite(skew) and skew >= 4


def decide(case, regular, cells, skew, native, extended, two_d=False):
    """The basic check and boundary policy are hard gates even if later data is absent."""
    # Keep diagnostics on a damaged wall, even though the wall itself
    # already rules out PASS. Missing diagnostics may never mask a FAIL.
    def rejected(reason, **details):
        if cells > 0 and native:
            try:
                details.update(diagnostic(case, cells))
            except (OSError, ValueError, KeyError, IndexError, TypeError, csv.Error):
                pass
        return reason, details

    if not regular.startswith('PASS'):
        return rejected(regular) if regular.startswith('FAIL(1)') else (regular, {})
    try:
        s = json.loads((case / 'run_summary.json').read_text())
    except FileNotFoundError:
        if not two_d:
            raise
        s = {}                      # (the 2D mesher writes none)
    if not isinstance(s, dict):
        return 'REVIEW(incomplete)', {}
    if s.get('wallMissingPatch'):
        return rejected('FAIL(wall-missing)')
    if s.get('wallHoles'):
        return rejected('FAIL(wall-holes)')
    if s.get('wallPredictedInvalid'):
        return rejected('FAIL(invalid-cells)')
    if s.get('wallDamagedFaces', 0) > 0:
        return rejected('FAIL(wall-damage)')
    limit = min(float(s.get('maxAcceptableSkewness', 4)), 4.0)
    if not math.isfinite(skew) or not math.isfinite(limit) or skew >= limit:
        return rejected('FAIL(skewness)', skewLimit=limit if math.isfinite(limit) else None)
    if s.get('wallUnmeasuredPoints'):
        return 'REVIEW(wall-distance)', {}
    if cells < 1 or not native:
        return 'REVIEW(incomplete)', {}
    if not two_d and (s.get('status') != 'meshWritten' or s.get('wallDamagedFaces') != 0):
        return 'REVIEW(incomplete)', {}
    missing_layers = False
    if 'maxAcceptableSkewness' in s and not two_d:
        kept = [p for p in s['passes'] if p.get('kept')]
        if len(kept) != 1 or not kept[0]['quality']['complete']:
            return 'REVIEW(incomplete)', {}
        missing_layers = kept[0]['quality'].get('layers') is False
    entries = []
    if s.get('wallOffsetWarnings'):
        from repair_progress import repair_progress
        entries = repair_progress(case).get('allowances', [])
        if not offsets_accounted_for(s['wallOffsetWarnings'], entries):
            return 'REVIEW(wall-distance)', {}
    stats = diagnostic(case, cells)
    if entries:
        stats['wallOffsets'] = entries
    stats['meshFiles'] = signature(case)
    stats['meshContents'] = contents(case)
    # Faces that fail the tetrahedron decomposition are counted and shown, and do not hold the mesh back:
    # OpenFOAM uses that decomposition for particle tracking, sampling and cellPoint interpolation, and no
    # operator of the flow solvers does.
    if stats['boundaryEdges']['defects']:
        return 'REVIEW(boundary-edges)', stats
    if stats['boundaryPoints']['defects']:
        return 'REVIEW(boundary-points)', stats
    problem = snapped_problem(s)
    if problem:
        return problem, stats
    if regular != 'PASS' or missing_layers:
        return 'REVIEW(layers)', stats
    if extended:
        log = (case / 'log.checkMesh.all').read_text(errors='replace')
        if not log.rstrip().endswith('\nEnd') or 'FOAM FATAL' in log:
            return 'REVIEW(incomplete)', stats
        if not stats['faceTets'] and re.search(r'Error in face tets:\s*[1-9]', log):
            return 'REVIEW(inconsistent)', stats
    if closed_passages(s):
        return 'REVIEW(sealed-gaps)', stats
    if off_shape(s):
        return 'REVIEW(shape)', stats
    return 'PASS', stats


JOINED = '.joinedParts.json'            # in a case joined from parts: what tools/parts/parts.py had to say about its mesh


def sizes(case):
    """The sizes of the mesh files but the list of patches (the flow setup writes their types into it)."""
    return {f.name: f.stat().st_size for f in mesh_files(case) if not f.name.startswith('boundary')}


def joined(case):
    """The sentences on the mesh of a case joined from parts (none: every part passed its checks and they meet closely), or
    None when the case was not joined that way, its mesh check failed or its mesh is another one since."""
    try:
        d = json.loads((Path(case) / JOINED).read_text())
        status = (Path(case) / 'STATUS').read_text().split()
        return list(d['warnings']) if status[0] == 'PASS' and d['mesh'] == sizes(case) else None
    except (OSError, ValueError, KeyError, TypeError, IndexError):
        return None


def launch_problem(case):
    """Why this mesh does not count as one that passed its checks; None when it does. Imported cases lack a Tessera
    run and keep their separate workflow. It holds no run back: launch_warning says it to the user, who decides."""
    case = Path(case)
    status = case / 'STATUS'
    report = case / 'run_summary.json'
    if not any((status.exists(), report.exists(), (case / '.checking').exists(),
                (case / 'log.cartesianMesh').exists(), (case / 'run.pid').exists())):
        return None
    said = joined(case)
    if said is not None:
        return 'This mesh was joined from parts: %s.' % '; '.join(said) if said else None
    try:
        s = json.loads(report.read_text())
        token = status.read_text().split()[0]
        if token != 'PASS':
            return 'Mesh verdict is %s. Open Quality to review it.' % token
        if not (s['status'] == s['acceptance']['verdict'] == token
                and not any(s.get(key) for key in ('wallDamagedFaces', 'wallPredictedInvalid',
                                                   'wallMissingPatch', 'wallHoles', 'wallUnmeasuredPoints'))
                and not snapped_problem(s)
                and not closed_passages(s)
                and not off_shape(s)
                and offsets_accounted_for(s.get('wallOffsetWarnings'), s['acceptance'].get('wallOffsets'))
                and s['acceptance']['faceTets'] >= 0 and s['checkMesh']['regular']['ok']
                and s['acceptance']['boundaryEdges']['defects'] == 0
                and s['acceptance']['boundaryPoints']['defects'] == 0
                and s['acceptance']['boundaryPoints']['atBadEdges'] == 0
                and same_mesh(case, s['acceptance'])
                and not (case / '.checking').exists()):
            raise ValueError()
    except (OSError, ValueError, KeyError, TypeError, IndexError):
        return 'Mesh checks are missing, pending or out of date.'
    return None


def in_words(status, s):
    """What a verdict other than PASS means for a flow run, in plain words. status: the STATUS line, s: the run summary."""
    token = (status.split() or [''])[0]
    n = lambda key, word: '%s %s%s' % (format(int(s.get(key) or 0), ','), word, '' if s.get(key) == 1 else 's')   # noqa: E731
    mm = lambda x: '%.2g mm' % (float(x) * 1000)                                                                   # noqa: E731
    if token.startswith('FAIL('):
        kind = token[5:-1]
        if kind == 'skewness':
            m = re.search(r'maxSkew=(\S+)', status)
            return 'Its most skewed cell is at %s, over the limit of %s. The flow there is less reliable and the solver may diverge.' % (
                ('%.2f' % float(m.group(1))) if m and re.fullmatch(r'[\d.eE+-]+', m.group(1)) else 'an unknown value', s.get('maxAcceptableSkewness', 4))
        if kind == 'wall-damage':
            return '%s of the wall %s off the input surface. The flow at those places is not reliable and the solver may diverge.' % (
                n('wallDamagedFaces', 'face'), 'is' if s.get('wallDamagedFaces') == 1 else 'are')
        if kind == 'wall-holes':
            return 'The wall has holes: the flow can pass through it.'
        if kind == 'wall-missing':
            return 'The wall %s of the input surface is not in the mesh.' % s.get('wallMissingPatch', '')
        if kind == 'invalid-cells':
            return '%s will be invalid for the solver. It may stop or diverge.' % n('wallPredictedInvalid', 'cell').capitalize()
        return "OpenFOAM's mesh check failed%s. The solver may stop at once or diverge." % (
            ' %s of its tests' % kind if kind.isdigit() else '')
    words = {
        'REVIEW(snapped-patches)': 'A wall patch has less than half or more than twice the area it has in the input surface.',
        'REVIEW(sealed-gaps)': 'The mesher closed %s that flow would go through.' % n('sealedPassages', 'gap'),
        'REVIEW(shape)': 'The mesh does not follow the geometry everywhere: a gap is closed, a thin part has lost its edge or a part is left out.',
        'REVIEW(layers)': 'Boundary layers are missing or incomplete. The friction on those walls is less reliable.',
        'REVIEW(boundary-edges)': 'Faces of the boundary do not meet in pairs along every edge.',
        'REVIEW(boundary-points)': 'Parts of the boundary touch in single points.',
        'REVIEW(wall-distance)': 'Some wall points could not be measured against the input surface, so the wall may be off it there.',
        'REVIEW(incomplete)': 'The checks of this mesh are incomplete.',
        'REVIEW(inconsistent)': 'The two mesh checks do not agree with each other.'}
    if token == 'REVIEW(snapped-wall)' and s.get('snappedWallDamagedFaces') and s.get('snappedMeasuredFaces'):
        far = s.get('snappedWallWorstDistance')
        return '%s of %s wall faces stand more than half a cell off the true surface%s. The flow at those places is less reliable.' % (
            format(int(s['snappedWallDamagedFaces']), ','), format(int(s['snappedMeasuredFaces']), ','),
            ', the worst by %s on %s' % (mm(far), s.get('snappedWallWorstPatch')) if far else '')
    if token == 'REVIEW(snapped-wall)':
        return 'Parts of the snapped wall are missing or could not be measured against the input surface.'
    if token == 'REVIEW(shape)' and off_shape(s):
        return shape_warning(s)['text']
    if token in words:
        return words[token]
    if token and token != 'PASS' and not token.startswith('REVIEW'):
        return 'The last run of the mesher did not finish (%s). The mesh in the case may be incomplete or from an earlier run.' % status[:160]
    return 'The checks of this mesh are missing, not finished, or belong to an older mesh.'


def launch_warning(case):
    """What the user should know before a flow run on this mesh: {'verdict', 'text'}, or None for a mesh that passed its
    checks or was imported. A warning, never a refusal: a bad mesh may be tried."""
    if not launch_problem(case):
        return None
    case = Path(case)
    if joined(case):
        text = '; '.join(joined(case))
        return {'verdict': 'REVIEW(parts)', 'text': text[0].upper() + text[1:] + '.'}
    try:
        status = (case / 'STATUS').read_text().strip()
    except OSError:
        status = ''
    try:
        s = json.loads((case / 'run_summary.json').read_text())
    except (OSError, ValueError):
        s = {}
    token = (status.split() or [''])[0]
    try:
        text = in_words(status, s if isinstance(s, dict) else {})
    except (ValueError, TypeError):
        text = 'The checks of this mesh are incomplete.'
    return {'verdict': 'not checked' if token in ('', 'PASS') else token, 'text': text}


def mesh_status(case):
    """Keep the case, log and Simulation shortcut consistent with solver launch."""
    try:
        status = (case / 'STATUS').read_text().strip()
    except FileNotFoundError:
        status = None
    if status and status.split()[0] != 'PASS':
        return status
    # An imported mesh has no managed run. A lost STATUS file from a
    # managed run must not turn an old mesh into an unverified import.
    if status or (case / 'constant/polyMesh/owner').is_file():
        if launch_problem(case):
            return 'REVIEW(stale)'
    return status


if __name__ == '__main__':
    if sys.argv[1:] == ['--skew-only']:
        sys.exit(0 if skew_only_failure(Path('log.checkMesh').read_text(errors='replace')) else 1)
    _, regular, cells, skew, native, extended, mesher = sys.argv
    try:
        verdict, stats = decide(Path('.'), regular, int(cells), float(skew), native == '0',
                                extended == '1', mesher == 'cartesian2DMesh')
    except (OSError, ValueError, KeyError, TypeError, AttributeError, csv.Error) as exc:
        print('Incomplete mesh acceptance:', exc, file=sys.stderr)
        verdict, stats = (regular if regular.startswith('FAIL') else 'REVIEW(incomplete)'), {}
    stats['verdict'] = verdict
    Path('.meshAcceptance.json').write_text(json.dumps(stats, allow_nan=False))
    print(verdict)
