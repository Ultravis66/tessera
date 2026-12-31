#!/usr/bin/env python3
# SPDX-License-Identifier: GPL-3.0-or-later
"""Add checkMesh results, the mesher's warnings and the watchdog STATUS to <case>/run_summary.json.

Reads log.checkMesh (regular checks) and, if present, log.checkMesh.all
(checkMesh -allGeometry -allTopology). Safe to run more than once (for
example again after the extended check finishes).

    tools/summary/add_checkmesh.py <case>
"""
import csv
import json
import re
import sys
from pathlib import Path

from layer_refinement_status import classify_refinement
from repair_progress import analyse as repair_rounds
from mesh_repair import failure_profile
from mesh_verdict import shape_warning, squashed_warning

# extended-check failure lines -> summary keys
EXTENDED = [
    ('faceTets', r'Error in face tets: (\d+)'),
    ('smallDeterminant', r'small determinant .*?number of cells: (\d+)'),
    ('concave', r'Concave cells .*?number of cells: (\d+)'),
    ('lowWeight', r'small interpolation weight .*?number of faces: (\d+)'),
    ('lowVolRatio', r'small volume ratio .*?number of faces: (\d+)'),
    ('warpedFaces', r'warped faces .*?number of faces: (\d+)'),
]


# the mesher's own warnings: one line each, "<stage>: WARNING: <what and what to do>"
WARNING = re.compile(r'^\s*([A-Z][A-Za-z -]{2,40}): WARNING: (.+)$', re.M)


def warnings(text, most=12):
    """The mesher's warning lines, each once, in the order of the log: [{'stage', 'text'}]."""
    out, seen = [], set()
    for stage, what in WARNING.findall(text):
        key = (stage, re.sub(r'[-+]?\d[\d.eE+-]*', '#', what))        # the same warning with other numbers counts once
        if key in seen:
            continue
        seen.add(key)
        out.append({'stage': stage, 'text': what.strip()})
    return out[:most]


def wall_detail(text):
    """Last wall measurement associated with the retained quality pass.

    This is a mesher diagnostic. Its tolerances are tighter than the hard
    wall gate, and it precedes any subsequent cleanup of the written mesh.
    """
    latest = candidate = saved = None
    for line in re.finditer(r'^(?:Wall check: |Quality pass |Quality loop: ).*$', text, re.M):
        value = line[0]
        m = re.match(r'Wall check: of (\d+) boundary faces (\d+) have a point farther', value)
        if m:
            latest = dict(measured=int(m[1]), offset=int(m[2]), across=0)
            continue
        m = re.match(r'Wall check: (\d+) more faces lie on the surface', value)
        if m and latest is not None:
            latest['across'] = int(m[1])
        m = re.match(r'Quality pass (\d+): ', value)
        if m:
            candidate = dict(latest, passIndex=int(m[1])) if latest is not None else None
            latest = None
        m = re.match(r'Quality loop: pass (\d+) is the best so far; written', value)
        if m:
            saved = candidate if candidate and int(m[1]) == candidate['passIndex'] else None
        m = re.match(r'Quality loop: kept pass (\d+) with ', value)
        if (m and saved and int(m[1]) == saved['passIndex']
                and 0 < saved['measured'] and saved['offset'] + saved['across'] <= saved['measured']):
            return saved
    return None


def stack_rejections(text, summary):
    """First failed test on the full stack, for candidates with no accepted variant."""
    passes = [p for p in summary.get('passes', []) if p.get('kept')]
    if len(passes) != 1 or passes[0].get('pass') != summary.get('keptPass'):
        return None
    stats = passes[0].get('quality', {}).get('reconstruction', {})
    if not stats.get('stackTrials'):
        return None
    expected = (stats.get('stacks'), stats['stackTrials'])
    keys = ('shell', 'volume', 'validity', 'decomposition', 'weight', 'angle', 'skew', 'thickness', 'surface')
    pair = reasons = None
    for line in re.finditer(r'^(?:Layer stack |Quality pass \d+: ).*$', text, re.M):
        value = line[0]
        match = re.match(r'Layer stack repair: (\d+) of (\d+) candidates rebuilt,', value)
        if match:
            pair = tuple(map(int, match.groups()))
            reasons = None
        elif value.startswith('Layer stack rejections: '):
            entries = re.findall(r'(\w+) (\d+)', value)
            if tuple(name for name, _ in entries) == keys:
                reasons = {name: int(count) for name, count in entries}
        else:
            match = re.match(r'Quality pass (\d+): ', value)
            if match and int(match[1]) == summary['keptPass']:
                if pair == expected and reasons and sum(reasons.values()) == pair[1] - pair[0]:
                    return reasons
                return None
            pair = reasons = None
    return None


def number(pattern, text, cast=float):
    m = re.search(pattern, text)
    return cast(m.group(1)) if m else None


def parse(text):
    failed = number(r'Failed (\d+) mesh checks', text, int)
    exit_code = number(r'(?m)^checkMesh exited with code (\d+)$', text, int)
    complete = text.rstrip().endswith('\nEnd') and 'FOAM FATAL' not in text
    out = {
        'ok': complete and bool(re.search(r'^Mesh OK\.$', text, re.M)) and failed is None,
        'failedChecks': failed or 0,
        'cells': number(r'\n\s*cells:\s+(\d+)', text, int),
        'maxSkew': number(r'Max skewness = ([0-9.eE+-]+)', text),
        'maxNonOrtho': number(r'non-orthogonality Max: ([0-9.eE+-]+)', text),
        'severeNonOrtho': number(r'severely non-orthogonal \(> 70 degrees\) faces: (\d+)',
                                 text, int) or 0,
    }
    if exit_code is not None:
        out['exitCode'] = exit_code
    for key, pat in EXTENDED:
        v = number(pat, text, int)
        if v is not None:
            out[key] = v
    # checkMesh's face-tet error line counts failed tests (up to three per
    # face); the set it writes holds the distinct faces
    distinct = number(r'Writing (\d+) faces with low quality or negative volume decomposition tets', text, int)
    if distinct is not None and 'faceTets' in out:
        out['faceTetTests'] = out['faceTets']
        out['faceTets'] = distinct
    return out


def main():
    case = Path(sys.argv[1])
    summary_path = case / 'run_summary.json'
    summary = json.loads(summary_path.read_text()) if summary_path.exists() else {}
    cm = summary.get('checkMesh', {})
    for name, log in (('regular', 'log.checkMesh'), ('extended', 'log.checkMesh.all')):
        p = case / log
        if p.exists():
            cm[name] = parse(p.read_text(errors='replace'))
    if cm:
        summary['checkMesh'] = cm
    summary.pop('repairProgress', None)
    summary.pop('wallDetail', None)
    summary.pop('stackRejections', None)
    log = case / 'log.cartesianMesh'
    text = ''
    if log.exists():
        text = log.read_text(errors='replace')
        summary['warnings'] = warnings(text)
        progress = repair_rounds(text.splitlines())
        if progress:
            summary['repairProgress'] = progress
        if summary.get('wallOffsetWarnings'):
            summary['warnings'].append(dict(stage='Wall fidelity', text=(
                'Accepted %d isolated offsets on flat walls. Inspect the reported locations.'
                % summary['wallOffsetWarnings'])))
        reasons = stack_rejections(text, summary)
        if reasons:
            summary['stackRejections'] = reasons
        detail = wall_detail(text)
        if detail is not None:
            summary['wallDetail'] = detail
            if detail['offset'] or detail['across']:
                summary['warnings'].append(dict(
                    stage='Wall fidelity',
                    text=('The retained pass checked {measured:,} boundary faces. '
                          '{offset:,} had a point more than 5% of the face size off the surface. '
                          '{across:,} others reached across patch junctions. '
                          'These are finer checks than the wall damage limit. '
                          'Inspect the affected patches in Quality.').format(**detail)))
        summary['boundaryLayerRefinement'] = classify_refinement(text)
        if re.search(r'^Exec\s*:\s*\S*cartesian2DMesh\b', text, re.M) and 'the layers are continued onto' not in text:
            # what the 2D mesher did not see to itself (tools/summary/twod_checks.py): a mesher from before it
            # continued layers onto a patch in the same plane, or one told not to
            try:
                sys.path.insert(0, str(Path(__file__).resolve().parent))
                from twod_checks import layer_end_warnings
                summary['warnings'] = (layer_end_warnings(case) + summary['warnings'])[:12]
            except Exception as e:  # noqa: BLE001
                print('2D checks not made: %s' % e, file=sys.stderr)
    try:
        shape = shape_warning(summary)
    except (KeyError, IndexError, TypeError, ValueError) as exc:
        shape = None
        print('Shape check not read (%s)' % exc, file=sys.stderr)
    if shape and shape not in summary.setdefault('warnings', []):
        summary['warnings'].insert(0, shape)
    acceptance = case / 'boundary_acceptance.json'
    if acceptance.exists():
        summary['boundaryAcceptance'] = json.loads(acceptance.read_text())
    else:
        summary.pop('boundaryAcceptance', None)
    final = case / '.meshAcceptance.json'
    summary.pop('failureGroups', None)
    if final.exists():
        summary['acceptance'] = json.loads(final.read_text())
        squashed = squashed_warning(summary['acceptance'].get('squashedFaces'))
        if squashed and squashed not in summary.setdefault('warnings', []):
            summary['warnings'].append(squashed)
        failed = summary['acceptance'].get('faceTets')
        if isinstance(failed, int) and 0 < failed <= 100000:
            try:
                summary['failureGroups'] = failure_profile(case, failed)
            except (OSError, ValueError, KeyError, IndexError, TypeError, csv.Error) as exc:
                print(f'Unable to group failed faces in {case} ({exc})', file=sys.stderr)
    status = case / 'STATUS'
    if status.exists():
        line = status.read_text().strip()
        summary['watchdog'] = line
        summary['status'] = line.split()[0] if line else summary.get('status')
        if (line.startswith(('FAIL(', 'TIMEOUT', 'STALLED')) and
                not line.startswith('FAIL(boundary-acceptance)')):
            cap = re.search(r'^Cut repair: replacement wall distance limit ([\d.eE+-]+) m', text, re.M)
            unresolved = re.findall(r'^Cut cells: after repair: .*?; (\d+) would fail checkMesh;', text, re.M)
            worst = max(map(int, unresolved), default=0)
            if cap and worst:
                summary['warnings'].insert(0, {
                    'stage': 'Cut-cell wall repair',
                    'text': f'With the {cap.group(1)} m replacement limit, a cut pass left {worst} '
                            'predicted mesh-check failures before layering. Compare a looser limit '
                            'or refine locally before repeating the repair.'
                })
    tmp = summary_path.with_suffix('.json.tmp')
    tmp.write_text(json.dumps(summary, indent=1) + '\n')
    tmp.replace(summary_path)


if __name__ == '__main__':
    main()
