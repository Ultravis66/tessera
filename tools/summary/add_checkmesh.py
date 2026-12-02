#!/usr/bin/env python3
# SPDX-License-Identifier: GPL-3.0-or-later
"""Add checkMesh results, the mesher's warnings and the watchdog STATUS to <case>/run_summary.json.

Reads log.checkMesh (regular checks) and, if present, log.checkMesh.all
(checkMesh -allGeometry -allTopology). Safe to run more than once (for
example again after the extended check finishes).

    tools/summary/add_checkmesh.py <case>
"""
import json
import re
import sys
from pathlib import Path

from layer_refinement_status import classify_refinement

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
    log = case / 'log.cartesianMesh'
    text = ''
    if log.exists():
        text = log.read_text(errors='replace')
        summary['warnings'] = warnings(text)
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
    acceptance = case / 'boundary_acceptance.json'
    if acceptance.exists():
        summary['boundaryAcceptance'] = json.loads(acceptance.read_text())
    else:
        summary.pop('boundaryAcceptance', None)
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
