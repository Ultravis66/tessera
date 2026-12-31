# SPDX-License-Identifier: GPL-3.0-or-later
"""Short, disposable solver experiments on a small, already extracted mesh.

Only the JSON history is kept. No solver verdict is fed back into mesh acceptance.
"""
import copy
import hashlib
import json
import math
import os
from pathlib import Path
import re
import subprocess
import sys
import tempfile
import time

import numpy as np

if __package__:
    from . import run, setup
else:
    import run
    import setup

for directory in ('summary', 'post'):
    sys.path.insert(0, str(Path(__file__).resolve().parents[1] / directory))
from layer_report import read_labels, read_patches  # noqa: E402
from mesh_verdict import launch_warning, signature  # noqa: E402
from turbo import internal_field, TurboError  # noqa: E402

MAX_CELLS = 250_000
STEPS = 60
REVISION = 1
REPORT = '.solver/stability.json'
CONTINUITY = re.compile(r'time step continuity errors : sum local = ([^,]+), global = ([^,]+),')


class TestError(Exception):
    pass


def fingerprint(case, model):
    data = [REVISION, setup.openfoam_version(), signature(case), setup.mesh_quality(case), model]
    return hashlib.sha256(json.dumps(data, sort_keys=True, allow_nan=False).encode()).hexdigest()


def stored(case, model):
    """Never show old measurements as the result of the current settings."""
    path = Path(case) / REPORT
    if not path.is_file():
        return None
    try:
        record = json.loads(path.read_text())
        if record['fingerprint'] == fingerprint(case, model):
            return record
    except (ValueError, OSError, KeyError, TypeError):
        pass
    return dict(stale=True)


def piece_cells(case):
    # Some binary meshes omit the owner header's nCells note. Bound reads before
    # looking at any labels. Verify against checkMesh again before running CFD.
    pm = Path(case) / 'constant/polyMesh'
    highest = -1
    for name in ('owner', 'neighbour'):
        path = pm / name
        if not path.is_file() or path.stat().st_size > 16 * 1024**2:
            raise TestError('Use an uncompressed small piece with at most 250,000 cells.')
        try:
            labels = read_labels(path)
            if name == 'owner':
                n_faces = len(labels)
            elif len(labels) == n_faces:
                # Tessera can pad neighbour with -1 for every boundary face.
                # Only trim the suffix explicitly accounted for by the patches.
                patches = read_patches(pm / 'boundary')
                internal = cursor = patches[0]['start']
                for patch in patches:
                    if patch['start'] != cursor:
                        raise ValueError()
                    cursor += patch['n']
                if cursor != n_faces or (labels[internal:] != -1).any():
                    raise ValueError()
                labels = labels[:internal]
            if not labels.size or labels.min() < 0:
                raise ValueError()
            highest = max(highest, int(labels.max()))
        except (OSError, ValueError, AttributeError, IndexError, OverflowError):
            raise TestError('Cannot measure the size of this piece.')
        if highest >= MAX_CELLS:
            raise TestError('Extract a piece with at most 250,000 cells before testing.')
    return highest + 1


def scenarios(case, model):
    ph = model['physics']
    if (ph.get('time') != 'steady' or ph.get('flow') != 'incompressible'
            or ph.get('bodyMotion') or ph.get('inviscid') or run.multi_region(case)
            or ph.get('turbulence') not in ('laminar', 'kOmegaSST')
            or (ph.get('rotation') and (ph.get('rotationMethod') != 'frame'
                                         or ph.get('rotationZone') != 'all'))):
        raise TestError('Use one steady incompressible region, laminar or k–ω SST, with optional whole-domain MRF.')
    if model.get('manualFiles') or model['initial'].get('fromCase'):
        raise TestError('This test needs generated fields and dictionaries and a fresh start.')
    plan = setup.stage_plan(case, model)
    first = setup.stage_model(model, plan[0], 0) if plan else copy.deepcopy(model)
    steps = min(STEPS, int(first['run']['iterations']))
    if steps < 1:
        raise TestError('The first stage needs at least one iteration.')
    first['run'].update(cores=1, steadyStop=False)
    first['numerics']['accuracy'] = 'robust'
    still = copy.deepcopy(first)
    still['physics']['rotation'] = False
    for bc in still['boundaries'].values():
        if bc.get('motion') == 'frame':
            bc.pop('motion')
    laminar = copy.deepcopy(still)
    laminar['physics']['turbulence'] = 'laminar'
    yield 'Potential flow', laminar, True, 0
    pairs = [('Laminar', laminar)]
    if ph['turbulence'] != 'laminar':
        pairs.append(('SST', still))
    if ph.get('rotation'):
        pairs.append(('MRF ' + ('SST' if ph['turbulence'] == 'kOmegaSST' else 'laminar'), first))
    for name, variant in pairs:
        for seed in (False, True):
            trial = copy.deepcopy(variant)
            trial['initial']['potentialFlow'] = seed
            yield name, trial, seed, steps


def control(steps):
    # Function objects keep every iteration even when no time directories are written.
    fields = ''
    for name, op, field in [('speed', 'maxMag', 'U'), ('high', 'max', 'p'), ('low', 'min', 'p')]:
        fields += f"""
    {name}
    {{
        type volFieldValue;
        libs ("libfieldFunctionObjects.so");
        cellZone all;
        operation {op};
        fields ({field});
        log no;
        writeFields false;
        writeControl timeStep;
        writeInterval 1;
    }}
"""
    return """FoamFile { format ascii; class dictionary; object controlDict; }
solver incompressibleFluid;
startFrom startTime;
startTime 0;
stopAt endTime;
endTime %d;
deltaT 1;
writeControl timeStep;
writeInterval %d;
writeFormat binary;
writePrecision 12;
runTimeModifiable no;
functions
{%s}
""" % (max(1, steps), steps + 2, fields)


def history(folder, log, steps):
    errors = CONTINUITY.findall(log)
    tables = []
    for name in ('speed', 'high', 'low'):
        path = next(folder.glob(f'postProcessing/{name}/*/*.dat'), None)
        tables.append({int(t): v for t, v in run._read_dat(path)} if path else {})
    speed, high, low = tables
    rows = []
    for i, (local, signed) in enumerate(errors[:steps], 1):
        if not all(i in table for table in tables):
            break
        values = (speed[i], low[i], high[i], float(local), float(signed))
        if not all(map(math.isfinite, values)):
            break
        rows.append(dict(iteration=i, maxU=values[0], pMin=values[1], pMax=values[2],
                         localContinuity=values[3], globalContinuity=values[4]))
    return rows


def execute(folder, bashrc, *command):
    try:
        result = subprocess.run(
            ['bash', '-c', 'ulimit -c 0; source "$1" >/dev/null 2>&1 || exit 125; shift; exec "$@"',
             'stability', str(bashrc), *command],
            cwd=folder, stdout=subprocess.PIPE, stderr=subprocess.STDOUT, timeout=180,
            env=dict(os.environ, OMP_NUM_THREADS='1', OPENBLAS_NUM_THREADS='1'))
        return result.returncode, result.stdout.decode(errors='replace')
    except subprocess.TimeoutExpired as exc:
        return 124, (exc.stdout or b'').decode(errors='replace') + '\nTest timed out.'


def check_piece(folder, bashrc, cells):
    code, log = execute(folder, bashrc, 'checkMesh', '-constant')
    count = re.search(r'^\s*cells:\s*(\d+)', log, re.M)
    if (code or not count or int(count[1]) != cells or 'Mesh OK.' not in log
            or 'Number of regions: 1 (OK)' not in log):
        raise TestError('The piece needs a single connected region and a clean ordinary checkMesh result. '
                        + log[-500:])
    code, log = execute(folder, bashrc, 'checkMesh', '-constant', '-allTopology', '-allGeometry')
    failed = re.search(r'Failed (\d+) mesh checks?', log)
    tets = re.search(r'Error in face tets:\s*(\d+)', log)
    if code or (not failed and 'Mesh OK.' not in log):
        raise TestError('Extended checkMesh did not finish. ' + log[-500:])
    return dict(extendedFailures=int(failed[1]) if failed else 0, faceTets=int(tets[1]) if tets else 0)


def experiment(folder, bashrc, cells, name, model, seed, steps):
    row = dict(name=name, start='potential' if seed else 'uniform', steps=steps,
               rpm=model['physics']['rotationRpm'] if model['physics']['rotation'] else None,
               history=[], complete=False)
    if seed:
        # Match the GUI runner. Initialising MRF wall BCs before MRF exists can abort.
        code, log = execute(folder, bashrc, 'potentialFoam', '-writep')
        if code:
            return dict(row, error='potentialFoam failed. ' + log[-550:])
    u = internal_field(folder / '0/U', cells)
    initial = float(np.linalg.norm(u, axis=1).max())
    if not math.isfinite(initial):
        return dict(row, error='Non-finite initial velocity.')
    row['initialU'] = initial
    if not steps:
        return dict(row, complete=True, peakU=initial, peakAt=0, finalU=initial)
    code, log = execute(folder, bashrc, 'foamRun')
    rows = history(folder, log, steps)
    row['history'] = rows
    if rows:
        peak = max(rows, key=lambda r: r['maxU'])
        row.update(peakU=peak['maxU'], peakAt=peak['iteration'], finalU=rows[-1]['maxU'])
    row['complete'] = not code and len(rows) == steps
    if not row['complete']:
        row['error'] = 'Incomplete solver history. ' + log[-550:]
    return row


def test_piece(case, model, bashrc):
    case = Path(case).resolve()
    cells = piece_cells(case)
    warning = launch_warning(case)                      # (said with the result: a bad mesh may be tried)
    if run.running(case):
        raise TestError('Wait for the solver to finish.')
    record = dict(fingerprint=fingerprint(case, model), cells=cells, runs=[],
                  mesh=warning, openfoam=setup.openfoam_version(), created=int(time.time()),
                  accuracy='robust', selectedStart='potential' if model['initial'].get('potentialFlow') else 'uniform')
    for name, variant, seed, steps in scenarios(case, model):
        files = setup.generate(case, variant)
        if not record['runs']:
            angle, scheme, n = setup.Ctx(case, variant).non_orth()
            record.update(maxNonOrtho=angle, correction=scheme, correctors=n)
            # The same relaxation settings and ramp apply to both starts.
            record['numerics'] = variant['numerics']
            record['stage'] = setup.stage_plan(case, model)[:1]
        files['system/controlDict'] = control(steps)
        with tempfile.TemporaryDirectory(dir=run.rundir(case), prefix='piece-') as tmp:
            folder = Path(tmp)
            # Link only the five mesh inputs. Any sets, fields, logs or times
            # OpenFOAM writes remain in the temporary case, including on failure.
            pm = folder / 'constant/polyMesh'
            pm.mkdir(parents=True)
            for part in ('points', 'faces', 'owner', 'neighbour', 'boundary'):
                (pm / part).symlink_to(case / 'constant/polyMesh' / part)
            for key, content in files.items():
                path = folder / key
                path.parent.mkdir(parents=True, exist_ok=True)
                path.write_text(content)
            if not record['runs']:
                record.update(check_piece(folder, bashrc, cells))
            try:
                row = experiment(folder, bashrc, cells, name, variant, seed, steps)
            except (ValueError, TurboError, IndexError, OSError) as exc:
                raise TestError('Cannot measure solver history. ' + str(exc))
            row['settings'] = hashlib.sha256(json.dumps(files, sort_keys=True).encode()).hexdigest()
            record['runs'].append(row)
            if not steps and not row['complete']:
                break
    if fingerprint(case, setup.load(case)) != record['fingerprint']:
        raise TestError('Mesh or setup changed during testing. Discarded these measurements.')
    with tempfile.NamedTemporaryFile(mode='w', dir=run.rundir(case), delete=False) as tmp:
        json.dump(record, tmp, allow_nan=False)
    os.replace(tmp.name, case / REPORT)
    return record
