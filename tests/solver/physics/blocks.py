# SPDX-License-Identifier: GPL-3.0-or-later
"""Small meshes and runs for the tests of tools/solver/physics: one structured block, bent into any shape by a function, with
the six patches xmin, xmax, ymin, ymax, zmin, zmax."""
import os
import re
import shutil
import subprocess
import sys
import time
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parents[2] / 'tools' / 'solver'))
sys.path.insert(0, str(HERE))
import extras as X  # noqa: E402
import run as R  # noqa: E402
import setup as S  # noqa: E402
from same_files import HEAD  # noqa: E402


def block(case, n, shape, types=None):
    """n = (nx, ny, nz) cells; shape(s, t, u) -> (x, y, z) for s, t, u from 0 to 1 (right-handed)."""
    case, types = Path(case), types or {}
    nx, ny, nz = n
    pm = case / 'constant' / 'polyMesh'
    pm.mkdir(parents=True, exist_ok=True)
    (case / 'system').mkdir(exist_ok=True)
    P = lambda i, j, k: i + (nx + 1) * (j + (ny + 1) * k)      # noqa: E731
    C = lambda i, j, k: i + nx * (j + ny * k)                  # noqa: E731
    points = ['(%.12g %.12g %.12g)' % tuple(shape(i / nx, j / ny, k / nz)) for k in range(nz + 1) for j in range(ny + 1) for i in range(nx + 1)]
    quad = {0: lambda i, j, k: [P(i, j, k), P(i, j + 1, k), P(i, j + 1, k + 1), P(i, j, k + 1)],
            1: lambda i, j, k: [P(i, j, k), P(i, j, k + 1), P(i + 1, j, k + 1), P(i + 1, j, k)],
            2: lambda i, j, k: [P(i, j, k), P(i + 1, j, k), P(i + 1, j + 1, k), P(i, j + 1, k)]}
    inner, groups = [], {a + b: [] for a in 'xyz' for b in ('min', 'max')}
    step = ((1, 0, 0), (0, 1, 0), (0, 0, 1))
    for k in range(nz):
        for j in range(ny):
            for i in range(nx):
                at = (i, j, k)
                for d in range(3):
                    far = [a + b for a, b in zip(at, step[d])]
                    if at[d] == 0:
                        groups['xyz'[d] + 'min'].append((quad[d](i, j, k)[::-1], C(i, j, k)))
                    if at[d] < n[d] - 1:
                        inner.append((quad[d](*far), C(i, j, k), C(*far)))
                    else:
                        groups['xyz'[d] + 'max'].append((quad[d](*far), C(i, j, k)))
    faces = [f for f, _, _ in inner] + [f for g in groups.values() for f, _ in g]
    owner = [o for _, o, _ in inner] + [o for g in groups.values() for _, o in g]
    for name, cls, rows in (('points', 'vectorField', points), ('faces', 'faceList', ['4(%s)' % ' '.join(map(str, f)) for f in faces]),
                            ('owner', 'labelList', owner), ('neighbour', 'labelList', [q for _, _, q in inner])):
        head = HEAD % (cls, name)
        if name == 'owner':                            # (the page reads the number of cells here)
            head = re.sub(r'object ', 'note "nCells:%d"; object ' % (nx * ny * nz), head, count=1)
        (pm / name).write_text(head + '\n%d\n(\n%s\n)\n' % (len(rows), '\n'.join(map(str, rows))))
    text, at = [], len(inner)
    for name, g in groups.items():
        text.append('    %s\n    {\n        type            %s;\n        nFaces          %d;\n        startFace       %d;\n    }\n' % (name, types.get(name, 'wall'), len(g), at))
        at += len(g)
    (pm / 'boundary').write_text(HEAD % ('polyBoundaryMesh', 'boundary') + '\n%d\n(\n%s)\n' % (len(text), ''.join(text)))


def box(*size):
    return lambda s, t, u: (s * size[0], t * size[1], u * size[2])


def model(case, *settings, **run):
    m = S.defaults(case)
    m['run'].update(cores=1, steadyStop=False, writeFormat='ascii')
    m['monitors'].update(forcePatches=[], yPlus=False)
    for p, v in settings:
        if p == '+':                                  # add a row: ('+', (module, list, kind))
            m = S.px.row_edit(case, m, v[0], v[1], 'add', kind=v[2])
        elif p == '=':                                # a whole list at once: ('=', (module, list, rows))
            m.setdefault('px', {}).setdefault(v[0], {})[v[1]] = v[2]
        else:
            m = S.set_value(case, m, p, v)
    m['run'].update(run)
    return m


def solver_of(pid):
    """The solver below bash and timeout."""
    while True:
        below = Path('/proc/%s/task/%s/children' % (pid, pid)).read_text().split()
        if not below:
            return pid
        pid = below[0]


def solve(case, m, version, seconds=300):
    """Write the case and run it as the page would (the commands before the first step too). -> (0 or the code, the end of the log, memory)."""
    case = Path(case)
    os.environ['MESHER_OPENFOAM_VERSION'] = version
    bad = [p['message'] for p in S.problems(case, m) if p['level'] == 'error']
    if bad:
        return 99, '; '.join(bad), []
    S.write(case, m)
    first = ' && '.join('%s > log.start.%d 2>&1' % (c[0], i) for i, c in enumerate(S.px.gather_list(S.Ctx(case, m), 'commands')))
    values = X.prerun(case, m).replace('\n', ' && ')
    if values:
        first = ' && '.join(q for q in (first, 'fail() { echo "$1" > log.start.values; exit 1; }; ' + values) if q)
    p = subprocess.Popen(['bash', '-c', 'source /opt/openfoam%s/etc/bashrc; cd "%s"; %s exec nice -n 10 timeout %d foamRun > log 2>&1' % (version, case, (first + ' &&') if first else '', seconds)])
    memory = []
    while p.poll() is None:
        try:
            pages = int(Path('/proc/%s/statm' % solver_of(p.pid)).read_text().split()[1])
            log = (case / 'log').read_text(errors='replace') if (case / 'log').exists() else ''
            memory.append((len(re.findall(r'^Time = ', log, re.M)), pages * 4096 / 1048576.0))
        except (OSError, IndexError):
            pass
        time.sleep(1.0)
    log = (case / 'log').read_text(errors='replace') if (case / 'log').exists() else ''
    if p.returncode:
        for f in case.glob('log.start.*'):
            log += '\n' + f.name + ': ' + '\n'.join(f.read_text(errors='replace').splitlines()[-12:])
    return p.returncode, '\n'.join(log.splitlines()[-30:]), memory


def growth(memory):
    """MB per 100 steps after the first quarter of the run (None: too short to say)."""
    if len(memory) < 6 or memory[-1][0] < 100:
        return None
    rows = [r for r in memory if r[0] >= 0.25 * memory[-1][0]]
    return 100.0 * (rows[-1][1] - rows[0][1]) / max(rows[-1][0] - rows[0][0], 1)


def last_time(case):
    return max((d for d in Path(case).iterdir() if re.match(r'^[0-9][\d.e+-]*$', d.name) and d.name != '0'), key=lambda d: float(d.name), default=None)


def cells(case, field, time=None):
    """The values of a scalar or vector field in the cells, in the order x, y, z of the block."""
    text = ((Path(case) / time) if time else last_time(case)).joinpath(field).read_text()
    text = text[text.index('internalField'):]
    text = text[:text.index('boundaryField')]
    if 'nonuniform' not in text:
        v = text.split('uniform', 1)[1].split(';')[0].strip()
        return [float(v)] if not v.startswith('(') else [tuple(float(x) for x in v.strip('()').split())]
    if 'List<vector>' in text:
        return [tuple(float(x) for x in u) for u in re.findall(r'\(([-\d.e+]+) ([-\d.e+]+) ([-\d.e+]+)\)', text)]
    return [float(x) for x in text[text.index('(') + 1:text.rindex(')')].split()]


def together(jobs, workers=2):
    """Run [(name, function)] beside each other, two at a time (each solver takes one core). -> {name: what it gave, or the exception}"""
    with ThreadPoolExecutor(workers) as pool:
        made = {n: pool.submit(f) for n, f in jobs}
    out = {}
    for n, f in made.items():
        try:
            out[n] = f.result()
        except Exception as e:                       # noqa: BLE001
            out[n] = e
    return out


def clean(case):
    shutil.rmtree(case, ignore_errors=True)
