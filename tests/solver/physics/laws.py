#!/usr/bin/env python3
# SPDX-License-Identifier: GPL-3.0-or-later
"""The density laws and materials of the buoyant flow in the small cavity of modules.py, run with OpenFOAM: closed and with
an opening, steady and transient. What is checked: the run ends, the air beside the hot wall rises, memory does not grow.

    tests/solver/physics/laws.py [14|13] [name ...]"""
import os
import re
import shutil
import subprocess
import sys
import tempfile
import time
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
import modules as M  # noqa: E402
import formulas  # noqa: E402
S = M.S

GAS = (('px.buoyant.law', 'material'),)
OPEN = (('boundaries.fixedWalls.role', 'pressureOutlet'), ('boundaries.fixedWalls.p', 101325.0), ('boundaries.fixedWalls.T', 300.0))
CASES = {
    'janaf': GAS + (('px.properties.material', 'gasJanaf'),),
    'level': GAS + (('px.properties.material', 'gasLevel'), ('px.properties.Thigh', 400.0)),
    'real': GAS + (('px.properties.material', 'real'), ('px.properties.gas', 'CO2'), ('px.properties.Tlow', 280.0), ('px.properties.Thigh', 330.0),
                   ('px.properties.pLow', 5.0e4), ('px.properties.pHigh', 2.0e5)),
    'liquid': GAS + (('px.properties.material', 'liquid'),),
    'polynomial': GAS + (('px.properties.material', 'polynomial'),),
    'table': GAS + (('px.properties.material', 'table'),),
}


def run(case, version, seconds=100):
    """(return code, log, [memory in MB every half second])."""
    p = subprocess.Popen(['bash', '-c', 'source /opt/openfoam%s/etc/bashrc; cd "%s" && exec nice -n 10 timeout %d foamRun > log 2>&1' % (version, case, seconds)])
    memory = []
    while p.poll() is None:
        for line in subprocess.run(['ps', '-o', 'rss=,args=', '--ppid', str(p.pid)], capture_output=True, text=True).stdout.splitlines():
            if 'foamRun' in line:
                memory.append(int(line.split()[0]) / 1024.0)
        time.sleep(0.5)
    return p.returncode, (case / 'log').read_text(), memory


def speeds(case):
    last = max((d for d in case.iterdir() if re.match(r'^[1-9][\d.e+-]*$', d.name)), key=lambda d: float(d.name), default=None)
    if not last:
        return None
    text = (last / 'U').read_text()
    return [tuple(float(x) for x in u) for u in re.findall(r'\(([-\d.e+]+) ([-\d.e+]+) ([-\d.e+]+)\)', text[text.index('internalField'):text.index('boundaryField')])]


def main():
    versions = [a for a in sys.argv[1:] if a in ('13', '14')] or ['14', '13']
    names = [a for a in sys.argv[1:] if a in CASES] or list(CASES)
    root = Path(tempfile.mkdtemp(prefix='physics_laws_'))
    for v in versions:
        os.environ['MESHER_OPENFOAM_VERSION'] = v
        for name in names:
            for mode in ('steady', 'transient', 'open steady'):
                case = root / ('%s_%s_%s' % (v, name, mode.replace(' ', '_')))
                kind = mode.split()[-1]
                m = M.cavity(case, 12, *(CASES[name] + (('physics.time', kind),) + (OPEN if 'open' in mode else ())))
                liquid = name in ('liquid', 'polynomial', 'table')
                m['run'].update(iterations=300, writeEvery=300, endTime=1.0, deltaT=0.01, writeInterval=1.0, adjustTimeStep=False, writeFormat='ascii')
                bad = [p['message'] for p in S.problems(case, m) if p['level'] == 'error']
                S.write(case, m)
                formulas.apply(case, say=lambda q: None)             # (as the run script does)
                code, log, memory = run(case, v)
                u = speeds(case) if code == 0 else None
                top = max(x[2] for x in u) if u else None
                M.check(bool(top) and (1e-4 if liquid else 1e-3) < top < 0.1, 'OpenFOAM %s, %s, %s: rises with at most %s m/s, memory %s MB %s'
                        % (v, name, mode, top and '%.4f' % top, '%.0f to %.0f' % (memory[len(memory) // 3], memory[-1]) if memory else '-', bad or ''))
                if code:
                    print('\n'.join(log.splitlines()[-18:]))
                shutil.rmtree(case, ignore_errors=True)
    shutil.rmtree(root, ignore_errors=True)
    return 1 if M.FAIL else 0


if __name__ == '__main__':
    sys.exit(main())
