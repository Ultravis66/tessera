#!/usr/bin/env python3
# SPDX-License-Identifier: GPL-3.0-or-later
"""Audit the drag of a steady, stationary incompressible airfoil case from a reconstructed solution."""
import argparse
import json
import math
from pathlib import Path
import re
import shutil
import subprocess
import sys
import tempfile

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / 'summary'))
from layer_coverage import read_boundary_types


def last_values(folder):
    files = list(folder.glob('*/*.dat'))
    if len(files) != 1:
        raise ValueError(f'Expected one native data file in {folder}, found {len(files)}')
    records = [line for line in files[0].read_text().splitlines()
               if line.strip() and not line.lstrip().startswith('#')]
    if not records:
        raise ValueError(f'No record in {files[0]}')
    values = records[-1].replace('(', ' ').replace(')', ' ').split()
    return np.array([float(v) for v in values[1:]])


def functions(body, outer, rho):
    text = []
    for name, patches in [('bodyLoads', body), ('outerLoads', outer)]:
        text.append(f'''{name}
{{
    type forces; libs ("libforces.so"); patches ({" ".join(patches)});
    CofR (0 0 0); rho rhoInf; rhoInf {rho:.16g}; writePrecision 15;
}}''')
    for i, patch in enumerate(outer):
        for name, field, weight in [('mom', 'U', 'weightField phi;'), ('flux', 'phi', '')]:
            text.append(f'''{name}{i}
{{
    type surfaceFieldValue; libs ("libfieldFunctionObjects.so"); select patch;
    patch {patch}; fields ({field}); operation sum; {weight} writeFields no; writePrecision 15;
}}''')
    text.append('''pressureGradient
{
    type grad; libs ("libfieldFunctionObjects.so"); field p; result auditGradP;
}
integratedGradient
{
    type volFieldValue; libs ("libfieldFunctionObjects.so"); select all;
    fields (auditGradP); operation volIntegrate; writeFields no; writePrecision 15;
}''')
    return '\n'.join(text)


def measure(case, time_name, body, rho, speed, area, angle, work_root=None):
    case = Path(case).resolve()
    if not re.fullmatch(r'[-+]?(?:\d+\.?\d*|\.\d+)(?:[eE][-+]?\d+)?', time_name):
        raise ValueError('Supply one numeric reconstructed time directory')
    if not all(math.isfinite(x) and x > 0 for x in (rho, speed, area)) or not math.isfinite(angle):
        raise ValueError('Density, reference speed and projected area must be finite and positive; angle must be finite')
    for field in ('p', 'U', 'phi'):
        if not any((case / time_name / (field + suffix)).is_file() for suffix in ('', '.gz')):
            raise ValueError(f'Missing reconstructed {field} at time {time_name}')
    patches = [(n, t) for n, t, _, count in read_boundary_types(case / 'constant/polyMesh/boundary') if count]
    walls = {n for n, t in patches if t == 'wall'}
    if not body or len(body) != len(set(body)) or not set(body) <= walls:
        raise ValueError(f'Body names must be distinct, populated wall patches. Available walls: {sorted(walls)}')
    outer = [n for n, t in patches if n not in body and t != 'empty']
    if not outer or any(not re.fullmatch(r'[\w.+-]+', n) for n in [*body, *outer]):
        raise ValueError('Expected literal patch names and a populated outer boundary')
    with tempfile.TemporaryDirectory(prefix='airfoil-balance-', dir=work_root) as temp:
        work = Path(temp)
        for sub in ('constant', 'system', time_name):
            shutil.copytree(case / sub, work / sub)
        control = ('''FoamFile { format ascii; class dictionary; object controlDict; }
application foamRun; solver incompressibleFluid; startFrom latestTime; startTime 0;
stopAt endTime; endTime 1; deltaT 1; writeControl timeStep; writeInterval 1;
writeFormat ascii; writePrecision 15;
functions
{
''' + functions(body, outer, rho) + '\n}\n')
        (work / 'system/controlDict').write_text(control)
        cmd = ['foamPostProcess', '-case', str(work), '-solver', 'incompressibleFluid', '-time', time_name]
        run = subprocess.run(cmd, stdout=subprocess.PIPE, stderr=subprocess.STDOUT, text=True)
        if run.returncode:
            raise RuntimeError('Native OpenFOAM post-processing failed:\n' + run.stdout[-3000:])
        post = work / 'postProcessing'
        loads = {name: last_values(post / name)[:6].reshape(2, 3) for name in ('bodyLoads', 'outerLoads')}
        momentum = {p: rho * last_values(post / f'mom{i}') for i, p in enumerate(outer)}
        flux = {p: last_values(post / f'flux{i}').item() for i, p in enumerate(outer)}
        grad = rho * last_values(post / 'integratedGradient')
    result = coefficients_from_budget(loads, momentum, flux, grad, rho, speed, area, angle)
    return dict(case=str(case), time=time_name, bodyPatches=body, outerPatches=outer,
                rho=rho, speed=speed, projectedArea=area, flowAngleDegrees=angle, **result)


def coefficients_from_budget(loads, momentum, flux, grad, rho, speed, area, angle):
    """Project each independent force estimate onto the free-stream and lift axes."""
    theta = math.radians(angle)
    drag = np.array([math.cos(theta), math.sin(theta), 0])
    lift = np.array([-drag[1], drag[0], 0])
    force_scale = 0.5 * rho * speed ** 2 * area

    def coefficients(force):
        return {'Cd': float(force @ drag / force_scale), 'Cl': float(force @ lift / force_scale)}

    wall_p, wall_v = loads['bodyLoads']
    outer_p, outer_v = loads['outerLoads']
    outer_body = -(sum(momentum.values()) + outer_p + outer_v)
    discrepancy = outer_body - (wall_p + wall_v)
    gradient_defect = grad - (wall_p + outer_p)
    return dict(wall=coefficients(wall_p + wall_v), wallPressure=coefficients(wall_p),
                wallViscous=coefficients(wall_v), outerInferred=coefficients(outer_body),
                outerMinusWall=coefficients(discrepancy), gradientVolumeMinusSurface=coefficients(gradient_defect),
                residualAfterGradient=coefficients(discrepancy - gradient_defect),
                netVolumeFlux=sum(flux.values()), volumeFluxByPatch=flux,
                advectiveMomentumNewton={p: v.tolist() for p, v in momentum.items()},
                pressureVolumeIntegralNewton=grad.tolist(), bodyTractionNewton=loads['bodyLoads'].tolist(),
                outerTractionNewton=loads['outerLoads'].tolist())


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('case', type=Path)
    parser.add_argument('--time', required=True)
    parser.add_argument('--body', nargs='+', required=True, help='all wall patches of the airfoil')
    parser.add_argument('--rho', type=float, required=True)
    parser.add_argument('--speed', type=float, required=True)
    parser.add_argument('--area', type=float, required=True, help='span times chord in m²')
    parser.add_argument('--angle', type=float, required=True, help='free-stream angle from global +x toward +y in degrees')
    parser.add_argument('--work-root', type=Path, help='parent directory for the isolated native analysis')
    args = parser.parse_args()
    try:
        result = measure(args.case, args.time, args.body, args.rho, args.speed, args.area, args.angle, args.work_root)
    except (ValueError, OSError, RuntimeError) as error:
        parser.exit(1, f'{error}\n')
    print(json.dumps(result, indent=2, allow_nan=False))
