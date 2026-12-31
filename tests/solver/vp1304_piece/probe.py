#!/usr/bin/env python3
# SPDX-License-Identifier: GPL-3.0-or-later
"""Measure startup sensitivity on VP1304 pieces. See docs/VP1304_STARTUP.md.

This experiment has no mesh acceptance or convergence verdict. Run with OpenFOAM 14
on the original GUI case. Only the temporary extracted pieces are passed to solvers.
"""
import argparse
import csv
import json
import os
from pathlib import Path
import re
import shutil
import sys
import tempfile

import numpy as np

from extract import BOXES, MESH_FILES, PEAK, Mesh, digest, execute, internal_field, prepare
from fields import patch_entry_spans
import setup as solver

CONTROL = """FoamFile { format ascii; class dictionary; object controlDict; }
solver incompressibleFluid;
startFrom startTime;
startTime START;
stopAt endTime;
endTime END;
deltaT 1;
writeControl timeStep;
writeInterval 1;
purgeWrite 0;
writeFormat binary;
writePrecision 12;
writeCompression off;
timeFormat general;
timePrecision 10;
runTimeModifiable no;
functions
{
    forces
    {
        type forces;
        libs ("libforces.so");
        patches (blades bladeEdges bladeThin);
        CofR (0 0 0);
        writeControl timeStep;
        writeInterval 1;
        log no;
        rho rhoInf;
        rhoInf 998.67;
    }
}
"""


def patch_values(path, name):
    raw = path.read_bytes()
    a, z = next((i, j) for i, j, n in patch_entry_spans(raw) if n.decode() == name)
    data = raw[a:z]
    m = re.search(rb'\bvalue\s+nonuniform\s+List<(vector|scalar)>\s+(\d+)\s*\(', data)
    if not m:
        raise ValueError(f'Expected a nonuniform binary list in {path}, patch {name}')
    width = 3 if m[1] == b'vector' else 1
    result = np.frombuffer(data, offset=m.end(), dtype='<f8', count=width * int(m[2]))
    return result.reshape(-1, 3) if width == 3 else result


def sample(mesh, centres, folder, rotating):
    speed = np.linalg.norm(internal_field(folder / 'U', mesh.nCells), axis=1)
    distances = np.linalg.norm(centres - PEAK, axis=1)
    c = speed.argmax()
    x, y, z = centres[c] * 1000
    row = dict(iteration=folder.name, maxU=speed[c], spikeU=speed[distances.argmin()],
               cell=int(c), x_mm=x, y_mm=y, z_mm=z, distance_mm=distances[c]*1000)
    for f in ('p', 'k', 'omega', 'nut'):
        if (folder / f).exists():
            values = internal_field(folder / f, mesh.nCells)
            row[f + 'Min'], row[f + 'Max'] = values.min(), values.max()
    flux = np.concatenate([patch_values(folder / 'phi', p) for p in ('inlet', 'outlet', 'farfield')])
    incoming = -flux[flux < 0].sum()
    row['flowIn'] = incoming
    row['fluxImbalance'] = abs(flux.sum()) / incoming if incoming > 0 else float('inf')
    if rotating:
        h = mesh.patch('hub')
        xyz = mesh.fCentre[h['start']:h['start'] + h['n']]
        u = patch_values(folder / 'U', 'hub')
        angular = (u[:, 2]*xyz[:, 1] - u[:, 1]*xyz[:, 2]) / np.sum(xyz[:, 1:]**2, axis=1)
        row['hubRPM'] = np.median(angular) * 30 / np.pi
    return row


def startup_flux(mesh, folder, initial_velocity):
    """Stationary case only. Compare flux balance beside closed, stationary walls."""
    walls, opened = [], []
    for p in mesh.patches:
        subset = walls if p['type'] == 'wall' else opened
        subset.extend(mesh.own[p['start']:p['start']+p['n']])
    cells = np.setdiff1d(walls, opened)
    a, b = mesh.own[:mesh.nInt], mesh.nei

    def balance(phi):
        def sums(values):
            owner = np.bincount(a, values, minlength=mesh.nCells)[cells]
            neighbour = np.bincount(b, values, minlength=mesh.nCells)[cells]
            return owner, neighbour
        # The wall flux is zero. No selected cell touches an artificial open face.
        own_flux, nei_flux = sums(phi)
        x, y = sums(abs(phi))
        mismatch = np.abs(own_flux - nei_flux).sum()
        return dict(netAbs_m3s=mismatch, throughput_m3s=(x+y).sum(), ratio=mismatch/(x+y).sum())

    uniform = mesh.fArea[:mesh.nInt] @ initial_velocity
    seed = internal_field(folder / 'phi', mesh.nInt)
    return dict(wallCells=len(cells), uniform=balance(uniform), potential=balance(seed))


def measure(case, report, mesh, centres, rotating, start, end):
    log = (report / 'solver.log').read_text(errors='replace')
    continuity = re.findall(r'time step continuity errors : sum local = ([^,]+), global = ([^,]+),', log)
    loads = {}
    forces = next(case.glob('postProcessing/forces/*/*.dat'))
    for line in forces.read_text().splitlines():
        if line.strip() and not line.startswith('#'):
            v = np.fromstring(re.sub('[()]', ' ', line), sep=' ')
            loads[int(v[0])] = v[1]+v[4], v[7]+v[10]
    with (report / 'history.csv').open('w', newline='') as f:
        for i, (local, signed) in enumerate(continuity, start + 1):
            row = sample(mesh, centres, case / str(i), rotating)
            row.update(localContinuity=float(local), globalContinuity=float(signed),
                       forceX=loads[i][0], torqueX=loads[i][1])
            if i == start + 1:
                writer = csv.DictWriter(f, fieldnames=row)
                writer.writeheader()
            writer.writerow(row)
            if not np.isfinite(np.asarray(list(row.values()), float)).all():
                raise ValueError(f'Non-finite results in {report}, iteration {i}')
    if len(continuity) != end-start:
        raise ValueError(f'Incomplete run in {report}, inspect solver.log')
    print(report.name, 'last iteration', end, 'max speed', round(row['maxU'], 4), flush=True)


def write_case(case, piece, source, turbulence, rotating):
    (case / 'constant').mkdir()
    (case / 'system').mkdir()
    (case / '0').mkdir()
    (case / 'constant/polyMesh').symlink_to(piece / 'constant/polyMesh', target_is_directory=True)
    files = ['system/fvSolution', 'system/fvSchemes', 'constant/physicalProperties',
             'constant/momentumTransport', '0/U', '0/p', '0/k', '0/omega', '0/nut']
    if rotating:
        files.append('constant/MRFProperties')
    for f in files:
        text = (source / f).read_text()
        if f == '0/U' and not rotating:
            text = text.replace('MRFnoSlip', 'noSlip')
        if f == 'constant/momentumTransport' and not turbulence:
            text = text[:text.index('simulationType')] + 'simulationType laminar;\n'
        (case / f).write_text(text)


def run(case, report, mesh, centres, rotating, end, start=0, seed='uniform'):
    report.mkdir()
    control = CONTROL.replace('START', str(start)).replace('END', str(end))
    (case / 'system/controlDict').write_text(control)
    if seed in ('potential', 'gui'):
        compare_flux = not rotating and report.name == 'sst_gui'
        if compare_flux:
            u = internal_field(case / '0/U', mesh.nCells)
            if not np.all(u == u[0]):
                raise ValueError('Expected a uniform initial velocity')
        flag = '-writep' if seed == 'gui' else '-initialiseUBCs'
        execute(case, report / 'potential.log', 'potentialFoam', flag)
        if compare_flux:
            values = startup_flux(mesh, case / '0', u[0])
            (report / 'wall_flux.json').write_text(json.dumps(values, indent=2) + '\n')
        if seed == 'potential':
            row = sample(mesh, centres, case / '0', False)
            (report / 'potential.json').write_text(json.dumps(row, indent=2, allow_nan=False) + '\n')
            return
    inputs = [p for folder in ('system', 'constant', str(start))
              for p in (case / folder).iterdir() if p.is_file()]
    inputs += [case / 'constant/polyMesh' / key for key in MESH_FILES]
    hashes = {str(p.relative_to(case)): digest(p) for p in inputs}
    (report / 'inputs.json').write_text(json.dumps(hashes, indent=2, sort_keys=True) + '\n')
    if rotating:
        shutil.copyfile(case / 'constant/MRFProperties', report / 'MRFProperties')
    execute(case, report / 'solver.log', 'foamRun')
    measure(case, report, mesh, centres, rotating, start, end)


def second_stage(source, case, report, mesh, centres, smooth):
    model = json.loads((source / 'system/solverSetup.json').read_text())
    plan = solver.stage_plan(case, model)
    if [(p['iterations'], p['rpm']) for p in plan] != [(150, 270.), (400, 900.)]:
        raise ValueError('The saved two-stage program has changed')

    def settings(i):
        stage = solver.stage_model(model, plan[i], 0 if i == 0 else 150)
        return solver.mrf_properties(solver.Ctx(case, stage))

    if (case / 'constant/MRFProperties').read_text() != settings(0):
        raise ValueError('The first stage does not match the saved setup')
    props = settings(1)
    if smooth:
        # Preserve the actual speed at restart. Ramp to 900 rpm over 200 more iterations.
        first = 2.82743 + 0.75 * (28.274333882308138 - 2.82743)
        props = re.sub(r'table [^;]+;', f'table ((0 {first}) (150 {first}) (350 {30*np.pi}));', props)
    with tempfile.TemporaryDirectory(dir=case.parent) as scratch:
        next_case = Path(scratch)
        write_case(next_case, case.parent, source, True, True)
        (next_case / 'constant/MRFProperties').write_text(props)
        (next_case / '150').symlink_to(case / '150', target_is_directory=True)
        run(next_case, report, mesh, centres, True, 550, start=150)


def parallel_pair(source, piece, out, steps):
    """Recheck the rotating pair with the GUI ordering of initialization and decomposition."""
    previous = None
    for mode in ('uniform', 'gui'):
        report = out / ('mpi32_' + mode)
        report.mkdir()
        with tempfile.TemporaryDirectory(dir=piece) as work:
            case = Path(work)
            write_case(case, piece, source, True, True)
            control = CONTROL.replace('START', '0').replace('END', str(steps))
            control = control.replace('writeInterval 1;', f'writeInterval {steps};', 1)
            monitor = """
    speed
    {
        type volFieldValue;
        libs ("libfieldFunctionObjects.so");
        writeControl timeStep;
        writeInterval 1;
        writeFields false;
        cellZone all;
        operation maxMag;
        fields (U);
    }
"""
            (case / 'system/controlDict').write_text(control.replace('    forces', monitor + '    forces', 1))
            shutil.copyfile(source / 'system/decomposeParDict', case / 'system/decomposeParDict')
            if mode == 'gui':
                execute(case, report / 'potential.log', 'potentialFoam', '-writep')
            execute(case, report / 'decompose.log', 'decomposePar')
            parts = [digest(case / f'processor{i}/constant/polyMesh/cellProcAddressing') for i in range(32)]
            if previous is not None and parts != previous:
                raise ValueError('Different partitions in the parallel pair')
            previous = parts
            (report / 'partitions.json').write_text(json.dumps(parts) + '\n')
            flags = ['--allow-run-as-root'] if os.getuid() == 0 else []
            execute(case, report / 'solver.log', 'mpirun', *flags, '--oversubscribe', '-np', '32',
                    'foamRun', '-parallel')
            series = case / 'postProcessing/speed/0/volFieldValue.dat'
            shutil.copyfile(series, report / 'speed.dat')
            a = np.loadtxt(series, ndmin=2)
            if a[-1, 0] != steps or not np.isfinite(a).all():
                raise ValueError(f'Invalid parallel history in {report}')
            print(report.name, 'last iteration', steps, 'max speed', a[-1, 1], flush=True)


def ladder(source, piece, out, args):
    mesh = Mesh(piece, area_centres=True)
    centres = internal_field(piece / 'constant/C', mesh.nCells)
    out.mkdir()
    for name in ('log.check', 'log.all'):
        shutil.copyfile(piece / name, out / name)
    if args.mpi32:
        parallel_pair(source, piece, out, args.steps)
        return
    trials = [('potential', False, False, 'potential')]
    for init in ('uniform', 'gui'):
        for flow in ('laminar', 'sst', 'mrf'):
            trials.append((flow + '_' + init, flow != 'laminar', flow == 'mrf', init))
    for name, turbulent, rotating, seed in trials:
        print(piece.name, name, flush=True)
        with tempfile.TemporaryDirectory(dir=piece) as work:
            case = Path(work)
            write_case(case, piece, source, turbulent, rotating)
            run(case, out / name, mesh, centres, rotating, args.steps, seed=seed)
            if name != 'mrf_gui':
                continue
            if args.isolate:
                for inputs in (['U'], ['phi'], ['p'], ['U', 'phi']):
                    with tempfile.TemporaryDirectory(dir=piece) as other:
                        test = Path(other)
                        write_case(test, piece, source, True, True)
                        for f in inputs:
                            shutil.copyfile(case / '0' / f, test / '0' / f)
                        run(test, out / ('only_' + '_'.join(inputs)), mesh, centres, True, min(args.steps, 60))
            if args.stage2:
                second_stage(source, case, out / 'stage2', mesh, centres, False)
                if args.smooth:
                    second_stage(source, case, out / 'smooth', mesh, centres, True)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('source', type=Path, help='VP1304 GUI run 4 case')
    parser.add_argument('out', type=Path, help='fresh output directory outside the source')
    parser.add_argument('--pieces', nargs='+', choices=list(BOXES), default=list(BOXES))
    parser.add_argument('--steps', type=int, default=150, help='first-stage iterations, 1 to 150')
    parser.add_argument('--isolate', action='store_true', help='vary one initial field at a time')
    parser.add_argument('--stage2', action='store_true', help='continue the rotating GUI start to 550')
    parser.add_argument('--smooth', action='store_true', help='also compare a continuous restart ramp')
    parser.add_argument('--mpi32', action='store_true', help='only the 32-rank first-stage MRF comparison')
    args = parser.parse_args()
    if args.mpi32 and (args.isolate or args.stage2):
        parser.error('--mpi32 runs the first-stage pair alone')
    if os.environ.get('WM_PROJECT_VERSION') != '14' or os.environ.get('WM_LABEL_SIZE') != '32' \
            or os.environ.get('WM_PRECISION_OPTION') != 'DP' or sys.byteorder != 'little':
        parser.error('source the OpenFOAM 14 environment (little endian, double precision, 32-bit labels)')
    if not 1 <= args.steps <= 150 or (args.stage2 and args.steps != 150) or (args.smooth and not args.stage2):
        parser.error('use 1 to 150 steps, 150 for --stage2, and --stage2 for --smooth')
    source, out = args.source.resolve(), args.out.resolve()
    if len(set(args.pieces)) != len(args.pieces):
        parser.error('specify each piece once')
    if out.is_relative_to(source) or out.exists():
        parser.error('choose a fresh output directory outside the source')
    out.mkdir(parents=True)
    with tempfile.TemporaryDirectory(dir=out) as scratch:
        prepare(source, Path(scratch), args.pieces)
        for name in args.pieces:
            ladder(source, Path(scratch) / name, out / name, args)
    print('Diagnostic measurements only. No mesh verdict changed.')


if __name__ == '__main__':
    main()
