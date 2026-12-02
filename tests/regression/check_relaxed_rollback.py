#!/usr/bin/env python3
# SPDX-License-Identifier: GPL-3.0-or-later
"""Verify the relaxed layer-untangling rollback through cartesianMesh.

    tests/regression/check_relaxed_rollback.py --build build
    tests/regression/check_relaxed_rollback.py --check-only CASE [CASE ...]
"""
import argparse
import os
from pathlib import Path
import re
import shlex
import shutil
import subprocess
import tempfile


HERE = Path(__file__).resolve().parent
FIXTURE = HERE / 'cases/flat_plate_offset_layers'
RUNNER = HERE.parent / 'tools/run_mesher.sh'
PROOF = 'Relaxed rollback cold comparison:'


def check_case(case):
    mesher = (case / 'log.cartesianMesh').read_text(errors='replace')
    proofs = [line for line in mesher.splitlines() if line.startswith(PROOF)]
    if not proofs:
        raise RuntimeError(f'{case}: no relaxed rollback comparison recorded')
    for line in proofs:
        match = re.fullmatch(PROOF + r' restored=(\d+) rejected=(\d+) verified=(\d+)', line)
        if not match:
            raise RuntimeError(f'{case}: malformed rollback comparison: {line}')
        restored, rejected, verified = map(int, match.groups())
        if verified != restored or restored >= rejected:
            raise RuntimeError(f'{case}: rollback was not repeatable and strictly better: {line}')

    if not mesher.rstrip().endswith('\nEnd') or 'FOAM FATAL' in mesher:
        raise RuntimeError(f'{case}: cartesianMesh did not finish')

    mesh_check = (case / 'log.checkMesh').read_text(errors='replace')
    invocation = re.search(r'^Exec\s*:\s*((?:\S*/)?checkMesh\b.*)$', mesh_check, re.M)
    check_args = shlex.split(invocation[1]) if invocation else []
    if (not check_args or {'-allGeometry', '-allTopology', '-meshQuality', '-noTopology'}.intersection(check_args)
            or re.findall(r'^Time = (.+)$', mesh_check, re.M) != ['constant']
            or 'Checking topology...' not in mesh_check.splitlines()
            or 'Checking geometry...' not in mesh_check.splitlines()
            or not mesh_check.rstrip().endswith('\nEnd')
            or 'FOAM FATAL' in mesh_check
            or not re.search(r'^Mesh OK\.$', mesh_check, re.M)):
        raise RuntimeError(f'{case}: ordinary checkMesh did not pass')

    print(f'{case.name}: ordinary checkMesh passed with {len(proofs)} verified rollback comparison(s)')
    for proof in proofs:
        print(f'  {proof}')


def run_case(work, build, threads, planner):
    case = work / f'{planner}-on'
    shutil.copytree(FIXTURE, case)
    mesh_dict = case / 'system/meshDict'
    text = mesh_dict.read_text().replace('boundaryLayerArchitecture offsetLayers;',
                                         f'boundaryLayerArchitecture {planner};')
    mesh_dict.write_text(text.rstrip() + '\n\ncutCell\n{\n    enabled                 true;\n}\n\n')
    env = os.environ | {'EXTENDED': '0', 'LAYER_REPORT': '0', 'CHECKS_SIDE_BY_SIDE': '0'}
    env.setdefault('OMP_PLACES', 'cores')
    env.setdefault('OMP_PROC_BIND', 'spread')
    result = subprocess.run([RUNNER, case, build, str(threads), '5', '2'], env=env)
    if result.returncode:
        status = (case / 'STATUS').read_text().strip()
        mesher = (case / 'log.cartesianMesh').read_text(errors='replace')
        raise RuntimeError(f'{case}: {status}\n{mesher[-2000:]}')
    check_case(case)


def main():
    parser = argparse.ArgumentParser(description=__doc__.split('\n\n')[0])
    modes = parser.add_mutually_exclusive_group(required=True)
    modes.add_argument('--build', type=Path, help='configured OpenFOAM build directory')
    modes.add_argument('--check-only', nargs='+', type=Path, metavar='CASE',
                       help='completed cases with ordinary checkMesh logs')
    parser.add_argument('--threads', type=int, default=16)
    args = parser.parse_args()
    try:
        if args.check_only:
            for case in args.check_only:
                check_case(case)
        else:
            if args.threads < 1:
                parser.error('--threads must be positive')
            with tempfile.TemporaryDirectory(prefix='relaxed-rollback-') as tmp:
                for planner in ('constraintPlanner', 'legacyEnhanced'):
                    run_case(Path(tmp), args.build.resolve(), args.threads, planner)
    except (OSError, RuntimeError) as error:
        parser.exit(1, f'{error}\n')


if __name__ == '__main__':
    main()
