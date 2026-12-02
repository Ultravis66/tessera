#!/usr/bin/env python3
# SPDX-License-Identifier: GPL-3.0-or-later
"""Measure one OpenMP meshing job at a time within a Linux workstation or scheduler allocation."""
import argparse
from collections import defaultdict
import hashlib
from itertools import zip_longest
import json
import os
from pathlib import Path
import platform
import re
import shutil
import statistics
import subprocess
import sys

RUNNER = Path(__file__).resolve().with_name('run_mesher.sh')
MESH_FILES = ('points', 'faces', 'owner', 'neighbour', 'boundary')


def physical_cpus():
    """One allowed logical CPU per physical core, interleaved over available NUMA nodes."""
    seen = set()
    nodes = defaultdict(list)
    for cpu in sorted(os.sched_getaffinity(0)):
        path = Path(f'/sys/devices/system/cpu/cpu{cpu}')
        siblings = (path / 'topology/thread_siblings_list').read_text().strip()
        if siblings in seen:
            continue
        seen.add(siblings)
        node = next(path.glob('node[0-9]*'), None)
        nodes[int(node.name[4:]) if node else 0].append(cpu)
    return [cpu for group in zip_longest(*(nodes[i] for i in sorted(nodes)))
            for cpu in group if cpu is not None]


def digest(path):
    result = hashlib.sha256()
    with path.open('rb') as stream:
        for chunk in iter(lambda: stream.read(1024 * 1024), b''):
            result.update(chunk)
    return result.hexdigest()


def mesher_seconds(path):
    if not path.exists():
        return None
    for line in path.read_text().splitlines():
        if 'Elapsed (wall clock)' in line:
            value = line.split()[-1]
            if re.fullmatch(r'\d+(?::\d+){1,2}(?:\.\d+)?', value):
                total = 0.
                for part in value.split(':'):
                    total = 60*total + float(part)
                return total
    return None


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('template', type=Path, help='clean case input directory')
    parser.add_argument('build', type=Path, help='Tessera build matching the OpenFOAM installation')
    parser.add_argument('output', type=Path, help='new scratch directory outside the template')
    parser.add_argument('--threads', help='comma-separated physical-core counts, e.g. 1,16,48,96,192')
    parser.add_argument('--repeats', type=int, default=1)
    parser.add_argument('--timeout-minutes', type=int, default=90)
    parser.add_argument('--stall-minutes', type=int, default=20)
    args = parser.parse_args()
    template, build, output = (p.resolve() for p in (args.template, args.build, args.output))
    required = (template / 'system/meshDict', build / 'bin/cartesianMesh',
                build / 'lib/libmeshLibrary.so', build / 'openfoam_bashrc')
    if not all(p.is_file() for p in required):
        parser.error('provide a case with system/meshDict and a complete Tessera build')
    if output.exists() or template in output.parents or build in output.parents:
        parser.error('output must be a new directory outside the case and build')
    cpus = physical_cpus()
    counts = sorted({1, min(4,len(cpus)), min(8,len(cpus)), len(cpus)})
    if args.threads:
        try:
            counts = sorted(set(map(int, args.threads.split(','))))
        except ValueError:
            parser.error('thread counts must be integers separated by commas')
    if min(counts) < 1 or max(counts) > len(cpus):
        parser.error(f'this process has {len(cpus)} physical cores available')
    if min(args.repeats, args.timeout_minutes, args.stall_minutes) < 1:
        parser.error('repeat count and time limits must be positive')
    output.mkdir(parents=True)
    report = dict(host=platform.node(), physicalCPUs=cpus, openfoam=(build / 'openfoam_bashrc').read_text().strip(),
                  executableSHA256=digest(build / 'bin/cartesianMesh'), librarySHA256=digest(build / 'lib/libmeshLibrary.so'),
                  runs=[])
    def skip_generated_mesh(directory, names):
        return {'polyMesh'} if Path(directory) == template / 'constant' else set()

    for repeat in range(args.repeats):
        for n in counts:
            case = output / f't{n}-r{repeat+1}'
            shutil.copytree(template, case, ignore=skip_generated_mesh)
            selected = cpus[:n]
            env = dict(os.environ, OMP_DYNAMIC='FALSE', OMP_PROC_BIND='spread', OMP_PLACES='cores',
                       EXTENDED='0', LAYER_REPORT='0', LC_ALL='C')
            with (case / 'scaling-runner.log').open('w') as log:
                result = subprocess.run(['taskset','-c',','.join(map(str,selected)),RUNNER,case,build,
                                         str(n),str(args.timeout_minutes),str(args.stall_minutes)],
                                        env=env, stdout=log, stderr=log)
            row = dict(threads=n, repeat=repeat+1, cpus=selected, exit=result.returncode,
                       status=(case/'STATUS').read_text().strip() if (case/'STATUS').exists() else 'runner failed',
                       seconds=mesher_seconds(case/'log.time'))
            if result.returncode == 0:
                row['meshSHA256'] = {name:digest(case/'constant/polyMesh'/name) for name in MESH_FILES}
            report['runs'].append(row)
            print(f"{n:3} cores  {row['seconds']} s  {row['status']}", flush=True)
            (output/'scaling.json').write_text(json.dumps(report,indent=2)+'\n')
    ok = [r for r in report['runs'] if r['exit'] == 0 and r['seconds']]
    medians = {n:statistics.median(r['seconds'] for r in ok if r['threads']==n)
               for n in counts if any(r['threads']==n for r in ok)}
    report['medianMesherSeconds'] = medians
    if 1 in medians:
        report['speedup'] = {n:medians[1]/t for n,t in medians.items()}
        report['parallelEfficiency'] = {n:medians[1]/(n*t) for n,t in medians.items()}
    report['allSuccessfulMeshesIdentical'] = all(r['meshSHA256']==ok[0]['meshSHA256'] for r in ok) if ok else None
    (output/'scaling.json').write_text(json.dumps(report,indent=2)+'\n')
    return 0 if len(ok)==len(report['runs']) else 1


if __name__=='__main__':
    sys.exit(main())
