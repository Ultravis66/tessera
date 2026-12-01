#!/usr/bin/env python3
# SPDX-License-Identifier: GPL-3.0-or-later
"""A validation worker and its subprocess must inherit the caller's selected CPUs."""
import os
import subprocess
import sys
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path


def check_child():
    initial = os.sched_getaffinity(0)
    sys.path.insert(0, str(Path(__file__).resolve().parents[2] / 'tools/validation'))
    import runner  # noqa: F401  (production startup loads NumPy and VTK)

    assert os.sched_getaffinity(0) == initial, 'Native import narrowed the launcher CPU set'

    def probe():
        cmd = [sys.executable, '-c', 'import os; print(*sorted(os.sched_getaffinity(0)))']
        return set(map(int, subprocess.check_output(cmd, text=True).split()))

    with ThreadPoolExecutor(1) as workers:
        inherited = workers.submit(probe).result()
    assert inherited == initial, f'Expected native child to inherit {initial}, got {inherited}'
    print('Preserved the requested CPUs through VTK, worker creation and child execution:', sorted(inherited))


if __name__ == '__main__':
    if '--child' in sys.argv:
        check_child()
    elif not hasattr(os, 'sched_getaffinity'):
        print('SKIP: CPU affinity is unavailable')
    else:
        allowed = sorted(os.sched_getaffinity(0))
        if len(allowed) < 2:
            print('SKIP: test requires at least two available CPUs')
        else:
            # Use a strict subset when possible. Restoring every host CPU would
            # violate a user or scheduler restriction and must also fail.
            os.sched_setaffinity(0, {allowed[0], allowed[-1]})
            subprocess.run([sys.executable, '-B', __file__, '--child'], check=True,
                           env=dict(os.environ, OMP_PLACES='threads', OMP_PROC_BIND='spread',
                                    OPENBLAS_NUM_THREADS='1'))
