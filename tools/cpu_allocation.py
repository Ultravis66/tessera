# SPDX-License-Identifier: GPL-3.0-or-later
"""CPUs available to a local mesher process."""
from collections import defaultdict
from itertools import zip_longest
import os
from pathlib import Path


def physical_cpus(allowed=None, cpu_root=Path('/sys/devices/system/cpu')):
    """One allowed logical CPU per physical core, interleaved over available NUMA nodes."""
    allowed = logical_cpus(allowed)
    seen = set()
    nodes = defaultdict(list)
    for cpu in sorted(allowed):
        path = cpu_root / f'cpu{cpu}'
        try:
            siblings = (path / 'topology/thread_siblings_list').read_text().strip()
        except OSError:
            # Topology is optional on non-Linux systems and restricted containers.
            siblings = f'cpu{cpu}'
        if siblings in seen:
            continue
        seen.add(siblings)
        node = next(path.glob('node[0-9]*'), None)
        nodes[int(node.name[4:]) if node else 0].append(cpu)
    return [cpu for group in zip_longest(*(nodes[i] for i in sorted(nodes)))
            for cpu in group if cpu is not None]


def logical_cpus(allowed=None):
    """All hardware threads available to this process, including SMT siblings."""
    if allowed is None:
        try:
            allowed = os.sched_getaffinity(0)
        except (AttributeError, OSError):
            allowed = range(os.cpu_count() or 1)
    return sorted(allowed)
