#!/usr/bin/env python3
# SPDX-License-Identifier: GPL-3.0-or-later
"""Verify physical-core selection on full, restricted and SMT-only allocations."""
from pathlib import Path
import sys
import tempfile
import unittest

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / 'tools'))
from cpu_allocation import physical_cpus, logical_cpus  # noqa: E402


class CpuAllocation(unittest.TestCase):
    def test_logical_threads(self):
        self.assertEqual(logical_cpus({31, 3, 19}), [3, 19, 31])
        self.assertEqual(logical_cpus(range(32)), list(range(32)))

    def test_dual_socket_and_restricted_affinity(self):
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            for cpu in range(384):
                core = cpu % 192
                folder = root / f'cpu{cpu}'
                (folder / 'topology').mkdir(parents=True)
                (folder / 'topology/thread_siblings_list').write_text(f'{core},{core+192}')
                (folder / f'node{core//96}').mkdir()
            all_cores = physical_cpus(range(384), root)
            self.assertEqual(len(set(all_cores)), 192)
            self.assertEqual(all_cores[:4], [0, 96, 1, 97])
            self.assertEqual(physical_cpus([1, 193, 291], root), [1, 291])
            self.assertEqual(physical_cpus([193, 194], root), [193, 194])

    def test_restricted_container_without_topology(self):
        with tempfile.TemporaryDirectory() as tmp:
            self.assertEqual(physical_cpus([4, 9], Path(tmp)), [4, 9])


if __name__ == '__main__':
    unittest.main()
