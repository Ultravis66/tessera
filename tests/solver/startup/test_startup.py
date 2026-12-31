# SPDX-License-Identifier: GPL-3.0-or-later
"""No OpenFOAM executable required. Four cells with a shared, widening face."""
import json
from pathlib import Path
import sys
from tempfile import TemporaryDirectory
import unittest
from unittest.mock import patch

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[3] / 'tools/solver'))
import startup  # noqa: E402


def channel(case, binary=False, compact=False, padded=False, widths=(1, 1, 2, 1, 1)):
    pm = case / 'constant/polyMesh'
    pm.mkdir(parents=True, exist_ok=True)
    pts = [(x, y, z) for x, w in enumerate(widths) for y, z in [(0, 0), (w, 0), (w, 1), (0, 1)]]
    planes = [list(range(i, i+4)) for i in range(0, 20, 4)]
    faces = planes[1:-1]
    for low, high in zip(planes, planes[1:]):
        for k in range(4):
            faces.append([low[k-1], low[k], high[k], high[k-1]])
    faces += [planes[0][::-1], planes[-1]]
    own = [0, 1, 2] + [i for i in range(4) for _ in range(4)] + [0, 3]
    nei = [1, 2, 3] + ([-1]*18 if padded else [])

    def write(name, cls, payload):
        fmt = 'binary' if binary else 'ascii'
        header = f'FoamFile\n{{\n    format {fmt};\n    class {cls};\n    object {name};\n}}\n'
        (pm / name).write_bytes(header.encode() + payload + b'\n')

    def labels(data):
        body = np.array(data, '<i4').tobytes() if binary else ' '.join(map(str, data)).encode()
        return str(len(data)).encode() + b'\n(' + body + b')'

    write('owner', 'labelList', labels(own))
    write('neighbour', 'labelList', labels(nei))
    points = np.array(pts, '<f8').tobytes() if binary else ''.join('(%g %g %g)\n' % xyz for xyz in pts).encode()
    write('points', 'vectorField', b'20\n(' + points + b')')
    if compact:
        write('faces', 'faceCompactList', labels(range(0, 85, 4)) + b'\n' + labels(sum(faces, [])))
    else:
        write('faces', 'faceList', b'21\n(\n\n' + b'\n\n'.join(map(labels, faces)) + b'\n)')
    # The physical wall starts as type patch. The GUI setup chooses its role.
    write('boundary', 'polyBoundaryMesh', b'''3
(
side { type patch; nFaces 16; startFace 3; }
inlet { type patch; nFaces 1; startFace 19; }
outlet { type patch; nFaces 1; startFace 20; }
)''')


class TestStartup(unittest.TestCase):
    def setUp(self):
        temp = TemporaryDirectory()
        self.addCleanup(temp.cleanup)
        self.case = Path(temp.name)
        channel(self.case)
        with patch.object(startup.setup, 'suggested_cores', return_value=1):
            self.m = startup.setup.defaults(self.case)
        self.m['initial'].update(U=[2, 0, 0])
        self.m['boundaries'] = dict(side=dict(role='wall'), inlet=dict(role='velocityInlet', speed=2),
                                     outlet=dict(role='pressureOutlet'))

    def check(self, **kwargs):
        out = startup.preflight(self.case, self.m, **kwargs)
        json.dumps(out, allow_nan=False)
        return out

    def test_flux(self):
        # Open end cells excluded. The central face contributes once per side.
        # Internal fluxes 2, 4, 2 give |4-2| + |2-4| over (2+4) + (4+2).
        for binary, compact, padded in [(False, False, False), (True, False, True), (True, True, False)]:
            with self.subTest(binary=binary, compact=compact):
                channel(self.case, binary, compact, padded)
                with patch.object(startup, '_BLOCK', 42):
                    out = self.check()
                self.assertEqual((out['wallCells'], out['uniform']), (
                    2, dict(netAbs_m3s=4, throughput_m3s=12, ratio=1/3)))
                self.assertTrue(out['recommendPotential'])
                self.assertIn('provisional', out['message'])
        self.assertFalse((self.case / '.solver').exists())

    def test_setup(self):
        channel(self.case, widths=[1]*5)
        out = self.check()
        self.assertEqual(out['uniform']['ratio'], 0)
        self.assertFalse(out['recommendPotential'])
        self.m['physics'].update(rotation=True, rotationMethod='frame')
        self.m['boundaries']['side']['motion'] = 'frame'
        out = self.check()
        self.assertTrue(out['stationaryApproximation'] and out['recommendPotential'])
        self.assertIn('stationary approximation', out['message'])
        self.m['boundaries']['side']['motion'] = 'slip'
        self.assertFalse(self.check()['recommendPotential'])
        self.m['boundaries']['side']['motion'] = 'rotating'
        self.assertFalse(self.check()['recommendPotential'])
        self.m['boundaries']['side']['motion'] = 'stationary'
        self.m['physics']['rotationMethod'] = 'slidingMesh'
        self.assertEqual(self.check()['reason'], 'motion')

    def test_applicability(self):
        with patch.dict(self.m['boundaries']['inlet'], speed=0):
            self.assertEqual(self.check()['reason'], 'boundaries')
        with patch.dict(self.m['boundaries']['outlet'], role='unassigned'):
            self.assertEqual(self.check()['reason'], 'unassigned')
        with patch.object(startup, '_MAX_TEXT', 1):
            self.assertFalse(self.check()['recommendPotential'])
            self.m['physics'].update(rotation=True, rotationMethod='frame')
            out = self.check()
            self.assertEqual(out['status'], 'unavailable')
            self.assertTrue(out['recommendPotential'] and out['stationaryApproximation'])
            self.assertIsNone(out['uniform'])

    def test_restart(self):
        for root in [self.case, self.case / 'processor0']:
            (root / '10').mkdir(parents=True)
            self.assertEqual(self.check()['reason'], 'restart')
            self.assertTrue(self.check(fresh=True)['recommendPotential'])
            self.assertTrue((root / '10').is_dir())
            (root / '10').rmdir()
        (self.case / '0').mkdir()
        (self.case / '0/phi').write_text('saved flux')
        self.assertEqual(self.check(fresh=True)['reason'], 'existingPhi')

    def test_bypass(self):
        for section, key, value, why in [
            ('initial', 'U', [0, 0, 0], 'atRest'), ('initial', 'fromCase', 'other', 'fromCase'),
            ('initial', 'potentialFlow', True, 'potentialFlow'), ('physics', 'flow', 'vof', 'physics'),
            ('physics', 'time', 'transient', 'physics'), ('physics', 'flow', 'compressible', 'physics'),
        ]:
            with patch.dict(self.m[section], {key: value}):
                out = self.check()
                self.assertEqual(out['reason'], why)
                self.assertFalse(out['recommendPotential'])
        self.m['manualFiles'] = ['0/U']
        self.assertEqual(self.check()['reason'], 'manual')

    def test_no_flux_and_missing_data(self):
        self.m['initial']['U'] = [0, 1, 0]
        self.assertEqual(self.check()['reason'], 'throughput')
        (self.case / 'constant/polyMesh/points').unlink()
        self.assertEqual(self.check()['status'], 'unavailable')


if __name__ == '__main__':
    unittest.main()
