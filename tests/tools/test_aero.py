#!/usr/bin/env python3
# SPDX-License-Identifier: GPL-3.0-or-later
"""tools/post/aero.py and tools/solver/study.py without OpenFOAM or the mesher:

    python3 tests/tools/test_aero.py        (or python3 -m unittest tests/tools/test_aero.py)

Checked:
  - wall y+ statistics by area: largest, 95th percentile, mean, area shares under 1 and under 5 (a face of large y+
    but little area moves the largest, not the percentile)
  - the chord line of a section turned by 10 degrees: leading and trailing edge, chord length
  - the reference polar (Ladson's NACA 0012 data of the repository): each zone up to its stall, averaged at an
    angle (0 and 4 degrees as in tests/validation/cases/naca0012_disk.py), nothing outside the data; the Cp zone
    nearest an angle at Re 6 million
  - the polar from recorded rows of an angle sweep (.solver/stages.json: the points only) and a study
    (.solver/study.json), with the differences to the reference; PNG and CSV, saved into <case>/pictures/
  - the far field's angle and plane, and the moment sign convention's plane
  - study: the angles (parsed, refused when repeated or out of range), the folder names, the setup of each angle
    (stream along x at 0 degrees, drag and lift along x and y, no stages, saved once at the end), the surface turned
    nose-up about the moment point (the nose rises, a disk round the axis stays where it was, z untouched bit for
    bit), which results are kept and started from (settled, finite, positive friction drag), the cell values the next
    angle's start is mapped from (ascii, binary, uniform), a killed study not shown as running
  - the y+ summary never rounds a share below 1 up to 100 % and counts the faces at 5 or more
  - the airfoil of the Pre-processor (surface.op_add_airfoil): closed, its chord and thickness, turned nose-up
The files are written under a temporary folder that is removed at the end."""
import json
import math
import shutil
import os
import subprocess
import sys
import tempfile
import time
import unittest
from pathlib import Path

import numpy as np

REPO = Path(__file__).resolve().parents[2]
for d in ('tools/post', 'tools/solver', 'tools/preprocess'):
    sys.path.insert(0, str(REPO / d))
import aero  # noqa: E402
import study  # noqa: E402


def _rows():
    sweep = {'rows': [
        {'index': 1, 'kind': 'stage', 'label': 'stage 1', 'aero': {'alpha': 0.0, 'Cl': 0.5, 'Cd': 0.02}},
        {'index': 2, 'kind': 'point', 'label': 'point 1', 'converged': True, 'aero': {'alpha': 0.0, 'Cl': 0.0, 'Cd': 0.0085, 'CdPressure': 0.002, 'CdFriction': 0.0065, 'Cm': 0.0,
                                                                                  'yPlus': {'max': 3.0, 'p95': 0.9, 'mean': 0.5, 'below1': 0.96, 'below5': 1.0}}},
        {'index': 3, 'kind': 'point', 'label': 'point 2', 'converged': True, 'aero': {'alpha': 4.0, 'Cl': 0.45, 'Cd': 0.0090, 'CdPressure': 0.0025, 'CdFriction': 0.0065, 'Cm': 0.001}},
        {'index': 4, 'kind': 'point', 'label': 'point 3', 'failed': True, 'aero': {'alpha': 8.0, 'Cl': 9.0, 'Cd': 1.0}},
    ]}
    turned = {'rows': [{'index': 1, 'kind': 'study', 'label': 'alpha 8', 'kept': True, 'cells': 1000,
                        'aero': {'alpha': 8.0, 'Cl': 0.85, 'Cd': 0.0105, 'CdPressure': 0.004, 'CdFriction': 0.0065, 'Cm': 0.002}}]}
    return sweep, turned


class Aero(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.tmp = Path(tempfile.mkdtemp(prefix='test_aero_'))

    @classmethod
    def tearDownClass(cls):
        shutil.rmtree(cls.tmp, ignore_errors=True)

    def test_yplus_stats(self):
        yp = np.array([0.5, 0.5, 0.8, 2.0, 400.0])
        area = np.array([1.0, 1.0, 1.0, 1.0, 0.001])
        s = aero.yplus_stats(yp, area)
        self.assertEqual(s['max'], 400.0)
        self.assertEqual(s['p95'], 2.0)                         # the big y+ on a tiny face is not the 95th percentile
        self.assertAlmostEqual(s['mean'], (0.5 + 0.5 + 0.8 + 2.0 + 0.4) / 4.001, places=9)
        self.assertAlmostEqual(s['below1'], 3 / 4.001, places=9)
        self.assertAlmostEqual(s['below5'], 4 / 4.001, places=9)
        self.assertIsNone(aero.yplus_stats(np.array([np.nan]), np.array([1.0])))
        self.assertEqual((s['facesOver1'], s['facesOver5']), (2, 1))

    def test_yplus_text(self):
        # G40: three faces of 6000 at y+ 103-186 read "under 5: 100.0 %"; the share is never rounded up to 100 %
        # and the faces at 5 or more are counted with the largest value
        yp = np.concatenate([np.full(5997, 0.6), [103.0, 150.0, 186.0]])
        s = aero.yplus_stats(yp, np.ones(6000))
        t = aero.yplus_text(s)
        self.assertIn('under 5: >99.9 %', t)
        self.assertIn('3 of 6000 faces at 5 or more, largest 186', t)
        self.assertEqual(aero.share_text(1.0), '100.0 %')
        self.assertNotIn('faces at 5', aero.yplus_text(aero.yplus_stats(np.full(10, 0.5), np.ones(10))))

    def test_chord_frame(self):
        import surface as G
        a = 10.0
        pts, nose, _ = G.Model.naca4_outline('0012', 1.0, 120)
        pts = np.array(pts)
        c, s = math.cos(math.radians(-a)), math.sin(math.radians(-a))
        piv = np.array([0.25, 0.0])
        turned = piv + (pts - piv) @ np.array([[c, -s], [s, c]]).T
        centre = np.column_stack([turned, np.zeros(len(turned))])
        le, te, chord, ax = aero.chord_frame(centre, 'xy')
        self.assertAlmostEqual(chord, 1.0, places=3)
        self.assertAlmostEqual(le[1], 0.25 * math.sin(math.radians(a)), delta=0.002)   # turned nose up about c/4
        self.assertAlmostEqual(math.degrees(math.atan2(le[1] - te[1], te[0] - le[0])), a, places=1)

    def test_reference(self):
        ref = aero.read_reference('ladson')
        self.assertEqual(len(ref['zones']), 3)
        for alpha, (cl, cd) in {0: (0.0, 0.00808), 4: (0.4283, 0.00838)}.items():
            r = aero.reference_at(ref, alpha)
            self.assertAlmostEqual(r[0], cl, delta=0.01)
            self.assertAlmostEqual(r[1], cd, delta=0.0002)
        self.assertEqual(aero.reference_at(ref, 30.0), (None, None))
        rows, title = aero.read_cp_reference('ladson', 10.2)
        self.assertIn('6 million', title)
        self.assertTrue(rows and all(len(r) == 2 for r in rows))
        self.assertEqual(aero.read_cp_reference('ladson', 5.0), (None, None))

    def test_polar(self):
        case = self.tmp / 'polar'
        (case / '.solver').mkdir(parents=True)
        sweep, turned = _rows()
        (case / '.solver' / 'stages.json').write_text(json.dumps(sweep))
        (case / '.solver' / 'study.json').write_text(json.dumps(turned))
        rows = aero.records(case)
        self.assertEqual([(r['alpha'], r['source']) for r in rows],
                         [(0.0, '.solver/stages.json'), (4.0, '.solver/stages.json'), (8.0, '.solver/stages.json'), (8.0, '.solver/study.json')])
        out = aero.run_view(case, 'polar', {'reference': 'ladson'}, save='polar_test')
        self.assertTrue(Path(out['saved']['png']).read_bytes().startswith(b'\x89PNG'))
        lines = Path(out['saved']['csv']).read_text().splitlines()
        self.assertEqual(len(lines), 1 + 3)                    # the failed point is left out
        head = lines[0].split(',')
        r4 = dict(zip(head, lines[2].split(',')))
        self.assertAlmostEqual(float(r4['dClPercent']), 100 * (0.45 - 0.4283) / 0.4283, delta=1.0)
        self.assertAlmostEqual(float(r4['dCdPercent']), 100 * (0.0090 - 0.00838) / 0.00838, delta=1.5)
        r0 = dict(zip(head, lines[1].split(',')))
        self.assertEqual(r0['dClPercent'], '')                 # no percentage of a lift near 0
        self.assertEqual(float(r0['yPlusP95']), 0.9)

    def test_angle_and_plane(self):
        m = {'boundaries': {'ff': {'role': 'farField', 'given': 'angle', 'alpha': 6.0, 'alphaPlane': 'xz'}, 'w': {'role': 'wall'}},
             'monitors': {'forcePatches': ['w']}}
        self.assertEqual(aero.far_field(m)[0], 'ff')
        self.assertTrue(aero.is_external(m))
        self.assertEqual((aero.angle_of(m), aero.plane_of(m)), (6.0, 'xz'))
        m['boundaries']['ff'] = {'role': 'farField', 'given': 'vector', 'velocity': [10.0, 10.0 * math.tan(math.radians(3)), 0.0]}
        self.assertAlmostEqual(aero.angle_of(m), 3.0, places=9)
        self.assertFalse(aero.is_external({'boundaries': {'inlet': {'role': 'velocityInlet'}}, 'monitors': {'forcePatches': ['w']}}))


class Study(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.tmp = Path(tempfile.mkdtemp(prefix='test_study_'))

    @classmethod
    def tearDownClass(cls):
        shutil.rmtree(cls.tmp, ignore_errors=True)

    def test_angles(self):
        self.assertEqual(study.parse_angles('0, 4 8;10'), [0.0, 4.0, 8.0, 10.0])
        self.assertEqual(study.parse_angles([0, -2.5]), [0.0, -2.5])
        for bad in ('', 'a', '0 0', '95'):
            with self.assertRaises(study.StudyError):
                study.parse_angles(bad)
        self.assertEqual([study.angle_name(a) for a in (4, -2, 10.5)], ['a4', 'a-2', 'a10.5'])

    def test_angle_model(self):
        m = {'boundaries': {'ff': {'role': 'farField', 'given': 'vector', 'velocity': [30.0, 40.0, 0.0]}},
             'monitors': {'dragDirection': [0, 1, 0], 'liftDirection': [1, 0, 0]},
             'run': {'iterations': 3000, 'writeEvery': 100, 'staged': True, 'sweep': True}}
        a = study.angle_model(m, 'ff')
        b = a['boundaries']['ff']
        self.assertEqual((b['given'], b['alpha'], b['speed']), ('angle', 0.0, 50.0))
        self.assertEqual(b['velocity'], [50.0, 0.0, 0.0])
        self.assertEqual((a['monitors']['dragDirection'], a['monitors']['liftDirection']), ([1.0, 0.0, 0.0], [0.0, 1.0, 0.0]))
        self.assertEqual((a['run']['staged'], a['run']['sweep'], a['run']['writeEvery']), (False, False, 3000))
        self.assertEqual(m['boundaries']['ff']['given'], 'vector')     # the case's own setup is not changed

    def test_turned_surface(self):
        import surface as G
        case = self.tmp / 'turn'
        (case / 'system').mkdir(parents=True)
        (case / 'constant' / 'triSurface').mkdir(parents=True)
        g = G.Model(np.zeros((0, 3)), np.zeros((0, 3), int), np.zeros(0, int), [])
        g.op_add_airfoil(code='0012', chord=1.0, z0=-0.05, z1=0.05, points=80)
        g.op_add_cylinder(p0=[0.25, 0, -0.05], p1=[0.25, 0, 0.05], radius=20.0, name='farfield', ends=['side1', 'side2'], segments=90)
        g.write(case / 'constant' / 'triSurface' / 's.fms')
        (case / 'system' / 'meshDict').write_text('surfaceFile "constant/triSurface/s.fms";\nmaxCellSize 1;\n')
        info = {'pivot': [0.25, 0.0, 0.0], 'axis': study.axis_of({'boundaries': {}, 'monitors': {'liftDirection': [0, 1, 0]}}).tolist()}
        t = study.turned_surface(case, 10.0, info)
        names = [q['name'] for q in t.patches]
        P, T, R = np.array(t.P), np.array(t.T), np.array(t.R)
        wall = P[np.unique(T[np.isin(R, [names.index('upper'), names.index('lower')])])]
        nose = wall[np.argmin(wall[:, 0])]
        self.assertGreater(nose[1], 0.03)                       # nose up
        ff = P[np.unique(T[R == names.index('farfield')])]
        r = np.hypot(ff[:, 0] - 0.25, ff[:, 1])
        self.assertLess(np.ptp(r), 1e-9 * 20)                     # the disk stays round about the axis


    def test_turned_surface_keeps_z(self):
        # the turn about z leaves every z coordinate as it was, bit for bit: the side planes stay exactly planar
        import surface as G
        case = self.tmp / 'turnz'
        (case / 'system').mkdir(parents=True)
        (case / 'constant' / 'triSurface').mkdir(parents=True)
        g = G.Model(np.zeros((0, 3)), np.zeros((0, 3), int), np.zeros(0, int), [])
        g.op_add_airfoil(code='0012', chord=1.0, z0=-0.015625, z1=0.015625, points=80)
        g.op_add_cylinder(p0=[0.25, 0, -0.015625], p1=[0.25, 0, 0.015625], radius=500.0, name='farfield', ends=['side1', 'side2'], segments=90)
        g.write(case / 'constant' / 'triSurface' / 's.fms')
        (case / 'system' / 'meshDict').write_text('surfaceFile "constant/triSurface/s.fms";\nmaxCellSize 1;\n')
        info = {'pivot': [0.25, 0.0, 0.0], 'axis': [0.0, 0.0, -1.0]}
        import remesh
        _, g0 = remesh.surface_of(case)
        for a in (4.0, 12.0):
            t = study.turned_surface(case, a, info)
            self.assertTrue(np.array_equal(np.array(t.P)[:, 2], np.array(g0.P)[:, 2]))

    def test_usable(self):
        # G41: only a settled run with finite coefficients and a positive friction drag is kept and started from
        good = {'converged': True, 'aero': {'Cl': 0.86, 'Cd': 0.0108, 'CdFriction': 0.0062}}
        self.assertTrue(study.usable(good))
        self.assertFalse(study.usable(dict(good, converged=False)))                      # the iteration cap
        self.assertFalse(study.usable(dict(good, failed=True)))                          # diverged
        self.assertFalse(study.usable({'converged': True, 'aero': {'Cl': 1.24, 'Cd': 0.179, 'CdFriction': -0.011}}))   # 8 deg, cold start
        self.assertFalse(study.usable({'converged': True, 'aero': {'Cl': float('nan'), 'Cd': 0.01, 'CdFriction': 0.006}}))
        self.assertFalse(study.usable({'converged': True}))

    def test_internal_field(self):
        # the start of an angle is mapped from the cell values of the angle before: ascii, binary and uniform fields
        import struct
        head = 'FoamFile\n{\n    format      %s;\n    arch        "LSB;label=32;scalar=64";\n    class       volVectorField;\n}\n'
        d = self.tmp / 'fields'
        d.mkdir(exist_ok=True)
        (d / 'Ua').write_text(head % 'ascii' + 'internalField   nonuniform List<vector> \n2\n(\n(1 2 3)\n(4 5 6e-1)\n)\n;\nboundaryField\n{\n}\n')
        (d / 'Ub').write_bytes((head % 'binary').encode() + b'internalField   nonuniform List<vector> 2(' + struct.pack('<6d', 1, 2, 3, 4, 5, 0.6)
                               + b');\nboundaryField\n{\n}\n')
        (d / 'pu').write_text(head % 'ascii' + 'internalField   uniform 0.5;\nboundaryField\n{\n}\n')
        want = np.array([[1, 2, 3], [4, 5, 0.6]])
        self.assertTrue(np.allclose(study.internal_field(d / 'Ua', 2), want))
        self.assertTrue(np.allclose(study.internal_field(d / 'Ub', 2), want))
        self.assertTrue(np.allclose(study.internal_field(d / 'pu', 3), [0.5, 0.5, 0.5]))
        with self.assertRaises(ValueError):
            study.internal_field(d / 'Ua', 3)
        # and a list written back is read again
        (d / 'Uc').write_text(head % 'ascii' + 'internalField   ' + study._ascii_list(want) + ';\nboundaryField\n{\n}\n')
        self.assertTrue(np.allclose(study.internal_field(d / 'Uc', 2), want))

    def test_layer_audit(self):
        # columns left with few layers are counted from the mesher's last placement audit (the layer report's medians
        # hide them)
        d = self.tmp / 'audit'
        d.mkdir(exist_ok=True)
        (d / 'log.cartesianMesh').write_text(
            'CFMITCH V5.4 PLACEMENT AUDIT: audited=7140 layers1=0 layers2to3=0 layers4to6=0 layers7to9=0 layers10to13=0 layers14=0 layersGt14=7140\n'
            'CFMITCH V5.4 PLACEMENT AUDIT: audited=7140 invalid=0 layers1=3 layers2to3=9 layers4to6=13 layers7to9=38 layers10to13=67 layers14=0 layersGt14=7010 minHair=0.0002\n')
        self.assertEqual(study.layer_audit(d), {'columns': 7140, 'under10': 63, 'single': 3})
        self.assertIsNone(study.layer_audit(self.tmp / 'nowhere'))

    def test_killed_study_is_not_running(self):
        # a study process killed while the server runs is a zombie until reaped: not alive
        p = subprocess.Popen([sys.executable, '-c', 'pass'])
        t0 = time.time()
        while time.time() - t0 < 10 and 'Z' not in Path('/proc/%d/status' % p.pid).read_text().split('State:')[1][:4]:
            time.sleep(0.05)
        self.assertFalse(study._alive(p.pid))
        p.wait()
        self.assertTrue(study._alive(os.getpid()))


class Airfoil(unittest.TestCase):
    def test_closed_and_shape(self):
        import surface as G
        g = G.Model(np.zeros((0, 3)), np.zeros((0, 3), int), np.zeros(0, int), [])
        g.op_add_airfoil(code='0012', chord=2.0, z0=0.0, z1=0.5, alpha=0.0, points=100)
        P = np.array(g.P)
        self.assertAlmostEqual(np.ptp(P[:, 0]), 2.0, places=6)
        self.assertAlmostEqual(np.ptp(P[:, 1]), 0.12 * 2.0, delta=0.002)
        self.assertEqual(sorted(q['name'] for q in g.patches), ['lower', 'tip', 'upper'])
        rep = g.checks()
        self.assertEqual((rep['openEdges'], rep['nonManifoldEdges'], rep['degenerateTriangles']), (0, 0, 0))
        h = G.Model(np.zeros((0, 3)), np.zeros((0, 3), int), np.zeros(0, int), [])
        h.op_add_airfoil(code='0012', chord=1.0, alpha=8.0, pivot=0.25)
        Q = np.array(h.P)
        self.assertAlmostEqual(Q[np.argmin(Q[:, 0]), 1], 0.25 * math.sin(math.radians(8)), delta=0.002)   # nose up 8 degrees about c/4


if __name__ == '__main__':
    unittest.main()
