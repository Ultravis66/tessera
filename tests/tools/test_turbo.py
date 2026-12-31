#!/usr/bin/env python3
# SPDX-License-Identifier: GPL-3.0-or-later
"""tools/post/turbo.py on a made-up case with known answers (no OpenFOAM, no mesher):

    python3 tests/tools/test_turbo.py        (or python3 -m unittest tests/tools/test_turbo.py)

The case is a 20-degree sector of an annulus (hub r = 1, casing r = 2, z from 0 to 1) of hexahedra, written as a
polyMesh with patches inlet, outlet, hub, shroud, periodic_1, periodic_2, and a flow with uniform p and T, a
uniform axial velocity and solid-body swirl (circumferential velocity c r). Checked:
  - the setup guess: hub, casing, inflow, outflow, sector angle, axial direction
  - the pitch averages of the meridional view: the swirl c r and the axial velocity in every inner bin
  - unrolling a constant-span surface to (axial position, r theta) keeps its area
  - the performance numbers: the mass flow of the whole wheel (rho u_a times the annulus area of the polygonal
    sector times the sector count), total ratios 1 at uniform totals
  - the reference CSV reader and its column matching; the operating points read from several layouts
  - run_view (the GUI's and the assistant's entry): PNG, CSV, saving into <case>/pictures/; camera views
  - the .xlsx reference reader (sheet and table by name), the total-pressure loss (none at uniform statics), planes
    across the axis, the 3D layer payloads of these quantities (a plane cut at its place, the relative speed), and
    the blade-only views refusing a case without blades
The case is written under a temporary folder (TMPDIR) that is removed at the end."""
import json
import math
import shutil
import sys
import tempfile
import unittest
from pathlib import Path

import numpy as np

REPO = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(REPO / 'tools' / 'post'))
import turbo  # noqa: E402

R1, R2, LZ, SECTOR = 1.0, 2.0, 1.0, 20.0
NR, NT, NZ = 6, 16, 10
P0, T0, UA, SWIRL = 100000.0, 300.0, 50.0, 30.0        # Pa, K, m/s, (m/s)/m


def _header(cls, obj):
    return ('FoamFile\n{\n    version 2.0;\n    format ascii;\n    class %s;\n    location "constant/polyMesh";\n'
            '    object %s;\n}\n' % (cls, obj))


def write_annulus(case):
    """A hexahedral sector of an annulus, its faces ordered as OpenFOAM wants (internal faces upper-triangular,
    then the patches), each face's normal from its owner to its neighbour (outwards on the boundary)."""
    pm = case / 'constant' / 'polyMesh'
    pm.mkdir(parents=True)
    r = np.linspace(R1, R2, NR + 1)
    t = np.radians(np.linspace(0.0, SECTOR, NT + 1))
    z = np.linspace(0.0, LZ, NZ + 1)
    pid = lambda i, j, k: (k * (NT + 1) + j) * (NR + 1) + i
    P = np.array([[r[i] * math.cos(t[j]), r[i] * math.sin(t[j]), z[k]] for k in range(NZ + 1) for j in range(NT + 1) for i in range(NR + 1)])
    cid = lambda i, j, k: (k * NT + j) * NR + i
    ncell = NR * NT * NZ
    centre = np.zeros((ncell, 3))
    for k in range(NZ):
        for j in range(NT):
            for i in range(NR):
                cs = [pid(i + a, j + b, k + c) for a in (0, 1) for b in (0, 1) for c in (0, 1)]
                centre[cid(i, j, k)] = P[cs].mean(0)
    internal, patches = [], {n: [] for n in ('inlet', 'outlet', 'hub', 'shroud', 'periodic_1', 'periodic_2')}

    def orient(f, inside, outside_point):
        n = np.cross(P[f[1]] - P[f[0]], P[f[2]] - P[f[0]])
        return f if np.dot(n, outside_point - centre[inside]) > 0 else f[::-1]

    for k in range(NZ):
        for j in range(NT):
            for i in range(NR):
                c = cid(i, j, k)
                # +r face
                f = [pid(i + 1, j, k), pid(i + 1, j + 1, k), pid(i + 1, j + 1, k + 1), pid(i + 1, j, k + 1)]
                fc = P[f].mean(0)
                if i + 1 < NR:
                    internal.append((c, cid(i + 1, j, k), orient(f, c, fc)))
                else:
                    patches['shroud'].append((c, orient(f, c, fc)))
                if i == 0:
                    f0 = [pid(0, j, k), pid(0, j + 1, k), pid(0, j + 1, k + 1), pid(0, j, k + 1)]
                    patches['hub'].append((c, orient(f0, c, P[f0].mean(0))))
                # +theta face
                f = [pid(i, j + 1, k), pid(i + 1, j + 1, k), pid(i + 1, j + 1, k + 1), pid(i, j + 1, k + 1)]
                fc = P[f].mean(0)
                if j + 1 < NT:
                    internal.append((c, cid(i, j + 1, k), orient(f, c, fc)))
                else:
                    patches['periodic_2'].append((c, orient(f, c, fc)))
                if j == 0:
                    f0 = [pid(i, 0, k), pid(i + 1, 0, k), pid(i + 1, 0, k + 1), pid(i, 0, k + 1)]
                    patches['periodic_1'].append((c, orient(f0, c, P[f0].mean(0))))
                # +z face
                f = [pid(i, j, k + 1), pid(i + 1, j, k + 1), pid(i + 1, j + 1, k + 1), pid(i, j + 1, k + 1)]
                fc = P[f].mean(0)
                if k + 1 < NZ:
                    internal.append((c, cid(i, j, k + 1), orient(f, c, fc)))
                else:
                    patches['outlet'].append((c, orient(f, c, fc)))
                if k == 0:
                    f0 = [pid(i, j, 0), pid(i + 1, j, 0), pid(i + 1, j + 1, 0), pid(i, j + 1, 0)]
                    patches['inlet'].append((c, orient(f0, c, P[f0].mean(0))))
    internal.sort(key=lambda x: (x[0], x[1]))
    faces = [f for _, _, f in internal]
    owner = [o for o, _, _ in internal]
    nei = [n for _, n, _ in internal]
    bnd = []
    for name, lst in patches.items():
        bnd.append((name, len(faces), len(lst)))
        faces += [f for _, f in lst]
        owner += [o for o, _ in lst]
    (pm / 'points').write_text(_header('vectorField', 'points') + '%d\n(\n%s\n)\n' % (len(P), '\n'.join('(%.12g %.12g %.12g)' % tuple(p) for p in P)))
    (pm / 'faces').write_text(_header('faceList', 'faces') + '%d\n(\n%s\n)\n' % (len(faces), '\n'.join('4(%s)' % ' '.join(map(str, f)) for f in faces)))
    note = 'nPoints:%d  nCells:%d  nFaces:%d  nInternalFaces:%d' % (len(P), ncell, len(faces), len(internal))
    (pm / 'owner').write_text(_header('labelList', 'owner').replace('    object owner;', '    note "%s";\n    object owner;' % note)
                              + '%d\n(\n%s\n)\n' % (len(owner), '\n'.join(map(str, owner))))
    (pm / 'neighbour').write_text(_header('labelList', 'neighbour').replace('    object neighbour;', '    note "%s";\n    object neighbour;' % note)
                                  + '%d\n(\n%s\n)\n' % (len(nei), '\n'.join(map(str, nei))))
    types = {'inlet': 'patch', 'outlet': 'patch', 'hub': 'wall', 'shroud': 'wall', 'periodic_1': 'patch', 'periodic_2': 'patch'}
    (pm / 'boundary').write_text(_header('polyBoundaryMesh', 'boundary') + '%d\n(\n%s)\n' % (len(bnd), ''.join(
        '    %s\n    {\n        type %s;\n        nFaces %d;\n        startFace %d;\n    }\n' % (n, types[n], cnt, st) for n, st, cnt in bnd)))
    return centre


def write_flow(case, centre, time='100'):
    d = case / time
    d.mkdir()
    x, y = centre[:, 0], centre[:, 1]
    rr = np.hypot(x, y)
    ut = SWIRL * rr                                      # solid-body swirl, positive about +z
    U = np.stack([-ut * y / rr, ut * x / rr, np.full(len(rr), UA)], 1)

    def field(name, cls, internal):
        return ('FoamFile\n{\n    version 2.0;\n    format ascii;\n    class %s;\n    object %s;\n}\ndimensions [0 0 0 0 0 0 0];\n'
                'internalField %s;\nboundaryField\n{\n    ".*"\n    {\n        type zeroGradient;\n    }\n}\n' % (cls, name, internal))
    (d / 'U').write_text(field('U', 'volVectorField', 'nonuniform List<vector>\n%d\n(\n%s\n)\n' % (
        len(U), '\n'.join('(%.12g %.12g %.12g)' % tuple(u) for u in U))))
    (d / 'p').write_text(field('p', 'volScalarField', 'uniform %g' % P0))
    (d / 'T').write_text(field('T', 'volScalarField', 'uniform %g' % T0))


class TurboOnAnnulus(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.tmp = Path(tempfile.mkdtemp(prefix='turbo_test_'))
        cls.case = cls.tmp / 'annulus'
        (cls.case / 'system').mkdir(parents=True)
        (cls.case / 'system' / 'solverSetup.json').write_text(json.dumps({'physics': {
            'flow': 'compressible', 'molWeight': 28.96, 'Cp': 1005.0,
            'rotation': True, 'rotationRpm': 1000.0, 'rotationAxis': [0, 0, 1], 'rotationOrigin': [0, 0, 0]}}))
        cls.centre = write_annulus(cls.case)
        write_flow(cls.case, cls.centre)
        cls.R = 8314.462618 / 28.96

    @classmethod
    def tearDownClass(cls):
        shutil.rmtree(cls.tmp, ignore_errors=True)

    def test_setup_guess(self):
        s = turbo.setup(self.case)
        self.assertEqual(s['hub'], ['hub'])
        self.assertEqual(s['casing'], ['shroud'])
        self.assertEqual(s['inflow'], ['inlet'])
        self.assertEqual(s['outflow'], ['outlet'])
        self.assertAlmostEqual(float(s['sectorAngle']), SECTOR, places=3)
        self.assertEqual(s['sectors'], 18)
        self.assertGreater(s['axialDirection'][2], 0.99)        # inflow at z = 0, outflow at z = 1

    def test_pitch_average_swirl(self):
        F = turbo.flow_of(self.case)
        ae, re_, avg = turbo.pitch_average(F, ['Ut', 'Ua'])
        ac, rc = 0.5 * (ae[1:] + ae[:-1]), 0.5 * (re_[1:] + re_[:-1])
        inner_a = (ac > 0.15) & (ac < 0.85)
        inner_r = (rc > R1 + 0.2) & (rc < R2 - 0.2)
        # A cell's value holds over its radial extent: a bin well inside a ring of cells has that ring's value,
        # the swirl at the cells' centres (a little inside the mid radius: the cosine of half a cell's angle).
        dr = (R2 - R1) / NR
        ring = np.floor((rc - R1) / dr)
        rcell = (R1 + (ring + 0.5) * dr) * math.cos(math.radians(SECTOR / NT / 2))
        well = inner_r & (np.abs(rc - (R1 + (ring + 0.5) * dr)) < 0.25 * dr)
        self.assertGreater(well.sum(), NR - 2)
        ut = avg['Ut'][np.ix_(inner_a, well)]
        expect = SWIRL * rcell[well][None, :] * np.ones((inner_a.sum(), 1))
        # (in the rotation direction: the swirl turns with the rotor, about +z)
        ok = np.isfinite(ut)
        self.assertGreater(ok.mean(), 0.9)
        np.testing.assert_allclose(ut[ok], expect[ok], rtol=2e-3)
        # and between the rings the average goes from one ring's value to the next (never outside them)
        allr = avg['Ut'][np.ix_(inner_a, inner_r)]
        lo, hi = SWIRL * (R1 + 0.5 * dr) * 0.99, SWIRL * (R2 - 0.5 * dr) * 1.01
        self.assertTrue(np.all((allr[np.isfinite(allr)] > lo) & (allr[np.isfinite(allr)] < hi)))
        ua = avg['Ua'][np.ix_(inner_a, inner_r)]
        np.testing.assert_allclose(ua[np.isfinite(ua)], UA, rtol=1e-9)

    def test_unrolled_area(self):
        md = turbo.mesh_of(self.case)
        s = turbo.setup(self.case)
        fr = turbo.frame_of(s)
        for span in (0.25, 0.5, 0.8):
            cut = turbo.span_cut(self.case, md, s, span)
            a, r, t = fr.coords(cut.points())
            y = r * t
            p0, p1, p2 = cut.tri[:, 0], cut.tri[:, 1], cut.tri[:, 2]
            area = 0.5 * np.abs((a[p1] - a[p0]) * (y[p2] - y[p0]) - (a[p2] - a[p0]) * (y[p1] - y[p0])).sum()
            rs = R1 + span * (R2 - R1)
            expect = LZ * rs * math.radians(SECTOR)
            self.assertAlmostEqual(area / expect, 1.0, delta=2e-3, msg='span %g' % span)

    def test_performance(self):
        p = turbo.performance(self.case, {})
        rho = P0 / (self.R * T0)
        dt = math.radians(SECTOR / NT)
        area = NT * 0.5 * math.sin(dt) * (R2 ** 2 - R1 ** 2)       # the polygonal sector
        self.assertAlmostEqual(p['massFlowSector'] / (rho * UA * area), 1.0, places=6)
        self.assertAlmostEqual(p['massFlow'] / (18 * rho * UA * area), 1.0, places=6)
        self.assertAlmostEqual(p['imbalance'], 0.0, places=9)
        self.assertAlmostEqual(p['totalPressureRatio'], 1.0, places=9)
        self.assertAlmostEqual(p['totalTemperatureRatio'], 1.0, places=9)
        self.assertIsNone(p['efficiency'])
        for k in ('massFlow', 'totalPressureRatio', 'totalTemperatureRatio', 'efficiency', 'time'):
            self.assertIn(k, p)

    def test_run_view_and_saving(self):
        out = turbo.run_view(self.case, 'meridional', {'quantities': ['Ut']}, save='mer test')
        self.assertTrue(out['png'])
        self.assertIn('a_m', out['csv'].splitlines()[0] if out['csv'] else 'a_m')
        png = Path(out['saved']['png'])
        self.assertEqual(png.parent, self.case / 'pictures')
        self.assertTrue(png.read_bytes().startswith(b'\x89PNG'))
        self.assertTrue(Path(out['saved']['csv']).exists())
        with self.assertRaises(turbo.TurboError):
            turbo.run_view(self.case, 'nonsense')
        with self.assertRaises(turbo.TurboError):
            turbo.save_files(self.case, 'x', png=b'not a png')
        self.assertEqual(turbo.safe_name('../../etc/passwd.png'), '_.._etc_passwd')
        v = turbo.save_view(self.case, 'Side view', {'position': [3, 0, 0.5], 'target': [0, 0, 0.5], 'up': [0, 0, 1], 'fov': 30})
        self.assertEqual(v['Side view']['up'], [0.0, 0.0, 1.0])
        self.assertEqual(turbo.read_views(self.case)['Side view']['fov'], 30.0)
        with self.assertRaises(turbo.TurboError):
            turbo.save_view(self.case, 'bad', {'position': [1, 2]})
        self.assertNotIn('Side view', turbo.save_view(self.case, 'Side view', remove=True))

    def test_reference_csv(self):
        f = self.tmp / 'ref.csv'
        f.write_text('# measured\nspan_percent,total_pressure_ratio,total_temperature_ratio,efficiency\n5,2.1,1.25,0.93\n50,2.0,,0.88\n')
        cols = turbo.read_reference(f)
        self.assertEqual(cols['total_temperature_ratio'], [1.25, None])
        self.assertEqual(turbo._ref_column(cols, *turbo.REF_PR), 'total_pressure_ratio')
        self.assertEqual(turbo._ref_column(cols, *turbo.REF_TR), 'total_temperature_ratio')
        self.assertEqual(turbo._ref_column({'massflow_kg_s': [], 'PR': []}, *turbo.REF_PR), 'PR')

    def test_stage_rows_layouts(self):
        d = self.case / '.solver'
        d.mkdir(exist_ok=True)
        rows = [{'kind': 'point', 'label': 'p = 110 kPa', 'rpm': 17188.7, 'value': 110000.0,
                 'performance': {'massFlow': 20.9, 'totalPressureRatio': 1.92, 'efficiency': 0.845}},
                {'kind': 'point', 'label': 'p = 120 kPa', 'value': 120000.0, 'failed': True, 'performanceError': 'diverged'},
                {'kind': 'stage', 'label': 'ramp', 'massFlow': 20.0}]
        (d / 'stages.json').write_text(json.dumps({'rows': rows}))
        got = turbo.stage_rows(self.case)
        self.assertEqual(len(got['rows']), 3)
        self.assertEqual(got['rows'][0]['backPressure'], 110000.0)
        self.assertEqual(got['rows'][1]['error'], 'diverged')
        self.assertIsNone(got['rows'][2]['totalPressureRatio'])
        out = turbo.speedline(self.case, {})
        self.assertTrue(out['png'])
        # other layouts: a plain list, a dict of dicts
        alt = self.tmp / 'points.json'
        alt.write_text(json.dumps({'a': {'massFlow': 1.0, 'PR': 1.5}, 'b': {'mdot': 2.0, 'pressureRatio': 1.4}}))
        got = turbo.stage_rows(self.case, str(alt))
        self.assertEqual(sorted(r['name'] for r in got['rows']), ['a', 'b'])
        self.assertEqual(sorted(r['massFlow'] for r in got['rows']), [1.0, 2.0])
        alt.write_text(json.dumps([{'massFlow': 3.0, 'totalPressureRatio': 1.2}, 'junk']))
        self.assertEqual(len(turbo.stage_rows(self.case, str(alt))['rows']), 1)
        shutil.rmtree(d)

    def test_reference_xlsx(self):
        # a workbook of two sheets written by hand (the reader uses only the standard library)
        import zipfile
        f = self.tmp / 'ref.xlsx'
        strings = ['notes', 'peak efficiency', 'span', 'pressure ratio', 'choke']
        cell = lambda ref, v: ('<c r="%s" t="s"><v>%d</v></c>' % (ref, strings.index(v)) if isinstance(v, str)
                               else '<c r="%s"><v>%g</v></c>' % (ref, v))
        rows = [[(1, 'A', 'notes')], [(2, 'A', 'choke')], [(3, 'A', 'span'), (3, 'B', 'pressure ratio')], [(4, 'A', 1), (4, 'B', 9)],
                [], [(6, 'A', 'peak efficiency')], [(7, 'A', 'span'), (7, 'B', 'pressure ratio')],
                [(8, 'A', 10), (8, 'B', 2.05)], [(9, 'A', 50)], [(10, 'A', 'notes')]]
        xml = '<worksheet><sheetData>%s</sheetData></worksheet>' % ''.join(
            '<row r="%d">%s</row>' % (i + 1, ''.join(cell('%s%d' % (c, n), v) for n, c, v in r)) for i, r in enumerate(rows))
        with zipfile.ZipFile(f, 'w') as z:
            z.writestr('xl/workbook.xml', '<workbook><sheets><sheet name="first" sheetId="1" r:id="rId1"/>'
                                          '<sheet name="Exit data" sheetId="2" r:id="rId2"/></sheets></workbook>')
            z.writestr('xl/_rels/workbook.xml.rels', '<Relationships><Relationship Id="rId1" Target="worksheets/sheet1.xml"/>'
                                                     '<Relationship Id="rId2" Target="worksheets/sheet2.xml"/></Relationships>')
            z.writestr('xl/sharedStrings.xml', '<sst>%s</sst>' % ''.join('<si><t>%s</t></si>' % s for s in strings))
            z.writestr('xl/worksheets/sheet1.xml', '<worksheet><sheetData></sheetData></worksheet>')
            z.writestr('xl/worksheets/sheet2.xml', xml)
        cols = turbo.read_reference('%s#exit data#Peak efficiency' % f)
        self.assertEqual(cols, {'span': [10.0, 50.0], 'pressure ratio': [2.05, None]})
        # without the heading: the first table of the sheet (rows of numbers up to the first row without any)
        self.assertEqual(turbo.read_reference('%s#Exit data' % f)['pressure ratio'], [9.0])
        with self.assertRaises(turbo.TurboError):
            turbo.read_reference('%s#no such sheet' % f)
        with self.assertRaises(turbo.TurboError):
            turbo.read_reference('%s#exit data#no such table' % f)
        self.assertIn('Exit data', turbo._ref_label({'reference': '%s#Exit data#peak efficiency' % f}))
        self.assertEqual(turbo._ref_label({'reference': str(f), 'referenceLabel': 'NASA'}), 'NASA')

    def test_loss(self):
        # uniform static pressure and temperature: p0 / T0^(g/(g-1)) is the same everywhere, so no loss
        F = turbo.flow_of(self.case)
        self.assertIn('loss', {c['id'] for c in F.catalog()})
        loss = F.get('loss')
        self.assertTrue(np.all(np.isfinite(loss)))
        self.assertLess(np.abs(loss).max(), 1e-3)

    def test_planes(self):
        out = turbo.run_view(self.case, 'planes', {'stations': [0.35, 0.75], 'labels': ['in', ''], 'sectors': 3})
        self.assertTrue(out['png'])
        self.assertEqual(out['quantity'], 'loss')
        self.assertEqual(out['stations'], [0.35, 0.75])
        head, *rows = out['csv'].splitlines()
        self.assertTrue(head.startswith('a_m,x_m,y_m,z_m,loss'))
        self.assertEqual(sorted({float(r.split(',')[0]) for r in rows}), [0.35, 0.75])
        with self.assertRaises(turbo.TurboError):
            turbo.planes(self.case, {'stations': [0.5], 'quantity': 'nonsense'})

    def test_layer_payloads(self):
        import base64
        sys.path.insert(0, str(REPO / 'gui'))
        cut = turbo.layer(self.case, None, 'slice', 'W', origin=[0, 0, 0.55], normal=[0, 0, 1])
        self.assertEqual(len(cut), 1)
        P = np.frombuffer(base64.b64decode(cut[0]['positions']), np.float32).reshape(-1, 3)
        np.testing.assert_allclose(P[:, 2], 0.55, atol=1e-6)
        r = np.hypot(P[:, 0], P[:, 1])
        self.assertTrue(np.all((r > R1 - 1e-6) & (r < R2 + 1e-6)))
        self.assertEqual(cut[0]['n'] * 3, len(np.frombuffer(base64.b64decode(cut[0]['index']), np.uint32)))
        # the relative speed: W = U - omega x r (the rotor turns about +z at 1000 rpm)
        w = np.frombuffer(base64.b64decode(cut[0]['scalars']), np.float32)
        om = 1000 * 2 * math.pi / 60
        expect = np.hypot(UA, (SWIRL - om) * r)
        self.assertLess(np.median(np.abs(w - expect) / expect), 0.05)
        hub = turbo.layer(self.case, None, 'patches', 'loss', patches=['hub'])
        self.assertEqual([p['name'] for p in hub], ['hub'])
        with self.assertRaises(turbo.TurboError):
            turbo.layer(self.case, None, 'iso', 'W')
        with self.assertRaises(turbo.TurboError):
            turbo.layer(self.case, None, 'slice', 'nonsense', origin=[0, 0, 0.5], normal=[0, 0, 1])

    def test_blade_views_need_blades(self):
        # the section across a blade and the tip leakage need blades: a plain annulus is refused with a message
        for view in ('section', 'tipleakage'):
            with self.assertRaises(turbo.TurboError, msg=view):
                turbo.run_view(self.case, view, {})
        self.assertIn('section', turbo.VIEWS)
        self.assertIn('planes', turbo.VIEWS)


if __name__ == '__main__':
    unittest.main(verbosity=2)
