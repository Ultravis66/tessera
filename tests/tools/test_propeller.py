#!/usr/bin/env python3
# SPDX-License-Identifier: GPL-3.0-or-later
"""tools/post/propeller.py, the turn-based run control and recording of tools/solver/setup.py, the video writers of
tools/post/stitch.py and tools/post/video.py, without OpenFOAM or the mesher:

    python3 tests/tools/test_propeller.py        (or python3 -m unittest tests/tools/test_propeller.py)

Checked:
  - J, KT, 10KQ and eta0 of the published marine propeller (D 0.72 m, 401.07 rpm, 2 m/s, water; 4506 N, 735 N m
    give J 0.4155, KT 0.3753, 10KQ 0.850, eta0 0.292); no speed of turning or no diameter refused
  - thrust against the stream and torque about the axis from the force records: signs (a propeller turning
    positively about +x pushes the water along +x: force on it along -x, moment about +x negative), the moment moved
    from the records' centre to the axis point, a negative speed of turning
  - the averaging window: the last revolution of a transient run, the last tenth of a steady one, a given window;
    the running mean of a sine over one period is its mean
  - the reference: the CSV of the repository (two rows at one J, averaged), a CSV with KQ instead of 10KQ and no
    eta (eta computed), interpolation between points, nothing outside
  - the open-water curve from recorded rows (.solver/stages.json: the points only) with the differences to the
    reference, PNG and CSV saved into <case>/pictures/
  - run control from the turn: the time step from degrees per step, the end time from revolutions; recording every
    so many degrees in whole time steps (or as solution time when the step adapts)
  - the start from another case: its internal fields with this case's boundary entries; another mesh refused
  - the automatic gradient scheme: Gauss linear for a rotor joined to a stator (tools/solver/sliding.py), least
    squares for one incompressible mesh; the run status names the cause and remedy of a floating-point exception
    in leastSquaresVectors (tools/solver/crash_hints.py)
  - the Motion-JPEG AVI written without ffmpeg: RIFF header, frame count, index; the video command and names
The files are written under a temporary folder that is removed at the end."""
import json
import math
import shutil
import struct
import sys
import tempfile
import types
import unittest
from pathlib import Path

import numpy as np

REPO = Path(__file__).resolve().parents[2]
for d in ('tools/post', 'tools/solver'):
    sys.path.insert(0, str(REPO / d))
import propeller as P  # noqa: E402
import setup as S  # noqa: E402
import stitch  # noqa: E402
import video  # noqa: E402

PUBLISHED = {'diameter': 0.72, 'rpm': 401.07, 'speed': 2.0, 'density': 1000.0}


def _settings(**kw):
    s = {'patches': ['Propeller'], 'axis': np.array([1.0, 0, 0]), 'origin': np.zeros(3), 'flowDirection': np.array([1.0, 0, 0]),
         'transient': False, 'window': None, 'from': {}}
    s.update(PUBLISHED)
    s.update(kw)
    return s


class Numbers(unittest.TestCase):
    def test_published_point(self):
        c = P.coefficients(4506.0, 735.0, _settings())
        self.assertAlmostEqual(c['J'], 0.4155, places=3)
        self.assertAlmostEqual(c['KT'], 0.3753, places=3)
        self.assertAlmostEqual(c['tenKQ'], 0.8502, places=3)
        self.assertAlmostEqual(c['eta0'], 0.2919, places=3)
        with self.assertRaises(P.PropellerError):
            P.coefficients(1.0, 1.0, _settings(rpm=0))
        with self.assertRaises(P.PropellerError):
            P.coefficients(1.0, 1.0, _settings(diameter=None))

    def test_signs_and_moment_point(self):
        import run as R
        rec = {'time': [1.0, 2.0], 'Fx': [-4506.0, -4506.0], 'Fy': [0.0, 100.0], 'Fz': [0.0, 0.0],
               'Mx': [-735.0, -735.0], 'My': [0.0, 0.0], 'Mz': [0.0, 0.0], 'patches': ['Propeller'], 'origin': [0.0, 0.0, 0.0]}
        old = R.monitors
        R.monitors = lambda case, model, max_points=None: {'forces': rec}
        try:
            t, T, Q, F, M = P._series('.', {'monitors': {}}, _settings())
            self.assertEqual(list(T), [4506.0, 4506.0])
            self.assertEqual(list(Q), [735.0, 735.0])
            # about the point (0 0 -1) instead of the records' centre: the side force adds (C - O) x F = (0 0 1) x (0 100 0)
            t, T, Q, F, M = P._series('.', {'monitors': {}}, _settings(origin=np.array([0.0, 0.0, -1.0])))
            self.assertAlmostEqual(M[1][0], -735.0 - 100.0)
            # turning the other way: the torque the shaft gives has the other sign about +x
            t, T, Q, F, M = P._series('.', {'monitors': {}}, _settings(rpm=-401.07))
            self.assertEqual(list(Q), [-735.0, -735.0])
        finally:
            R.monitors = old

    def test_window_and_running_mean(self):
        t = np.linspace(0.0, 0.5, 501)
        s = _settings(transient=True)
        idx = P.window_of(t, s)
        self.assertAlmostEqual(t[idx[-1]] - t[idx[0]], 60.0 / 401.07, places=2)
        steady = np.arange(1.0, 101.0)
        self.assertEqual(len(P.window_of(steady, _settings())), 10)                 # iterations 91..100 (the last tenth of 99)
        self.assertEqual(len(P.window_of(steady, _settings(window=4))), 5)
        period = 60.0 / 401.07
        y = 3.0 + np.sin(2 * math.pi * t / period)
        m = P.running_mean(t, y, period)
        self.assertAlmostEqual(m[-1], 3.0, places=2)
        self.assertEqual(m[0], y[0])


class Reference(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.tmp = Path(tempfile.mkdtemp(prefix='test_propeller_'))

    @classmethod
    def tearDownClass(cls):
        shutil.rmtree(cls.tmp, ignore_errors=True)

    def test_repository_reference(self):
        ref = P.read_reference('marine')
        self.assertEqual(len(ref['rows']), 2)
        self.assertTrue(ref['notes'])
        kt, tkq, eta = P.reference_at(ref, 0.4155)
        self.assertAlmostEqual(kt, (0.3753 + 0.3764) / 2, places=6)
        self.assertAlmostEqual(tkq, 0.8502, places=6)
        self.assertEqual(P.reference_at(ref, 0.6), (None, None, None))

    def test_kq_file_and_interpolation(self):
        f = self.tmp / 'owc.csv'
        f.write_text('# a test curve\nJ;KT;KQ\n0.2;0.40;0.050\n0.6;0.20;0.030\n')
        ref = P.read_reference(f)
        self.assertAlmostEqual(ref['rows'][0]['tenKQ'], 0.5)
        self.assertAlmostEqual(ref['rows'][0]['eta'], 0.2 * 0.40 / (2 * math.pi * 0.050))
        kt, tkq, eta = P.reference_at(ref, 0.4)
        self.assertAlmostEqual(kt, 0.30)
        self.assertAlmostEqual(tkq, 0.40)
        with self.assertRaises(P.PropellerError):
            P.read_reference(self.tmp / 'missing.csv')

    def test_curve_from_records(self):
        case = self.tmp / 'sweep'
        (case / '.solver').mkdir(parents=True)
        rows = [{'index': 1, 'kind': 'stage', 'label': 'stage 1', 'propeller': {'J': 0.1, 'KT': 9.0, 'tenKQ': 9.0, 'eta0': 0.1}},
                {'index': 2, 'kind': 'point', 'label': 'point 1', 'converged': True,
                 'propeller': {'J': 0.4155, 'KT': 0.36, 'tenKQ': 0.84, 'eta0': 0.283, 'thrust': 4320.0, 'torque': 726.0}},
                {'index': 3, 'kind': 'point', 'label': 'point 2', 'converged': False,
                 'propeller': {'J': 0.30, 'KT': 0.42, 'tenKQ': 0.93, 'eta0': 0.216}}]
        (case / '.solver' / 'stages.json').write_text(json.dumps({'rows': rows}))
        got = P.records(case)
        self.assertEqual([r['J'] for r in got], [0.30, 0.4155])                       # the points only, in order of J
        out = P.run_view(case, 'curve', {'reference': 'marine'}, save='owc')
        r = next(x for x in out['rows'] if abs(x['J'] - 0.4155) < 1e-9)
        self.assertAlmostEqual(r['dKTPercent'], 100 * (0.36 - 0.37585) / 0.37585, places=6)
        self.assertIsNone(next(x for x in out['rows'] if x['J'] == 0.30)['KTRef'])    # outside the reference
        self.assertTrue((case / 'pictures' / 'owc.png').read_bytes().startswith(b'\x89PNG'))
        self.assertIn('dKTPercent', (case / 'pictures' / 'owc.csv').read_text().splitlines()[0])


def _model(**run):
    m = {'physics': {'rotation': True, 'rotationMethod': 'slidingMesh', 'rotationRpm': 401.07, 'rotationMotion': 'steady',
                     'time': 'transient'},
         'run': {'deltaT': 0.001, 'endTime': 1.0, 'adjustTimeStep': True, 'degreesPerStep': 0, 'revolutions': 0}}
    m['run'].update(run)
    return m


class TurnControl(unittest.TestCase):
    def test_turn_steps(self):
        m = _model(degreesPerStep=2, revolutions=3)
        S.turn_steps(m)
        self.assertAlmostEqual(m['run']['deltaT'], 2.0 / (6 * 401.07), places=8)
        self.assertFalse(m['run']['adjustTimeStep'])
        self.assertAlmostEqual(m['run']['endTime'], 3 * 60.0 / 401.07, places=7)
        m = _model()
        S.turn_steps(m)
        self.assertEqual((m['run']['deltaT'], m['run']['endTime']), (0.001, 1.0))     # nothing given: unchanged

    def test_record_every_degrees(self):
        ctx = types.SimpleNamespace(iterating=False, m=_model(degreesPerStep=2, adjustTimeStep=False))
        self.assertEqual(S.scene_control(ctx, {'every': 'degrees', 'degrees': 10}), ('timeStep', 5))
        self.assertEqual(S.scene_control(ctx, {'every': 'degrees', 'degrees': 3}), ('timeStep', 2))
        ctx = types.SimpleNamespace(iterating=False, m=_model())
        kind, dt = S.scene_control(ctx, {'every': 'degrees', 'degrees': 10})
        self.assertEqual(kind, 'adjustableRunTime')
        self.assertAlmostEqual(dt, 10.0 / (6 * 401.07))
        ctx.m['physics']['rotation'] = False
        self.assertEqual(S.scene_control(ctx, {'every': 'degrees', 'degrees': 10, 'steps': 7}), ('timeStep', 7))

    def test_frame_caption_in_degrees(self):
        import scene_frames as SF
        t = 360.0 / (6 * 401.07)                                        # one revolution at 401.07 rpm
        self.assertEqual(SF.time_text(t, ['0.149600'], False, 401.07), 'rotated 360° (1.00 rev), t = 0.149600 s')
        self.assertEqual(SF.time_text(0.5, ['0.5'], False), 't = 0.5 s')               # nothing turns: the time alone
        self.assertEqual(SF.time_text(1200, [], True, 401.07), 'iteration 1200')        # steady (rotating frame)


class JoinedRotor(unittest.TestCase):
    """Automatic gradient on a rotor joined to a stator, and the monitor's words for a least-squares crash."""
    @classmethod
    def setUpClass(cls):
        cls.tmp = Path(tempfile.mkdtemp(prefix='test_joined_'))

    @classmethod
    def tearDownClass(cls):
        shutil.rmtree(cls.tmp, ignore_errors=True)

    def _ctx(self, name, joined, gradient='auto', compressible=False):
        case = self.tmp / name
        (case / 'system').mkdir(parents=True)
        if joined:     # as tools/solver/sliding.py writes it
            (case / 'system' / 'meshDict').write_text('assembledFrom\n{\n    tool    "tools/solver/sliding.py";\n    stator  "a";\n    rotor   "b";\n}\n')
        else:
            (case / 'system' / 'meshDict').write_text('maxCellSize 0.1;\n')
        return types.SimpleNamespace(case=case, compressible=compressible, m={'numerics': {'gradient': gradient}})

    def test_auto_gradient(self):
        self.assertEqual(S.gradient_choice(self._ctx('single', False)), 'leastSquares')       # incompressible, one mesh
        self.assertEqual(S.gradient_choice(self._ctx('joined', True)), 'gaussLinear')         # rotor + stator: Gauss
        self.assertEqual(S.gradient_choice(self._ctx('comp', False, compressible=True)), 'gaussLinear')
        self.assertEqual(S.gradient_choice(self._ctx('asked', True, gradient='leastSquares')), 'leastSquares')  # asked for
        self.assertFalse(S.joined_rotor_stator(self.tmp / 'nowhere'))

    def test_crash_hint_and_status(self):
        import crash_hints
        import run as R
        case = self.tmp / 'crashed'
        (case / '.solver').mkdir(parents=True)
        log = case / R.LOG
        log.write_text('sigFpe : Enabling floating point exception trapping (FOAM_SIGFPE).\n'
                       '[3] #1  Foam::sigFpe::sigHandler(int) at ??:?\n'
                       '[3] #5  Foam::leastSquaresVectors::calcLeastSquaresVectors() at ??:?\n')
        hint = crash_hints.crash_hint(log)
        self.assertIn('leastSquaresVectors', hint)
        self.assertIn('Gauss linear', hint)
        (case / '.solver' / 'STATUS').write_text('FAILED: the solver stopped with an error. \n')
        st = R.status(case)
        self.assertEqual(st['state'], 'FAILED')
        self.assertEqual(st['hint'], hint)
        self.assertIn('Gradient scheme Gauss linear', st['text'])
        log.write_text('[0] #1  Foam::sigFpe::sigHandler(int) at ??:?\n[0] #4  Foam::GAMGSolver::solve() at ??:?\n')
        self.assertIn('linear solve', crash_hints.crash_hint(log))
        log.write_text('Time = 1\nEnd\n')
        self.assertEqual(crash_hints.crash_hint(log), '')
        self.assertEqual(crash_hints.crash_hint(case / 'missing.log'), '')


FIELD = '''FoamFile
{
    format      ascii;
    class       volVectorField;
    object      U;
}
dimensions      [0 1 -1 0 0 0 0];
internalField   %s;
boundaryField
{
    inlet
    {
        type            %s;
        value           uniform (2 0 0);
    }
    wall
    {
        type            %s;
        value           uniform (0 0 0);
    }
}
'''


def _case(root, name, cells):
    c = root / name
    (c / 'constant' / 'polyMesh').mkdir(parents=True)
    (c / 'constant' / 'polyMesh' / 'owner').write_text('FoamFile\n{\n    note "nPoints:8 nCells:%d nFaces:6 nInternalFaces:0";\n}\n' % cells)
    (c / '0').mkdir()
    return c


class StartFrom(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.tmp = Path(tempfile.mkdtemp(prefix='test_startfrom_'))

    @classmethod
    def tearDownClass(cls):
        shutil.rmtree(cls.tmp, ignore_errors=True)

    def test_fields_taken_boundaries_kept(self):
        src = _case(self.tmp, 'mrf', 2)
        (src / '0' / 'U').write_text(FIELD % ('uniform (0 0 0)', 'fixedValue', 'noSlip'))
        (src / '80').mkdir()
        (src / '80' / 'U').write_text(FIELD % ('nonuniform List<vector> 2((1 0 0) (3 0 0))', 'fixedValue', 'rotatingWallVelocity'))
        here = _case(self.tmp, 'rbm', 2)
        (here / '0' / 'U').write_text(FIELD % ('uniform (0 0 0)', 'fixedValue', 'movingWallVelocity'))
        self.assertEqual(S.start_sources(here), [('mrf', '80', True)])
        taken = S.start_from_case(here, {'initial': {'fromCase': 'mrf'}})
        self.assertEqual(list(taken), ['U'])
        text = (here / '0' / 'U').read_text()
        self.assertIn('(3 0 0)', text)
        self.assertIn('movingWallVelocity', text)
        self.assertNotIn('rotatingWallVelocity', text)
        other = _case(self.tmp, 'fine', 5)
        (other / '0' / 'U').write_text(FIELD % ('uniform (0 0 0)', 'fixedValue', 'noSlip'))
        # another mesh: listed as such, left to the run script (carry.py)
        self.assertEqual(S.start_sources(other), [('mrf', '80', False)])
        self.assertEqual(S.start_from_case(other, {'initial': {'fromCase': 'mrf'}}), {})
        self.assertEqual(S.start_from_case(other, {'initial': {}}), {})


class Video(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.tmp = Path(tempfile.mkdtemp(prefix='test_video_'))

    @classmethod
    def tearDownClass(cls):
        shutil.rmtree(cls.tmp, ignore_errors=True)

    def test_avi(self):
        from PIL import Image
        frames = []
        for i in range(6):
            f = self.tmp / ('frame_%04d.png' % (i + 1))
            Image.new('RGB', (61, 40), (40 * i, 100, 200)).save(f)
            frames.append((i + 1, f))
        out = self.tmp / 'clip.avi'
        stitch.write_avi(frames, 12.0, out)
        b = out.read_bytes()
        self.assertEqual((b[:4], b[8:12]), (b'RIFF', b'AVI '))
        self.assertEqual(struct.unpack('<I', b[4:8])[0], len(b) - 8)
        i = b.index(b'avih')
        usec, _, _, _, total = struct.unpack('<5I', b[i + 8:i + 28])
        self.assertEqual((usec, total), (round(1e6 / 12), 6))
        w, h = struct.unpack('<2I', b[i + 40:i + 48])
        self.assertEqual((w % 2, h % 2), (0, 0))
        self.assertEqual(b.count(b'00dc'), 6 + 6)              # the frame chunks and their index entries
        self.assertIn(b'idx1', b)
        self.assertIn(stitch.video_format(), ('mp4', 'avi'))

    def test_command(self):
        cmd = video.command(self.tmp, 'spin', fps=24, results=True, every=2, size='1280x720', bashrc='/x/bashrc')
        self.assertIn('--from-results', cmd)
        self.assertEqual(cmd[cmd.index('--fps') + 1], '24')
        self.assertEqual(cmd[cmd.index('--out') + 1], str(self.tmp / 'pictures' / 'spin'))
        with self.assertRaises(video.VideoError):
            video.command(self.tmp, 'spin', fps=0)
        with self.assertRaises(video.VideoError):
            video.command(self.tmp, 'spin', size='big')
        with self.assertRaises(video.VideoError):
            video._name('9lives')
        self.assertEqual(video._name('my view'), 'my_view')
        st = video.status(self.tmp, 'spin')
        self.assertEqual((st['frames'], st['running'], st['videos']), (0, False, {}))


if __name__ == '__main__':
    unittest.main(verbosity=2)
