#!/usr/bin/env python3
# SPDX-License-Identifier: GPL-3.0-or-later
"""The steady test, the residual stop and Stop/Abort of tools/solver/run.py without OpenFOAM:

    python3 tests/tools/test_solver_stop.py        (or python3 -m unittest tests/tools/test_solver_stop.py)

Checked:
  - G30: with reference values (force coefficients) each coefficient is judged by itself, steady within band_percent of
    its own value or an absolute change: a symmetric section at 0 degrees (lift near zero, wandering by 2e-5) is steady;
    a lift still moving by 2e-4 is not; a drag moving by 3e-5 is not (its tolerance is 1e-5); the tolerances come
    from run.steadyLift / run.steadyDrag. Without reference values the whole force is the scale, as before.
  - G31: with forces monitored and the steady stop on, the solver's own residual stop (residualControl) is left out
  - G42: a second Stop writes the controlDict again and moves its stamp past OpenFOAM's 10 s window, also when it
    says writeNow already; the background re-stamp writes it while the solver runs and the stop stands
  - after Abort .solver/STATUS says STOPPED (it said RUNNING: the run script is killed with the solver)
The files are written under a temporary folder that is removed at the end."""
import json
import os
import shutil
import subprocess
import sys
import tempfile
import time
import unittest
from pathlib import Path

REPO = Path(__file__).resolve().parents[2]
for d in ('tools/solver', 'tools/post'):
    sys.path.insert(0, str(REPO / d))
import run as R  # noqa: E402
import setup as S  # noqa: E402

QA = 0.5 * 1.225 * 88.65 ** 2 * 0.03125


def forces(n, cl, cd, cm=lambda i: 0.0):
    """A total-force history as monitors() gives it (reference values set), drag along x, lift along y."""
    t = list(range(1, n + 1))
    lift = [cl(i) * QA for i in t]
    drag = [cd(i) * QA for i in t]
    return {'time': t, 'drag': drag, 'lift': lift, 'Cd': [d / QA for d in drag], 'Cl': [x / QA for x in lift],
            'Fx': drag, 'Fy': lift, 'Fz': [0.0] * n, 'Mx': [0.0] * n, 'My': [0.0] * n, 'Mz': [cm(i) * QA for i in t],
            'density': 1.225, 'referenceSpeed': 88.65, 'referenceArea': 0.03125, 'referenceLength': 1.0, 'referenceIssue': None}


class Steady(unittest.TestCase):
    def test_zero_lift_is_steady(self):
        # NACA 0012 at 0 degrees: drag settled, lift near zero wandering by 2e-5 (G30: never steady against the drag)
        f = forces(1200, lambda i: 1e-5 * ((i % 7) - 3) / 3, lambda i: 0.0079)
        st = R.steady_state({'forces': f, 'flows': {}}, 500, 0.005)
        self.assertTrue(st['steady'], st)
        # measured the old way (no reference values): the lift's 2e-5 is 0.25 % of the drag -> not steady
        old = dict(f, referenceIssue='no reference')
        self.assertFalse(R.steady_state({'forces': old, 'flows': {}}, 500, 0.005)['steady'])

    def test_moving_coefficients_are_not(self):
        f = forces(1200, lambda i: 0.86 + 4e-7 * i, lambda i: 0.0108)          # lift moves 2e-4 over 500
        st = R.steady_state({'forces': f, 'flows': {}}, 500, 0.005)
        self.assertFalse(st['steady'])
        self.assertEqual(st['worst'][0], 'lift coefficient')
        f = forces(1200, lambda i: 0.86, lambda i: 0.0108 + 6e-8 * i)          # drag moves 3e-5 over 500
        ext = {'external': True}                                                # a body in a far field
        self.assertEqual(R.steady_state({'forces': f, 'flows': {}}, 500, 0.005, coefficient_tolerance=ext)['worst'][0], 'drag coefficient')
        self.assertFalse(R.steady_state({'forces': f, 'flows': {}}, 500, 0.005, coefficient_tolerance=ext)['steady'])
        # a looser drag tolerance (run.steadyDrag) accepts it
        self.assertTrue(R.steady_state({'forces': f, 'flows': {}}, 500, 0.005, coefficient_tolerance={'drag': 5e-5, 'external': True})['steady'])
        # in a duct the force along x may be a small part of the whole: judged against the whole force, as before
        self.assertTrue(R.steady_state({'forces': f, 'flows': {}}, 500, 0.005)['steady'])
        self.assertEqual(R.steady_tolerances({'run': {'steadyLift': 2e-4, 'steadyDrag': 'x'}}), {'lift': 2e-4, 'drag': 1e-5, 'external': False})
        self.assertTrue(R.steady_tolerances({'boundaries': {'ff': {'role': 'farField'}}})['external'])

    def test_far_field_flow_does_not_block(self):
        # the net flow through a far field (in and out across one patch) is noise of about 1e-8 that never settles
        # against its own size; it kept every far-field run of the NACA 0012 study from its steady stop
        f = forces(1200, lambda i: 0.86, lambda i: 0.0108)
        noise = {'farfield': {'time': list(range(1, 1201)), 'massFlow': [1e-8 * ((i * 7919) % 13 - 6) for i in range(1, 1201)]}}
        self.assertTrue(R.steady_state({'forces': f, 'flows': noise}, 500, 0.005)['steady'])
        self.assertFalse(R.flow_is_a_result({'boundaries': {'farfield': {'role': 'farField'}}}))

    def test_short_history(self):
        f = forces(600, lambda i: 0.5, lambda i: 0.01)
        self.assertFalse(R.steady_state({'forces': f, 'flows': {}}, 500, 0.005)['steady'])     # shorter than two windows


class GentleStart(unittest.TestCase):
    """The gentle start's rotation ramp (numerics.rotationRamp): only with the gentle start on, a steady
    incompressible run in a rotating frame; the steady test does not judge the iterations of the ramp."""
    @staticmethod
    def model(**kw):
        ph = {'time': 'steady', 'flow': 'incompressible', 'rotation': True, 'rotationMethod': 'frame', 'rotationRpm': 600.0}
        nm = {'gentleStart': 'on', 'rotationRamp': 200}
        for k, v in kw.items():
            (nm if k in nm else ph)[k] = v
        return {'physics': ph, 'numerics': nm}

    def test_ramp_applies(self):
        self.assertEqual(S.rotation_ramp(self.model()), 200)
        self.assertTrue(S.gentle_start(self.model(flow='compressible')))
        for kw in ({'gentleStart': 'off'}, {'flow': 'compressible'}, {'time': 'transient'}, {'time': 'pseudo'},
                   {'rotationMethod': 'slidingMesh'}, {'rotation': False}, {'rotationRpm': 0.0}, {'rotationRamp': 0}):
            self.assertEqual(S.rotation_ramp(self.model(**kw)), 0, kw)
        self.assertFalse(S.gentle_start(self.model(flow='supersonic')))

    def test_steady_waits_for_the_ramp(self):
        f = forces(230, lambda i: 0.5, lambda i: 0.01)              # settled from the first iteration
        mon = {'forces': f, 'flows': {}}
        self.assertTrue(R.steady_state(mon, 20, 0.005)['steady'])
        since = R.steady_since(0.0, self.model())
        self.assertEqual(since, 200.0)
        self.assertFalse(R.steady_state(mon, 20, 0.005, since=since)['steady'])    # 230 < ramp + two windows
        g = forces(260, lambda i: 0.5, lambda i: 0.01)
        self.assertTrue(R.steady_state({'forces': g, 'flows': {}}, 20, 0.005, since=since)['steady'])
        self.assertEqual(R.steady_since(500.0, self.model()), 500.0)                # a run continued after the ramp
        self.assertIsNone(R.steady_since(None, self.model(gentleStart='off')))


class ResidualStop(unittest.TestCase):
    def test_forces_decide(self):
        m = {'run': {'steadyStop': True}, 'monitors': {'forcePatches': ['upper', 'lower']}}
        self.assertTrue(S.residuals_yield_to_forces(m))
        self.assertFalse(S.residuals_yield_to_forces({'run': {'steadyStop': False}, 'monitors': {'forcePatches': ['w']}}))
        self.assertFalse(S.residuals_yield_to_forces({'run': {'steadyStop': True}, 'monitors': {'forcePatches': []}}))


class Stop(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.tmp = Path(tempfile.mkdtemp(prefix='test_solver_stop_'))

    @classmethod
    def tearDownClass(cls):
        shutil.rmtree(cls.tmp, ignore_errors=True)

    def case(self, name):
        c = self.tmp / name
        (c / 'system').mkdir(parents=True)
        (c / '0').mkdir()
        (c / 'system' / 'controlDict').write_text('application foamRun;\nstopAt          endTime;\nendTime 100;\n')
        return c

    def solver(self, c):
        """A stand-in for the run script: a process in its own session, its pid where run.py looks."""
        p = subprocess.Popen(['setsid', 'sleep', '60'], stdin=subprocess.DEVNULL)
        (c / '.solver').mkdir(exist_ok=True)
        (c / '.solver' / 'pid').write_text('%d\n' % p.pid)
        (c / '.solver' / 'STATUS').write_text('RUNNING\n')
        time.sleep(0.2)
        return p

    def test_second_stop_moves_the_stamp(self):
        c = self.case('again')
        f = c / 'system' / 'controlDict'
        R.set_control(c, '', 'stopAt', 'writeNow')
        first = f.stat().st_mtime
        self.assertIn('stopAt          writeNow;', f.read_text())
        self.assertFalse(R.set_control(c, '', 'stopAt', 'writeNow') and f.stat().st_mtime != first)   # unchanged text: no write
        R.set_control(c, '', 'stopAt', 'writeNow', force=True)
        self.assertGreater(f.stat().st_mtime, first + R.FILE_MODIFICATION_SKEW)

    def test_restamp(self):
        c = self.case('restamp')
        p = self.solver(c)
        try:
            (c / '.solver' / 'stop').write_text('1\n')
            R.set_control(c, '', 'stopAt', 'writeNow', force=True)
            before = (c / 'system' / 'controlDict').stat().st_mtime
            R.restamp(c, '', delays=(0.1,))
            self.assertGreater((c / 'system' / 'controlDict').stat().st_mtime, before + R.FILE_MODIFICATION_SKEW)
        finally:
            p.kill()
            p.wait()

    def test_abort_status(self):
        c = self.case('abort')
        p = self.solver(c)
        R.stop(c, '', 'abort')
        p.wait(timeout=10)
        self.assertEqual((c / '.solver' / 'STATUS').read_text().strip(), 'STOPPED: aborted')
        self.assertEqual(R.status(c)['state'], 'STOPPED')


if __name__ == '__main__':
    unittest.main()
