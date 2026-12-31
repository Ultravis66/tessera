#!/usr/bin/env python3
# SPDX-License-Identifier: GPL-3.0-or-later
"""The names of quantities: a colon is a component only before x, y, z or xx, yy, ...; else it belongs to the name
(cloud:alpha, thermo:mu). One rule (tools/solver/fieldnames.py) for the results, the recorded views and their pictures."""
import sys
import types
import unittest
from pathlib import Path

REPO = Path(__file__).resolve().parents[2]
for d in ('gui', 'tools/post', 'tools/solver'):
    sys.path.insert(0, str(REPO / d))
import fieldnames  # noqa: E402
import scene_frames  # noqa: E402
import setup  # noqa: E402
import solve  # noqa: E402

NAMES = {'p': ('p', ''), 'U:x': ('U', 'x'), 'sigma:xy': ('sigma', 'xy'), 'cloud:alpha': ('cloud:alpha', ''), 'thermo:mu': ('thermo:mu', ''),
         'cloud:UTrans:z': ('cloud:UTrans', 'z'), 'mesh:x': ('mesh', 'x'), 'mesh:phi': ('mesh:phi', ''), ':x': (':x', '')}


class FieldNames(unittest.TestCase):
    def test_parts(self):
        for fid, want in NAMES.items():
            self.assertEqual(fieldnames.parts(fid), want, fid)

    def test_what_openfoam_is_asked_for(self):
        asked = []
        kept, solve.fields.ensure = solve.fields.ensure, lambda case, time, names, bashrc, solver: asked.append(set(names))
        try:
            solve.ensure_fields('/none', '0', ['cloud:alpha', 'wallShearStress:x', 'Q', None], None, '/none')
        finally:
            solve.fields.ensure = kept
        self.assertEqual(asked, [{'cloud:alpha', 'wallShearStress', 'Q'}])

    def test_title_of_the_scale(self):
        self.assertEqual(scene_frames.title_of('cloud:alpha'), 'cloud:alpha')
        self.assertEqual(scene_frames.title_of('thermo:mu'), 'Dynamic viscosity [Pa s]')
        self.assertEqual(scene_frames.title_of('U:x'), 'Velocity x [m/s]')
        self.assertEqual(scene_frames.title_of('sigma:xy'), 'sigma xy')

    def test_recorded_views(self):
        ctx = types.SimpleNamespace(compressible=False, liquid=False, vof=False, density_based=False, rho=2.0)
        self.assertEqual(setup.scene_sampled(ctx, 'cloud:alpha'), ['cloud:alpha'])
        self.assertEqual(setup.scene_sampled(ctx, 'sigma:xy'), ['sigma'])
        self.assertEqual(setup.scene_iso(ctx, 'cloud:alpha', 0.3), ('cloud:alpha', 0.3, None))
        self.assertEqual(setup.scene_iso(ctx, 'U:x', 0.3), (None, None, None))


if __name__ == '__main__':
    unittest.main()
