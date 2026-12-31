# SPDX-License-Identifier: GPL-3.0-or-later
"""Source-only geometry checks on tiny, deterministic FMS surfaces."""
import json
import sys
import tempfile
import unittest
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[2]/'tools'/'summary'))
from geometry_preflight import preflight


def group(lines):
    return f'{len(lines)}\n(\n' + '\n'.join(lines) + '\n)\n'


class GeometryPreflight(unittest.TestCase):
    def setUp(self):
        tmp = tempfile.TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        self.path = Path(tmp.name)
        self.md = dict(surfaceFile='source.fms', maxCellSize=.1, cutCell={'enabled': True})
        self.patches = ['floor', 'ceiling', 'sides']
        self.faces, self.points, self.edges = [], [], []

    def box(self, z0, z1, lo=0, hi=2, inner=False):
        offset = len(self.points)
        self.points.extend((x, y, z) for z in (z0, z1)
                           for x, y in ((lo, lo), (hi, lo), (hi, hi), (lo, hi)))
        quads = [(3, 2, 1, 0), (4, 5, 6, 7)]
        quads.extend((i, (i+1)%4, 4+(i+1)%4, 4+i) for i in range(4))
        if inner:
            self.patches.append('body')
        for j, (a, b, c, d) in enumerate(quads):
            for tri in ((a, b, c), (a, c, d)):
                ids = tri[::-1] if inner else tri
                self.faces.append((*[offset+i for i in ids], 3 if inner else min(2, j)))

    def scan(self, **kwargs):
        data = (group([p + ' wall' for p in self.patches]) +
                group([f'({x} {y} {z})' for x, y, z in self.points]) +
                group([f'(({a} {b} {c}) {p})' for a, b, c, p in self.faces]) +
                group([f'({a} {b})' for a, b in self.edges]) + '0()\n0()\n0()\n')
        (self.path/'source.fms').write_text(data)
        d = preflight(self.path, self.md, **kwargs)
        json.dumps(d, allow_nan=False)
        self.by_code = {f['code']: f for f in d['findings']}
        return d

    def test_symmetry_section_and_named_clearance(self):
        self.box(0, .08)
        pair = dict(floor={'newType': 'symmetryPlane'}, ceiling={'type': 'symmetryPlane'})
        self.md.update(renameBoundary={'newPatchNames': pair})
        self.assertEqual(self.scan()['status'], 'clear')
        self.assertNotIn('gapCells', self.by_code)
        self.md['gapFill'] = {'slot': {'patches': ['floor', 'ceiling'], 'cellsAcrossGap': 6}}
        self.scan()
        self.assertIn('protectedGap', self.by_code)
        del self.md['gapFill']
        pair['floor']['newType'] = 'wall'
        self.scan()
        self.assertIn('gapCells', self.by_code)

    def test_nominal_layers_and_feature_location(self):
        self.box(0, .2)
        self.edges = [(0, 1), (2, 3)]
        self.md['boundaryLayers'] = dict(boundaryLayerArchitecture='offsetLayers',
            nLayers=2, maxFirstLayerThickness=.06, thicknessRatio=1, excludedPatches=['sides'])
        d = self.scan()
        self.assertEqual(d['status'], 'review', d)
        self.assertEqual(set(self.by_code), {'layerFit', 'gapCells'})
        fit = self.by_code['layerFit']
        self.assertAlmostEqual(fit['cellsAcross'], 2)
        self.assertAlmostEqual(fit['stackThickness'], .24)
        self.assertTrue(fit['nearFeature'])
        self.assertEqual(sorted([fit['location'][2], fit['opposite'][2]]), [0, .2])
        self.md['boundaryLayers']['excludedPatches'].append('ceiling')
        d = self.scan(patches={'floor': dict(size=.025, type='wall')})
        self.assertEqual(d['status'], 'clear', d)

    def test_named_pair_with_max_gap(self):
        self.box(0, .2)
        gap = dict(patches=['ceiling', 'floor'], cellsAcrossGap=6, maxGap=.3)
        self.md['gapFill'] = {'slot': gap}
        self.assertEqual(self.scan()['status'], 'clear')
        self.assertEqual(set(self.by_code), {'protectedGap'})
        self.assertEqual(self.by_code['protectedGap']['requestedCellsAcross'], 6)
        gap['maxGap'] = .1
        self.assertEqual(self.scan()['status'], 'review')
        self.assertEqual(set(self.by_code), {'gapCells'})

    def test_saved_meshdict_split_names_and_uncertain_protection(self):
        self.box(0, .2)
        self.patches[:2] = ['floor_5', 'ceiling_7']
        self.scan()
        (self.path/'system').mkdir()
        (self.path/'system'/'meshDict').write_text(
            'surfaceFile "source.fms"; maxCellSize 0.1;\n'
            'gapFill { slot { patches (floor ceiling); cellsAcrossGap 6; } }\n')
        d = preflight(self.path)
        self.assertEqual(d['status'], 'clear', d)
        self.assertGreater(d['summary']['protectedGapSamples'], 0)
        self.faces.pop()
        self.scan()
        d = preflight(self.path)
        self.assertEqual(d['status'], 'review', d)
        self.assertEqual(d['summary']['protectedGapSamples'], 0)
        self.assertTrue(any(f['code'] == 'ambiguousSide' for f in d['findings']))

    def test_nested_exclusion_first_hit(self):
        self.box(0, 1)
        self.box(.49, .51, .625, 1.375, inner=True)
        d = self.scan()
        self.assertEqual(set(self.by_code), {'thinPart'}, d)
        thin = self.by_code['thinPart']
        self.assertEqual(thin['patches'], ['body', 'body'])
        self.assertAlmostEqual(thin['distance'], .02)
        self.md['boundaryLayers'] = dict(boundaryLayerArchitecture='offsetLayers',
            nLayers=2, maxFirstLayerThickness=.15, thicknessRatio=1)
        fits = [f for f in self.scan()['findings'] if f['code'] == 'layerFit']
        self.assertEqual(len(fits), 2, fits)
        self.assertTrue(all(f['patches'].count('body') == 1 for f in fits))

    def test_snapped_strip_and_local_size(self):
        self.points = [(0, 0, 0), (1, 0, 0), (1, .04, 0), (0, .04, 0)]
        self.faces = [(0, 1, 2, 0), (0, 2, 3, 0)]
        self.scan()
        self.assertNotIn('narrowPatch', self.by_code)
        self.md['cutCell']['enabled'] = False
        self.scan()
        self.assertAlmostEqual(self.by_code['narrowPatch']['width'], .04)
        self.md['protectNarrowPatches'] = False
        self.scan()
        self.assertIn('is off', self.by_code['narrowPatch']['message'])
        self.md['localRefinement'] = {'floor': {'cellSize': .025}}
        self.scan()
        self.assertNotIn('narrowPatch', self.by_code)

    def test_narrow_patch_protection_with_offset_layers(self):
        # the protection acts on snapped meshes, whatever their layers
        self.points = [(0, 0, 0), (1, 0, 0), (1, .04, 0), (0, .04, 0)]
        self.faces = [(0, 1, 2, 0), (0, 2, 3, 0)]
        self.md['cutCell'] = {'enabled': False}
        self.scan()
        self.assertIn('can refine', self.by_code['narrowPatch']['message'])
        self.md['boundaryLayers'] = {'boundaryLayerArchitecture': 'offsetLayers'}
        self.scan()
        self.assertIn('can refine', self.by_code['narrowPatch']['message'])
        self.md['cutCell'] = {}
        self.scan()
        self.assertNotIn('narrowPatch', self.by_code)

    def test_offset_layers_on_both_paths(self):
        self.box(0, .4)
        self.md['boundaryLayers'] = {'boundaryLayerArchitecture': 'offsetLayers'}
        for cut, name in (({}, 'cutCell'), ({'enabled': True}, 'cutCell'), ({'enabled': False}, 'snapped'),
                          ({'enabled': 'no'}, 'snapped')):
            self.md['cutCell'] = cut
            d = self.scan()
            self.assertEqual(d['summary']['path'], name, cut)
            self.assertEqual(d['status'], 'clear' if name == 'cutCell' else 'review')

    def test_exactly_three_nominal_cut_cells(self):
        self.box(0, .3)
        self.assertEqual(self.scan()['status'], 'clear')

    def test_snapped_and_cut_pending_settings(self):
        self.box(0, .4)
        self.assertEqual(self.scan()['status'], 'clear')
        self.md['cutCell']['enabled'] = False
        self.assertEqual(self.scan()['status'], 'review')
        self.assertEqual(set(self.by_code), {'gapCells'})
        self.md['localRefinement'] = {'"floor.*"': {'cellSize': .05}}
        self.assertEqual(self.scan()['status'], 'clear')

    def test_topology_and_ambiguous_side(self):
        self.box(0, .05)
        self.faces.pop()
        self.faces.append(self.faces[0])
        d = self.scan()
        self.assertTrue({'ambiguousSide', 'openEdges', 'nonManifoldEdges',
                         'duplicateTriangles'} <= set(self.by_code), d)
        self.assertNotIn('gapCells', self.by_code)

    def test_adjacent_fold(self):
        self.points = [(0, 0, 0), (1, 0, 0), (0, 1, 0), (0, 1, .01)]
        self.faces = [(0, 1, 2, 0), (1, 0, 3, 0)]
        self.assertEqual(self.scan()['summary']['opposedSamples'], 0)
        self.assertEqual(set(self.by_code), {'openEdges'})

    def test_layered_crease_is_not_a_gap(self):
        # Closed tetrahedron with a long ridge between nearly opposed faces.
        self.points = [(0, 0, 0), (1, 0, 0), (0, 1, 0), (0, 1, .1)]
        self.faces = [(0, 1, 2, 0), (1, 0, 3, 1), (1, 3, 2, 2), (0, 2, 3, 2)]
        self.edges = [(0, 1)]
        self.md['boundaryLayers'] = dict(nLayers=2, thicknessRatio=1.15)
        d = self.scan()
        self.assertEqual(set(self.by_code), {'sharpLayerEdge'}, d)
        edge = self.by_code['sharpLayerEdge']
        self.assertEqual(edge['location'], [.5, 0, 0])
        self.assertTrue(edge['nearFeature'])
        self.assertAlmostEqual(edge['openingDegrees'], 5.71059, places=4)
        self.md['boundaryLayers']['excludedPatches'] = ['ceiling']
        self.assertEqual(self.scan()['status'], 'clear')

    def test_bounded_repeatable_and_incomplete(self):
        self.assertEqual(preflight(self.path, self.md)['status'], 'unknown')
        self.box(0, 1)
        d = self.scan(sample_limit=2)
        self.assertEqual(d['summary']['sampledTriangles'], 2)
        self.assertEqual(d, self.scan(sample_limit=2))
        self.assertEqual(d['status'], 'unknown')
        self.assertEqual(self.scan(mesher='cartesian2DMesh')['status'], 'unknown')
        self.md['gapFill'] = {'bad': {'patches': ['no_pair']}}
        self.assertEqual(self.scan()['status'], 'unknown')
        self.md.pop('gapFill')
        (self.path/'source.fms').write_text('3 (')
        self.assertEqual(preflight(self.path, self.md)['status'], 'unknown')


if __name__ == '__main__':
    unittest.main()
