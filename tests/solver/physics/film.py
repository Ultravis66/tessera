#!/usr/bin/env python3
# SPDX-License-Identifier: GPL-3.0-or-later
"""tools/solver/physics/film.py: a film on a wall, what the setup writes and what it says, without OpenFOAM (a second or two)."""
import re
import shutil
import sys
import tempfile
from pathlib import Path

HERE = Path(__file__).resolve().parent
REPO = HERE.parents[2]
sys.path[:0] = [str(HERE), str(REPO / 'tools' / 'solver'), str(REPO / 'tools' / 'post')]
import setup as S  # noqa: E402
from modules import FAIL, check, setup_of  # noqa: E402
from physics import film as F  # noqa: E402
from same_files import box  # noqa: E402


def field(text, patch):
    return re.search(r'^\s+%s\s*\{(.*?)\n    \}' % patch, text, re.S | re.M).group(1)


def main():
    root = Path(tempfile.mkdtemp(prefix='physics_film_'))
    try:
        case = root / 'box'
        box(case)
        m = S.set_value(case, S.defaults(case), 'physics.flow', 'film')
        check(any(p['level'] == 'error' and 'not a film mesh' in p['message'] for p in S.problems(case, m)), 'a common mesh: says to make the film\'s mesh')
        try:
            F.action(case, m, 'make', {}, '/nowhere')
            check(False, 'no wall chosen: refused')
        except S.SetupError as e:
            check('select the substrate wall' in str(e), 'no wall chosen: refused in words')
        try:
            F.action(case, S.set_value(case, m, 'px.film.wall', 'fixedWalls'), 'make', {}, '/nowhere')
            check(False, 'no OpenFOAM: refused')
        except S.SetupError:
            check([p.name for p in root.iterdir()] == ['box'], 'a mesh that fails leaves no half-made case')

        # (solver.js draws these without asking whether they are there)
        ids = {x['id'] for x in S.form(case, m)['sections']}
        check({'physics', 'fluid', 'film', 'rotation', 'initial', 'numerics', 'run', 'monitors'} <= ids, 'every section the page draws is there')

        # the same box with the types of a film's mesh; gravity along the way from the inlet to the outlet
        b = case / 'constant' / 'polyMesh' / 'boundary'
        text = b.read_text()
        b.write_text(re.sub(r'(fixedWalls\s*\{\s*type\s+)\w+', r'\1filmWall', text))
        n = S.inlet_normal(case, 'inlet')
        m = S.set_value(case, m, 'px.film.gravity', [9.81 * c for c in n])
        for p, v in (('fixedWalls.role', 'filmWall'), ('orificeRegion.role', 'filmEdge'), ('inlet.role', 'filmInlet'), ('inlet.filmFlow', 0.02), ('outlet.role', 'filmOutlet')):
            m = S.set_value(case, m, 'boundaries.' + p, v)
        f = S.generate(case, m)
        check(re.search(r'^solver\s+isothermalFilm;', f['system/controlDict'], re.M) is not None, 'OpenFOAM\'s isothermalFilm')
        d = float(re.search(r'uniform ([\d.e+-]+)', field(f['0/delta'], 'inlet')).group(1))
        u = -float(re.search(r'uniform ([\d.e+-]+)', field(f['0/U'], 'inlet')).group(1))
        check(abs(d / (3 * 1.002e-3 * 0.02 / (998.2 ** 2 * 9.81)) ** (1 / 3) - 1) < 1e-6, 'the inlet takes the thickness of Nusselt')
        check(abs(998.2 * d * u / 0.02 - 1) < 1e-6, 'and the speed that brings the flow asked for')
        check(abs(float(re.search(r'gradient\s+uniform ([\d.e+-]+)', field(f['0/p'], 'inlet')).group(1)) / (-998.2 * 9.81) - 1) < 1e-6,
              'gravity pushes no more in (OpenFOAM 13)')
        mu = lambda m: float(re.search(r'\bmu\s+([\d.e+-]+);', S.generate(case, m)['constant/physicalProperties']).group(1))      # noqa: E731
        check(abs(mu(m) / 1.503e-3 - 1) < 1e-9 and abs(mu(S.set_value(case, m, 'px.film.friction', 'openfoam')) / 1.002e-3 - 1) < 1e-9, 'friction put right by the viscosity, or as OpenFOAM has it')
        check('orthogonal' in f['system/fvSchemes'] and 'corrected' not in f['system/fvSchemes'], 'no corrected gradients (they break a film up on a curved wall)')
        check('filmContactAngle' in S.generate(case, S.set_value(case, m, 'px.film.angle', 70))['0/delta'], 'a contact angle')
        hot = S.generate(case, S.set_value(case, m, 'px.film.heat', True))
        check(re.search(r'^solver\s+film;', hot['system/controlDict'], re.M) is not None and 'fixedValue' in field(hot['0/T'], 'inlet'), 'with heat: OpenFOAM\'s film')
        check(any('turbulent' in p['message'] for p in S.problems(case, S.set_value(case, m, 'boundaries.inlet.filmFlow', 1.0))), 'a flow too large for a laminar film: said')
    finally:
        shutil.rmtree(root, ignore_errors=True)
    print('%d failure%s' % (len(FAIL), '' if len(FAIL) == 1 else 's'))
    return 1 if FAIL else 0


if __name__ == '__main__':
    sys.exit(main())
