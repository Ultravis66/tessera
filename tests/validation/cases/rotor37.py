# SPDX-License-Identifier: GPL-3.0-or-later
"""NASA Rotor 37 at design speed: a speed line (mass flow, total pressure ratio, adiabatic efficiency between the
measuring stations) against the measurements of the isolated rotor.

Every reference number has its source in tests/validation/data/rotor37/SOURCES.txt (files, URLs, checksums):

  * Measured speed line, 100 % speed, isolated rotor (Suder; the data of the ASME/AGARD test case): NASA's
    "rotor 37 exp data.xlsx", sheet "map data", block "r37_map.dat" (13 points, mass flow in lbm/s, total
    pressure ratio, total temperature ratio, adiabatic efficiency), from the NASA Turbulence Modeling Resource
    page "rotor37 exp" (zip rotor37-exp.zip). Kept unchanged as data/rotor37/rotor37_exp_data.xlsx; the numbers
    in data/rotor37/speedline_100pct.csv are read from it by `measured_speedline()` (checked in setup_checks).
  * Choking mass flow 20.93 kg/s: Suder, NASA TM-107310 (1996), p. 59 of the report: "the best estimate of the
    actual rotor choking mass flow is 20.93 kg/s" (the highest measured flow, 20.90 kg/s, choked the facility's
    diffuser, not the rotor). The spreadsheet's highest point, marked "choked", is 46.032 lbm/s = 20.880 kg/s.
  * Measuring stations: 4.19 cm upstream (station 1) and 10.67 cm downstream (station 4) of the blade hub
    leading edge: Chima, NASA/TM-2009-215520, p. 2. The hub leading edge of this surface is at z = 0.0005 m.
  * Measurement uncertainty: Suder, NASA TM-107310, pp. 28-29: mass flow +-0.3 kg/s, total pressure
    +-0.01 N/cm2, total temperature +-0.6 K. From these: total pressure ratio +-0.2 %, temperature ratio
    +-0.27 %, adiabatic efficiency about +-1.1 points (`uncertainty()`).
  * Scatter of RANS codes: Chima, NASA/TM-2009-215520, p. 3, on the 1994 ASME/IGTI blind test (16 codes):
    "Predicted overall pressure ratios varied by nearly 10 percent and predicted efficiencies varied by about
    6 points"; most codes over-predicted pressure and temperature ratio and under-predicted efficiency.
  * Design intent (not a measurement; shown, not compared): Reid and Moore, NASA TP-1337 (1978), Table I,
    stage 37: rotor total pressure ratio 2.106, temperature ratio 1.270, adiabatic efficiency 0.877, flow
    20.188 kg/s, 17188.7 rpm, 36 blades.

Tolerances, fixed before any run (2026-11-26): choking mass flow 1.5 % (the measurement's +-0.3 kg/s is 1.4 %);
total pressure ratio 5 % and adiabatic efficiency 3 points (3.4 % of 0.879) at 98 % of the choking flow:
half the spread of the blind-test codes, which is far wider than the measurement's own uncertainty
(0.2 % and 1.1 points). Both sides are taken at 98 % of their own choking flow (the AGARD test case's operating
point), so that an error in the choking flow does not count twice.

The surface (data/rotor37/Rotor37_cfmesh_gap.stl.xz, unchanged copy of the user's Rotor37_cfmesh_gap.stl, sha256
in SOURCES.txt): a 20 degree sector with two blades (1/18 of the annulus), axis z, periodic sides at +-10
degrees, tip clearance 0.356 mm. THE PATCH NAMES ARE THE OTHER WAY ROUND FROM THE FLOW: the gas enters through
the patch named `outlet` (z = -0.08 m) and leaves through `inlet` (z = +0.13 m). The rotor turns about -z.
"""
import lzma
import math
import re
import sys
from pathlib import Path

import numpy as np

REPO = Path(__file__).resolve().parents[3]
DATA = Path(__file__).resolve().parents[1] / 'data' / 'rotor37'
STL = DATA / 'Rotor37_cfmesh_gap.stl.xz'

TITLE = 'NASA Rotor 37, design speed: speed line against the isolated-rotor measurements'
ABOUT = '''
A 20 degree sector of the transonic compressor rotor NASA Rotor 37 (two of its 36 blades, tip clearance
0.356 mm), air from 101325 Pa and 288.15 K total, 17188.7 rpm, as a steady rotating frame with the two
periodic sides joined by a rotational non-conformal couple. Density-based solver (densityFluid: HLLC face
flux, implicit steps with the automatic Courant number), k-omega SST with wall functions. The speed is raised
in steps (20, 50, 76, 100 %), then the back pressure is raised point by point along the speed line; each point
continues from the one before and ends when the flow through the boundaries has settled. Compared: the
choking mass flow, and the total pressure ratio and adiabatic efficiency at 98 % of the choking flow, all
between measuring stations 1 and 4 (mass-flow-weighted totals in slabs 8 mm thick, as the old runs did). Every
point of the line is kept in result.json (records) with its mass flow, ratios and efficiency.
NOTE: the surface's patch `outlet` is where the gas ENTERS and `inlet` where it LEAVES.
'''
REFERENCE = ('Isolated rotor, 100 % speed: NASA "rotor 37 exp data.xlsx" (r37_map.dat, Turbulence Modeling Resource, '
             'from Suder NASA TM-107310); choking flow 20.93 kg/s (Suder TM-107310 p. 59); stations 4.19 cm upstream and '
             '10.67 cm downstream of the hub leading edge (Chima NASA/TM-2009-215520 p. 2); tolerances from the '
             'measurement uncertainty (Suder TM-107310 pp. 28-29) and the blind-test scatter (Chima p. 3: pressure ratio '
             'nearly 10 %, efficiency about 6 points). Files and checksums: tests/validation/data/rotor37/SOURCES.txt.')

NOTES = '''
## Settings that matter (from the runs of 2026-11-21/22 with the earlier solver, shockFluidMRF)

* The patch names of the surface are the other way round from the flow: `outlet` (z = -0.08 m, area
  6.07e-3 m2 per sector) takes the total-pressure inflow, `inlet` (z = +0.13 m) the back pressure. With the
  names taken literally the rotor runs backwards (pressure ratio 1.3).
* The rotor turns about -z (flow along +z). The periodic sides are coupled with B = periodic_2 turned +20
  degrees about +z onto A = periodic_1 (-20 finds no couplings). Coverage 99.96 / 99.9 % with
  `cutCell { exactFlatBoundaries yes; }`; without it the cut mesh rounds the corners of the periodic planes.
* Inflow: total pressure and temperature with the total-conditions inlet velocity (the stock directed
  total-pressure inlet freezes an arbitrary flux with this solver). Casing: MRFstationaryWall (a faceted
  standing wall in a rotating frame leaked 3 % as noSlip). Uncovered parts of the periodic sides: a wall that
  turns with the frame.
* A start at full speed crashed: the speed is raised 20 / 50 / 76 / 100 %. The local time step may grow by
  half from cell to cell (rDeltaTSmoothingCoeff 0.5).
* 100 kPa back pressure is deep choke (supersonic behind the rotor). Results are taken at the measuring
  stations, not at the boundaries.

## Earlier results on the layered mesh r_L1 (923 000 cells), old solver: central flux, implicit, Courant 5

Stations 1 and 4: 100 kPa 20.66 kg/s, pressure ratio 1.897, efficiency 0.782; 120 kPa 20.65, 2.087, 0.820;
128 kPa 20.42, 2.180, 0.832 (settled); 136 kPa stalled. These are not this case's results (another solver,
fluxes and stepping); they show what to expect: on that run the line stalled at 97.6 % of its choking flow,
where the measured line reaches 92.6 %.
'''

SECTORS = 18                     # 20 degree sector
RPM = 17188.7
P0, T0 = 101325.0, 288.15
Z_HUB_LE = 0.0005                # hub leading edge of the surface, m (the lowest blade point at the hub radius)
Z_STATION_1 = Z_HUB_LE - 0.0419
Z_STATION_4 = Z_HUB_LE + 0.1067
SLAB = 0.004                     # half thickness of the slab of cells a station is taken from, m
LBM = 0.45359237                 # kg per lbm
CHOKE_MEASURED = 20.93           # kg/s, Suder TM-107310
AT_CHOKE_SHARE = 0.98            # where pressure ratio and efficiency are compared (share of each side's choking flow)
GAMMA, R_GAS = 1.4, 287.0        # as the measurements are reduced (and as the old station script did)

# ---------------------------------------------------------------- references --


def measured_speedline():
    """The measured speed line at 100 % speed from the NASA spreadsheet: rows (mass flow kg/s, mass flow lbm/s,
    total pressure ratio, total temperature ratio, adiabatic efficiency, note), highest flow first."""
    import zipfile
    z = zipfile.ZipFile(DATA / 'rotor37_exp_data.xlsx')
    strings = [''.join(re.findall(r'<t[^>]*>([^<]*)</t>', si)) for si in
               re.findall(r'<si>(.*?)</si>', z.read('xl/sharedStrings.xml').decode(), re.S)]
    book = z.read('xl/workbook.xml').decode()
    rels = z.read('xl/_rels/workbook.xml.rels').decode()
    rid = re.search(r'<sheet [^>]*name="map data"[^>]*r:id="([^"]+)"', book).group(1)
    target = re.search(r'<Relationship [^>]*Id="%s"[^>]*Target="([^"]+)"' % rid, rels) or \
        re.search(r'<Relationship [^>]*Target="([^"]+)"[^>]*Id="%s"' % rid, rels)
    sheet = z.read('xl/' + target.group(1).lstrip('/').replace('xl/', '')).decode()
    rows, started = [], False
    for row in re.findall(r'<row[^>]*>(.*?)</row>', sheet, re.S):
        cells = {}
        for ref, attr, inner in re.findall(r'<c r="([A-Z]+)\d+"([^>]*?)(?:/>|>(.*?)</c>)', row, re.S):
            v = re.search(r'<v>([^<]*)</v>', inner or '')
            v = v.group(1) if v else ''
            cells[ref] = strings[int(v)] if ('t="s"' in attr and v) else v
        if cells.get('A', '').startswith('r37_map.dat'):
            started = True
            continue
        if started and cells.get('B', '').replace('.', '', 1).isdigit():
            lbm = float(cells['B'])
            rows.append((lbm * LBM, lbm, float(cells['C']), float(cells['D']), float(cells['E']), cells.get('F', '')))
    return rows


def measured_at(share, choke=CHOKE_MEASURED):
    """Measured (pressure ratio, temperature ratio, efficiency) at `share` of the choking flow (linear between the
    measured points; None outside them)."""
    rows = sorted(measured_speedline())
    m = np.array([r[0] for r in rows])
    target = share * choke
    if not m[0] <= target <= m[-1]:
        return None
    return tuple(float(np.interp(target, m, [r[k] for r in rows])) for k in (2, 3, 4))


def uncertainty(p01=P0, pr=2.08, t01=T0, tr=1.266):
    """The measurement's uncertainty in pressure ratio, temperature ratio (absolute) and efficiency (points) from
    Suder's instrument uncertainties (total pressure +-0.01 N/cm2 = 100 Pa, total temperature +-0.6 K), the two
    stations independent."""
    dp, dT = 100.0, 0.6
    dpr = pr * math.hypot(dp / p01, dp / (pr * p01))
    dtr = tr * math.hypot(dT / t01, dT / (tr * t01))
    k = (GAMMA - 1) / GAMMA
    eta = (pr ** k - 1) / (tr - 1)
    deta = math.hypot(k * pr ** (k - 1) / (tr - 1) * dpr, eta / (tr - 1) * dtr)
    return dpr, dtr, deta


_MEASURED_98 = measured_at(AT_CHOKE_SHARE)
EXPECTED = {
    'chokeMassFlow': (CHOKE_MEASURED, 0.015, 'kg/s'),
    'PR98': (round(_MEASURED_98[0], 4), 0.05, '-'),
    'eta98': (round(_MEASURED_98[2], 4), round(0.03 / _MEASURED_98[2], 4), '-'),
}

# --------------------------------------------------------------------- mesh --


def geometry():
    return STL


def read_stl(path):
    """{solid name: triangles (n, 3, 3)} of an ASCII STL (.xz allowed)."""
    raw = (lzma.open if str(path).endswith('.xz') else open)(path, 'rb').read().decode('latin1')
    out, name, cur = {}, None, []
    for line in raw.splitlines():
        w = line.split()
        if not w:
            continue
        if w[0] == 'solid':
            name = w[1] if len(w) > 1 else 'patch'
            out.setdefault(name, [])
        elif w[0] == 'vertex':
            cur.append([float(x) for x in w[1:4]])
        elif w[0] == 'endfacet':
            out[name].append(cur)
            cur = []
    return {k: np.array(v) for k, v in out.items() if len(v)}


def blade_edges(stl, out, angle=40.0, patches=r'blade'):
    """The sharp and strongly bent edges of the blade patches as VTK lines, for edgeMeshRefinement: edges between
    two blade patches, and edges where the two triangles' normals differ by more than `angle` degrees. (The old
    runs' work/r37/blade_edges.py; geometry/blade_edges_40.vtk there.) -> number of edges."""
    S = read_stl(stl) if not isinstance(stl, dict) else stl
    rx = re.compile(patches)
    pts, P, edges = {}, [], {}

    def pid(p):
        k = tuple(np.round(p, 7))
        if k not in pts:
            pts[k] = len(P)
            P.append(p)
        return pts[k]
    for name, T in S.items():
        if not rx.search(name):
            continue
        for t in T:
            n = np.cross(t[1] - t[0], t[2] - t[0])
            n /= max(np.linalg.norm(n), 1e-300)
            ids = [pid(p) for p in t]
            for k in range(3):
                a, b = ids[k], ids[(k + 1) % 3]
                edges.setdefault((min(a, b), max(a, b)), []).append((n, name))
    keep = []
    for (a, b), lst in edges.items():
        if len(lst) != 2:
            continue
        c = abs(float(lst[0][0] @ lst[1][0]))
        if lst[0][1] != lst[1][1] or np.degrees(np.arccos(min(1.0, c))) > angle:
            keep.append((a, b))
    P = np.array(P)
    used = sorted(set(i for e in keep for i in e))
    re_ = {v: i for i, v in enumerate(used)}
    with open(out, 'w') as fh:
        fh.write('# vtk DataFile Version 3.0\nblade edges\nASCII\nDATASET POLYDATA\nPOINTS %d double\n' % len(used))
        for i in used:
            fh.write('%.9g %.9g %.9g\n' % tuple(P[i]))
        fh.write('LINES %d %d\n' % (len(keep), 3 * len(keep)))
        for a, b in keep:
            fh.write('2 %d %d\n' % (re_[a], re_[b]))
    return len(keep)


def before_mesh(case, variant):
    blade_edges(STL, Path(case) / 'constant' / 'triSurface' / 'blade_edges.vtk')


BASE_MESH = {
    'insideMesh': [0.214, 0.0, 0.025],
    # the periodic sides and the open ends as plain patches (the couple is made on them)
    'renameBoundary': {'newPatchNames': {n: {'newName': n, 'type': 'patch'} for n in ('inlet', 'outlet', 'periodic_1', 'periodic_2')}},
    # the tip gap (0.356 mm) filled with 3 cells from blade tip to casing (fewer are not enough; 4 doubles the mesh)
    'gapFill': {'tipGap': {'patches': ['blade_tip', 'shroud'], 'cellsAcrossGap': 3}},
    'cutCell': {'enabled': True, 'exactFlatBoundaries': True},
}


def mesh(h, layers=False, edges=False):
    """Cells of h in the passage, h/4 on the blades, h/8 on the blade tip, h/2 on hub and casing, h/16 along the
    sharp blade edges. h = 4 mm is the working size of the earlier runs (r_m1, r_L1).
    edges (2026-11-27, with layers): the settings that keep the mesh's wall on the blade's surface at its thin
    edges, tip and root (measured with tools/summary/wall_standoff.py on the 4 mm mesh: wall points more than 0.1 mm
    off the surface on 1.22 % of the blades' area in 710 spots without them, 0.21 % in 40 spots with them and the
    seam at the blade root followed, mesher of the same day; cells removed by the final repair 1190 -> 9):
      * the blade tip gets layers too (the mesher's own advice: layers that end at the tip's rim roll over it, and
        the repair removed 1100 cells there);
      * the layers of tip and casing take 0.14 of the gap each instead of a third, so the two grid cells between
        them stay 0.125 mm (a third each needs 0.0625 mm cells there: 2.87 instead of 1.30 million cells);
      * the layers thin towards sharp edges, to half a cell at the edge (knifeEdgeThickness 0.5): the leading edge
        is 1.4 cells wide and the trailing edge 0.8, and layers 1.8 cells thick left 55 single cells there that the
        repair removed (9 with the thinning)."""
    m = {'maxCellSize': h,
         'localRefinement': {'"blade_.*"': {'cellSize': h / 4, 'refinementThickness': h / 2},
                             'blade_tip': {'cellSize': h / 8},
                             'hub': {'cellSize': h / 2}, 'shroud': {'cellSize': h / 2}},
         'edgeMeshRefinement': {'bladeEdges': {'edgeFile': 'constant/triSurface/blade_edges.vtk',
                                               'cellSize': h / 16, 'refinementThickness': 3 * h / 16}}}
    if layers:
        lay = {'nLayers': 5, 'thicknessRatio': 1.3, 'maxFirstLayerThickness': 5e-5}
        m['boundaryLayers'] = {'boundaryLayerArchitecture': 'offsetLayers',
                               'patchBoundaryLayers': {'"blade_[1-4]"': dict(lay), 'hub': dict(lay), 'shroud': dict(lay)}}
        if edges:
            m['boundaryLayers']['patchBoundaryLayers'] = {'"blade_.*"': dict(lay), 'hub': dict(lay), 'shroud': dict(lay)}
            m['boundaryLayers']['maxGapFraction'] = 0.14
            m['boundaryLayers']['knifeEdgeThickness'] = 0.5
    return m


FLAT = ('inlet', 'outlet', 'periodic_1', 'periodic_2')
FLAT_AREA_LIMIT = 0.005          # a flat patch's area against the surface's (old meshes: within 0.2 %)
VOLUME_LIMIT = 0.002             # the mesh's volume against the surface's (old meshes: within 0.03 %)


def geometry_check(case, write=True):
    """The mesh against the surface (checkMesh does not see a domain cut short or a boundary labelled wrong): the
    volume, the area of every patch, and the wall faces that lie in a periodic plane. -> dict, also written to
    log.geometryCheck. Measured 2026-11-26 with the build of that day: the cut-cell meshes put 3.4 % (4 mm cells)
    to 6.9 % (8 mm) of each periodic side on the walls next to it; the earlier r_m1 (2026-11-22) had none."""
    sys.path.insert(0, str(REPO / 'tools' / 'summary'))
    from layer_report import Mesh
    S = read_stl(STL)
    area = {k: float(0.5 * np.linalg.norm(np.cross(t[:, 1] - t[:, 0], t[:, 2] - t[:, 0]), axis=1).sum()) for k, t in S.items()}
    vol = float(sum(np.einsum('ij,ij->i', t[:, 0], np.cross(t[:, 1], t[:, 2])).sum() / 6 for t in S.values()))
    m = Mesh(case)
    out = {'cells': m.nCells, 'volume': float(m.cVol.sum()), 'surfaceVolume': vol, 'areas': {}, 'wallInPlane': {}}
    for q in m.patches:
        f = np.arange(q['start'], q['start'] + q['n'])
        if q['name'] in area:
            out['areas'][q['name']] = (float(m.fMag[f].sum()), area[q['name']])
        for side, th in (('periodic_1', 10.0), ('periodic_2', -10.0)):
            if q['name'] in FLAT or not len(f):
                continue
            n = np.array([-math.sin(math.radians(th)), math.cos(math.radians(th)), 0.0])
            on = (np.abs(m.fCentre[f] @ n) < 1e-5) & (np.abs((m.fArea[f] / np.maximum(m.fMag[f], 1e-300)[:, None]) @ n) > 0.99)
            if on.any():
                out['wallInPlane'].setdefault(side, {})[q['name']] = float(m.fMag[f][on].sum())
    problems = []
    if abs(out['volume'] / vol - 1) > VOLUME_LIMIT:
        problems.append('volume %+.3f %% off the surface\'s' % (100 * (out['volume'] / vol - 1)))
    for k in FLAT:
        a, ref = out['areas'].get(k, (0.0, area[k]))
        if abs(a / ref - 1) > FLAT_AREA_LIMIT:
            problems.append('%s area %+.2f %% off the surface\'s' % (k, 100 * (a / ref - 1)))
    for side, d in out['wallInPlane'].items():
        if sum(d.values()) > FLAT_AREA_LIMIT * area[side]:
            problems.append('%.2f %% of %s labelled as walls (%s)' % (100 * sum(d.values()) / area[side], side, ', '.join(sorted(d))))
    out['problems'] = problems
    if write:
        import json
        (Path(case) / 'log.geometryCheck').write_text(json.dumps(out, indent=1) + '\n')
    return out


def after_mesh(case, variant):
    """The mesh checked against the surface; then the periodic sides joined: periodic_2 turned +20 degrees about
    +z lands on periodic_1."""
    g = geometry_check(case)
    if g['problems'] and not variant.get('solveBadMesh'):
        raise RuntimeError('the mesh does not match the surface: ' + '; '.join(g['problems']) + ' (log.geometryCheck)')
    sys.path.insert(0, str(REPO / 'tools' / 'solver'))
    import sliding
    import runner
    r = sliding.periodic(case, 'periodic_1', 'periodic_2', 20.0, (0.0, 0.0, 1.0), (0.0, 0.0, 0.0), bashrc=runner.BASHRC)
    (Path(case) / 'log.periodic').write_text('%r\n' % (r,))

# -------------------------------------------------------------------- setup --


BLADES = ('hub', 'blade_1', 'blade_2', 'blade_3', 'blade_4', 'blade_tip')
BASE_SETUP = dict({
    'physics.flow': 'supersonic', 'physics.inviscid': False, 'physics.turbulence': 'kOmegaSST', 'physics.fluid': 'air',
    'physics.time': 'steady',
    'physics.rotation': True, 'physics.rotationZone': 'all', 'physics.rotationMethod': 'frame',
    'physics.rotationOrigin': [0.0, 0.0, 0.0], 'physics.rotationAxis': [0.0, 0.0, -1.0], 'physics.rotationRpm': 0.2 * RPM,
    # the names are the other way round from the flow: the gas ENTERS through "outlet" (z = -0.08) ...
    'boundaries.outlet.role': 'totalPressureInlet', 'boundaries.outlet.p0': P0, 'boundaries.outlet.T0': T0,
    'boundaries.outlet.direction': 'vector', 'boundaries.outlet.vector': [0.0, 0.0, 1.0],
    'boundaries.outlet.intensity': 0.05, 'boundaries.outlet.lengthScale': 0.01,
    # ... and LEAVES through "inlet" (z = +0.13)
    'boundaries.inlet.role': 'pressureOutlet', 'boundaries.inlet.p': 100000.0,
    'boundaries.shroud.role': 'wall', 'boundaries.shroud.motion': 'stationary',
    'initial.U': [0.0, 0.0, 150.0], 'initial.p': P0, 'initial.T': T0,
    'numerics.densityFlux': 'hllc', 'numerics.densityStepping': 'implicit', 'numerics.accuracy': 'balanced',
    'numerics.cflStart': 2.0, 'numerics.cflMin': 1.0, 'numerics.cflMax': 20.0,
    'run.steadyStop': True, 'run.steadyWindow': 300, 'run.steadyBand': 0.05,
    'monitors.flowRates': True,
}, **{'boundaries.%s.role' % w: 'wall' for w in BLADES}, **{'boundaries.%s.motion' % w: 'frame' for w in BLADES})

# speed ramp of the old runs (20 / 50 / 76 % in 400 / 600 / 1000 iterations), then the speed line. The back
# pressures: 100 kPa is deep choke; the old line settled up to 128 kPa and stalled at 136 kPa; the measured line
# reaches 92.6 % of the choking flow, so points are placed closer together towards stall.
BACK_PRESSURES = (100e3, 110e3, 116e3, 120e3, 124e3, 128e3, 131e3, 134e3, 137e3, 140e3)
POINT_ITERATIONS = 2500          # at most per point (the steady stop usually ends it earlier); old runs: 1200-2500


def stages(pressures=BACK_PRESSURES):
    out = [{'setup': {'physics.rotationRpm': 0.5 * RPM}, 'iterations': 1000},
           {'setup': {'physics.rotationRpm': 0.76 * RPM}, 'iterations': 2000}]
    it = 2000
    for p in pressures:
        it += POINT_ITERATIONS if p > pressures[0] else 1500
        out.append({'setup': {'physics.rotationRpm': RPM, 'boundaries.inlet.p': float(p)}, 'iterations': it,
                    'record': 'p%03d' % round(p / 1e3)})
    return out


def variant(name, h, layers, note, cores=16, edges=False, **kw):
    v = {'name': name, 'mesh': mesh(h, layers, edges), 'stages': stages(), 'cores': cores, 'meshMinutes': 90,
         'solveMinutes': 240, 'setup': {'run.iterations': 400, 'run.writeEvery': 400}, 'note': note}
    v.update(kw)
    return v


VARIANTS = [
    variant('cut_coarse', 0.008, False, 'cut cells, gap filled with 3 cells, 8 mm passage cells (blades 2 mm, tip 1 mm, edges 0.5 mm)'),
    variant('cut', 0.004, False, 'cut cells, gap filled with 3 cells, the sizes of the earlier mesh r_m1 (4 mm, blades 1 mm, tip 0.5 mm, edges 0.25 mm)'),
    variant('layers_coarse', 0.008, True, 'offset layers 5 x 1.3 (first 0.05 mm) on blades, hub and casing, gap 3 cells, 8 mm passage cells'),
    variant('layers', 0.004, True, 'offset layers 5 x 1.3 (first 0.05 mm) on blades, hub and casing, gap 3 cells, the sizes of the earlier mesh r_L1'),
    # the first run to make: does the solver get through the speed ramp on this case, and where does it choke?
    variant('layers_coarse_choke', 0.008, True, 'as layers_coarse, but only the speed ramp and the points at 100 and 110 kPa',
            stages=stages((100e3, 110e3)), verdict=False,
            verdictReason='a first look: the start and the choking flow only; the line does not reach 98 % of the choking flow'),    # 2026-11-26: the coarse mesh separates on the suction side from 50 to 90 % span (reversed flow on 15 to 21 % of the
    # blade area; the earlier runs on the 4 mm mesh: 0.2 %), its blade faces are stepped where the separation starts
    # (6 % of a blade's area tilted more than 30 degrees, 1.7 % on the earlier mesh), and it passes 18.8 to 19.7 kg/s.
    # The same two points on the sizes of the earlier mesh: is it the mesh?
    variant('layers_choke', 0.004, True, 'as layers (the sizes of the earlier mesh r_L1), but only the speed ramp and the points at 100 and 110 kPa',
            stages=stages((100e3, 110e3)), verdict=False,
            verdictReason='a diagnosis: the choking flow on the finer mesh, against layers_coarse_choke'),
    # 2026-11-27: the 4 mm mesh with the wall kept on the blade's surface at tip, root and thin edges (see mesh()):
    # first the two choked points, against layers_choke (20.97 kg/s, +0.2 %); then the whole line
    variant('layers_edges_choke', 0.004, True, 'as layers_choke with layers on the blade tip (0.14 of the gap each), thinning towards sharp edges, and the blade-root seam followed',
            edges=True, stages=stages((100e3, 110e3)), verdict=False,
            verdictReason='a diagnosis: the choking flow on the mesh with the wall kept on the surface, against layers_choke'),
    variant('layers_edges', 0.004, True, 'as layers with layers on the blade tip (0.14 of the gap each), thinning towards sharp edges, and the blade-root seam followed',
            edges=True),
]

# ------------------------------------------------------------------ results --


def internal_field(path, n, vec=False):
    """The internal field of a field file (binary or ASCII; uniform or not) as an array of n values (n x 3)."""
    raw = Path(path).read_bytes()
    m = re.search(rb'internalField\s+uniform\s+(\([^)]*\)|[-+0-9.eE]+)\s*;', raw)
    if m:
        v = np.array(m.group(1).strip(b'()').split(), float)
        return np.tile(v, (n, 1)) if vec else np.full(n, float(v[0]))
    m = re.search(rb'internalField\s+nonuniform\s+List<(\w+)>\s*(\d+)\s*\(', raw)
    k = int(m.group(2))
    if k != n:
        raise ValueError('%s: %d values for %d cells' % (path, k, n))
    if re.search(rb'format\s+binary', raw[:1000]):
        a = np.frombuffer(raw[m.end():m.end() + k * (24 if vec else 8)], dtype='<f8')
    else:
        end = raw.index(b';', m.end())
        a = np.array(raw[m.end():end].replace(b'(', b' ').replace(b')', b' ').split(), float)[:k * (3 if vec else 1)]
    return a.reshape(k, 3) if vec else a


_MESHES = {}


def stations(case, time, mesh=None):
    """Mass flow (whole annulus, at each station) and the mass-flow-weighted total pressure and temperature at
    stations 1 and 4, from the cells in slabs 8 mm thick (the old runs' work/r37/stations.py). -> dict."""
    sys.path.insert(0, str(REPO / 'tools' / 'summary'))
    from layer_report import Mesh
    case = Path(case)
    if mesh is None:
        key = str(case.resolve())
        mesh = _MESHES.get(key) or _MESHES.setdefault(key, Mesh(case))
    n = mesh.nCells
    p = internal_field(case / time / 'p', n)
    T = internal_field(case / time / 'T', n)
    U = internal_field(case / time / 'U', n, True)
    rho = internal_field(case / time / 'rho', n) if (case / time / 'rho').exists() else p / (R_GAS * T)
    z = mesh.cCentre[:, 2]
    V = np.abs(mesh.cVol)
    M2 = (U ** 2).sum(1) / (GAMMA * R_GAS * T)
    T0 = T * (1 + 0.5 * (GAMMA - 1) * M2)
    p0 = p * (1 + 0.5 * (GAMMA - 1) * M2) ** (GAMMA / (GAMMA - 1))

    def station(zs):
        k = np.abs(z - zs) < SLAB
        w = rho[k] * U[k, 2] * V[k]                  # axial mass flux times volume
        return (p0[k] * w).sum() / w.sum(), (T0[k] * w).sum() / w.sum(), w.sum() / (2 * SLAB) * SECTORS
    p1, T1, m1 = station(Z_STATION_1)
    p4, T4, m4 = station(Z_STATION_4)
    PR, TR = p4 / p1, T4 / T1
    eta = (PR ** ((GAMMA - 1) / GAMMA) - 1) / (TR - 1) if TR != 1 else float('nan')
    return {'massFlow': float(m1), 'massFlow4': float(m4), 'imbalance': float((m4 - m1) / m1), 'p01': float(p1), 'p04': float(p4),
            'T01': float(T1), 'T04': float(T4), 'PR': float(PR), 'TR': float(TR), 'eta': float(eta)}


def record(ctx):
    """One point of the speed line (the stage just finished)."""
    return stations(ctx.case, ctx.time)


def settled(rec, limit=0.01):
    """A point counts on the speed line when its run ended by the steady stop and stations 1 and 4 carry the same
    mass flow to 1 %."""
    r = rec.get('results') or {}
    return bool(rec.get('steady')) and r.get('massFlow') is not None and abs(r.get('imbalance', 1.0)) <= limit


def speedline(records):
    """The settled points, by back pressure: [(back pressure Pa, results)]."""
    pts = []
    for rec in records.values():
        if settled(rec):
            pts.append((float(rec['setup'].get('boundaries.inlet.p', 0.0)), rec['results']))
    return sorted(pts)


def at_share(points, share):
    """(pressure ratio, temperature ratio, efficiency) of a computed line at `share` of its choking flow (that of
    its lowest back pressure), linear between the two settled points on either side; None when no two points
    bracket it."""
    if len(points) < 2:
        return None
    choke = points[0][1]['massFlow']
    target = share * choke
    for (_, a), (_, b) in zip(points, points[1:]):
        lo, hi = sorted((a['massFlow'], b['massFlow']))
        if lo <= target <= hi and hi > lo:
            f = (target - a['massFlow']) / (b['massFlow'] - a['massFlow'])
            return tuple(a[k] + f * (b[k] - a[k]) for k in ('PR', 'TR', 'eta'))
    return None


def post(ctx):
    """The speed line's comparison quantities, and the last point's own numbers."""
    out = {}
    last = stations(ctx.case, ctx.time)
    out.update({'last_' + k: v for k, v in last.items()})
    pts = speedline(ctx.records)
    out['pointsSettled'] = float(len(pts))
    out['pointsRun'] = float(len(ctx.records))
    for label, rec in ctx.records.items():
        for k in ('massFlow', 'PR', 'TR', 'eta', 'imbalance'):
            out['%s@%s' % (k, label)] = (rec.get('results') or {}).get(k)
    if pts:
        choke = pts[0][1]['massFlow']
        out['chokeMassFlow'] = choke
        # the choking flow is only that if the next point's flow is the same (within 0.3 %)
        out['chokeConfirmed'] = float(len(pts) > 1 and abs(pts[1][1]['massFlow'] / choke - 1) < 0.003)
        out['lowestFlowShare'] = min(r['massFlow'] for _, r in pts) / choke
        # each settled point against the measured line at the same share of the choking flow (information)
        for p, r in pts:
            ref = measured_at(r['massFlow'] / choke)
            if ref:
                out['PR/measured@p%03d' % round(p / 1e3)] = r['PR'] / ref[0]
                out['eta-measured@p%03d' % round(p / 1e3)] = r['eta'] - ref[2]
    else:
        out['chokeMassFlow'] = None
    a = at_share(pts, AT_CHOKE_SHARE)
    out['PR98'], out['TR98'], out['eta98'] = a if a else (None, None, None)
    return out
