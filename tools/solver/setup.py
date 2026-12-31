#!/usr/bin/env python3
# SPDX-License-Identifier: GPL-3.0-or-later
"""Solver setup for OpenFOAM (Foundation) 13/14: one saved model per case -> the case files.

The model is a plain dictionary (saved as system/solverSetup.json). Everything is entered in
SI units and in physical quantities (pressure in Pa, mass flow in kg/s); the conversion to
what the solver wants (kinematic pressure for incompressible flow, wall functions, turbulence
inlet values, schemes that suit the mesh) is done here.

    model  = load(case)                 # saved model merged over the defaults for this mesh
    form   = form(case, model)          # what a client shows: sections, fields, problems
    model  = set_value(case, model, 'physics.flow', 'compressible')
    files  = generate(case, model)      # {relative path: text}
    write(case, model)                  # files to disk, patch types into polyMesh/boundary

save() writes only the model file; the OpenFOAM files are written by write().
"""
import copy
import json
import os
import subprocess
import math
import re
from pathlib import Path

import casefiles as CF           # what of a case's files is the setup's own, and the copies of what it replaces
import automatic                # values worked out where the person leaves them on automatic
import physics as px            # the kinds of physics in files of their own (tools/solver/physics, README.md there)
import fieldnames
import jumps                            # (beside this file) fans and porous sheets
import slices                           # meshes one cell thick

SETUP_FILE = 'system/solverSetup.json'
R_UNIVERSAL = 8314.462618          # J/(kmol K)

FLUIDS = {
    'air': dict(label='Air (15 C)', rho=1.225, mu=1.81e-5, Cp=1005.0, Pr=0.71, molWeight=28.96),
    'water': dict(label='Water (20 C)', rho=998.2, mu=1.002e-3, Cp=4182.0, Pr=7.0, molWeight=18.02),
    'custom': dict(label='Custom'),
}

# solids of a conjugate heat transfer case (density, specific heat, conductivity)
SOLIDS = {
    'steel': dict(label='Stainless steel (304)', rho=8000.0, Cp=500.0, kappa=16.2),
    'carbonSteel': dict(label='Carbon steel', rho=7850.0, Cp=490.0, kappa=50.0),
    'aluminium': dict(label='Aluminium (6061)', rho=2700.0, Cp=896.0, kappa=167.0),
    'copper': dict(label='Copper', rho=8940.0, Cp=385.0, kappa=390.0),
    'glass': dict(label='Glass', rho=2500.0, Cp=840.0, kappa=1.0),
    'brass': dict(label='Brass', rho=8500.0, Cp=380.0, kappa=115.0),
    'titanium': dict(label='Titanium (Ti-6Al-4V)', rho=4430.0, Cp=526.0, kappa=6.7),
    'castIron': dict(label='Cast iron', rho=7200.0, Cp=460.0, kappa=52.0),
    'inconel718': dict(label='Inconel 718', rho=8190.0, Cp=435.0, kappa=11.4),
    'magnesium': dict(label='Magnesium (AZ31)', rho=1770.0, Cp=1000.0, kappa=96.0),
    'tungsten': dict(label='Tungsten', rho=19300.0, Cp=134.0, kappa=174.0),
    'silicon': dict(label='Silicon', rho=2330.0, Cp=705.0, kappa=148.0),
    'alumina': dict(label='Alumina', rho=3900.0, Cp=880.0, kappa=30.0),
    'concrete': dict(label='Concrete', rho=2300.0, Cp=880.0, kappa=1.4),
    'brick': dict(label='Brick', rho=1900.0, Cp=840.0, kappa=0.72),
    'wood': dict(label='Wood (pine, across the grain)', rho=510.0, Cp=1380.0, kappa=0.12),
    'abs': dict(label='ABS', rho=1050.0, Cp=1400.0, kappa=0.18),
    'pvc': dict(label='PVC', rho=1380.0, Cp=900.0, kappa=0.19),
    'hdpe': dict(label='Polyethylene (HDPE)', rho=950.0, Cp=1900.0, kappa=0.45),
    'ptfe': dict(label='PTFE', rho=2200.0, Cp=1000.0, kappa=0.25),
    'nylon': dict(label='Nylon', rho=1140.0, Cp=1700.0, kappa=0.25),
    'epoxyGlass': dict(label='Circuit board (FR4, across)', rho=1850.0, Cp=1100.0, kappa=0.3),
    'rubber': dict(label='Rubber', rho=1100.0, Cp=2000.0, kappa=0.16),
    'foam': dict(label='Insulation: polyurethane foam', rho=32.0, Cp=1400.0, kappa=0.026),
    'mineralWool': dict(label='Insulation: mineral wool', rho=80.0, Cp=840.0, kappa=0.038),
    'ice': dict(label='Ice', rho=917.0, Cp=2050.0, kappa=2.2),
    'custom': dict(label='Custom'),
}

# turbulence models: kind, the transported fields, the wall treatment of nut
TURBULENCE = {
    'laminar': dict(label='Laminar', kind='laminar', fields=()),
    'kOmegaSST': dict(label='k-omega SST', kind='RAS', fields=('k', 'omega')),
    # laminar-turbulent transition: 'own' is the model of libtransitionModels.so (tools/solver/openfoam/transitionModels)
    # written instead of OpenFOAM's own where its additions are needed (transition_model)
    'kOmegaSSTLM': dict(label='k-omega SST with transition (gamma-Re-theta)', kind='RAS', fields=('k', 'omega', 'gammaInt', 'ReThetat'),
                        own='transitionSST'),
    'kkLOmega': dict(label='k-kL-omega (transition)', kind='RAS', fields=('kt', 'kl', 'omega'), own='transitionKKL'),
    'kEpsilon': dict(label='k-epsilon', kind='RAS', fields=('k', 'epsilon')),
    'realizableKE': dict(label='Realizable k-epsilon', kind='RAS', fields=('k', 'epsilon')),
    'RNGkEpsilon': dict(label='RNG k-epsilon', kind='RAS', fields=('k', 'epsilon')),
    'kOmega': dict(label='k-omega (Wilcox)', kind='RAS', fields=('k', 'omega')),
    'SpalartAllmaras': dict(label='Spalart-Allmaras', kind='RAS', fields=('nuTilda',)),
    'kOmegaSSTDES': dict(label='k-omega SST DES', kind='LES', fields=('k', 'omega')),
    'SpalartAllmarasDDES': dict(label='Spalart-Allmaras DDES', kind='LES', fields=('nuTilda',)),
    'WALE': dict(label='LES, WALE', kind='LES', fields=()),
    'Smagorinsky': dict(label='LES, Smagorinsky', kind='LES', fields=()),
    'kEqn': dict(label='LES, k equation', kind='LES', fields=('k',)),
}

ROLES = {
    'wall': dict(label='Wall', colour='#8b97a8'),
    'velocityInlet': dict(label='Velocity inlet', colour='#3ecf8e'),
    'massFlowInlet': dict(label='Mass-flow inlet', colour='#2fb3a3'),
    'totalPressureInlet': dict(label='Total-pressure inlet', colour='#7bd65a'),
    'pressureOutlet': dict(label='Pressure outlet', colour='#ff6b5e'),
    'farField': dict(label='Far field (free stream)', colour='#5aa9ff'),
    # (two fluids with a free surface only: total pressure, the light fluid flows in and out)
    'atmosphere': dict(label='Atmosphere (open boundary)', colour='#9fd8ff'),
    'supersonicInlet': dict(label='Supersonic inlet', colour='#9be15d'),
    'supersonicOutlet': dict(label='Supersonic outlet', colour='#ff9f43'),
    'slidingInterface': dict(label='Sliding interface', colour='#c77dff'),
    # one of the two periodic sides of a sector (a rotor passage), not joined yet: the couple is made by
    # tools/solver/sliding.py join_periodic (Solver tab: "Join the periodic sides"); afterwards the original patch
    # holds only what the other side does not cover (slidingInterface)
    'periodic': dict(label='Periodic (rotational)', colour='#e39bff'),
    'symmetry': dict(label='Symmetry', colour='#f2c14e'),
    'constraint': dict(label='Defined by the mesh', colour='#b08cff'),
    'unassigned': dict(label='Unassigned', colour='#ff4fd8'),
}
# patch types the mesh fixes: the boundary condition follows the type
CONSTRAINT_TYPES = ('cyclic', 'cyclicAMI', 'cyclicSlip', 'empty', 'wedge', 'processor', 'processorCyclic',
                    'nonConformalCyclic', 'nonConformalError', 'symmetryPlane', 'symmetry', 'internal')
# the patch type each role needs in polyMesh/boundary
ROLE_PATCH_TYPE = {'supersonicInlet': 'patch', 'supersonicOutlet': 'patch', 'wall': 'wall', 'velocityInlet': 'patch', 'massFlowInlet': 'patch', 'totalPressureInlet': 'patch',
                   'pressureOutlet': 'patch', 'farField': 'patch', 'symmetry': 'symmetry', 'slidingInterface': 'patch',
                   'atmosphere': 'patch', 'periodic': 'patch'}
# Two fluids with a free surface (physics.flow 'vof', OpenFOAM's incompressibleVoF): the boundary roles it takes, and
# how many regions of one fluid or the other can be placed at the start (initial.region1 .. region4)
VOF_ROLES = ('wall', 'velocityInlet', 'pressureOutlet', 'atmosphere', 'symmetry', 'constraint', 'unassigned')
VOF_REGIONS = 4
VOF_SHAPES = ('box', 'sphere', 'cylinder')
OWN_FLOWS = ('incompressible', 'compressible', 'supersonic', 'vof')     # the flows written here; the others: physics/


class SetupError(Exception):
    pass


# ---------------------------------------------------------------- the mesh --
def strip_comments(text):
    return re.sub(r'/\*.*?\*/|//[^\n]*', '', text, flags=re.S)


def read_patches(case, region=None):
    """Patches of constant/polyMesh/boundary (or of a region's mesh): name, type, faces (in mesh order);
    a patch coupled to another region also has 'neighbourRegion'."""
    f = Path(case) / 'constant' / (region or '') / 'polyMesh' / 'boundary'
    if not f.exists():
        return []
    text = strip_comments(f.read_text(errors='replace'))
    text = re.sub(r'FoamFile\s*\{.*?\}', '', text, count=1, flags=re.S)
    # (the groups of a patch are written as a list in brackets: not part of the entry's structure)
    text = re.sub(r'inGroups\s+List<word>\s*\d*\s*\([^()]*\)\s*;', '', text)
    out = []
    for m in re.finditer(r'([A-Za-z_][\w.+-]*)\s*\{([^{}]*)\}', text):
        body = m.group(2)
        t = re.search(r'\btype\s+(\w+)\s*;', body)
        n = re.search(r'\bnFaces\s+(\d+)\s*;', body)
        if t and n:
            patch = {'name': m.group(1), 'type': t.group(1), 'faces': int(n.group(1))}
            if re.search(r'\bflatSide\s+yes\s*;', body):
                patch['type'] = 'empty'            # (a side of a 2D mesh, symmetric only while its cells are refined: physics/refine.py)
            r = re.search(r'\bneighbourRegion\s+([\w.+-]+)\s*;', body)
            if r:
                patch['neighbourRegion'] = r.group(1)
            r = re.search(r'\boriginalPatch\s+([\w.+-]+)\s*;', body)
            if r:
                patch['originalPatch'] = r.group(1)
            out.append(patch)
    # the two sides of a non-conformal couple: the patch each couple patch was made on is what is left of it
    # where the other side does not cover it ('cyclic': between two parts of the fluid, 'mapped': towards
    # another region)
    made_on = {q['originalPatch']: ('mapped' if q['type'].startswith('nonConformalMapped') else 'cyclic')
               for q in out if q.get('originalPatch') and (q['type'].startswith('nonConformalMapped') or q['type'] == 'nonConformalCyclic')}
    for q in out:
        if q['name'] in made_on:
            q['coupleSide'] = made_on[q['name']]
    return out


# A case joined from parts with a wall that conducts heat between the fluid and a solid part runs the fluid as a
# region of this name: OpenFOAM's decomposePar keeps the unnamed region under an empty name and looks the couple's
# neighbour up as "region0" ("region0 not found in table"), so such a case cannot be split for a parallel run while
# the fluid is the unnamed region. The mesh stays in constant/polyMesh (what the mesher, the GUI and the tools read);
# constant/fluid/polyMesh is a link to it, and the solver's files for the fluid are in 0/fluid, constant/fluid and
# system/fluid (see generate and write).
FLUID_REGION = 'fluid'


def _is_fluid_link(d):
    """constant/<name> is the fluid's region folder, its polyMesh a link to the case's own mesh."""
    m = d / 'polyMesh'
    return m.is_symlink() and m.resolve() == (d.parent / 'polyMesh').resolve()


def read_regions(case):
    """Names of the solid regions beside the case's own mesh (constant/<name>/polyMesh); not the fluid's own
    region folder (FLUID_REGION)."""
    c = Path(case) / 'constant'
    if not c.is_dir():
        return []
    return sorted(d.name for d in c.iterdir() if (d / 'polyMesh' / 'boundary').exists() and not _is_fluid_link(d))


def named_fluid(case):
    """FLUID_REGION when the case's fluid runs as a named region (a non-conformal wall towards a solid region:
    a case joined from parts), else None."""
    return FLUID_REGION if any(q['type'] == 'nonConformalMappedWall' for q in read_patches(case)) and read_regions(case) else None


def region_cells(case, region):
    """Number of cells of a region's mesh (from its owner file's note), 0 if unknown."""
    f = Path(case) / 'constant' / region / 'polyMesh' / 'owner'
    try:
        with open(f, 'rb') as fh:
            m = re.search(rb'nCells:\s*(\d+)', fh.read(2000))
        return int(m.group(1)) if m else 0
    except OSError:
        return 0


def is_coupled(patch):
    """A wall shared with another region: face to face (made by tools/solver/cht.py) or as a non-conformal
    couple between parts meshed separately (tools/parts/parts.py)."""
    return patch['type'].startswith('mapped') or patch['type'].startswith('nonConformalMapped')


def read_cell_zones(case):
    f = Path(case) / 'constant' / 'polyMesh' / 'cellZones'
    if not f.exists():
        return []
    text = strip_comments(f.read_text(errors='replace'))
    # a zone opens with "type cellZone;" or, as OpenFOAM 13's topoSet writes it, straight with "cellLabels"
    return re.findall(r'^\s*([A-Za-z_][\w.+-]*)\s*\{\s*(?:type\s+cellZone|cellLabels)', text, flags=re.M)


def mesh_quality(case):
    """Largest non-orthogonality and skewness from the case's checkMesh log, if there is one."""
    out = {}
    for name in ('log.checkMesh', 'log.checkMesh.all'):
        f = Path(case) / name
        if f.exists():
            t = f.read_text(errors='replace')
            m = re.search(r'Mesh non-orthogonality Max:\s*([\d.eE+-]+)', t)
            if m:
                out['maxNonOrtho'] = float(m.group(1))
            m = re.search(r'Max skewness = ([\d.eE+-]+)', t)
            if m:
                out['maxSkewness'] = float(m.group(1))
            m = re.search(r'cells:\s+(\d+)', t)
            if m:
                out['cells'] = int(m.group(1))
            m = re.search(r'Overall domain bounding box \(([^)]*)\) \(([^)]*)\)', t)
            if m:
                out['bounds'] = [[float(x) for x in m.group(1).split()], [float(x) for x in m.group(2).split()]]
            break
    return out


def guess_role(patch, names=()):
    n, t = patch['name'].lower(), patch['type']
    if t in CONSTRAINT_TYPES:
        return 'symmetry' if t in ('symmetry', 'symmetryPlane') else 'constraint'
    # the two sides of a non-conformal couple (tools/solver/sliding.py): what is left of them
    # where the other side does not cover them
    if 'nonConformalCyclic_on_' + patch['name'] in names or patch.get('coupleSide') == 'cyclic':
        return 'slidingInterface'
    if is_coupled(patch) or patch.get('coupleSide') == 'mapped':
        return 'wall'
    if re.search(r'inlet|inflow|upstream', n):
        return 'velocityInlet'
    if re.search(r'outlet|outflow|exit|downstream', n):
        return 'pressureOutlet'
    if re.search(r'farfield|far_field|freestream|ambient|atmosphere', n):
        return 'farField'
    if 'symm' in n:
        return 'symmetry'
    if t == 'wall':
        return 'wall'
    # periodic_1 / periodic_2, cyclic_a / cyclic_b: the two sides of a sector, to be joined
    if any(patch['name'] in pair for pair in periodic_pairs(names, strict=True)):
        return 'periodic'
    return 'unassigned'


# Pairs of names that say "the two sides of one sector": a common stem and an ending that differs only in the
# number or in one of these words (periodic_1 / periodic_2, cyclicA / cyclicB, side_low / side_high, ...).
PERIODIC_ENDINGS = (('1', '2'), ('a', 'b'), ('low', 'high'), ('lower', 'upper'), ('left', 'right'), ('min', 'max'),
                    ('minus', 'plus'), ('neg', 'pos'), ('start', 'end'), ('front', 'back'))
PERIODIC_WORD = re.compile(r'period|cycl', re.I)
SECTOR_WORD = re.compile(r'sector|side|passage', re.I)


def periodic_pairs(names, strict=False):
    """Pairs of patch names that look like the two periodic sides of a sector, the likeliest first: [(a, b), ...],
    each name in at most one pair. First those whose common stem says periodic or cyclic (periodic_1 /
    periodic_2), then those that say sector, side or passage, then any other pair of endings (strict: only the
    first kind). A numbered pair is left out where more than two names share its stem (blade_1 .. blade_4 are four
    blades, not two sides)."""
    found = []
    lower = {n.lower(): n for n in names}
    for n in names:
        low = n.lower()
        for x, y in PERIODIC_ENDINGS:
            if low.endswith(x) and len(low) > len(x):
                stem = low[:-len(x)]
                other = lower.get(stem + y)
                if other and other != n:
                    rank = 0 if PERIODIC_WORD.search(stem) else (1 if SECTOR_WORD.search(stem) else 2)
                    found.append((rank, n, other, stem if x.isdigit() else None))
    found.sort(key=lambda t: t[0])
    out, used = [], set()
    for rank, a, b, numbered in found:
        if a in used or b in used or (strict and rank > 0):
            continue
        if numbered is not None and rank > 0 and \
                sum(1 for q in names if q.lower().startswith(numbered) and q.lower()[len(numbered):].isdigit()) > 2:
            continue
        out.append((a, b))
        used.update((a, b))
    return out


def is_joined(patches, q):
    """Whether patch q is a side of a non-conformal couple (a couple patch was made on it)."""
    return bool(q.get('coupleSide')) or any(p.get('originalPatch') == q['name'] for p in patches) or \
        any(p['name'] == 'nonConformalCyclic_on_' + q['name'] for p in patches)


def periodic_pairs_of(patches, strict=False):
    """periodic_pairs among the patches of a mesh that can be a periodic side (not set by the mesh, not joined); a
    pair of wall patches only when their names say periodic, cyclic, sector, side or passage (wall_1 and wall_2 are
    two walls)."""
    free = {q['name']: q for q in patches if q['type'] not in CONSTRAINT_TYPES and not is_coupled(q) and not q.get('coupleSide')}
    out = []
    for a, b in periodic_pairs(list(free), strict):
        if 'wall' in (free[a]['type'], free[b]['type']) and not all(PERIODIC_WORD.search(n) or SECTOR_WORD.search(n) for n in (a, b)):
            continue
        out.append((a, b))
    return out


# -------------------------------------------------------------- the model --
def suggested_cores(case):
    """Processor cores for a first run: the machine's cores (not its hardware threads), but no more than one
    per 30 000 cells: a small mesh on many cores runs slower, not faster."""
    phys = set()
    try:
        pid = '0'
        for line in open('/proc/cpuinfo'):
            if line.startswith('physical id'):
                pid = line.split(':')[1].strip()
            elif line.startswith('core id'):
                phys.add((pid, line.split(':')[1].strip()))
    except OSError:
        pass
    n = len(phys) or (os.cpu_count() or 4)
    cells = 0
    # the cell count: the mesher's status line, the mesh check's log, or the note OpenFOAM writes into owner
    for name, pat, limit in (('STATUS', rb'cells=(\d+)', 4000), ('log.checkMesh', rb'cells:\s+(\d+)', 200000),
                             ('constant/polyMesh/owner', rb'nCells:\s*(\d+)', 2000)):
        try:
            with open(Path(case) / name, 'rb') as f:
                m = re.search(pat, f.read(limit))
            if m:
                cells = int(m.group(1))
                break
        except OSError:
            pass
    return max(1, min(n, cells // 30000)) if cells else min(n, 4)


def defaults(case):
    patches = read_patches(case)
    return {
        'version': 2,
        'physics': {
            'flow': 'incompressible',           # incompressible | compressible | supersonic (density-based)
            'inviscid': False,                  # supersonic: no viscosity, walls slip
            'time': 'steady',                   # steady | pseudo (steady by local time stepping) | transient
            'turbulence': 'kOmegaSST',
            'fluid': 'air',
            'rho': FLUIDS['air']['rho'], 'mu': FLUIDS['air']['mu'], 'Cp': FLUIDS['air']['Cp'],
            'Pr': FLUIDS['air']['Pr'], 'molWeight': FLUIDS['air']['molWeight'],
            'viscosityLaw': 'constant',         # constant | sutherland (compressible)
            'densityLaw': 'perfectGas',         # perfectGas | constant (a liquid with energy: for heat transfer)
            'transonic': False,
            'rotation': False, 'rotationZone': 'all', 'rotationOrigin': [0.0, 0.0, 0.0],
            'rotationAxis': [1.0, 0.0, 0.0], 'rotationRpm': 0.0,
            # the axes the axis point and direction are given in: 'global' (x, y, z of the model) or 'body': a
            # coordinate system fixed to the body, given by where its origin lies in the model, its x axis and
            # a second direction that fixes its y axis (z = x cross y)
            'rotationAxes': 'global', 'rotationAxesOrigin': [0.0, 0.0, 0.0],
            'rotationAxesX': [1.0, 0.0, 0.0], 'rotationAxesY': [0.0, 1.0, 0.0],
            'rotationMethod': 'frame',          # frame (steady, frozen rotor) | slidingMesh (the zone's mesh turns; transient)
                                                # | walls (a body given by its walls turns and travels; the mesh round it
                                                #   moves with it and is replaced by a new one at set times; transient)
            # method walls: the walls of the body, its steady travel and its travel to and fro (with rotationFrequency's
            # sister rotationTravelFrequency), and how often the mesh is replaced by one made with the body where it then
            # is (0: never; the meshes are made by tools/solver/remesh.py into constant/meshes/<time>)
            'rotationPatches': [], 'rotationTravel': [0.0, 0.0, 0.0],
            'rotationTravelAmplitude': [0.0, 0.0, 0.0], 'rotationTravelFrequency': 0.0,
            'remeshInterval': 0.0,
            # A body moved by the flow (the fluid's force on its walls moves it; up to six degrees of freedom).
            # bodyKind 'walls': a rigid body given by its walls; the mesh round it moves with it out to bodyInner
            # and stretches out to bodyOuter. 'zone': a part behind a sliding interface, turning about a fixed
            # axis (the rotation entries give zone, axis, point, inertia about the axis, starting speed, load).
            # Mass properties: mass, centre of mass, the inertia matrix about the centre of mass (six numbers:
            # Ixx Iyy Izz, Ixy Ixz Iyz). bodyFree: free to move along x, y, z and to turn about x, y, z.
            'bodyMotion': False, 'bodyKind': 'walls', 'bodyPatches': [],
            'bodyMass': 1.0, 'bodyCentre': [0.0, 0.0, 0.0],
            'bodyInertia': [1.0, 1.0, 1.0], 'bodyInertiaProducts': [0.0, 0.0, 0.0],
            'bodyFreeX': True, 'bodyFreeY': True, 'bodyFreeZ': True,
            'bodyTurnX': True, 'bodyTurnY': True, 'bodyTurnZ': True,
            'bodyVelocity': [0.0, 0.0, 0.0], 'bodyAngularVelocity': [0.0, 0.0, 0.0],
            'bodyGravity': [0.0, 0.0, 0.0], 'bodyInner': 0.0, 'bodyOuter': 0.0,
            # springs and dampers on the body (OpenFOAM's restraints), all off at 0. A spring between a point fixed in
            # space (bodySpringAnchor) and a point of the body (bodySpringAttach, where it is at the start; None: the
            # centre of mass; an anchor of None: where the attachment point starts, so the spring is relaxed at the
            # start for a rest length 0): stiffness N/m, damping N s/m along the spring, rest length m. A damper on the
            # body's velocity, N s/m. A spring that turns the body back to its starting attitude, N m/rad, with
            # damping N m s/rad (about the one free axis, or about all three); a damper on its rate of turning,
            # N m s/rad. Points in the axes the body is given in (bodyAxes).
            'bodyRestraints': False,
            # how much of the newly computed acceleration a correction inside the time step takes (OpenFOAM's
            # accelerationRelaxation): 0 = automatic, from the mass of the fluid that moves along (automatic.body_relaxation)
            'bodyRelax': 0.0,
            'bodySpringStiffness': 0.0, 'bodySpringDamping': 0.0, 'bodySpringRestLength': 0.0,
            'bodySpringAnchor': None, 'bodySpringAttach': None, 'bodyDamper': 0.0,
            'bodyTurnSpringStiffness': 0.0, 'bodyTurnSpringDamping': 0.0, 'bodyTurnDamper': 0.0,
            # the density of the body's material: given (above 0), the mass, the centre of mass and the inertia
            # matrix are worked out from the shape the body's walls enclose in the mesh, and filled in
            'bodyDensity': 0.0,
            # bodyState: set by tools/solver/remesh.py continue, when the mesh was made anew with the body where it
            # had got to: {'time', 'centre', 'orientation' (9 numbers, by rows), 'velocity', 'angularMomentum'}, along
            # the model's axes and in the body's frame as OpenFOAM writes them. The mover then starts from there
            # (the values above stay as they describe the body at the very start). None: the body is at its start.
            # bodyTest: a dry run of the motion: the body is moved by the acceleration on it alone, without the
            # fluid's force (OpenFOAM's "test" of the mover).
            'bodyState': None, 'bodyTest': False,
            # bodyRemesh: the mesh round the body stretches as the body moves and gives out at about 50 degrees of
            # turning. With this on the run stops by itself when the body has turned by bodyRemeshAngle or travelled
            # bodyRemeshTravel (0: half the band between bodyInner and bodyOuter) since the mesh was made, or done a
            # share of each that comes to as much together (tools/solver/run.py body_remesh_share); a mesh is made
            # with the body where it is (tools/solver/remesh.py continue), and the run goes on.
            'bodyRemesh': True, 'bodyRemeshAngle': 25.0, 'bodyRemeshTravel': 0.0,
            # as rotationAxes, for the body moved by the flow: in 'body' the centre of mass, the inertia matrix,
            # the free directions and the starting velocities are in the body's own coordinate system
            # (as a CAD system reports a part's mass properties); gravity stays along the model's axes
            'bodyAxes': 'global', 'bodyAxesOrigin': [0.0, 0.0, 0.0],
            'bodyAxesX': [1.0, 0.0, 0.0], 'bodyAxesY': [0.0, 1.0, 0.0],
            # a sliding region: turns at rotationRpm ('steady') or rocks about the axis ('oscillating':
            # angle = rotationAmplitude sin(2 pi rotationFrequency t))
            'rotationMotion': 'steady', 'rotationAmplitude': 10.0, 'rotationFrequency': 1.0,
            # 'free': the region turns as the fluid's torque on its walls drives it (a body about a fixed axis):
            # moment of inertia about the axis, kg m2; a load that brakes in proportion to the speed, N m s/rad;
            # rotationRpm is then the speed it starts with
            'rotationInertia': 0.01, 'rotationDamping': 0.0,
            # Two fluids with a free surface (flow 'vof'): fluid 1 is the one the phase fraction alpha.<name> counts
            # (alpha 1: all fluid 1), usually the liquid; each with a name (a word: it names OpenFOAM's files), a named
            # fluid that fills in its properties, density and viscosity; the surface tension between them (N/m, 0
            # allowed); gravity (m/s2), which also fixes what "height" means for the fill level and the reference
            # height of the pressure (the height against gravity, along -g)
            'phase1': 'water', 'phase1Fluid': 'water', 'rho1': FLUIDS['water']['rho'], 'mu1': FLUIDS['water']['mu'],
            'phase2': 'air', 'phase2Fluid': 'air', 'rho2': FLUIDS['air']['rho'], 'mu2': FLUIDS['air']['mu'],
            'sigma': 0.07, 'gravity': [0.0, 0.0, -9.81],
        },
        'boundaries': {p['name']: {'role': guess_role(p, [q['name'] for q in patches])} for p in patches},
        # solid regions (conjugate heat transfer): material, starting temperature, the heat condition of each
        # outer patch (adiabatic | temperature | convection | flux)
        'solids': {r: dict(material='steel', T=300.0, boundaries={q['name']: {'thermal': 'adiabatic'}
                                                                    for q in read_patches(case, r) if not is_coupled(q)},
                           **{k: SOLIDS['steel'][k] for k in ('rho', 'Cp', 'kappa')}) for r in read_regions(case)},
        'initial': {
            'U': [0.0, 0.0, 0.0], 'p': 0.0, 'T': 288.15,
            'intensity': 0.05, 'viscosityRatio': 10.0, 'referenceSpeed': 0.0,
            'potentialFlow': False,
            # flow 'vof': where the fluids are at the start. fill 'level': fluid 1 below the height fillLevel (measured
            # against gravity), fluid 2 above; 'none': fluid 2 everywhere. Then regions 1..regions (at most
            # VOF_REGIONS), each initial.region<i> = {'shape': box | sphere | cylinder, 'fluid': phase1 | phase2, 'min', 'max'
            # (box), 'centre', 'radius' (sphere), 'point1', 'point2', 'radius' (cylinder)}, later ones over earlier
            'fill': 'level', 'fillLevel': 0.0, 'regions': 0,
        },
        'numerics': {
            'accuracy': 'balanced',             # robust | balanced | accurate
            'gradient': 'auto',                 # auto | gaussLinear | leastSquares; auto: least squares for incompressible flow (p: Gauss linear)
            'gradientLimiter': 1.0,             # cellLimited coefficient: 1 strongest, 0 none
            'limiterType': 'minmod',            # minmod (OpenFOAM's plain cellLimited) | venkatakrishnan (cellLimited<Venkatakrishnan>)
            # not in the form: leastSquaresLimited is kept for experiments only (it broke the cylinder, the propeller
            # and the laminar airfoil; see the gradient schemes below). Set it in the saved model by hand.
            'pressureGradient': 'gaussLinear',
            # the density-based solver (physics.flow supersonic): its face flux and, for AUSM+-up, the reference
            # Mach number (0: from the free stream). central writes the same files as before (shockFluid,
            # shockFluidMRF); ausm, hllc and roe use the add-on densityFluid (tools/solver/openfoam/densityFluid).
            'densityFlux': 'central',           # central | ausm | hllc | roe
            'densityMachRef': 0.0,
            # its stepping in a steady (pseudo-time) run: explicit writes the same files as before; implicit uses
            # densityFluid's implicit step (LU-SGS) with the automatic Courant number (it starts at cflStart, the
            # solver pushes it towards cflMax and takes it down, not below cflMin, when a step was too long) and
            # the Venkatakrishnan reconstruction (docs/design/density_based_solver.md)
            'densityStepping': 'explicit',      # explicit | implicit
            'cflStart': 5.0, 'cflMin': 1.0, 'cflMax': 100.0,
            # the most a cell's density or pressure may change in one implicit iteration, as a share of its value
            # (larger changes are scaled back, and how many cells wanted more steers the Courant number); 0: no limit
            'cflMaxUpdate': 0.2,
            # the density-based solver's open boundaries (densityFluid only, not in a rotating frame): characteristic
            # = the pressure outlet, velocity inlet and total-pressure inlet let acoustic waves leave and keep their
            # set values at the steady state (the add-on's condition 'characteristic' on p and U); fixed = the
            # usual conditions (fixed pressure, fixed velocity, total conditions), which reflect them.
            # fixed is the default since 2026-11-27: on the Sajben diffuser (total-pressure inlet, pressure outlet,
            # a shock on turbulent wall layers) the characteristic pair did not hold the back pressure (exit p/p0 0.73
            # and 0.83 for a set 0.82, mass flow a quarter low, not settled in 30 000 iterations); its small tests
            # (a pulse in a duct, the Mach 0.1 bump) pass. Until that is understood it is a choice, not the default.
            'densityOpenBoundaries': 'fixed',   # fixed | characteristic
            'nonOrthCorrectors': -1,            # -1 = from the mesh
            'nonOrthCorrection': 'auto',        # auto (from the mesh) | corrected | limited05 | limited033 | uncorrected
            'residualTarget': 1e-5,
            'relaxU': 0.7, 'relaxP': 0.3, 'relaxTurbulence': 0.7,
            'relaxEnergy': 0.0,                 # 0 = automatic (energy_relaxation)
            'pressureRelTol': 0.01,             # incompressible, steady: each pressure solve brings its residual down by this factor
            # how a steady incompressible run couples pressure and velocity: SIMPLE, or SIMPLEC (OpenFOAM's
            # 'consistent'), which needs no pressure relaxation and takes velocity factors near 0.9
            'steadyCoupling': 'SIMPLE',
            # Gentle start (steady pressure-based runs; gentle_start): on, the gentle factors below replace the three
            # above for the whole run, and a rotating frame (incompressible) comes up to its speed over rotationRamp
            # iterations from a tenth of it (rotation_ramp). Off writes the same files as before. The factors are not
            # raised again later: OpenFOAM 13 and 14 read a relaxation factor as a plain number, not a function of
            # time, and on the propeller (MRF, k-omega SST, water, y+ 1) raising them again made the run diverge.
            'gentleStart': 'off',               # off | on
            'gentleRelaxU': 0.3, 'gentleRelaxP': 0.1, 'gentleRelaxTurbulence': 0.4, 'rotationRamp': 200,
            'timeScheme': 'Euler',              # Euler | backward
            # a time-dependent run with more than one outer corrector: the share of each new solution that is taken in
            # each of them, the last one too (step_relaxation); 1 = no relaxation, as before
            'stepRelaxU': 1.0, 'stepRelaxP': 1.0, 'stepRelaxTurbulence': 1.0,
            'outerCorrectors': 1, 'pressureCorrectors': 2, 'pseudoCo': 0.5,
            # the passes of a time step end early (outerCorrectors is then the most): below a residual, or once it fell to a share
            'outerStop': False, 'outerStopResidual': 1e-4, 'outerStopDrop': 0.1,
            # pseudo-time marching with the pressure-based solver: the Courant number can be raised to
            # pseudoCoMax once the start is over (after pseudoRampAfter iterations; by the run's watcher, the
            # step then growing 2 % per iteration). The start from rest needs the low number. Off unless asked
            # for (0, or at or under pseudoCo): how far it can go depends on the case. A nozzle with wall
            # layers converged in 1600 iterations with 5 where 6000 at 0.5 were not enough; the same nozzle
            # inviscid converged with 1.5, and with 2 reached its state and then left it.
            'pseudoCoMax': 0.0, 'pseudoRampAfter': 200,
            'nutMaxCoeff': NUT_MAX,             # RAS: the largest turbulent viscosity, times the laminar one
        },
        'run': {
            'iterations': 1000, 'writeEvery': 100,
            # a steady run also ends when what is monitored (forces, moments, average pressures, temperatures,
            # heat) has stopped changing: by less than steadyBand percent of its size over steadyWindow
            # iterations (0: automatic, automatic.steady_test). Without such a monitor nothing is watched.
            'steadyStop': True, 'steadyWindow': 0, 'steadyBand': 0.0,
            # with force coefficients (reference values set): each coefficient is also steady when it changes by
            # less than these over the window (lift, side force and moments; drag) - run.steady_state
            'steadyLift': 1e-4, 'steadyDrag': 1e-5,
            'endTime': 1.0, 'deltaT': 1e-3, 'adjustTimeStep': True, 'maxCo': 1.0, 'writeInterval': 0.1,
            # flow 'vof': the largest Courant number of the interface (the flow through the cells the interface is in)
            'maxAlphaCo': 1.0,
            # and its longest time step: 'tension' = as the surface tension allows on this mesh (automatic.longest_step),
            # 'given' = maxDeltaT, 'free' = only the Courant numbers hold it
            'surfaceStep': 'tension', 'maxDeltaT': 1e-4,
            'cores': suggested_cores(case), 'keepLast': 0, 'writeFormat': 'binary',
            # A steady run in stages (tools/solver/stages.py), each going on from the result of the one before: a staged
            # start (stages: {id: {speed: % of rotationRpm, value: of the boundary value stageTarget, '' keeps the
            # last, iterations, steady: may end sooner when steady}}), then a sweep of the boundary value stageTarget
            # ('<patch>.<key>', the back pressure of a speed line) over sweepValues, each point at most sweepIterations
            # long. One row per stage and point is recorded in .solver/stages.json. sweepKeep: which results stay
            # (all | last | auto: last for a far field's angle of attack, else all; see sweep_keep).
            'staged': False, 'stageTarget': '', 'stages': {},
            'sweep': False, 'sweepValues': '', 'sweepIterations': 2500, 'sweepSteady': True, 'sweepKeep': 'auto', 'pointPictures': False,
        },
        'monitors': {
            'forcePatches': [], 'forceOrigin': [0.0, 0.0, 0.0],
            'dragDirection': [1.0, 0.0, 0.0], 'liftDirection': [0.0, 0.0, 1.0],
            'referenceArea': 1.0, 'referenceLength': 1.0, 'referenceDensity': 0.0,
            'flowRates': True, 'yPlus': True, 'pressurePatches': [],
            # force coefficients beside the forces (the forces and moments themselves are always recorded)
            'coefficients': False,
            # further monitors, each recorded every step: {id: {kind, name, ...}}
            #   force    patches, origin: force and moment on a group of walls of its own (a fin, a nose, a base)
            #   surface  patches, field, operation: a value over patches (average, smallest, largest, integral)
            #   volume   region, field, operation: a value over the cells of the fluid or of a solid
            #   probe    region, point, field: a value at a point
            'items': {},
        },
        'manualFiles': [],
    }


def merge(base, over):
    out = copy.deepcopy(base)
    for k, v in (over or {}).items():
        if isinstance(v, dict) and isinstance(out.get(k), dict):
            out[k] = merge(out[k], v)
        else:
            out[k] = copy.deepcopy(v)
    return out


def load(case):
    """The saved model merged over the defaults; patches that left the mesh are dropped."""
    case = Path(case)
    model = defaults(case)
    f = case / SETUP_FILE
    if CF.foreign(case):
        # set up by hand or by a tutorial: the case stays as it is until somebody chooses the form
        model['keep'] = True
        model['run']['cores'] = CF.describe(case)['cores'] or 1
    if f.exists():
        try:
            saved = json.loads(f.read_text())
        except ValueError:
            raise SetupError('%s is not readable JSON' % f)
        upgrade(saved)
        names = set(model['boundaries'])
        solids = {r: set(v['boundaries']) for r, v in model['solids'].items()}
        model = merge(model, saved)
        saved_monitors = saved.get('monitors') or {}
        if 'coefficients' not in saved_monitors and saved_monitors.get('forcePatches'):
            # a setup from before the coefficients became optional keeps its coefficient plots
            model['monitors']['coefficients'] = True
        model['boundaries'] = {k: v for k, v in model['boundaries'].items() if k in names}
        model['solids'] = {r: v for r, v in model.get('solids', {}).items() if r in solids}
        for r, v in model['solids'].items():
            v['boundaries'] = {k: b for k, b in v.get('boundaries', {}).items() if k in solids[r]}
    return model


def upgrade(saved):
    """A setup saved by an earlier version keeps the meaning it had (in place): where a default has changed since, the old one
    is written down."""
    if saved.get('version', 1) < 2:
        more = saved.get('px') or {}
        if (saved.get('physics') or {}).get('flow') == 'buoyant' or (saved.get('physics') or {}).get('flow') == 'species' and (more.get('species') or {}).get('gravityOn'):
            # version 2: the pressure outside an opening falls with height, and the outside is as warm as the start
            for b in (saved.get('boundaries') or {}).values():
                if b.get('role') in ('pressureOutlet', 'totalPressureInlet'):
                    b.setdefault('outside', 'same')
                    b.setdefault('T' if b['role'] == 'pressureOutlet' else 'T0', 288.15)
        for r in (more.get('regions') or {}).values():
            if isinstance(r, dict) and isinstance(r.get('fluid'), dict):
                upgrade(r['fluid'])
    saved['version'] = max(2, saved.get('version', 1))
    return saved


def save(case, model):
    f = Path(case) / SETUP_FILE
    f.parent.mkdir(parents=True, exist_ok=True)
    f.write_text(json.dumps(model, indent=1, sort_keys=True) + '\n')


def is_saved(case):
    return (Path(case) / SETUP_FILE).exists()


# ---------------------------------------------------------- derived values --
def physical_cores():
    try:
        out = subprocess.run(['lscpu', '-p=CORE,SOCKET'], capture_output=True, text=True).stdout
        return max(1, len({l for l in out.splitlines() if l and not l.startswith('#')}))
    except OSError:
        return os.cpu_count() or 1


def mag(v):
    return math.sqrt(sum(float(x) ** 2 for x in v))


def unit(v, fallback=(1.0, 0.0, 0.0)):
    m = mag(v)
    return [float(x) / m for x in v] if m > 0 else list(fallback)


class Ctx:
    """The model with what follows from it."""

    def __init__(self, case, model):
        self.case, self.m = Path(case), model
        ph = model['physics']
        self.body = bool(ph.get('bodyMotion')) and ph.get('bodyKind', 'walls') == 'walls'
        self.body_zone = bool(ph.get('bodyMotion')) and ph.get('bodyKind', 'walls') == 'zone'
        if self.body_zone:
            # the part turns as a sliding mesh driven by the flow: the same thing, asked for the other way
            ph = dict(ph, rotation=True, rotationMethod='slidingMesh', rotationMotion='free')
        ph = motion_in_global(ph)                    # given in a body-fixed coordinate system or not: along x, y, z from here on
        self.ph = ph
        self.body_travel_turns = self.body and body_travel_turns(ph)
        self.density_based = ph['flow'] == 'supersonic'   # shockFluid: Kurganov fluxes, shocks
        # two fluids that do not mix, with a free surface between them (incompressibleVoF)
        self.vof = ph['flow'] == 'vof'
        # a flow of tools/solver/physics (None: one of those written here); it says which of these it is most like
        self.physics, self.active = px.flow_of(model), []
        self.compressible = ph['flow'] in ('compressible', 'supersonic') or getattr(self.physics, 'LIKE', '') == 'compressible'
        self.inviscid = self.density_based and bool(ph.get('inviscid'))
        # the density-based solver has no steady algorithm: steady means pseudo-time marching
        self.steady = ph['time'] == 'steady' and not self.density_based   # SIMPLE-type iteration
        self.pseudo = ph['time'] == 'pseudo' or (ph['time'] == 'steady' and self.density_based)
        self.iterating = self.steady or self.pseudo    # counted in iterations, not seconds
        turb = 'laminar' if self.inviscid else ph['turbulence']           # inviscid: no stresses at all
        self.turb = TURBULENCE.get(turb, TURBULENCE['kOmegaSST'])
        self._mesh = None
        self._patch_plane = {}
        self.model_name = turb if turb in TURBULENCE else 'kOmegaSST'
        self.tfields = self.turb['fields']
        self.turbulent = self.turb['kind'] != 'laminar'
        self.transition = 'own' in self.turb
        self.rho, self.mu = float(ph['rho']), (0.0 if self.inviscid else float(ph['mu']))
        if self.vof:
            # fluid 1 (the counted one, usually the liquid) scales what one density does: force coefficients, the
            # starting turbulence
            self.phase1, self.phase2 = str(ph.get('phase1', 'water')), str(ph.get('phase2', 'air'))
            self.alpha = 'alpha.' + self.phase1
            self.rho1, self.mu1 = float(ph.get('rho1', 998.2)), float(ph.get('mu1', 1.002e-3))
            self.rho2, self.mu2 = float(ph.get('rho2', 1.225)), float(ph.get('mu2', 1.81e-5))
            self.rho, self.mu = self.rho1, self.mu1
        self.nu = self.mu / self.rho if self.rho > 0 else 1e-5
        self.Cp, self.Pr, self.W = float(ph['Cp']), float(ph['Pr']), float(ph['molWeight'])
        self.Rgas = R_UNIVERSAL / self.W if self.W > 0 else 287.0
        self.gamma = self.Cp / (self.Cp - self.Rgas) if self.Cp > self.Rgas else 1.4
        self.patches = read_patches(case)
        self.quality = mesh_quality(case)
        self.zones = read_cell_zones(case)
        # a sliding mesh turns the cells of the zone; a rotating frame adds the frame's forces and leaves the mesh
        self.sliding = bool(ph['rotation']) and ph.get('rotationMethod', 'frame') == 'slidingMesh'
        self.oscillating = self.sliding and ph.get('rotationMotion', 'steady') == 'oscillating'
        self.free_rotation = self.sliding and ph.get('rotationMotion', 'steady') == 'free'
        # a body given by its walls with its motion prescribed: the mesh round it moves and is re-made on the way
        self.moved_body = bool(ph['rotation']) and ph.get('rotationMethod', 'frame') == 'walls'
        self.rotating = bool(ph['rotation']) and not self.sliding and not self.moved_body
        # the frame covers the whole mesh (a rotor passage), not a zone around a propeller
        self.frame_everywhere = self.rotating and ph['rotationZone'] not in self.zones
        # the density-based solver: central fluxes are OpenFOAM's shockFluid, in a rotating frame the add-on
        # shockFluidMRF; the upwind fluxes, and the implicit step with any flux, are the add-on densityFluid in
        # either frame (tools/solver/openfoam/shockFluidMRF, densityFluid)
        self.density_flux = str(model['numerics'].get('densityFlux', 'central')) if self.density_based else 'central'
        self.upwind_flux = self.density_flux in DENSITY_FLUX_SCHEMES and self.density_flux != 'central'
        # the implicit step (steady runs only: it is first order in time)
        self.density_implicit = self.density_based and self.pseudo and \
            str(model['numerics'].get('densityStepping', 'explicit')) == 'implicit'
        self.density_module = self.density_based and (self.upwind_flux or self.density_implicit)
        if self.density_module:
            self.solver = 'densityFluid'
        else:
            self.solver = ('shockFluidMRF' if self.rotating else 'shockFluid') if self.density_based \
                else ('fluid' if self.compressible else ('incompressibleVoF' if self.vof else 'incompressibleFluid'))
        self.directed_total_inlet = any(
            self.role(q) == 'totalPressureInlet' and model['boundaries'].get(q['name'], {}).get('direction') == 'vector'
            for q in self.patches)
        self.pname = 'p'
        # conjugate heat transfer: solid regions beside the fluid, which is the case's own mesh
        self.regions = read_regions(case)
        self.cht = bool(self.regions)
        self.fluid_region = named_fluid(case) if self.cht else None
        # a liquid with an energy equation: constant density, energy as internal energy
        self.liquid = self.compressible and not self.density_based and ph.get('densityLaw', 'perfectGas') == 'constant'
        self.energy = 'e' if self.liquid else 'h'
        self.fields = ['U', 'p'] + (['T'] if self.compressible else []) + list(self.tfields) \
            + (['nut'] if self.turbulent else []) + (['alphat'] if self.turbulent and self.compressible else [])
        if self.vof:
            # the solver's pressure is p_rgh (p less the hydrostatic part); p is computed from it, not read
            self.fields = ['U', 'p_rgh', self.alpha] + list(self.tfields) + (['nut'] if self.turbulent else [])
        # what the modules of tools/solver/physics may change (context): is the solver's pressure in Pa (else divided by
        # the density), and is it counted from vacuum; does something other than an inlet or a wall drive the flow; the
        # boundary types that fix the pressure level and those the mass flow is recorded through, and the flux recorded;
        # dimensions of further fields; the solver of each region where it is not fluid and solids
        self.pascal = self.compressible or self.vof
        self.absolute = self.compressible and not self.liquid
        if self.physics:
            self.absolute = px.absolute(model)
        self.driven = False
        self.pressure_roles = ('pressureOutlet', 'totalPressureInlet', 'farField', 'supersonicInlet')
        self.open_roles = ('velocityInlet', 'massFlowInlet', 'totalPressureInlet', 'pressureOutlet', 'farField',
                           'supersonicInlet', 'supersonicOutlet')
        self.flux = 'rhoPhi' if self.vof else 'phi'
        self.dims = {}
        self.region_solvers = None
        px.context(self)

    def px(self, name):
        """The values a module of tools/solver/physics keeps in the setup, its defaults filled in."""
        return px.values(self, name)

    def fixes_pressure(self):
        """Does a boundary set the pressure level?"""
        return any(self.role(q) in self.pressure_roles for q in self.patches)

    # pressure as the solver wants it (two fluids: in Pa, as the density changes across the interface)
    def p_file(self, pascal):
        return float(pascal) if self.pascal else float(pascal) / self.rho

    def boundary(self, name):
        return self.m['boundaries'].get(name, {'role': 'unassigned'})

    def role(self, patch):
        if patch.get('flatSide'):
            return 'symmetry'
        if patch['type'] in CONSTRAINT_TYPES and patch['type'] not in ('symmetry', 'symmetryPlane'):
            return 'constraint'
        role = self.boundary(patch['name']).get('role', 'unassigned')
        if role == 'periodic' and patch.get('coupleSide') == 'cyclic':
            # joined already (by the command line, say): what is left of the side where the other does not cover it
            return 'slidingInterface'
        return role

    def reference_speed(self, fallback=1.0, *, include_supersonic_inlets=False):
        """A speed to scale turbulence and time steps with: given, else the fastest inlet or far field."""
        given = float(self.m['initial'].get('referenceSpeed') or 0)
        if given > 0:
            return given
        best = mag(self.m['initial']['U'])
        for p in self.patches:
            b, r = bvalues(self, p), self.role(p)
            if r == 'velocityInlet':
                best = max(best, abs(float(b['speed'])) if b['specify'] == 'normal' else mag(b['velocity']))
            elif r == 'farField' or (include_supersonic_inlets and r == 'supersonicInlet'):
                best = max(best, mag(b['velocity']))
        return best if best > 0 else fallback

    def force_reference(self):
        """Inputs to the force coefficient and a field-specific explanation if undefined."""
        monitors = self.m['monitors']
        area = float(monitors['referenceArea'])
        specified_speed = float(self.m['initial'].get('referenceSpeed') or 0)
        speed = self.reference_speed(fallback=None, include_supersonic_inlets=True)
        specified_density = float(monitors.get('referenceDensity') or 0)
        density = specified_density or self.rho
        if not math.isfinite(area) or area <= 0:
            problem = ('monitors.referenceArea', 'Force coefficients require a positive reference area in m².')
        elif not math.isfinite(density) or density <= 0:
            density_field = 'monitors.referenceDensity'
            if not specified_density:
                if self.vof:
                    density_field = 'physics.rho1'
                elif not self.compressible:
                    density_field = 'physics.rho'
            problem = (density_field, 'Force coefficients require a positive reference density in kg/m³.')
        elif not math.isfinite(specified_speed) or specified_speed < 0 or not speed or not math.isfinite(speed):
            problem = ('initial.referenceSpeed', 'Set a positive reference speed in m/s for force coefficients, or supply an inlet or far-field speed.')
        elif not 0 < 0.5 * density * speed * speed * area < math.inf:
            problem = ('monitors.referenceArea', 'The reference density, speed and area give an unrepresentable force scale.')
        else:
            problem = None
        return area, density, speed, problem

    def turbulence_values(self, speed=None, intensity=None, ratio=None):
        """k, omega, epsilon, nuTilda, nut for a speed, intensity and viscosity ratio nut/nu."""
        U = self.reference_speed() if speed is None else max(float(speed), 1e-6)
        I = float(self.m['initial']['intensity'] if intensity is None else intensity)
        r = float(self.m['initial']['viscosityRatio'] if ratio is None else ratio)
        k = max(1.5 * (U * I) ** 2, 1e-12)
        nut = max(r * self.nu, 1e-12)
        omega = k / nut
        eps = 0.09 * k * k / nut
        out = {'k': k, 'omega': omega, 'epsilon': eps, 'nuTilda': nut, 'nut': nut,
               'gammaInt': 1.0, 'ReThetat': onset_re_theta(I), 'kt': k, 'kl': 0.0}
        if self.model_name == 'kkLOmega':
            out['omega'] = KKL_OMEGA * omega
        return out

    def marched(self):
        """Is the pressure equation solved once per time step, without iterating the step to convergence? True for
        every pressure-based run that is not SIMPLE-type steady: transient (PIMPLE with a fixed number of outer
        correctors, also one: PISO-like; moving and sliding meshes, the fluid of a conjugate heat transfer case)
        and pseudo-time marching (one outer corrector per local time step, no relaxation). A steady run repeats the
        pressure solve every iteration under relaxation; the density-based solver has no pressure equation."""
        return not self.steady and not self.density_based

    def non_orth(self, why=False):
        """(max non-orthogonality or None, laplacian scheme tail, correctors), and with why=True the reason as
        words. Chosen from the mesh (nonOrthCorrectors -1): 0 below 60 degrees, 1 to 75, 2 above; a run marched in
        time gets at least 1. Without any corrector the explicit non-orthogonal part of the pressure equation is
        never brought up to date within a step: on the 2D cylinder at Re 40 (mesh under 60 degrees, one outer
        corrector) it fed a spurious pressure spot in the wall layers that held the drag coefficient at 31 instead
        of about 1.5; with one corrector it does not form. A number given (0 or more) is used as given.
        The scheme tail is from the mesh too unless nonOrthCorrection names one: the correction in full, limited to
        a half or a third of the orthogonal part face by face (the limit only acts on the faces steep enough to
        reach it), or none; without a correction there is nothing for a corrector to bring up to date, so the
        mesh's choice of correctors is then none."""
        q = self.quality.get('maxNonOrtho')
        n = int(self.m['numerics']['nonOrthCorrectors'])
        given = {'corrected': 'corrected', 'limited05': 'limited corrected 0.5', 'limited033': 'limited corrected 0.33',
                 'uncorrected': 'uncorrected'}.get(self.m['numerics'].get('nonOrthCorrection', 'auto'))
        if q is None:
            tail, auto = 'limited corrected 0.5', 1
        elif q < 60:
            tail, auto = 'corrected', 0
        elif q < 75:
            tail, auto = 'limited corrected 0.5', 1
        else:
            tail, auto = 'limited corrected 0.33', 2
        if given:
            tail = given
        if given == 'uncorrected' and n < 0:
            return (q, tail, 0, 'none without a correction') if why else (q, tail, 0)
        raised = n < 0 and auto < 1 and self.marched()
        ncorr = n if n >= 0 else (max(auto, 1) if self.marched() else auto)
        if not why:
            return q, tail, ncorr
        if n >= 0:
            reason = 'user-defined'
        elif self.density_based:
            reason = ''                              # no pressure equation: the number is not written
        elif raised:
            reason = 'at least one for a time-marching run'
        elif q is None:
            reason = 'one, as no mesh check is available'
        elif q < 60:
            reason = 'none below 60 degrees for a steady run'
        elif q < 75:
            reason = 'one from 60 to 75 degrees'
        else:
            reason = 'two above 75 degrees'
        return q, tail, ncorr, reason


# ------------------------------------------------- boundary inputs per role --

# Help shown with a field that has none of its own (by the field's path in the form, or by the key and
# label of a boundary field): every field says what it is for.
FIELD_HELP = {
    'physics.rho': 'Density of the fluid, kg/m3. Air at 15 C: 1.225; water at 20 C: 998.',
    'physics.mu': 'Dynamic (molecular) viscosity of the fluid, Pa s. Air: 1.8e-5; water: 1.0e-3. With the density and a speed it sets the Reynolds number.',
    'physics.molWeight': 'Molar mass of the gas, g/mol. Air: 28.96. It sets the density through the ideal-gas law.',
    'physics.Cp': 'Specific heat capacity at constant pressure, J/(kg K). Air: 1005.',
    'physics.Pr': 'Ratio of momentum diffusivity to thermal diffusivity. Air: 0.71; water: 7.',
    'physics.viscosityLaw': 'Constant viscosity, or Sutherland\'s law, in which the viscosity of a gas increases with temperature (recommended for high-speed or heated flow).',
    'physics.inviscid': 'Solves the Euler equations: viscosity is neglected, walls are slip walls and no boundary layer forms. Suitable for a first estimate of a supersonic flow.',
    'physics.rotationZone': 'The cell zone that rotates.',
    'physics.rotationOrigin': 'A point on the rotation axis, x y z in metres.',
    'physics.rotationAxis': 'Direction of the rotation axis. A positive speed is counter-clockwise when viewed from the tip of this vector (right-hand rule).',
    'physics.rotationFrequency': 'Oscillation frequency, Hz.',
    'physics.rotationTravelAmplitude': 'Amplitude of the oscillating translation to either side, x y z in metres.',
    'physics.rotationTravelFrequency': 'Frequency of the oscillating translation, Hz.',
    'physics.rotationInertia': 'Moment of inertia of the rotating part about its axis, kg m2.',
    'physics.bodyMass': 'Mass of the body, kg.',
    'physics.bodyCentre': 'Centre of mass of the body, x y z in metres.',
    'physics.bodyVelocity': 'Initial velocity of the body, m/s.',
    'physics.bodyAngularVelocity': 'Initial angular velocity of the body, rad/s about x, y, z.',
    'physics.bodySpringRestLength': 'Free length of the spring, at which it exerts no force, m.',
    'physics.bodyTurnSpringDamping': 'Damping coefficient of the torsional spring, N m s/rad.',
    'initial.U': 'Initial velocity in every cell, x y z in m/s. A value near the inflow velocity shortens the startup; zero is a safe choice.',
    'initial.p': 'Initial pressure in every cell.',
    'initial.T': 'Initial temperature in every cell, K.',
    'initial.intensity': 'Initial turbulence intensity as a fraction of the reference speed (0.05 is 5 %). It has little influence on the converged result of a steady run.',
    'initial.viscosityRatio': 'Initial ratio of turbulent to molecular viscosity. 1 to 10 for an external flow, 10 to 100 inside ducts and machines.',
    'numerics.residualTarget': 'The run stops when every equation\'s residual (the scaled imbalance of the equation) is below this value. 1e-5 is typical; steady monitored values are the better convergence criterion: with forces monitored and "Stop when the monitored values are steady" on, the run ends on the forces only and this target is not used.',
    'numerics.relaxU': 'Under-relaxation factor for velocity: the fraction of each velocity update that is applied per iteration (0 to 1). Lower values are more stable but converge more slowly; 0.7 is the standard value, 0.5 suits a difficult startup.',
    'numerics.steadyCoupling': 'Algorithm that couples pressure and velocity in each iteration.',
    'numerics.relaxP': 'Under-relaxation factor for pressure: the fraction of each pressure update that is applied per iteration. 0.3 is the standard value; reduce it if the pressure oscillates.',
    'numerics.pressureRelTol': 'Relative tolerance of the linear pressure solver in each iteration: 0.01 reduces its residual by a factor of 100, '
                               '0.1 by a factor of 10. With a pressure relaxation of 0.2 or less, 0.1 saves up to half the time per iteration and '
                               'gives the same converged result.',
    'numerics.relaxTurbulence': 'Under-relaxation factor for the turbulence equations: the fraction of each update that is applied per iteration. 0.7 is the standard value.',
    'numerics.relaxEnergy': 'Under-relaxation factor for the energy equation. 0 selects it automatically: 1 (no under-relaxation) for a liquid and for '
                            'conjugate heat transfer with solids, otherwise the factor of the turbulence equations (0.7 unless changed). Below 1, the temperature of solids and porous regions drifts '
                            'slowly towards its final value over many hundreds of iterations while the residuals are already small. The energy equation in the '
                            'solids is never under-relaxed. Reduce it to 0.9 if the temperature oscillates or the run diverges.',
    'numerics.gentleStart': 'Low under-relaxation factors for the whole run, with a linear ramp of the rotating-frame speed over the '
                            'first iterations. For runs that diverge within the first tens of iterations: rotating machinery in water '
                            '(a propeller at y+ 1 diverged at the blade root within 20 iterations with the standard factors), or a '
                            'difficult start from rest. Convergence is slower: typically two to three times the iterations. The '
                            'factors stay low until the end and are not raised again: on the propeller, raising them later made the '
                            'run diverge. Off uses the standard factors (above).',
    'numerics.gentleRelaxU': 'Under-relaxation factor for velocity for the whole run. 0.3 is recommended for startup ramping (standard value: 0.7).',
    'numerics.gentleRelaxP': 'Under-relaxation factor for pressure for the whole run. 0.1 is recommended for startup ramping (standard value: 0.3).',
    'numerics.gentleRelaxTurbulence': 'Under-relaxation factor for the turbulence equations (k, omega, epsilon, nuTilda; for a gas also the '
                                      'energy equation) for the whole run. 0.4 is recommended for startup ramping (standard value: 0.7). '
                                      'The factor for density stays at 0.05.',
    'numerics.rotationRamp': 'Number of iterations over which the rotational speed of the frame is ramped linearly from 10 % to its full '
                             'value. 0: full speed from the first iteration. The steady-state stopping criterion ignores the iterations of the ramp.',
    'numerics.pseudoRampAfter': 'Number of iterations at the initial Courant number before it is raised.',
    'numerics.pressureCorrectors': 'Pressure solves per time step. 2 is the standard value; 3 for large time steps.',
    'numerics.timeScheme': 'Euler is first order in time and robust; backward and Crank-Nicolson are second order (recommended for vortex shedding and other unsteady flow).',
    'run.iterations': 'Maximum number of iterations. A steady case typically needs a few hundred to a few thousand; the run stops earlier when the stopping criterion below is met.',
    'run.writeEvery': 'The complete solution is saved at this iteration interval. Each saved solution takes disk space; Results shows the last one.',
    'run.endTime': 'Physical time at which the run ends, s.',
    'run.deltaT': 'The time step, s. With adaptive time stepping (below) it is only the initial time step.',
    'run.adjustTimeStep': 'Adaptive time stepping: the solver sets each time step so that the Courant number stays below the limit. Robust, and usually faster.',
    'run.maxCo': 'Maximum number of cells the flow may cross in one time step. 1 is accurate; 5 to 10 is faster where only the final steady state matters. The supersonic solver needs 0.5 or less (0.2 is recommended).',
    'run.writeInterval': 'Physical time between saved solutions, s.',
    'monitors.dragDirection': 'Direction of the drag force: the free-stream direction, x y z. At an angle of attack a: cos a, sin a, 0.',
    'monitors.liftDirection': 'Direction of the lift force: perpendicular to the free stream. At an angle of attack a: -sin a, cos a, 0.',
    'monitors.forceOrigin': 'Reference point for the moments, x y z in metres (for an airfoil the quarter-chord point).',
    'monitors.referenceArea': 'Reference area for the force coefficients, m2. For a wing: chord times span.',
    'monitors.referenceLength': 'Reference length for the moment coefficients, m. For a wing: the chord.',
    'monitors.flowRates': 'Records the mass flow rate through every inlet and outlet during the run: the values must become steady and balance.',
    'monitors.yPlus': 'Writes wall y+ with each saved solution and plots its minimum, average and maximum on every wall in the run monitor. It shows whether the first cell suits the wall treatment (about 1 for resolved layers, 30 to 300 for wall functions).',
}
BOUNDARY_HELP = {
    ('p0', 'Total pressure'): 'Stagnation pressure of the incoming flow: static pressure plus dynamic pressure. The flow rate is part of the solution.',
    ('p', 'Static pressure'): 'The pressure at this boundary. Zero gauge pressure at the outlet is standard for incompressible flow: only pressure differences matter there.',
    ('p', 'Free-stream pressure'): 'Static pressure of the undisturbed free stream.',
    ('p', 'Pressure at the reference height'): 'Pressure at the height where the hydrostatic head is zero.',
    ('velocity', 'Velocity'): 'Velocity at this boundary, x y z in m/s.',
    ('velocity', 'Free-stream velocity'): 'Velocity of the undisturbed free stream, x y z in m/s. For an angle of attack a at speed V: V cos a, V sin a, 0. The boundary acts as an inlet where this vector points into the domain and as an outlet where it points out.',
    ('velocity', 'Wall velocity'): 'Velocity of the wall itself, x y z in m/s (a moving belt or lid).',
    ('specify', 'Velocity specification'): 'Velocity normal to the boundary, or the three velocity components (for an inclined inflow).',
    ('intensity', 'Turbulence intensity'): 'Turbulence intensity of the incoming flow: velocity fluctuation as a fraction of the mean speed. 0.001 for a low-turbulence wind tunnel or free air, 0.05 for a duct.',
    ('lengthScale', 'Turbulence length scale'): 'Length scale of the energy-carrying eddies in the incoming flow, m. About 7 % of the hydraulic diameter of a duct.',
    ('viscosityRatio', 'Eddy viscosity ratio'): 'Ratio of turbulent to molecular viscosity in the incoming flow.',
    ('T', 'Temperature'): 'Temperature of the flow at this boundary, K.',
    ('T', 'Wall temperature'): 'Prescribed wall temperature, K.',
    ('T', 'Static temperature'): 'Static temperature of the incoming flow, K.',
    ('T', 'Free-stream temperature'): 'Static temperature of the undisturbed free stream, K.',
    ('T', 'Backflow temperature'): 'Temperature assigned to flow that re-enters the domain through the outlet, K.',
    ('T0', 'Total temperature'): 'Stagnation temperature of the incoming flow, K.',
    ('massFlow', 'Mass flow rate'): 'Mass flow rate into the domain, kg/s, distributed uniformly over the boundary.',
    ('direction', 'Flow direction'): 'Normal to the boundary, or along a specified direction.',
    ('vector', 'Direction'): 'Direction of the incoming flow, x y z.',
    ('origin', 'Axis point'): 'A point on the rotation axis of the wall, x y z in metres.',
    ('axis', 'Axis direction'): 'Direction of the rotation axis of the wall.',
    ('rpm', 'Rotational speed'): 'Rotational speed of the wall, rpm.',
    ('thermal', 'Thermal condition'): 'Adiabatic (zero heat flux), a fixed temperature, or a fixed heat flux.',
    ('contactAngle', 'Contact angle value'): 'Angle between the free surface and the wall, measured through the liquid, degrees. Below 90: the liquid wets the wall.',
    ('level', 'Free-surface level at the inlet'): 'Fluid 1 enters below this level, fluid 2 above it.',
}


def F(key, label, type, default, unit=None, help=None, options=None, when=None, min=None):
    d = {'key': key, 'label': label, 'type': type, 'default': default}
    help = help or BOUNDARY_HELP.get((key, label))
    if unit:
        d['unit'] = unit
    if help:
        d['help'] = help
    if options:
        d['options'] = options
    if min is not None:
        d['min'] = min
    d['when'] = when
    return d


def boundary_fields(ctx, role):
    """Input fields of one role. 'when' is a function of the boundary's values."""
    out = plain_boundary_fields(ctx, role)
    return px.through(ctx, 'boundary_fields', out, role) if getattr(ctx, 'active', None) else out


def plain_boundary_fields(ctx, role):
    """The same without what the modules of tools/solver/physics change."""
    return vof_boundary_fields(ctx, role) if getattr(ctx, 'vof', False) else one_fluid_boundary_fields(ctx, role)


def vof_boundary_fields(ctx, role):
    """The roles of a case with two fluids and a free surface: those of one fluid that apply, with what the second
    fluid adds (which fluid comes in, the wall's contact angle), and the open boundary to the atmosphere."""
    if role not in ('wall', 'velocityInlet', 'pressureOutlet', 'atmosphere'):
        return []                                   # symmetry and the mesh's own types as for one fluid; others refused
    if role == 'atmosphere':
        return [F('p0', 'Total pressure', 'number', 0.0, 'Pa gauge',
                  'Total pressure of the ambient air. Outflow leaves at this pressure minus its dynamic pressure; inflow consists '
                  'of the lighter fluid. For the open top of a tank or a channel.')]
    if role == 'pressureOutlet':
        return [
            F('p', 'Pressure at the reference height', 'number', 0.0, 'Pa gauge',
              'The outlet pressure is hydrostatic: below the reference height it increases with depth according to the density of '
              'the fluid, above it according to the density of the lighter fluid. The downstream level is fixed at the reference height (the fill level).'),
            F('backflow', 'Backflow treatment', 'choice', 'prevent', options=[['prevent', 'Prevent backflow (robust)'], ['allow', 'Allow backflow']],
              help='Prevent backflow: faces with reversed flow act as a wall, which stabilises the startup.'),
        ]
    out = one_fluid_boundary_fields(ctx, role)
    if role == 'wall':
        out += [
            F('wetting', 'Contact angle', 'choice', 'none', options=[['none', 'Not specified (zero gradient)'], ['angle', 'Constant contact angle']],
              help='Wetting behaviour at the wall. Not specified: the angle follows from the flow (no wetting preference). A constant '
                   'contact angle is measured through fluid 1: below 90 degrees fluid 1 wets the wall and rises along it (water on glass '
                   'about 20 to 45 degrees), above 90 degrees the wall is non-wetting.', when=lambda b: b['motion'] != 'slip'),
            F('contactAngle', 'Contact angle value', 'number', 90.0, 'deg', when=lambda b: b['motion'] != 'slip' and b.get('wetting') == 'angle', min=0),
        ]
    elif role == 'velocityInlet':
        out[3:3] = [
            F('fluid', 'Inflow phase', 'choice', 'phase1', options=[['phase1', 'Fluid 1 (%s)' % ctx.phase1], ['phase2', 'Fluid 2 (%s)' % ctx.phase2],
                                                                      ['level', 'Stratified: fluid 1 below a level, fluid 2 above']],
              help='Stratified: the inlet faces below that level (measured against gravity) carry fluid 1, those above it fluid 2, '
                   'all at the velocity above (a channel inlet with the water surface at that level).'),
            F('level', 'Free-surface level at the inlet', 'number', 0.0, 'm', 'Measured against gravity, like the fill level.',
              when=lambda b: b.get('fluid') == 'level'),
        ]
    return out


def one_fluid_boundary_fields(ctx, role):
    """Input fields of one role for one fluid (all flow types but two fluids with a free surface)."""
    comp, turb = ctx.compressible, ctx.turbulent
    absp = getattr(ctx, 'absolute', comp and not ctx.liquid)    # a liquid's pressure is a level only: gauge
    pres_unit = 'Pa abs' if absp else 'Pa gauge'
    turb_fields = [
        F('intensity', 'Turbulence intensity', 'number', 0.05, '-', 'Velocity fluctuation divided by mean speed. 0.01 low turbulence, 0.05 pipe or duct, 0.1 highly turbulent.', min=0),
        F('lengthScale', 'Turbulence length scale', 'number', 0.01, 'm', 'Length scale of the energy-carrying eddies; about 7 % of the hydraulic diameter.', min=0),
    ] if turb else []
    if role == 'wall':
        motions = [['stationary', 'Stationary (no-slip)'], ['moving', 'Moving (specified velocity)'], ['rotating', 'Rotating (specified speed)'], ['slip', 'Slip (zero shear stress)']]
        if ctx.ph['rotation'] and not ctx.moved_body:
            motions.insert(1, ['frame', 'Moves with the rotating region' if ctx.sliding else 'Moves with the rotating frame'])
        out = [
            F('motion', 'Wall motion', 'choice', 'stationary', options=motions,
              help='Stationary: no-slip, at rest in the absolute frame. With a rotating frame, choose "Moves with the rotating frame" for blades and hub.'),
            F('velocity', 'Wall velocity', 'vector', [0.0, 0.0, 0.0], 'm/s', when=lambda b: b['motion'] == 'moving'),
            F('origin', 'Axis point', 'vector', [0.0, 0.0, 0.0], 'm', when=lambda b: b['motion'] == 'rotating'),
            F('axis', 'Axis direction', 'vector', [1.0, 0.0, 0.0], when=lambda b: b['motion'] == 'rotating'),
            F('rpm', 'Rotational speed', 'number', 0.0, 'rpm', when=lambda b: b['motion'] == 'rotating'),
        ]
        if turb and k_based(ctx):
            # The k-based wall function's own y+ (Cmu^0.25 sqrt(k) y / nu) is what OpenFOAM's yPlus reports on
            # it: in the viscous sublayer k goes to zero and that y+ with it (turbulent pipe, first cell at
            # y+ about 1 from the friction: reported mean 0.024). nutLowReWallFunction keeps nut 0 at the wall,
            # as the k-based one does below y+ 11, and its y+ comes from the wall shear.
            out.append(F('wallTreatment', 'Near-wall treatment', 'choice', 'functions',
                         options=[['functions', 'High y+ wall functions (first cell centre at y+ 30 to 100)'],
                                  ['blended', 'All y+ (blended wall function; first cell centre at y+ 1 to 300)'],
                                  ['resolved', 'Low y+, wall-resolved (first cell centre at y+ about 1)']],
                         help='Low y+: no wall function (zero eddy viscosity at the wall); the reported y+ is then '
                              'computed from the wall shear stress. High y+: the k-based wall function, whose y+ is '
                              'too small in cells inside the viscous sublayer. All y+: one continuous law of the wall '
                              'from the viscous sublayer through the buffer layer to the log layer (Spalding\'s law, '
                              'based on velocity) with omega blended between its sublayer and log-layer values; for a '
                              'wall with widely varying y+, such as a blade from root to tip.',
                         when=lambda b: b['motion'] != 'slip'))
        if comp:
            out += [
                F('thermal', 'Thermal condition', 'choice', 'adiabatic', options=[['adiabatic', 'Adiabatic'], ['temperature', 'Fixed temperature']]
                  + (px.wall_heat.OPTIONS if px.wall_heat.offered(ctx) else [])),
                F('T', 'Wall temperature', 'number', 300.0, 'K', when=lambda b: b['thermal'] == 'temperature', min=0),
            ] + (px.wall_heat.fields(F) if px.wall_heat.offered(ctx) else [])      # (tools/solver/physics/_wallheat.py)
        return out
    if role == 'velocityInlet':
        # At a velocity inlet the speed is known, so the turbulence can also be given as an eddy viscosity ratio
        # (STAR-CCM+ and Fluent ask for intensity and viscosity ratio): omega = k / (ratio nu) there.
        ratio_given = lambda b: b.get('turbulenceGiven', 'lengthScale') == 'viscosityRatio'
        vel_turb = [
            turb_fields[0],
            F('turbulenceGiven', 'Turbulence specification', 'choice', 'lengthScale',
              options=[['lengthScale', 'Intensity and length scale'], ['viscosityRatio', 'Intensity and eddy viscosity ratio']],
              help='Length scale: omega (or epsilon) follows from the turbulence length scale. Eddy viscosity ratio: it '
                   'follows from the ratio of turbulent to molecular viscosity, omega = k / (ratio x nu), as in '
                   'STAR-CCM+ and Fluent; 1 to 10 for a low-turbulence free stream (a towing tank, open water), 10 to 100 in ducts.'),
            dict(turb_fields[1], when=lambda b: not ratio_given(b)),
            F('viscosityRatio', 'Eddy viscosity ratio', 'number', 10.0, '-', when=ratio_given, min=0),
        ] if turb else []
        return [
            F('specify', 'Velocity specification', 'choice', 'normal', options=[['normal', 'Normal to boundary'], ['components', 'Components']]),
            F('speed', 'Normal velocity', 'number', 1.0, 'm/s', when=lambda b: b['specify'] == 'normal', help='Positive values are directed into the domain.'),
            F('profile', 'Inlet profile', 'choice', 'flat', options=[['flat', 'Uniform'], ['laminar', 'Fully developed, laminar (parabolic)'], ['turbulent', 'Fully developed, turbulent (1/7 power law)']],
              help='Fully developed channel or pipe flow: the velocity falls to zero at the walls adjoining the inlet, and the velocity above is the mean over the inlet.', when=lambda b: b['specify'] == 'normal'),
            F('velocity', 'Velocity', 'vector', [1.0, 0.0, 0.0], 'm/s', when=lambda b: b['specify'] == 'components'),
        ] + ([F('T', 'Temperature', 'number', 288.15, 'K', min=0)] if comp else []) + vel_turb
    if role == 'massFlowInlet':
        return [
            F('massFlow', 'Mass flow rate', 'number', 1.0, 'kg/s', 'Total mass flow rate over the patch, into the domain.', min=0),
            F('profile', 'Inlet profile', 'choice', 'flat', options=[['flat', 'Uniform'], ['laminar', 'Fully developed, laminar (parabolic)'], ['turbulent', 'Fully developed, turbulent (1/7 power law)']],
              help='Fully developed channel or pipe flow: the velocity falls to zero at the walls adjoining the inlet; the total mass flow rate stays as specified.'),
        ] + ([F('T', 'Temperature', 'number', 288.15, 'K', min=0)] if comp else []) + turb_fields
    if role == 'totalPressureInlet':
        return [
            F('p0', 'Total pressure', 'number', 101325.0 if absp else 0.0, pres_unit),
            F('direction', 'Flow direction', 'choice', 'normal', options=[['normal', 'Normal to boundary'], ['vector', 'Specified direction']]),
            F('vector', 'Direction', 'vector', [1.0, 0.0, 0.0], when=lambda b: b['direction'] == 'vector'),
        ] + ([F('T0', 'Total temperature', 'number', 288.15, 'K', min=0)] if comp else []) + turb_fields
    if role == 'supersonicInlet':
        return [
            F('velocity', 'Velocity', 'vector', [500.0, 0.0, 0.0], 'm/s'),
            F('p', 'Static pressure', 'number', 101325.0, 'Pa abs', min=0),
            F('T', 'Static temperature', 'number', 288.15, 'K', min=0),
        ] + turb_fields
    if role == 'supersonicOutlet':
        return []
    if role == 'pressureOutlet':
        return [
            F('p', 'Static pressure', 'number', 101325.0 if absp else 0.0, pres_unit),
            F('backflow', 'Backflow treatment', 'choice', 'prevent', options=[['prevent', 'Prevent backflow (robust)'], ['allow', 'Allow backflow']],
              help='Prevent backflow: faces with reversed flow act as a wall, which stabilises the startup. Not with '
                   'the density-based add-on (upwind flux or implicit formulation): there reversed flow keeps the '
                   'speed of the adjacent cell and only its tangential components are set to 0.'),
        ] + ([F('T', 'Backflow temperature', 'number', 288.15, 'K', min=0)] if comp else [])
    if role == 'farField':
        return [
            F('given', 'Free-stream specification', 'choice', 'vector', options=[['vector', 'Velocity components'], ['angle', 'Speed and angle of attack']],
              help='Velocity components, or a speed and an angle of attack: the same mesh then serves every angle (the body stays fixed, the free-stream direction changes).'),
            F('velocity', 'Free-stream velocity', 'vector', [1.0, 0.0, 0.0], 'm/s', when=lambda b: b.get('given', 'vector') != 'angle'),
            F('speed', 'Free-stream speed', 'number', 1.0, 'm/s', when=lambda b: b.get('given') == 'angle', help='Magnitude of the free-stream velocity.', min=0),
            F('alpha', 'Angle of attack', 'number', 0.0, 'deg', when=lambda b: b.get('given') == 'angle',
              help='At 0 degrees the free stream is along x; with increasing angle it rotates towards the second axis of the plane below: at an angle a the velocity is speed times (cos a, sin a).'),
            F('alphaPlane', 'Angle-of-attack plane', 'choice', 'xy', options=[['xy', 'x-y plane'], ['xz', 'x-z plane']], when=lambda b: b.get('given') == 'angle',
              help='Plane in which the free-stream direction rotates: the plane of the wing section.'),
            F('forcesFollow', 'Align drag and lift with the free stream', 'choice', 'yes', options=[['yes', 'Yes: drag parallel, lift perpendicular to the free stream'], ['no', 'No: use the directions under Monitors']], when=lambda b: b.get('given') == 'angle',
              help='With yes, the drag and lift directions under Monitors are updated whenever the angle changes, so the coefficients are in wind axes at every angle.'),
            F('p', 'Free-stream pressure', 'number', 101325.0 if absp else 0.0, pres_unit),
        ] + ([F('T', 'Free-stream temperature', 'number', 288.15, 'K', min=0)] if comp else []) + ([
            F('intensity', 'Turbulence intensity', 'number', 0.01, '-', min=0),
            F('viscosityRatio', 'Eddy viscosity ratio', 'number', 5.0, '-', 'Ratio of turbulent to molecular viscosity in the free stream; 1 to 10 for external flow.', min=0),
        ] if turb else [])
    if role == 'periodic':
        return periodic_fields(ctx)
    return []


def periodic_fields(ctx):
    """The inputs of a periodic side (role 'periodic'): the other side, the angle (0: measured on the mesh when the
    sides are joined) and the axis (the rotation axis, or given here)."""
    names = [q['name'] for q in ctx.patches if q['type'] not in CONSTRAINT_TYPES and not is_coupled(q) and not q.get('coupleSide')]
    rotation = bool(ctx.ph['rotation'])
    given = (lambda b: not rotation or b.get('axisFrom') == 'given')
    out = [
        F('partner', 'Periodic partner', 'choice', '', options=[['', 'choose…']] + [[n, n] for n in names],
          help='The matching patch on the opposite side of the sector. Selecting it makes that patch periodic too, paired with this one.'),
        F('angle', 'Sector angle', 'number', 0.0, 'deg', min=0,
          help='0: measured on the mesh when the periodic pair is created (the area-weighted mean angle of each side about the '
               'axis; 360/N when N sectors make a full turn), with the order of the two sides, so the sign is always correct. A '
               'value entered here is checked against the mesh.'),
    ]
    if rotation:
        out.append(F('axisFrom', 'Rotation axis', 'choice', 'rotation', options=[['rotation', 'From the Rotation section'], ['given', 'User-defined']],
                     help='Axis of rotational periodicity, normally the rotor axis.'))
    out += [
        F('axis', 'Axis direction', 'vector', [0.0, 0.0, 1.0], when=given, help='Axis of rotational periodicity; its sign does not matter.'),
        F('origin', 'Axis point', 'vector', [0.0, 0.0, 0.0], 'm', when=given, help='A point on this axis.'),
    ]
    return out


def periodic_axis(ctx, b):
    """The axis direction and point a periodic side is turned about (the rotation axis, or given on the side)."""
    if ctx.ph['rotation'] and b.get('axisFrom', 'rotation') != 'given':
        return [float(x) for x in ctx.ph['rotationAxis']], [float(x) for x in ctx.ph['rotationOrigin']]
    return [float(x) for x in b.get('axis') or [0, 0, 1]], [float(x) for x in b.get('origin') or [0, 0, 0]]


def periodic_partner(ctx, name):
    """The other side of a periodic side: as given; else the side that names this one as its partner; else the name
    that pairs with it (periodic_pairs); '' when none."""
    b = ctx.boundary(name)
    if b.get('partner'):
        return b['partner']
    for q in ctx.patches:
        if q['name'] != name and ctx.boundary(q['name']).get('partner') == name:
            return q['name']
    for a, c in periodic_pairs_of(ctx.patches):
        if name in (a, c):
            return c if name == a else a
    return ''


def bvalues(ctx, patch):
    """The boundary's values with the role's defaults filled in."""
    b = dict(ctx.boundary(patch['name']))
    role = ctx.role(patch)
    b['role'] = role
    if role == 'periodic' and not b.get('partner'):
        b['partner'] = periodic_partner(ctx, patch['name'])
    fields = boundary_fields(ctx, role)
    for f in fields:
        if f['key'] not in b or b[f['key']] is None:
            b[f['key']] = copy.deepcopy(f['default'])
    if getattr(ctx, 'active', None):
        # an input the kind of flow has taken out of the form stands at its default, whatever an earlier flow left there
        shown = {f['key'] for f in fields}
        for f in plain_boundary_fields(ctx, role):
            if f['key'] not in shown:
                b[f['key']] = copy.deepcopy(f['default'])
    if role == 'wall' and ctx.moved_body and b.get('motion') == 'frame':
        # a body given by its walls: there is no frame a wall could turn with ("There are no MRF zones"). The body's own
        # walls follow its motion whatever is set here, the others stand still
        b['motion'] = 'stationary'
    return b


# ------------------------------------------------------------ dictionaries --
HEADER = '''/*--------------------------------*- C++ -*----------------------------------*\\
  =========                 |
  \\\\      /  F ield         | OpenFOAM: The Open Source CFD Toolbox
   \\\\    /   O peration     | Written by the solver setup of the mesher GUI
    \\\\  /    A nd           | (system/solverSetup.json is the source)
     \\\\/     M anipulation  |
\\*---------------------------------------------------------------------------*/
FoamFile
{
    format      ascii;
    class       %s;
    location    "%s";
    object      %s;
}
// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

'''


def num(x):
    if isinstance(x, bool):
        return 'yes' if x else 'no'
    if isinstance(x, int):
        return str(x)
    if isinstance(x, float):
        return repr(x) if x == x else '0'
    return str(x)


def vec(v):
    return '(' + ' '.join(num(float(x)) for x in v) + ')'


# the flat patches of the meshes looked at last: reading the mesh takes half a minute at 14 million cells, and
# every list of files, form and run asks again. A mesh written anew has other times or sizes.
_PLANES = {}


def _planes(case):
    """Each patch of the mesh -> {'planar', 'normal'} as patch_plane gives it, or None."""
    import sys
    import numpy as np
    here = str(Path(__file__).resolve().parents[1] / 'summary')
    if here not in sys.path:
        sys.path.insert(0, here)
    from layer_report import polygon_geometry, read_patches as mesh_patches
    from surface_fidelity import read_faces_flat, read_list
    pm = Path(case).resolve() / 'constant' / 'polyMesh'
    patches = mesh_patches(pm / 'boundary')
    # (a patch that only changes its type keeps its faces)
    stamp = [(f.stat().st_mtime_ns, f.stat().st_size) for f in (pm / 'points', pm / 'faces')] + [(q['name'], q['start'], q['n']) for q in patches]
    old = _PLANES.get(str(pm))
    if old and old[0] == stamp:
        return old[1]
    P = np.asarray(read_list(pm / 'points', 'points'), float)
    off, idx = read_faces_flat(pm / 'faces')
    out = {}
    for q in patches:
        if q['n'] <= 0:
            continue
        A = np.concatenate([polygon_geometry(P, off, idx, a, min(a + 400000, q['start'] + q['n']))[1]
                            for a in range(q['start'], q['start'] + q['n'], 400000)])
        mag = np.maximum(np.linalg.norm(A, axis=1), 1e-300)
        unit = A / mag[:, None]
        mean = A.sum(0) / max(np.linalg.norm(A.sum(0)), 1e-300)
        near = unit @ mean > 0.9                           # the faces that face roughly the patch's way
        plane = None
        if near.any():
            n = np.median(unit[near], axis=0)
            n[np.abs(n) < 1e-6] = 0.0                      # an axis direction stays exactly one
            n /= max(np.linalg.norm(n), 1e-300)
            share = float(mag[unit @ n > np.cos(np.radians(2.0))].sum() / mag.sum())
            plane = {'planar': share, 'normal': [float(-x) for x in n]}      # face normals point out of the domain
        out[q['name']] = plane
    while len(_PLANES) >= 8:
        _PLANES.pop(next(iter(_PLANES)))
    _PLANES[str(pm)] = (stamp, out)
    return out


def patch_plane(ctx, name):
    """Is a patch a plane, and which way does it face?  -> {'planar': the share of its area that faces the
    patch's own direction within 2 degrees, 'normal': that direction, pointing into the domain} or None.

    A cut or snapped mesh leaves some faces of a flat inlet tilted along its edges; on a thin slab they
    can be a quarter of its area. A velocity "normal to the face" blows sideways there."""
    if name in ctx._patch_plane:
        return ctx._patch_plane[name]
    out = None
    try:
        out = _planes(ctx.case).get(name)
    except Exception:
        out = None
    ctx._patch_plane[name] = out
    return out


# The face fluxes of the density-based solver (numerics.densityFlux): the fvSchemes name of each. central is
# shockFluid's Kurganov flux; the others need the add-on densityFluid.
DENSITY_FLUX_SCHEMES = {'central': 'Kurganov', 'ausm': 'AUSMPlusUp', 'hllc': 'HLLC', 'roe': 'Roe'}
# the threshold of the implicit step's reconstruction (Venkatakrishnan's limiter): a fraction of each variable's
# range over the mesh, which holds for any size and units (the published (K h)^3 vanishes on a mesh of millimetre
# cells and the residual stalls). tests/solver/density_based: 0.005 to 0.1 converge alike on the Mach 2 ramp at two
# sizes; 0.01 lets the pressure ahead of a shock dip by 0.4 %.
VENKATAKRISHNAN_RANGE = 0.01


def density_mach_ref(ctx):
    """AUSM+-up's reference Mach number: numerics.densityMachRef where given (> 0), else the fastest
    free-stream, inlet or starting speed (and, in a rotating frame, the frame's speed at the mesh's outermost
    point) over the speed of sound at the starting temperature, not below 0.1 (Liou's cut-off: a smaller one
    scales the dissipation of every slow region down and makes the explicit step slower and less robust)."""
    given = float(ctx.m['numerics'].get('densityMachRef') or 0)
    if given > 0:
        return given
    speed = ctx.reference_speed() if float(ctx.m['initial'].get('referenceSpeed') or 0) > 0 else 0.0
    speed = max(speed, mag(ctx.m['initial']['U']))
    for q in ctx.patches:
        r = ctx.role(q)
        if r in ('velocityInlet', 'farField', 'supersonicInlet'):
            b = bvalues(ctx, q)
            if r == 'velocityInlet' and b.get('specify') == 'normal':
                speed = max(speed, abs(float(b['speed'])))
            else:
                speed = max(speed, mag(b['velocity']))
    if ctx.rotating:
        bounds = ctx.quality.get('bounds')
        if bounds:
            o, a = ctx.ph['rotationOrigin'], unit(ctx.ph['rotationAxis'])
            rmax = 0.0
            for x in (bounds[0][0], bounds[1][0]):
                for y in (bounds[0][1], bounds[1][1]):
                    for z in (bounds[0][2], bounds[1][2]):
                        d = [x - o[0], y - o[1], z - o[2]]
                        along = sum(d[i] * a[i] for i in range(3))
                        rmax = max(rmax, math.sqrt(max(0.0, sum(c * c for c in d) - along * along)))
            speed = max(speed, abs(float(ctx.ph['rotationRpm'])) * math.pi / 30.0 * rmax)
    c = math.sqrt(ctx.gamma * ctx.Rgas * float(ctx.m['initial'].get('T', 288.15)))
    return max(0.1, speed / c) if c > 0 else 0.3


# The compiled OpenFOAM add-ons (tools/solver/openfoam: built by its build.sh into <repo>/work/of_models,
# or wherever MESHER_OF_MODELS says), one set per OpenFOAM version in lib-of<version>.
ADDON_ROOT = Path(os.environ.get('MESHER_OF_MODELS', str(Path(__file__).resolve().parents[2] / 'work' / 'of_models')))


def openfoam_version():
    """The OpenFOAM version cases are run with: MESHER_OPENFOAM_VERSION, else the version in
    OPENFOAM_BASHRC, else that of the mesher build in use (MESHER_BUILD, or the default build:
    build-of14 when it exists, else build/ = 13)."""
    v = os.environ.get('MESHER_OPENFOAM_VERSION')
    if v:
        return v
    repo = Path(__file__).resolve().parents[2]
    rc = os.environ.get('OPENFOAM_BASHRC', '')
    if not rc:
        build = os.environ.get('MESHER_BUILD')
        build = Path(build) if build else (repo / 'build-of14' if (repo / 'build-of14' / 'bin' / 'cartesianMesh').exists()
                                           else repo / 'build')
        f = build / 'openfoam_bashrc'
        rc = f.read_text().strip() if f.exists() else ''
    m = re.search(r'openfoam[-_]?(\d+)', rc, re.I)
    return m.group(1) if m else '13'


def addon_dir():
    """Where the add-on libraries for the OpenFOAM in use are."""
    return ADDON_ROOT / ('lib-of' + openfoam_version())


def addon_path(lib):
    """The path a case names an add-on library by: it holds under whichever OpenFOAM version runs the case
    (OpenFOAM expands the variable when it loads the library)."""
    return '%s/lib-of$WM_PROJECT_VERSION/%s' % (ADDON_ROOT, lib)


def joined_walls(ctx):
    """The fluid was joined to a solid whose mesh does not match its own, and the add-on for the walls of such a case is built."""
    return any(p['type'].startswith('nonConformalMapped') for p in ctx.patches) and (addon_dir() / 'libjointWalls.so').exists()


def wall_function(ctx, field):
    """The wall condition of omega or epsilon. In a joined case on every wall the one that is right in a cell to which the
    couples give more wall than it has: with OpenFOAM's own, omega grows there until the run breaks off (openfoam/jointWalls)."""
    return 'joint%sWallFunction' % field.capitalize() if joined_walls(ctx) else field + 'WallFunction'


def addon_libs(ctx):
    """Names of the add-on libraries this setup needs (see tools/solver/openfoam/README.md)."""
    libs = []
    if ctx.density_based and (ctx.rotating or ctx.directed_total_inlet):
        libs.append('libshockFluidMRF.so')          # the rotating-frame solver; the total-conditions inlet
    if getattr(ctx, 'density_module', False):
        libs.append('libdensityFluid.so')           # the density-based solver: upwind fluxes, implicit step, either frame
    if ctx.compressible and ctx.rotating:
        libs.append('librotatingFrameWork.so')      # the frame's work term; a wall standing still in the frame
    if getattr(ctx, 'body_travel_turns', False):
        libs.append('libbodyFixedMotion.so')        # free directions of travel that turn with the body
    if getattr(ctx, 'moved_body', False):
        libs.append('libprescribedBodyMotion.so')   # the mesh points on the walls of a body whose motion is given
    if getattr(ctx, 'body', False):
        libs.append('libplacedBodyMotion.so')       # OpenFOAM's mover for a body moved by the flow, put right
    if transition_model(ctx) != ctx.model_name:
        libs.append('libtransitionModels.so')       # transition models: speed relative to the frame, incoming turbulence held
    if any(L.get('kind') == 'particles' for s in scenes_of(ctx.m, recorded=True).values() for L in s.get('layers') or []) and px.gather_list(ctx, 'clouds') \
            and (addon_dir() / 'libparticleRecord.so').exists():
        libs.append('libparticleRecord.so')         # the particles as points, for the recorded views
    if joined_walls(ctx) and ({'omega', 'epsilon'} & set(getattr(ctx, 'fields', None) or ['omega'])):
        libs.append('libjointWalls.so')             # omega and epsilon at the walls of a fluid joined to a solid
    return libs + px.gather_list(ctx, 'addons')     # what the physics additions need


class Raw(str):
    """A line written as it is (directives)."""


def fmt(d, indent=0):
    pad = '    ' * indent
    lines = []
    width = max([len(str(k)) for k, v in d.items() if not isinstance(v, (dict, Raw))] + [0])
    width = min(max(width + 1, 16), 32)
    # A key longer than that keeps a space before its value. Not the ones that end in a bracket: the terms of
    # fvSchemes, div(((rho*nuEff)*dev2(T(grad(U))))), have been written without one all along, OpenFOAM then takes the
    # default for them, which is the same scheme, and the files of a set-up are to stay as they are.
    key = lambda k: str(k) + ' ' if len(str(k)) >= width and str(k)[-1] != ')' else str(k).ljust(width)      # noqa: E731
    for k, v in d.items():
        if isinstance(v, Raw):
            lines.append(pad + v)
        elif isinstance(v, dict):
            lines += [pad + str(k), pad + '{'] + fmt(v, indent + 1) + [pad + '}']
            if indent == 0:
                lines.append('')
        elif isinstance(v, (list, tuple)):
            lines.append(pad + key(k) + '(' + ' '.join(num(x) for x in v) + ');')
        else:
            lines.append(pad + key(k) + num(v) + ';')
    return lines


def foam_file(cls, location, obj, body):
    text = HEADER % (cls, location, obj)
    text += ('\n'.join(fmt(body)) if isinstance(body, dict) else body).rstrip() + '\n\n'
    return text + '// ************************************************************************* //\n'


def case_file(ctx, location, obj, body, cls='dictionary'):
    """A file of the case from its nested dictionary, once the modules of tools/solver/physics in use have had their say
    (change(ctx, 'system/fvSolution', body))."""
    if isinstance(body, dict):
        px.each(ctx, 'change', '%s/%s' % (location, obj), body)
    return foam_file(cls, location, obj, body)


# ------------------------------------------------------------------ fields --
# The omega of k-kL-omega is the dissipation over kt; that of k-omega and SST is the dissipation over 0.09 k. Given the
# SST value it lets the incoming turbulence die away 11 times too fast, and the plate of ERCOFTAC T3A stays laminar.
KKL_OMEGA = 0.09


def onset_re_theta(intensity):
    """Transition onset momentum-thickness Reynolds number of a stream of this turbulence intensity (a fraction) without a
    pressure gradient: Langtry and Menter, AIAA Journal 47 (12), 2009, as in OpenFOAM's kOmegaSSTLM."""
    Tu = max(100.0 * abs(float(intensity)), 0.027)
    return max(20.0, 1173.51 - 589.428 * Tu + 0.2196 / Tu ** 2 if Tu <= 1.3 else 331.5 * (Tu - 0.5658) ** -0.671)


def inflow_turbulence(ctx, b, role):
    """(k, omega of SST) a boundary brings in when its speed is known (a velocity inlet, a far field), else None."""
    if role == 'farField':
        v = ctx.turbulence_values(max(mag(b['velocity']), 1e-6), b.get('intensity', 0.01), b.get('viscosityRatio', 5.0))
        return v['k'], v['k'] / max(v['nut'], 1e-12)
    if role != 'velocityInlet':
        return None
    speed = max(abs(float(b['speed'])) if b.get('specify', 'normal') == 'normal' else mag(b['velocity']), 1e-6)
    I = float(b.get('intensity', 0.05))
    if b.get('turbulenceGiven') == 'viscosityRatio':
        v = ctx.turbulence_values(speed, I, float(b.get('viscosityRatio', 10.0)))
        return v['k'], v['k'] / max(v['nut'], 1e-12)
    k = max(1.5 * (speed * I) ** 2, 1e-12)
    return k, math.sqrt(k) / (0.09 ** 0.25 * max(float(b.get('lengthScale', 0.01)), 1e-9))


def held_turbulence(ctx):
    """(k, omega) of the incoming stream that a transition model holds up to the body, in the model's own omega; None when
    it is left to die away: not asked for, no inflow of known speed, or inflows that differ."""
    if not ctx.transition or not ctx.ph.get('holdTurbulence', True):
        return None
    found = [inflow_turbulence(ctx, bvalues(ctx, p), ctx.role(p)) for p in ctx.patches
             if ctx.role(p) in ('velocityInlet', 'farField', 'massFlowInlet', 'totalPressureInlet', 'supersonicInlet')]
    if not found or None in found or any(abs(v[i] - found[0][i]) > 0.01 * found[0][i] for v in found for i in (0, 1)):
        return None
    k, omega = found[0]
    return k, omega * (KKL_OMEGA if ctx.model_name == 'kkLOmega' else 1.0)


def transition_model(ctx):
    """The name a transition model is written with: OpenFOAM's, or the add-on's where the frame turns (OpenFOAM's takes the
    absolute speed for the turbulence intensity a blade meets) or the incoming turbulence is held, and for the SST one under
    OpenFOAM 13, whose own stops at once on a uniform start (a division by the vorticity)."""
    if ctx.transition and (held_turbulence(ctx) or (ctx.model_name == 'kOmegaSSTLM' and (ctx.rotating or int(openfoam_version()) < 14))):
        return ctx.turb['own']
    return ctx.model_name


DIMENSIONS = {
    'gammaInt': '[0 0 0 0 0 0 0]', 'ReThetat': '[0 0 0 0 0 0 0]', 'kt': '[0 2 -2 0 0 0 0]', 'kl': '[0 2 -2 0 0 0 0]',
    'U': '[0 1 -1 0 0 0 0]', 'T': '[0 0 0 1 0 0 0]', 'k': '[0 2 -2 0 0 0 0]', 'omega': '[0 0 -1 0 0 0 0]',
    'epsilon': '[0 2 -3 0 0 0 0]', 'nut': '[0 2 -1 0 0 0 0]', 'nuTilda': '[0 2 -1 0 0 0 0]', 'alphat': '[1 -1 -1 0 0 0 0]',
}


def uniform(v):
    return 'uniform ' + (vec(v) if isinstance(v, (list, tuple)) else num(float(v)))


def k_based(ctx):
    return 'k' in ctx.tfields or 'kt' in ctx.tfields


# the speed over a developed inlet, by the distance to the walls that meet it (OpenFOAM's own two)
PROFILES = {'laminar': 'laminarBL', 'turbulent': 'turbulentBL'}


def field_bc(ctx, field, patch, init):
    """The boundary entry of one field on one patch."""
    b = bvalues(ctx, patch)
    role = b['role']
    tv = ctx.turbulence_values()
    scalar_init = init[field]
    if role == 'constraint':
        return jumps.condition(ctx, field, patch) or {'type': patch['type']}
    if role == 'symmetry':
        # the general symmetry type: a symmetryPlane patch must be exactly flat, and a mesh
        # can carry a slightly bent face at a corner (the patch type is changed to match)
        return {'type': 'symmetry'}
    if role == 'unassigned':
        raise SetupError('patch %s has no boundary condition yet' % patch['name'])

    if role == 'wall':
        motion = b['motion']
        if motion == 'frame' and not ctx.ph['rotation']:
            motion = 'stationary'
        if ctx.body and patch['name'] in ctx.ph.get('bodyPatches', []) and field == 'U' and not ctx.inviscid:
            return {'type': 'movingWallVelocity', 'value': uniform([0, 0, 0])}
        if ctx.moved_body and patch['name'] in ctx.ph.get('rotationPatches', []) and field == 'U' and not ctx.inviscid:
            return {'type': 'movingWallVelocity', 'value': uniform([0, 0, 0])}
        if ctx.inviscid:
            motion = 'slip'
        if field == 'U':
            if motion == 'stationary':
                # In a rotating frame that covers the whole mesh, a wall that stands still (a casing) must
                # let no gas through faces that are not exactly on a surface of revolution: as a plain
                # stationary wall a faceted casing leaked 3 % of the flow (Rotor 37, 2026-11-21).
                if ctx.compressible and ctx.frame_everywhere:
                    return {'type': 'MRFstationaryWall'}
                return {'type': 'noSlip'}
            if motion == 'frame':
                if ctx.sliding:
                    return {'type': 'movingWallVelocity', 'value': uniform([0, 0, 0])}
                return {'type': 'MRFnoSlip'}
            if motion == 'moving':
                return {'type': 'fixedValue', 'value': uniform(b['velocity'])}
            if motion == 'rotating':
                return {'type': 'rotatingWallVelocity', 'origin': vec(b['origin']), 'axis': vec(unit(b['axis'])),
                        'omega': num(float(b['rpm']) * math.pi / 30.0), 'value': uniform([0, 0, 0])}
            return {'type': 'slip'}
        if field == 'p':
            return {'type': 'zeroGradient'}
        if field == 'T':
            if is_coupled(patch):
                # the temperature and the heat flux are the solid's on the other side of the wall
                return {'type': 'coupledTemperature', 'value': uniform(scalar_init)}
            if b.get('thermal') == 'temperature' and motion != 'slip':
                return {'type': 'fixedValue', 'value': uniform(b['T'])}
            return px.wall_heat.condition(ctx, b, scalar_init) or {'type': 'zeroGradient'}
        if motion == 'slip':
            return {'type': 'calculated', 'value': uniform(0)} if field in ('nut', 'alphat') else {'type': 'zeroGradient'}
        if field == 'k':
            return {'type': 'kqRWallFunction', 'value': uniform(scalar_init)}
        if field in ('kt', 'kl'):
            return {'type': 'fixedValue', 'value': uniform(0)}
        if field in ('gammaInt', 'ReThetat') or (field == 'omega' and ctx.model_name == 'kkLOmega'):
            return {'type': 'zeroGradient'}
        if field == 'omega':
            # (not blended with a transition model: the blend adds the log-layer value in the sublayer too, and at y+ 3
            # with layers growing by 1.24 it made the laminar part of the T3A plate turbulent)
            if k_based(ctx) and b.get('wallTreatment') == 'blended' and not ctx.transition:
                return {'type': wall_function(ctx, 'omega'), 'blended': 'true', 'value': uniform(scalar_init)}
            return {'type': wall_function(ctx, 'omega'), 'value': uniform(scalar_init)}
        if field == 'epsilon':
            return {'type': wall_function(ctx, 'epsilon'), 'value': uniform(scalar_init)}
        if field == 'nuTilda':
            return {'type': 'fixedValue', 'value': uniform(0)}
        if field == 'nut':
            if k_based(ctx) and b.get('wallTreatment') == 'resolved':
                return {'type': 'nutLowReWallFunction', 'value': uniform(0)}
            if k_based(ctx) and b.get('wallTreatment') == 'blended':
                return {'type': 'nutUSpaldingWallFunction', 'value': uniform(0)}
            return {'type': 'nutkWallFunction' if k_based(ctx) else 'nutUSpaldingWallFunction', 'value': uniform(0)}
        if field == 'alphat':
            return {'type': 'compressible::alphatWallFunction', 'value': uniform(0)}

    if role == 'slidingInterface':
        # the faces of the interface that the other side does not cover: a wall without friction
        # (that moves with the mesh on the rotating side)
        if field == 'U':
            if ctx.sliding:
                return {'type': 'movingWallSlipVelocity', 'value': uniform([0, 0, 0])}
            if ctx.frame_everywhere:
                # the uncovered rest of the periodic sides of a passage in a rotating frame (tools/solver/sliding.py
                # periodic): it must turn with the frame. As a slip wall standing still the gas runs through it in
                # the frame's relative flux (the frame's speed is normal to a periodic plane through the axis); the
                # Rotor 37 runs of 2026-11-21 leaked there until these faces were set to turn with the frame.
                return {'type': 'MRFnoSlip'}
            return {'type': 'slip'}
        if field in ('nut', 'alphat'):
            return {'type': 'calculated', 'value': uniform(0)}
        return {'type': 'zeroGradient'}

    if role == 'supersonicInlet':
        v = {'U': b['velocity'], 'p': b['p'], 'T': b['T']}.get(field)
        if v is not None:
            return {'type': 'fixedValue', 'value': uniform(v)}
        if field in ('gammaInt', 'ReThetat', 'kl'):
            return {'type': 'fixedValue', 'value': uniform(ctx.turbulence_values(None, float(b.get('intensity', 0.05)))[field])}
        if field in ('k', 'omega', 'epsilon', 'nuTilda'):
            # the stream's turbulence, from its speed, intensity and length scale
            speed = math.sqrt(sum(float(x) ** 2 for x in b['velocity']))
            I, L = float(b.get('intensity', 0.05)), max(float(b.get('lengthScale', 0.01)), 1e-9)
            k = max(1.5 * (speed * I) ** 2, 1e-12)
            val = {'k': k, 'omega': math.sqrt(k) / (0.09 ** 0.25 * L), 'epsilon': 0.09 ** 0.75 * k ** 1.5 / L,
                   'nuTilda': math.sqrt(1.5) * speed * I * L}[field]
            return {'type': 'fixedValue', 'value': uniform(val)}
        return {'type': 'calculated', 'value': uniform(0)}
    if role == 'supersonicOutlet':
        if field in ('nut', 'alphat'):
            return {'type': 'calculated', 'value': uniform(0)}
        return {'type': 'zeroGradient'}

    if field in ('p', 'U') and role in ('pressureOutlet', 'velocityInlet', 'totalPressureInlet'):
        ch = characteristic_bc(ctx, field, patch, role, b)
        if ch is not None:
            return ch

    inflow = role in ('velocityInlet', 'massFlowInlet', 'totalPressureInlet')
    if inflow:
        if field == 'U':
            if role == 'velocityInlet':
                if b['specify'] == 'normal' and b.get('profile', 'flat') != 'flat':
                    return {'type': 'flowRateInletVelocity', 'meanVelocity': num(float(b['speed'])), 'profile': PROFILES[b['profile']], 'value': uniform([0, 0, 0])}
                if b['specify'] == 'normal':
                    # A flat inlet whose faces are not all in its plane (tilted faces along its edges):
                    # one direction for the whole patch, the plane's normal. A curved inlet, or one that
                    # is exactly flat, keeps the face-by-face normal.
                    g = patch_plane(ctx, patch['name']) if isinstance(patch, dict) and patch.get('name') else None
                    # (A flat inlet of a case whose mesh is replaced during the run, or whose cells go from process to
                    # process, as well: OpenFOAM's mapping of the fields onto the new mesh fails on the face-by-face
                    # condition in a parallel run.)
                    refined = ctx.px('refine')
                    swapped = (getattr(ctx, 'moved_body', False) and bool(remesh_times(ctx.m))) or bool(refined.get('on') and refined.get('balance'))
                    if g and (0.5 <= g['planar'] < 0.9999 or (swapped and g['planar'] >= 0.5)):
                        return {'type': 'fixedValue', 'value': uniform([float(b['speed']) * x for x in g['normal']])}
                    return {'type': 'surfaceNormalFixedValue', 'refValue': uniform(-float(b['speed']))}
                return {'type': 'fixedValue', 'value': uniform(b['velocity'])}
            if role == 'massFlowInlet':
                shape = {'profile': PROFILES[b['profile']]} if b.get('profile', 'flat') != 'flat' else {}
                if ctx.compressible:
                    return {'type': 'flowRateInletVelocity', 'massFlowRate': num(float(b['massFlow'])), **shape, 'value': uniform([0, 0, 0])}
                return {'type': 'flowRateInletVelocity', 'volumetricFlowRate': num(float(b['massFlow']) / ctx.rho), **shape, 'value': uniform([0, 0, 0])}
            if ctx.density_based and (b['direction'] == 'vector' or ctx.rotating):
                # The stock conditions take the speed from the flux, which the density-based solver computes
                # from the boundary velocity itself: the inlet then keeps whatever flux it happened to have.
                # This one takes it from the wave that reaches the inlet from inside (ring test, 2026-11-22).
                bc = {'type': 'totalConditionsInletVelocity', 'T0': num(float(b['T0'])), 'gamma': num(round(ctx.gamma, 6))}
                if b['direction'] == 'vector':
                    bc['inletDirection'] = uniform(unit(b['vector']))
                bc['value'] = uniform([0, 0, 0])
                return bc
            if b['direction'] == 'vector':
                return {'type': 'pressureDirectedInletOutletVelocity', 'inletDirection': uniform(unit(b['vector'])), 'value': uniform([0, 0, 0])}
            return {'type': 'pressureInletOutletVelocity', 'value': uniform([0, 0, 0])}
        if field == 'p':
            if role == 'totalPressureInlet':
                bc = {'type': 'totalPressure', 'p0': uniform(ctx.p_file(b['p0']))}
                if ctx.compressible:
                    bc.update({'psi': 'psi', 'gamma': num(round(ctx.gamma, 6))})
                bc['value'] = uniform(ctx.p_file(b['p0']))
                return bc
            return {'type': 'zeroGradient'}
        if field == 'T':
            if role == 'totalPressureInlet':
                return {'type': 'totalTemperature', 'T0': uniform(b['T0']), 'gamma': num(round(ctx.gamma, 6)), 'value': uniform(b['T0'])}
            return {'type': 'fixedValue', 'value': uniform(b['T'])}
        I, L = float(b.get('intensity', 0.05)), max(float(b.get('lengthScale', 0.01)), 1e-9)
        if field in ('gammaInt', 'ReThetat', 'kl'):
            return {'type': 'fixedValue', 'value': uniform(ctx.turbulence_values(None, I)[field])}
        if role == 'velocityInlet' and b.get('turbulenceGiven') == 'viscosityRatio' and field in ('omega', 'epsilon', 'nuTilda'):
            # Intensity and eddy viscosity ratio: k = 1.5 (U I)^2 from the inlet speed, omega = k / (ratio nu),
            # epsilon = Cmu k^2 / (ratio nu), nuTilda = ratio nu; fixed values (a velocity inlet's speed is uniform).
            speed = float(b['speed']) if b.get('specify', 'normal') == 'normal' else mag(b['velocity'])
            v = ctx.turbulence_values(max(abs(speed), 1e-6), I, float(b.get('viscosityRatio', 10.0)))[field]
            return {'type': 'fixedValue', 'value': uniform(v)}
        if field in ('k', 'kt'):
            return {'type': 'turbulentIntensityKineticEnergyInlet', 'intensity': num(I), 'value': uniform(scalar_init)}
        if field == 'omega' and ctx.model_name == 'kkLOmega':
            return {'type': 'turbulentMixingLengthFrequencyInlet', 'mixingLength': num(L / KKL_OMEGA), 'k': 'kt', 'value': uniform(scalar_init)}
        if field == 'omega':
            return {'type': 'turbulentMixingLengthFrequencyInlet', 'mixingLength': num(L), 'value': uniform(scalar_init)}
        if field == 'epsilon':
            return {'type': 'turbulentMixingLengthDissipationRateInlet', 'mixingLength': num(L), 'value': uniform(scalar_init)}
        if field == 'nuTilda':
            return {'type': 'fixedValue', 'value': uniform(3.0 * ctx.nu)}
        return {'type': 'calculated', 'value': uniform(0)}          # nut, alphat

    if role == 'pressureOutlet':
        if field == 'U':
            # densityFluid: inletOutlet switches a face between the whole velocity 0 and the cell's by the sign of
            # the flux, which this solver computes from the boundary velocity itself. Faces of a wall layer that
            # flow back at the outlet then run away and reverse the whole duct: the shocked nozzle with Roe and the
            # implicit step (2026-11-27: 93 to 104 kg/s the wrong way through inlet and outlet), a small viscous
            # duct explicit and implicit (tests/solver/density_based/run.py case backflow). Here only the
            # tangential components are held at 0 for returning flow; the normal one follows the cell.
            if b['backflow'] == 'allow' or ctx.density_module:
                return {'type': 'pressureInletOutletVelocity', 'value': uniform([0, 0, 0])}
            return {'type': 'inletOutlet', 'inletValue': uniform([0, 0, 0]), 'value': uniform([0, 0, 0])}
        if field == 'p':
            return {'type': 'fixedValue', 'value': uniform(ctx.p_file(b['p']))}
        if field in ('nut', 'alphat'):
            return {'type': 'calculated', 'value': uniform(0)}
        v = b['T'] if field == 'T' else scalar_init
        return {'type': 'inletOutlet', 'inletValue': uniform(v), 'value': uniform(v)}

    if role == 'farField':
        if field == 'U':
            return {'type': 'freestreamVelocity', 'freestreamValue': uniform(b['velocity']), 'value': uniform(b['velocity'])}
        if field == 'p':
            return {'type': 'freestreamPressure', 'freestreamValue': uniform(ctx.p_file(b['p'])), 'value': uniform(ctx.p_file(b['p']))}
        if field in ('nut', 'alphat'):
            return {'type': 'calculated', 'value': uniform(0)}
        if field == 'T':
            v = b['T']
        else:
            v = ctx.turbulence_values(max(mag(b['velocity']), 1e-6), b.get('intensity', 0.01), b.get('viscosityRatio', 5.0))[field]
        return {'type': 'inletOutlet', 'inletValue': uniform(v), 'value': uniform(v)}
    raise SetupError('no rule for %s on %s (%s)' % (field, patch['name'], role))


# The relaxation of the characteristic open boundaries (densityFluid's condition 'characteristic', K = sigma c (1 -
# M^2)/L, L the size of the domain), by what the boundary imposes. 1/K is 1/(sigma (1 - M^2)) sound crossings of
# the domain: with 0.1 everywhere a duct started far from its set state (the Sajben diffuser at half its total
# pressure) drifted for tens of thousands of steps, exit pressure and mass flow off by up to a quarter (2026-11-27).
# A pressure outlet and a total-pressure inlet take sigma 1: the small diffuser (tests/solver/density_based/run.py
# case diffuser) then settles as fast as with the fixed conditions. A velocity inlet keeps 0.1: held tightly it
# reflects the lowest acoustic mode completely, and with both ends of the Mach 0.1 bump held tightly (sigma 1) the
# bump never settled; with 1 at its outlet and 0.1 at its inlet it settles in 1685 (HLLC) and 3921 (AUSM+-up)
# steps (0.1 at both: 1867 and 4425). A total-pressure inlet absorbs much of that mode even when held tightly
# ((1 - M)/(1 + M) reflected). A time-accurate run keeps 0.1 everywhere (Poinsot and Lele's range: with 1 the
# boundary of the pulse test in a duct was still 3 % of the pulse off its set value 1 ms after it passed).
CHARACTERISTIC_SIGMA = {'pressure': 1.0, 'totalPressure': 1.0, 'velocity': 0.1}
CHARACTERISTIC_SIGMA_TRANSIENT = 0.1


def characteristic_sigma(ctx, impose):
    return CHARACTERISTIC_SIGMA[impose] if ctx.pseudo else CHARACTERISTIC_SIGMA_TRANSIENT     # pseudo: steady, density-based


def domain_size(ctx):
    """The extent of the mesh along x, y and z (checkMesh's bounding box, else the mesh's points), 1 m if neither is known."""
    bounds = ctx.quality.get('bounds')
    if bounds:
        return [bounds[1][i] - bounds[0][i] for i in range(3)]
    try:
        import sys
        here = str(Path(__file__).resolve().parents[1] / 'summary')
        if here not in sys.path:
            sys.path.insert(0, here)
        from layer_report import Mesh
        if ctx._mesh is None:
            ctx._mesh = Mesh(str(ctx.case))
        pts = ctx._mesh.P
        return [float(x) for x in pts.max(0) - pts.min(0)]
    except Exception:
        return [1.0, 1.0, 1.0]


def domain_length(ctx):
    """The largest extent of the mesh, 1 m if it is not known."""
    return max(domain_size(ctx))


def characteristic_bc(ctx, field, patch, role, b):
    """p or U of a pressure outlet, velocity inlet or total-pressure inlet as the characteristic open boundary of
    densityFluid (numerics.densityOpenBoundaries characteristic), or None where the usual condition is written: other
    solvers, the option off, a rotating frame (not tested there), an inlet whose velocity is normal to a patch that is
    not flat (the condition takes one vector)."""
    if not ctx.density_module or ctx.rotating or ctx.sliding or getattr(ctx, 'moved_body', False):
        return None
    if str(ctx.m['numerics'].get('densityOpenBoundaries', 'fixed')) != 'characteristic':
        return None
    bc = {'type': 'characteristic'}
    if role == 'pressureOutlet':
        bc.update({'impose': 'pressure', 'pInf': num(ctx.p_file(b['p']))})
    elif role == 'velocityInlet':
        if b['specify'] == 'normal':
            g = patch_plane(ctx, patch['name']) if isinstance(patch, dict) and patch.get('name') else None
            if not g or g['planar'] < 0.9999:
                return None
            vel = [float(b['speed']) * x for x in g['normal']]
        else:
            vel = [float(x) for x in b['velocity']]
        bc.update({'impose': 'velocity', 'UInf': vec(vel)})
    else:
        bc.update({'impose': 'totalPressure', 'p0': num(ctx.p_file(b['p0'])), 'T0': num(float(b['T0']))})
        if b['direction'] == 'vector':
            bc['direction'] = vec(unit(b['vector']))
    bc.update({'relaxationLength': num(round(domain_length(ctx), 6)), 'sigma': num(characteristic_sigma(ctx, bc['impose'])),
               'gamma': num(round(ctx.gamma, 6))})
    init = initial_values(ctx)
    bc['value'] = uniform(init['p'] if field == 'p' else init['U'])
    return bc


def initial_values(ctx):
    ini = ctx.m['initial']
    tv = ctx.turbulence_values()
    p = float(ini['p'])
    if ctx.absolute and p <= 0:
        p = 101325.0                                # a gas needs an absolute pressure; a liquid's is a level
    out = {'U': [float(x) for x in ini['U']], 'p': ctx.p_file(p), 'T': float(ini['T']),
            'k': tv['k'], 'omega': tv['omega'], 'epsilon': tv['epsilon'], 'nuTilda': tv['nuTilda'],
            'gammaInt': tv['gammaInt'], 'ReThetat': tv['ReThetat'], 'kt': tv['kt'], 'kl': tv['kl'],
            'nut': 0.0, 'alphat': 0.0}
    px.each(ctx, 'start', out)
    return out


def field_file(ctx, field):
    own = px.ask(ctx, 'field_file', field)
    if own is not None:
        return own
    if getattr(ctx, 'vof', False):
        return vof_field_file(ctx, field)
    init = initial_values(ctx)
    dims = ctx.dims.get(field) or ('[1 -1 -2 0 0 0 0]' if field == 'p' and ctx.pascal else '[0 2 -2 0 0 0 0]' if field == 'p' else DIMENSIONS[field])
    bf = {}
    for p in ctx.patches:
        bf[p['name']] = px.boundary_condition(ctx, field, p, init) or field_bc(ctx, field, p, init)
    body = {'dimensions': dims, 'internalField': uniform(init[field]), 'boundaryField': bf}
    return case_file(ctx, '0', field, body, 'volVectorField' if isinstance(init[field], (list, tuple)) else 'volScalarField')


# ------------------------------------------------- two fluids, free surface --
def vof_light(ctx):
    """The phase fraction of the lighter fluid (what flows in from the atmosphere): 0 when fluid 2 is the lighter."""
    return 1.0 if ctx.rho1 < ctx.rho2 else 0.0


def vof_field_bc(ctx, field, patch, init):
    """The boundary entry of one field on one patch, for two fluids with a free surface. The pressure is p_rgh (p less
    rho g h); walls and inlets take the gradient that matches their flux (fixedFluxPressure), as OpenFOAM's VoF
    tutorials do."""
    b = bvalues(ctx, patch)
    role = b['role']
    if role == 'constraint':
        return jumps.condition(ctx, field, patch) or {'type': patch['type']}
    if role == 'symmetry':
        return {'type': 'symmetry'}
    if role == 'unassigned':
        raise SetupError('patch %s has no boundary condition yet' % patch['name'])
    if role not in VOF_ROLES:
        raise SetupError('%s: the role %s is not available with two fluids' % (patch['name'], role))
    if field not in ('U', 'p_rgh', ctx.alpha):
        # turbulence: as for one fluid; the atmosphere as an outlet that lets the outside air back in
        if role == 'atmosphere':
            if field == 'nut':
                return {'type': 'calculated', 'value': uniform(0)}
            return {'type': 'inletOutlet', 'inletValue': uniform(init[field]), 'value': uniform(init[field])}
        return field_bc(ctx, field, patch, init)
    if field == 'U':
        if role == 'atmosphere':
            return {'type': 'pressureInletOutletVelocity', 'value': uniform([0, 0, 0])}
        return field_bc(ctx, 'U', patch, init)
    if field == 'p_rgh':
        if role == 'atmosphere':
            return {'type': 'prghTotalPressure', 'p0': uniform(ctx.p_file(b['p0'])), 'value': uniform(ctx.p_file(b['p0']))}
        if role == 'pressureOutlet':
            # p_rgh = p at the reference height: hydrostatic below and above it
            return {'type': 'fixedValue', 'value': uniform(ctx.p_file(b['p']))}
        return {'type': 'fixedFluxPressure', 'value': uniform(init['p_rgh'])}
    # the phase fraction
    if role == 'wall':
        if b.get('wetting') == 'angle' and b.get('motion') != 'slip':
            return {'type': 'contactAngle', 'theta0': num(float(b['contactAngle'])), 'limit': 'gradient', 'value': uniform(0)}
        return {'type': 'zeroGradient'}
    if role == 'velocityInlet':
        # fluid 1 below a height: 0 here, the faces below the height are set to 1 by setFields (system/setFieldsDict)
        return {'type': 'fixedValue', 'value': uniform(1.0 if b.get('fluid') == 'phase1' else 0.0)}
    if role == 'atmosphere':
        return {'type': 'inletOutlet', 'inletValue': uniform(vof_light(ctx)), 'value': uniform(vof_light(ctx))}
    return {'type': 'zeroGradient'}


def vof_field_file(ctx, field):
    init = initial_values(ctx)
    init['p_rgh'] = ctx.p_file(ctx.m['initial']['p'])
    init[ctx.alpha] = 0.0                            # fluid 2 everywhere; setFields puts fluid 1 where it starts
    dims = ctx.dims.get(field) or {'U': DIMENSIONS['U'], 'p_rgh': '[1 -1 -2 0 0 0 0]', ctx.alpha: '[0 0 0 0 0 0 0]'}.get(field) or DIMENSIONS[field]
    bf = {p['name']: px.boundary_condition(ctx, field, p, init) or vof_field_bc(ctx, field, p, init) for p in ctx.patches}
    body = {'dimensions': dims, 'internalField': uniform(init[field]), 'boundaryField': bf}
    return case_file(ctx, '0', field, body, 'volVectorField' if isinstance(init[field], (list, tuple)) else 'volScalarField')


def vof_up(ctx):
    """The direction against gravity (unit; z where there is no gravity)."""
    return [-x for x in unit(ctx.ph.get('gravity', [0, 0, -9.81]), (0.0, 0.0, -1.0))]


def vof_reference_height(ctx):
    """hRef: the height (against gravity) at which p_rgh is p: the fill level where the fluids start with one; 0 else."""
    ini = ctx.m['initial']
    return float(ini.get('fillLevel', 0.0)) if ini.get('fill', 'level') == 'level' else 0.0


# a length that stands for "everything" in the zones of setFields (a half-space as a box or a cylinder)
VOF_FAR = 1e5


def vof_below(ctx, level):
    """A zone of setFields that holds everything below a height (against gravity): a box when gravity is along an axis,
    else a cylinder along gravity whose end lies in the plane at that height."""
    up = vof_up(ctx)
    k = [i for i in range(3) if abs(up[i]) > 1 - 1e-12]
    if k:
        k = k[0]
        lo, hi = [-VOF_FAR] * 3, [VOF_FAR] * 3
        if up[k] > 0:
            hi[k] = float(level)
        else:
            lo[k] = -float(level)
        return {'type': 'box', 'box': '%s %s' % (vec(lo), vec(hi))}
    top = [float(level) * u for u in up]
    return {'type': 'cylinder', 'point1': vec([t - VOF_FAR * u for t, u in zip(top, up)]), 'point2': vec(top), 'radius': num(VOF_FAR)}


def vof_region(ini, i):
    """Region i (1 ..) of the starting fluids, with its defaults."""
    r = dict({'shape': 'box', 'fluid': 'phase1', 'min': [0.0, 0.0, 0.0], 'max': [0.0, 0.0, 0.0], 'centre': [0.0, 0.0, 0.0],
              'radius': 0.0, 'point1': [0.0, 0.0, 0.0], 'point2': [0.0, 0.0, 0.0]}, **(ini.get('region%d' % i) or {}))
    return r


def vof_regions(ctx):
    n = max(0, min(VOF_REGIONS, int(ctx.m['initial'].get('regions', 0) or 0)))
    return [vof_region(ctx.m['initial'], i) for i in range(1, n + 1)]


def set_fields_dict(ctx):
    """system/setFieldsDict: fluid 2 everywhere, fluid 1 below the fill level, then the regions in order (later over
    earlier), then on each inlet that brings fluid 1 below a height its faces below it. Run by the run script before
    the first step (tools/solver/run.py start), not on a run that goes on from saved results."""
    a = ctx.alpha
    zones = {}
    ini = ctx.m['initial']
    if ini.get('fill', 'level') == 'level':
        zones['fillLevel'] = dict(vof_below(ctx, ini.get('fillLevel', 0.0)), values={a: 1})
    for i, r in enumerate(vof_regions(ctx), 1):
        if r['shape'] == 'sphere':
            z = {'type': 'sphere', 'centre': vec(r['centre']), 'radius': num(float(r['radius']))}
        elif r['shape'] == 'cylinder':
            z = {'type': 'cylinder', 'point1': vec(r['point1']), 'point2': vec(r['point2']), 'radius': num(float(r['radius']))}
        else:
            z = {'type': 'box', 'box': '%s %s' % (vec(r['min']), vec(r['max']))}
        z['values'] = {a: 0 if r.get('fluid') == 'phase2' else 1}
        zones['region%d' % i] = z
    for q in ctx.patches:
        if ctx.role(q) == 'velocityInlet' and bvalues(ctx, q).get('fluid') == 'level':
            z = dict(vof_below(ctx, bvalues(ctx, q)['level']), zoneType='face')
            z['zone'] = {'type': 'patch', 'patch': q['name']}
            z['values'] = {a: 1}
            zones['inlet_' + q['name']] = z
    return case_file(ctx, 'system', 'setFieldsDict', {'defaultValues': {a: 0}, 'zones': zones})


def phase_properties(ctx):
    return case_file(ctx, 'constant', 'phaseProperties', {'phases': [ctx.phase1, ctx.phase2],
                                                                    'sigma': float(ctx.ph.get('sigma', 0.07))})


def phase_physical_properties(ctx, which):
    name, rho, mu = (ctx.phase1, ctx.rho1, ctx.mu1) if which == 1 else (ctx.phase2, ctx.rho2, ctx.mu2)
    body = {'viscosityModel': 'constant', 'nu': num(mu / rho if rho > 0 else 1e-6), 'rho': num(rho)}
    return case_file(ctx, 'constant', 'physicalProperties.' + name, body)


def gravity_file(ctx):
    return foam_file('uniformDimensionedVectorField', 'constant', 'g',
                     {'dimensions': '[0 1 -2 0 0 0 0]', 'value': vec(ctx.ph.get('gravity', [0, 0, -9.81]))})


def reference_height_file(ctx):
    return foam_file('uniformDimensionedScalarField', 'constant', 'hRef',
                     {'dimensions': '[0 1 0 0 0 0 0]', 'value': num(vof_reference_height(ctx))})


def vof_fixes_pressure(ctx):
    return any(ctx.role(q) in ('pressureOutlet', 'atmosphere') for q in ctx.patches) or bool(px.ask(ctx, 'fixes_pressure'))


def vof_reference_point(ctx):
    """For a closed box (no boundary fixes the pressure): the centre of the cell that lies highest (against gravity),
    where p is pinned to the starting pressure; it holds whatever the decomposition (a cell number would be one of the
    first processor's). None where the mesh cannot be read."""
    try:
        import sys
        import numpy as np
        here = str(Path(__file__).resolve().parents[1] / 'summary')
        if here not in sys.path:
            sys.path.insert(0, here)
        from layer_report import Mesh
        if ctx._mesh is None:
            ctx._mesh = Mesh(str(ctx.case))
        c = ctx._mesh.cCentre
        top = c[int(np.argmax(c @ np.array(vof_up(ctx))))]
        return [float('%.9g' % x) for x in top]
    except Exception:
        return None


def level_point(ctx):
    """For a closed box whose density follows the temperature: where the pressure level is held, the centre of a large cell.
    What is left over in the mass of all cells goes into this one: held in a small cut cell at a wall (cell 0 often is one) it
    got a density of -41 kg/m3 in the first step. None where the mesh cannot be read."""
    try:
        import numpy as np
        if vof_reference_point(ctx) is None:                # (reads the mesh once)
            return None
        c, v = ctx._mesh.cCentre, ctx._mesh.cVol
        large = np.flatnonzero(v >= 0.5 * v.max())
        middle = (c * v[:, None]).sum(0) / v.sum()
        return [float('%.9g' % x) for x in c[large[int(np.argmin(((c[large] - middle) ** 2).sum(1)))]]]
    except Exception:
        return None


def held_level(ctx, value):
    """The entries of fvSolution that hold the pressure level there."""
    at = level_point(ctx)
    return {**({'pRefPoint': vec(at)} if at else {'pRefCell': 0}), 'pRefValue': value}


def vof_schemes(ctx):
    """fvSchemes of two fluids with a free surface: Euler in time (the only scheme of OpenFOAM's VoF solver besides
    Crank-Nicolson), the phase fraction by MULES with interface compression (vanLeer, coefficient 1: the tutorials of
    13 and 14), momentum by the mass flux rhoPhi."""
    n = ctx.m['numerics']
    acc = n['accuracy']
    q, tail, _ = ctx.non_orth()
    if acc == 'robust':
        mom, scalar = 'Gauss upwind', 'Gauss upwind'
    elif acc == 'accurate':
        mom, scalar = 'Gauss linearUpwind limited', 'Gauss limitedLinear 1'
    else:
        mom, scalar = 'Gauss linearUpwind limited', 'Gauss upwind'
    div = {'div(phi,alpha)': 'Gauss interfaceCompression vanLeer 1', 'div(rhoPhi,U)': mom}
    for f in ctx.tfields:
        div['div(phi,%s)' % f] = scalar
    div['div(((rho*nuEff)*dev2(T(grad(U)))))'] = 'Gauss linear'
    # automatic: Gauss linear, as the tutorials (the interface's normal and curvature come from the gradient of the
    # phase fraction; least squares is not compared there)
    gchoice = n.get('gradient', 'auto')
    gscheme = 'leastSquares' if gchoice == 'leastSquares' else 'Gauss linear'
    glim = float(n.get('gradientLimiter', 1.0))
    grad = {'default': gscheme, 'limited': limited_gradient(n, gscheme, glim), 'grad(U)': '$limited'}
    for f in ctx.tfields:
        grad['grad(%s)' % f] = '$limited'
    body = {
        'ddtSchemes': {'default': 'Euler'},
        'gradSchemes': grad,
        'divSchemes': div,
        'laplacianSchemes': {'default': 'Gauss linear ' + tail},
        'interpolationSchemes': {'default': 'linear'},
        'snGradSchemes': {'default': tail},
    }
    if ctx.turbulent:
        body['wallDist'] = {'method': 'meshWave'}
    return case_file(ctx, 'system', 'fvSchemes', body)


# The phase fraction's controls, as OpenFOAM's damBreak tutorials (13 and 14 alike): two corrections per step, no
# sub-cycles (the time step is held to the interface Courant number instead), the semi-implicit MULES correction.
VOF_ALPHA = {'nCorrectors': 2, 'nSubCycles': 1, 'MULESCorr': True, 'MULES': {'nIter': 10, 'tolerance': 0.01},
             'solver': 'smoothSolver', 'smoother': 'symGaussSeidel', 'tolerance': 1e-8, 'relTol': 0}


def vof_solution(ctx):
    n = ctx.m['numerics']
    _, _, ncorr = ctx.non_orth()
    others = ['U'] + list(ctx.tfields)
    gamg = {'preconditioner': 'GAMG', 'smoother': 'DICGaussSeidel', 'tolerance': 1e-5, 'relTol': 0}
    solvers = {
        '"%s.*"' % ctx.alpha: dict(VOF_ALPHA, MULES=dict(VOF_ALPHA['MULES'])),
        '"pcorr.*"': {'solver': 'PCG', 'preconditioner': dict(gamg), 'tolerance': 1e-5, 'relTol': 0},
        'p_rgh': {'solver': 'PCG', 'preconditioner': dict(gamg), 'tolerance': 1e-7, 'relTol': 0.05},
        'p_rghFinal': {'$p_rgh': Raw('$p_rgh;'), 'relTol': 0},
        '"(%s)"' % '|'.join(others): {'solver': 'smoothSolver', 'smoother': 'symGaussSeidel', 'tolerance': 1e-8, 'relTol': 0.1},
        '"(%s)Final"' % '|'.join(others): {'solver': 'smoothSolver', 'smoother': 'symGaussSeidel', 'tolerance': 1e-8, 'relTol': 0},
    }
    # Without a momentum predictor, as the tutorials: the velocity comes from the pressure equation; with densities
    # 800 times apart the predicted velocity is of no use and costs a solve.
    control = passes_stop(ctx, {'momentumPredictor': False, 'nOuterCorrectors': max(1, int(n['outerCorrectors'])),
                                'nCorrectors': max(1, int(n['pressureCorrectors'])), 'nNonOrthogonalCorrectors': ncorr})
    if not vof_fixes_pressure(ctx):
        # a closed box: p is pinned at the highest cell to the starting pressure
        point = vof_reference_point(ctx)
        if point is not None:
            control['pRefPoint'] = vec(point)
        else:
            control['pRefCell'] = 0
        control['pRefValue'] = ctx.p_file(ctx.m['initial']['p'])
    body = {'solvers': solvers, 'PIMPLE': control, 'relaxationFactors': step_relaxation(ctx, 'p_rgh')}
    return case_file(ctx, 'system', 'fvSolution', body)


# --------------------------------------------------------------- constant --
NUT_MAX = 1e5                   # OpenFOAM's own limit of the turbulent viscosity in every RAS model (nutMaxCoeff)


def capped_turbulence(ctx, roles):
    """The turbulent viscosity (times the laminar one) that a stream turbulent over its whole height would have, where that is
    above the limit; else None. Wind over land, 500 m high: OpenFOAM's limit took a third of the turbulence at 10 m and four
    fifths of it at 100 m within 1000 m, without a word (validation case abl_empty_fetch). The estimate: friction speed 4 % of
    the wind, 0.41 u* H/4 at half height. Not asked where the stream is still (far field) or its height is water."""
    if ctx.turb['kind'] != 'RAS' or ctx.vof or not ctx.nu or 'farField' in roles.values():
        return None
    speed = max([abs(float(b['speed'])) if b.get('specify', 'normal') == 'normal' else mag(b['velocity'])
                 for b in (bvalues(ctx, q) for q in ctx.patches if roles[q['name']] == 'velocityInlet')] + [mag(ctx.m['initial']['U'])])
    if speed < 0.5:
        return None
    height = sorted(domain_size(ctx))[1 if any(q['type'] in ('empty', 'wedge') for q in ctx.patches) else 0]
    ratio = 0.004 * speed * height / ctx.nu
    return ratio if height >= 50 and ratio > 1.5 * float(ctx.m['numerics'].get('nutMaxCoeff', NUT_MAX)) else None


def momentum_transport(ctx):
    kind = ctx.turb['kind']
    if kind == 'laminar':
        body = {'simulationType': 'laminar'}
    elif kind == 'RAS':
        body = {'simulationType': 'RAS', 'RAS': {'model': transition_model(ctx), 'turbulence': True, 'printCoeffs': True}}
        if float(ctx.m['numerics'].get('nutMaxCoeff', NUT_MAX)) != NUT_MAX:
            body['RAS']['nutMaxCoeff'] = num(ctx.m['numerics']['nutMaxCoeff'])
        held = held_turbulence(ctx)
        if held:
            body['RAS'].update(kFreeStream=num(held[0]), omegaFreeStream=num(held[1]))
    else:
        body = {'simulationType': 'LES', 'LES': {'model': ctx.model_name, 'turbulence': True, 'printCoeffs': True,
                                               'delta': 'cubeRootVol', 'cubeRootVolCoeffs': {'deltaCoeff': 1}}}
    return case_file(ctx, 'constant', 'momentumTransport', body)


def physical_properties(ctx):
    if not ctx.compressible:
        body = {'viscosityModel': 'constant', 'nu': '[0 2 -1 0 0 0 0] ' + num(ctx.nu)}
        return case_file(ctx, 'constant', 'physicalProperties', body)
    if ctx.liquid:
        body = {
            'thermoType': {'type': 'heRhoThermo', 'mixture': 'pureMixture', 'transport': 'const', 'thermo': 'eConst',
                           'equationOfState': 'rhoConst', 'specie': 'specie', 'energy': 'sensibleInternalEnergy'},
            'mixture': {'specie': {'molWeight': ctx.W}, 'equationOfState': {'rho': ctx.rho},
                        'thermodynamics': {'Cv': ctx.Cp, 'hf': 0}, 'transport': {'mu': ctx.mu, 'Pr': ctx.Pr}},
        }
        return case_file(ctx, 'constant', 'physicalProperties', body)
    suth = ctx.ph['viscosityLaw'] == 'sutherland'
    suth = suth and not ctx.inviscid
    transport = {'As': 1.4792e-06, 'Ts': 116.0, 'Pr': ctx.Pr} if suth else {'mu': ctx.mu, 'Pr': ctx.Pr}
    body = {
        'thermoType': {'type': 'hePsiThermo', 'mixture': 'pureMixture', 'transport': 'sutherland' if suth else 'const',
                       'thermo': 'hConst', 'equationOfState': 'perfectGas', 'specie': 'specie',
                       'energy': 'sensibleInternalEnergy' if ctx.density_based else 'sensibleEnthalpy'},
        'mixture': {'specie': {'molWeight': ctx.W}, 'thermodynamics': {'Cp': ctx.Cp, 'hf': 0}, 'transport': transport},
    }
    return case_file(ctx, 'constant', 'physicalProperties', body)


def frame_work(ctx):
    """Does the energy equation need the rotating frame's work (fv_models)?"""
    return ctx.rotating and ctx.compressible and not ctx.density_based


def fv_models(ctx):
    """The work the rotating frame does on the gas, for the pressure-based solver. OpenFOAM's rotating frame (13 and 14)
    changes the momentum equation only; the energy equation carries the absolute total enthalpy with the
    relative flow, so without this term a rotor adds no energy at steady state (OpenFOAM issue 4242).
    Beside it the models of the modules in tools/solver/physics (heat sources, porous blocks, clouds, films)."""
    ph = ctx.ph
    more = px.gather(ctx, 'fv_models')
    if not frame_work(ctx):
        return case_file(ctx, 'constant', 'fvModels', more)
    body = {'rotatingFrameWork': {'type': 'rotatingFrameWork',
                                  'libs': Raw('libs            ("%s");' % addon_path('librotatingFrameWork.so')),
                                  'origin': vec(ph['rotationOrigin']), 'axis': vec(unit(ph['rotationAxis'])),
                                  'omega': num(float(ph['rotationRpm']) * math.pi / 30.0)}, **more}
    return case_file(ctx, 'constant', 'fvModels', body)


def axes_matrix(x, y):
    """The axes of a body-fixed coordinate system in the model's: x as given, y the second direction made square
    to x, z = x cross y. -> (3x3 array whose columns are the three axes, or None; error text or None)"""
    import numpy as np
    try:
        x, y = np.array([float(v) for v in x]), np.array([float(v) for v in y])
    except (TypeError, ValueError):
        return None, 'its axes are two directions of three numbers each'
    if x.shape != (3,) or y.shape != (3,):
        return None, 'its axes are two directions of three numbers each'
    if np.linalg.norm(x) < 1e-12:
        return None, 'its x axis has zero length'
    x = x / np.linalg.norm(x)
    given = np.linalg.norm(y)
    y = y - np.dot(y, x) * x
    if given < 1e-12 or np.linalg.norm(y) < 1e-6 * given:
        return None, 'the direction towards its y axis must not be zero or along its x axis'
    y = y / np.linalg.norm(y)
    return np.column_stack([x, y, np.cross(x, y)]), None


def _tidy(v, scale=None):
    """Numbers of a turned vector without the rounding crumbs (1e-17 for 0)."""
    v = [float(x) for x in v]
    scale = max([abs(x) for x in v] + [0.0]) if scale is None else scale
    return [0.0 if abs(x) <= 1e-12 * scale else x for x in v]


def motion_in_global(ph):
    """The physics settings with the motion's numbers along the model's axes, whichever axes they were given in:
    what the writers of the files work from. The model itself keeps the numbers as they were given."""
    import numpy as np
    out = ph
    if ph.get('rotationAxes', 'global') == 'body':
        b, _ = axes_matrix(ph.get('rotationAxesX', [1, 0, 0]), ph.get('rotationAxesY', [0, 1, 0]))
        if b is not None:
            o = np.array([float(x) for x in ph.get('rotationAxesOrigin', [0, 0, 0])])
            out = dict(out, rotationAxis=_tidy(b @ np.array([float(x) for x in ph['rotationAxis']])),
                       rotationOrigin=_tidy(o + b @ np.array([float(x) for x in ph['rotationOrigin']])),
                       rotationTravel=_tidy(b @ np.array([float(x) for x in ph.get('rotationTravel', [0, 0, 0])])),
                       rotationTravelAmplitude=_tidy(b @ np.array([float(x) for x in ph.get('rotationTravelAmplitude', [0, 0, 0])])))
    if ph.get('bodyAxes', 'global') == 'body':
        b, _ = axes_matrix(ph.get('bodyAxesX', [1, 0, 0]), ph.get('bodyAxesY', [0, 1, 0]))
        if b is not None:
            o = np.array([float(x) for x in ph.get('bodyAxesOrigin', [0, 0, 0])])
            ixx, iyy, izz = (float(x) for x in ph.get('bodyInertia', [1.0, 1.0, 1.0]))
            ixy, ixz, iyz = (float(x) for x in ph.get('bodyInertiaProducts', [0.0, 0.0, 0.0]))
            m = b @ np.array([[ixx, ixy, ixz], [ixy, iyy, iyz], [ixz, iyz, izz]]) @ b.T
            big = float(np.abs(m).max())
            out = dict(out, bodyCentre=_tidy(o + b @ np.array([float(x) for x in ph.get('bodyCentre', [0, 0, 0])])),
                       bodyInertia=_tidy([m[0, 0], m[1, 1], m[2, 2]], big), bodyInertiaProducts=_tidy([m[0, 1], m[0, 2], m[1, 2]], big),
                       bodyVelocity=_tidy(b @ np.array([float(x) for x in ph.get('bodyVelocity', [0, 0, 0])])),
                       bodyAngularVelocity=_tidy(b @ np.array([float(x) for x in ph.get('bodyAngularVelocity', [0, 0, 0])])),
                       bodyAxesMatrix=[_tidy(row, 1.0) for row in b.tolist()])
            for key in ('bodySpringAnchor', 'bodySpringAttach'):
                if ph.get(key) is not None:
                    out[key] = _tidy(o + b @ np.array([float(x) for x in ph[key]]))
            if ixy == 0 and ixz == 0 and iyz == 0:
                # the body's axes are its principal axes: the moments as given, the orientation the axes themselves
                out['bodyPrincipal'] = {'moments': [ixx, iyy, izz], 'orientation': [x for row in out['bodyAxesMatrix'] for x in row]}
    return out


def body_shape_properties(case, patches, density):
    """Mass, centre of mass and inertia matrix (about the centre of mass, along x, y, z) of the body that the
    given wall patches enclose, for a uniform density: from the body's own surface in the geometry the case was
    meshed from where that has patches of these names, else from the mesh's walls. The walls must close the body.
    -> {'mass', 'centre', 'inertia' [Ixx, Iyy, Izz], 'products' [Ixy, Ixz, Iyz], 'volume', 'open'}
    'open' is the size of the sum of the faces' area vectors against their total area: 0 for a closed
    surface; above about 1e-6 the walls do not close the body and the numbers mean nothing."""
    import sys
    import numpy as np
    tris = None
    # the body's own surface in the geometry the case was meshed from, where it has patches of these names:
    # that is the shape itself; the mesh's walls follow it only to within the cells
    try:
        md = Path(case) / 'system' / 'meshDict'
        name = re.search(r'surfaceFile\s+"([^"]+)"', md.read_text()) if md.exists() else None
        f = Path(case) / name.group(1) if name else None
        if f is not None and f.exists():
            for sub_ in ('preprocess', 'mesher_mcp'):
                d_ = str(Path(__file__).resolve().parents[1] / sub_)
                if d_ not in sys.path:
                    sys.path.insert(0, d_)
            import surface as G
            g = G.Model.load(f)
            ids = [i for i, q in enumerate(g.patches) if q['name'] in patches]
            if len(ids) == len(set(patches)):
                t = g.P[g.T[np.isin(g.R, ids)]]
                if len(t):
                    tris = t
    except Exception:                                # no readable surface: the mesh's walls
        tris = None
    source = 'surface'
    if tris is None:
        source = 'mesh'
        here = str(Path(__file__).resolve().parents[1] / 'summary')
        if here not in sys.path:
            sys.path.insert(0, here)
        from layer_report import Mesh
        m = Mesh(str(case))
        faces = []
        for q in m.patches:
            if q['name'] in patches:
                faces += list(range(q['start'], q['start'] + q['n']))
        if not faces:
            raise SetupError('the body has no walls in the mesh')
        # each face as a fan of triangles round its centre
        t = []
        for f_ in faces:
            pts = m.P[m.fIdx[m.fOff[f_]:m.fOff[f_ + 1]]]
            c = m.fCentre[f_]
            for i in range(len(pts)):
                t.append((c, pts[i], pts[(i + 1) % len(pts)]))
        tris = np.array(t)
    a_, b_, c_ = tris[:, 0], tris[:, 1], tris[:, 2]
    area = 0.5 * np.cross(b_ - a_, c_ - a_)
    open_ = float(np.linalg.norm(area.sum(0)) / max(np.linalg.norm(area, axis=1).sum(), 1e-300))
    v = np.einsum('ij,ij->i', a_, np.cross(b_, c_)) / 6.0
    sm = a_ + b_ + c_
    vol = float(v.sum())
    first = (v[:, None] * sm).sum(0) / 4.0
    second = np.einsum('n,nij->ij', v / 20.0, np.einsum('ni,nj->nij', a_, a_) + np.einsum('ni,nj->nij', b_, b_)
                       + np.einsum('ni,nj->nij', c_, c_) + np.einsum('ni,nj->nij', sm, sm))
    if vol < 0:
        vol, first, second = -vol, -first, -second
    if vol <= 0:
        raise SetupError('the body\'s walls enclose no volume')
    centre = first / vol
    about = second - vol * np.outer(centre, centre)
    inertia = float(density) * (np.trace(about) * np.eye(3) - about)
    return {'mass': float(density) * vol, 'centre': [float(x) for x in centre], 'volume': vol, 'open': open_, 'from': source,
            'inertia': [float(inertia[0, 0]), float(inertia[1, 1]), float(inertia[2, 2])],
            'products': [float(inertia[0, 1]), float(inertia[0, 2]), float(inertia[1, 2])]}


def body_inertia(ph):
    """The inertia matrix (six numbers) as OpenFOAM takes it: the three principal moments and the
    orientation whose columns are the principal axes. -> (moments, orientation as 9 numbers by rows, matrix)"""
    import numpy as np
    ixx, iyy, izz = (float(x) for x in ph.get('bodyInertia', [1.0, 1.0, 1.0]))
    ixy, ixz, iyz = (float(x) for x in ph.get('bodyInertiaProducts', [0.0, 0.0, 0.0]))
    m = np.array([[ixx, ixy, ixz], [ixy, iyy, iyz], [ixz, iyz, izz]])
    if ph.get('bodyPrincipal'):
        return list(ph['bodyPrincipal']['moments']), list(ph['bodyPrincipal']['orientation']), m
    if ixy == 0 and ixz == 0 and iyz == 0:
        return [ixx, iyy, izz], [1, 0, 0, 0, 1, 0, 0, 0, 1], m
    w, q = np.linalg.eigh(m)
    if np.linalg.det(q) < 0:                       # a rotation, not a reflection
        q[:, 2] = -q[:, 2]
    return [float(x) for x in w], [float(x) for x in q.reshape(-1)], m


def body_remesh_limits(ph, band=None):
    """How far a body moved by the flow may turn (degrees) and travel (m) before its mesh is made anew.
    band: the distances the mover is given ({'inner', 'outer'}, body_band). Where they are drawn in from the
    user's (another boundary is near), both limits are made stricter so that the thinner band keeps the margin a
    band as given has beyond them (see BAND_TRAVEL_SHARE)."""
    angle = float(ph.get('bodyRemeshAngle', 25.0) or 0)
    travel = float(ph.get('bodyRemeshTravel', 0) or 0)
    inner, outer = float(ph.get('bodyInner', 0) or 0), float(ph.get('bodyOuter', 0) or 0)
    if travel <= 0:
        travel = 0.5 * max(outer - inner, 0.0)
    if band is not None and (float(band['outer']) < outer or float(band['inner']) < inner):
        left = max(float(band['outer']) - float(band['inner']), 0.0)
        travel = min(travel, BAND_TRAVEL_SHARE * left)
        if outer > inner:
            angle *= min(1.0, left / (outer - inner))
    return angle, travel


# The band of a body moved by the flow must end before any other boundary. Inside it OpenFOAM 13 holds the
# boundary's points while the cells beside them move with the band (the cells fold: tests/solver/remesh/body_flow.py
# --free, max non-orthogonality 93 degrees with a side wall 0.15 m from the flap and the band reaching 0.35 m), and
# OpenFOAM 14 moves them with it (the wall bulges: the domain is no longer the one meshed). So the band is drawn in
# to BAND_SHARE of the gap to the nearest such boundary. The mover measures its distances from the points of the
# body's patches as the gap is measured here (OpenFOAM's pointPatchDist carries the nearest point of the body's
# patches through the mesh), so every point of that boundary, and of the cells next to it out to a tenth of the gap,
# gets the weight 0 and stays where it is; beyond that the weight rises from 0 with the cosine's flat start. The
# inner distance is at most BAND_INNER_SHARE of the outer one, so that at least half of what is left is band. The
# band is called too thin (a warning) below BAND_CELLS cells of the size next to that boundary near the body.
BAND_SHARE = 0.9
BAND_INNER_SHARE = 0.5
BAND_CELLS = 2.0
# Where the band is drawn in, the re-mesh limits follow it: the angle in proportion to the band left against the
# user's band (the shear of the band's cells goes with the turning over the band's width), never above the user's
# limit; the travel at most this share of the band left. Measured with tests/solver/body_motion/mover13.py (see
# its head): the band must still carry a motion 1.4 times beyond the limits (the watcher sees them a step or two
# late, and the band folds soon after).
BAND_TRAVEL_SHARE = 0.5
# patches that are not a boundary of the domain the mover could hold or move
_BAND_SKIP = ('empty', 'wedge', 'processor', 'processorCyclic', 'cyclic', 'cyclicAMI', 'cyclicSlip', 'nonConformalCyclic',
              'nonConformalError', 'nonConformalProcessorCyclic')
_GAP_CACHE = {}


def body_gap(case, patches):
    """The smallest distance between the points of the body's patches and the points of every other boundary patch
    that shares no point with them (a patch the body touches, such as a plane it passes through, slides with it
    and is left out; so are empty, wedge, cyclic, processor and coupled patches). From constant/polyMesh, read once
    per change of the mesh files. -> {'gap', 'patch': its name, 'cell': the size of that patch's faces near the
    body} or None (no mesh, no body patches, no such boundary)."""
    import numpy as np
    pm = Path(case) / 'constant' / 'polyMesh'
    files = [pm / n for n in ('points', 'faces', 'boundary')]
    if not patches or not all(f.exists() for f in files):
        return None
    key = (str(pm.resolve()), tuple(sorted(patches)), tuple((f.stat().st_mtime_ns, f.stat().st_size) for f in files))
    if key in _GAP_CACHE:
        return _GAP_CACHE[key]
    import sys
    here = str(Path(__file__).resolve().parents[1] / 'summary')
    if here not in sys.path:
        sys.path.insert(0, here)
    from surface_fidelity import read_list, read_faces_flat
    from layer_report import read_patches as read_starts
    bnd = read_starts(pm / 'boundary')
    P = np.asarray(read_list(pm / 'points', 'points'), float)
    off, lab = read_faces_flat(pm / 'faces')

    def points_of(q):
        return np.unique(lab[off[q['start']]:off[q['start'] + q['n']]])
    body = [q for q in bnd if q['name'] in patches and q['n'] > 0]
    out = None
    if body:
        bp = np.unique(np.concatenate([points_of(q) for q in body]))
        on_body = np.zeros(len(P), bool)
        on_body[bp] = True
        try:
            from scipy.spatial import cKDTree
            tree = cKDTree(P[bp])

            def nearest(x):
                return np.concatenate([tree.query(x[a:a + 500000])[0] for a in range(0, len(x), 500000)])
        except ImportError:                          # without scipy: in blocks, every pair (slow on large meshes)
            B = P[bp]

            def nearest(x):
                step = max(1, 4000000 // len(B))
                return np.concatenate([np.sqrt(((x[a:a + step, None, :] - B[None]) ** 2).sum(-1).min(1)) for a in range(0, len(x), step)])
        best = None
        for q in bnd:
            if q['name'] in patches or q['n'] == 0 or q['type'] in _BAND_SKIP or is_coupled(q):
                continue
            ip = points_of(q)
            if on_body[ip].any():
                continue
            d = nearest(P[ip])
            if best is None or d.min() < best[0]:
                best = (float(d.min()), q, ip, d)
        if best is not None:
            g, q, ip, d = best
            # the size of that patch's faces near the body (a point within 1.5 times the gap): the cells there
            near = np.zeros(len(P), bool)
            near[ip[d <= 1.5 * g]] = True
            o_ = off[q['start']:q['start'] + q['n'] + 1]
            hit = np.add.reduceat(near[lab[o_[0]:o_[-1]]].astype(np.int64), o_[:-1] - o_[0]) > 0
            sizes = []
            for f in q['start'] + np.flatnonzero(hit)[:20000]:
                p = P[lab[off[f]:off[f + 1]]]
                sizes.append(math.sqrt(0.5 * float(np.linalg.norm(np.cross(p, np.roll(p, -1, axis=0)).sum(0)))))
            out = {'gap': g, 'patch': q['name'], 'cell': float(np.median(sizes)) if sizes else None}
    if len(_GAP_CACHE) > 16:
        _GAP_CACHE.clear()
    _GAP_CACHE[key] = out
    return out


def _down(x, digits=3):
    """x rounded down to the given number of significant digits (a distance that has to stay below a bound)."""
    if x <= 0:
        return x
    e = math.floor(math.log10(x)) - digits + 1
    return float('%de%d' % (math.floor(x / 10.0 ** e + 1e-9), e))


def body_band(ctx):
    """The distances the mover of a body moved by the flow is given: the user's, drawn in where another boundary is
    nearer than the band reaches (see BAND_SHARE). -> {'inner', 'outer', 'drawn', 'gap', 'patch', 'cell',
    'userInner', 'userOuter'} (gap, patch and cell None where no other boundary was found)."""
    ph = ctx.ph
    inner, outer = float(ph.get('bodyInner', 0) or 0), float(ph.get('bodyOuter', 0) or 0)
    out = {'inner': inner, 'outer': outer, 'drawn': False, 'gap': None, 'patch': None, 'cell': None, 'userInner': inner, 'userOuter': outer}
    if not ctx.body:
        return out
    if getattr(ctx, '_band', None) is None:
        try:
            ctx._band = body_gap(ctx.case, list(ph.get('bodyPatches', []))) or {}
        except Exception:                            # a mesh that cannot be read: the user's distances as they are
            ctx._band = {}
    g = ctx._band
    if g:
        out.update(gap=g['gap'], patch=g['patch'], cell=g['cell'])
        if outer > BAND_SHARE * g['gap']:
            o = _down(BAND_SHARE * g['gap'])
            out.update(outer=o, inner=min(inner, _down(BAND_INNER_SHARE * o)), drawn=True)
    return out


def body_band_text(band):
    """The line that tells the user the band has been drawn in ('' where it has not)."""
    if not band.get('drawn'):
        return ''
    return ('the outer mesh-motion distance is reduced to %s m: boundary %s is %.3g m from the body%s' % (
        num(band['outer']), band['patch'], band['gap'],
        (' (inner distance: %s m)' % num(band['inner'])) if band['inner'] < band['userInner'] else ''))


def body_travel_turns(ph):
    """Whether the body's free directions of travel are given in its own coordinate system and its free turning
    changes them: then they have to turn with the body (the add-on solver bodyFixedNewmark; OpenFOAM's own
    line and plane hold in space). Along the model's axes they hold in space, which is what is asked for then.
    ph: the physics as motion_in_global gives them."""
    if not ph.get('bodyAxesMatrix'):
        return False
    move = [bool(ph.get(k, True)) for k in ('bodyFreeX', 'bodyFreeY', 'bodyFreeZ')]
    turn = [bool(ph.get(k, True)) for k in ('bodyTurnX', 'bodyTurnY', 'bodyTurnZ')]
    if not (0 < sum(move) < 3 and sum(turn) in (1, 3)):
        return False
    marked = move.index(True) if sum(move) == 1 else move.index(False)      # the line's direction, the plane's normal
    return not (sum(turn) == 1 and turn.index(True) == marked)             # turning about it changes nothing


def body_frame(ph):
    """The body's frame as OpenFOAM is given it, and what is free in it.
    -> (moments, q: 3x3 whose columns are the frame's axes in the model, the one free axis of turning in that frame
        or None, the starting angular momentum in that frame, the starting velocity in the model's axes)

    The frame is the model's own axes (orientation the unit matrix) wherever the body is not free to turn about all
    three axes, for two reasons found by running the mover without a flow:
    - OpenFOAM applies the constraint 'axis' to the angular momentum in the body's frame, as if the axis were given
      in that frame and were one of the body's principal axes. A body held to turn about one axis has no inertia
      that matters but the moment about that axis (the rest is taken up by what holds it): with that moment as all
      three moments every axis is a principal one, and in the model's axes the axis is written as it is.
    - OpenFOAM 13 turns the mesh between the body and the rest by the rotation Q0^T Q where the body itself turns by
      Q Q0^T (Q0: the frame at the start, Q: now). The two are the same rotation only for Q0 the unit matrix (or a
      turn about the same axis); otherwise the band is turned about another axis than the body and the mesh folds.
    Only a body free about all three axes needs its principal axes, and gets them; under OpenFOAM 13 the add-on's
    mover (body_mesh_dict, which every body moved by the flow gets) turns the band as the body.
    What the body is given at the start along directions that are held is left out (OpenFOAM would drop it in the
    first step)."""
    import numpy as np
    moments, orientation, m = body_inertia(ph)
    q = np.array(orientation, float).reshape(3, 3)
    b = np.array(ph['bodyAxesMatrix'], float) if ph.get('bodyAxesMatrix') else np.eye(3)
    move = [bool(ph.get(k, True)) for k in ('bodyFreeX', 'bodyFreeY', 'bodyFreeZ')]
    turn = [bool(ph.get(k, True)) for k in ('bodyTurnX', 'bodyTurnY', 'bodyTurnZ')]
    w0 = np.array([float(x) for x in ph.get('bodyAngularVelocity', [0, 0, 0])])
    v0 = np.array([float(x) for x in ph.get('bodyVelocity', [0, 0, 0])])
    axis_b = None
    diagonal = float(np.abs(m - np.diag(np.diag(m))).max()) <= 1e-12 * float(np.abs(m).max())
    if sum(turn) == 1:
        a = b[:, turn.index(True)]
        along_axis = float(np.abs(a).max()) > 1 - 1e-12
        about = float(a @ m @ a)
        moments = [float(x) for x in np.diag(m)] if diagonal and along_axis else [about, about, about]
        q = np.eye(3)
        axis_b = _tidy(a, 1.0)
        w0 = (w0 @ a) * a
    elif sum(turn) == 0:
        moments = [float(x) for x in np.diag(m)]
        q = np.eye(3)
        w0 = 0 * w0
    if sum(move) == 0:
        v0 = 0 * v0
    elif sum(move) == 1:
        d = b[:, move.index(True)]
        v0 = (v0 @ d) * d
    elif sum(move) == 2:
        n = b[:, move.index(False)]
        v0 = v0 - (v0 @ n) * n
    pi = np.array(moments) * (q.T @ w0)
    return [float(x) for x in moments], q, axis_b, _tidy(pi), _tidy(v0)


def body_constraints(ph, axis_in_frame=None, travel_turns=False):
    """The directions the body is not free in, as OpenFOAM's constraints. -> (dictionary, error text or None)
    axis_in_frame: the one free axis of turning in the body's frame (body_frame). travel_turns: the free directions
    of travel turn with the body and are the solver's matter (body_travel_turns): no line or plane here."""
    move = [bool(ph.get(k, True)) for k in ('bodyFreeX', 'bodyFreeY', 'bodyFreeZ')]
    turn = [bool(ph.get(k, True)) for k in ('bodyTurnX', 'bodyTurnY', 'bodyTurnZ')]
    b = ph.get('bodyAxesMatrix')                     # set by motion_in_global: the body's axes in the model's
    axes = tuple([row[i] for row in b] for i in range(3)) if b else ([1, 0, 0], [0, 1, 0], [0, 0, 1])
    c = {}
    centre = vec(ph.get('bodyCentre', [0, 0, 0]))
    if sum(move) == 0:
        c['noTravel'] = {'sixDoFRigidBodyMotionConstraint': 'point', 'centreOfRotation': centre}
    elif sum(move) == 1 and not travel_turns:
        c['alongALine'] = {'sixDoFRigidBodyMotionConstraint': 'line', 'centreOfRotation': centre, 'direction': vec(axes[move.index(True)])}
    elif sum(move) == 2 and not travel_turns:
        c['inAPlane'] = {'sixDoFRigidBodyMotionConstraint': 'plane', 'normal': vec(axes[move.index(False)])}
    err = None
    if sum(turn) == 0:
        c['noTurning'] = {'sixDoFRigidBodyMotionConstraint': 'orientation'}
    elif sum(turn) == 1:
        # OpenFOAM takes this axis in the body's frame (see body_frame)
        c['aboutAnAxis'] = {'sixDoFRigidBodyMotionConstraint': 'axis', 'axis': vec(axis_in_frame if axis_in_frame is not None else axes[turn.index(True)])}
    elif sum(turn) == 2:
        err = 'free rotation about two axes but not the third is not available: free one axis, all three, or none'
    return c, err


def body_mesh_dict(ctx):
    """A rigid body given by its walls, moved by the fluid's force on them (OpenFOAM's sixDoFRigidBodyMotion).
    The cells within bodyInner of the body move with it, those beyond bodyOuter stay, the ones between stretch."""
    import numpy as np
    ph = ctx.ph
    # the frame OpenFOAM is given, the free axis of turning in it, the angular momentum in it
    moments, q, axis_b, pi, v0 = body_frame(ph)
    ph0, q0 = ph, q                                  # the body as it was at the very start
    turns = bool(getattr(ctx, 'body_travel_turns', False))
    state = ph.get('bodyState')
    turned = np.eye(3)                               # how far the body has turned since the very start
    if state:
        # The mesh was made anew with the body where it had got to: that place and attitude are the mover's start
        # now (tools/solver/remesh.py continue gives the attitude in the frame the mover is to start in: the
        # model's axes again where the body is not free about all three). The moments and the free axis stay.
        ph = dict(ph, bodyCentre=[float(x) for x in state['centre']])
        q = np.array([float(x) for x in state['orientation']]).reshape(3, 3)
        v0, pi = [float(x) for x in state['velocity']], [float(x) for x in state['angularMomentum']]
        turned = np.array([float(x) for x in state.get('turned', [1, 0, 0, 0, 1, 0, 0, 0, 1])]).reshape(3, 3)
    constraints, _ = body_constraints(ph, axis_b, turns)
    solver = {'type': 'Newmark'}
    if turns:
        # the free directions of travel turn with the body: given to the add-on solver in the body's frame
        move = [bool(ph.get(k, True)) for k in ('bodyFreeX', 'bodyFreeY', 'bodyFreeZ')]
        b = np.array(ph['bodyAxesMatrix'], float)
        if sum(move) == 1:
            d = b[:, move.index(True)]
            free = np.outer(d, d)
        else:
            n = b[:, move.index(False)]
            free = np.eye(3) - np.outer(n, n)
        # (free: along the body's axes as they stood at the start; turned with the body since; in the frame written)
        free = turned @ free @ turned.T
        solver = {'type': 'bodyFixedNewmark',
                  'travel': Raw('travel          (%s);' % ' '.join(num(x) for x in _tidy((q.T @ free @ q).reshape(-1), 1.0)))}
    # the user's distances, drawn in where another boundary is nearer than the band reaches (body_band): measured
    # on the mesh as it is now, so at every new mesh on the way as well
    band = body_band(ctx)
    mover = {'patches': list(ph.get('bodyPatches', [])), 'innerDistance': float(band['inner']), 'outerDistance': float(band['outer']),
             'mass': float(ph.get('bodyMass', 1.0)), 'centreOfMass': vec(ph.get('bodyCentre', [0, 0, 0])),
             'momentOfInertia': vec(moments), 'orientation': Raw('orientation     (%s);' % ' '.join(num(float(x)) for x in _tidy(q.reshape(-1), 1.0))),
             'velocity': vec(v0), 'angularMomentum': vec(pi),
             'rho': 'rhoInf', 'rhoInf': ctx.rho, 'report': True, 'accelerationRelaxation': automatic.body_relaxation(ctx)['value'], 'solver': solver}
    if mag(ph.get('bodyGravity', [0, 0, 0])) > 0:
        mover['g'] = vec(ph['bodyGravity'])
    if ph.get('bodyTest'):
        mover['test'] = True                         # moved by the acceleration alone: the fluid's force is left out
    if constraints:
        mover['constraints'] = constraints
    restraints = body_restraints(ph0, q0, axis_b, q, turned, state)
    if restraints:
        mover['restraints'] = restraints
    if int(openfoam_version()) >= 14:
        # OpenFOAM 14's own mover puts a body that turns and travels (or turns about a centre away from the origin)
        # elsewhere in the mesh than its state says; the add-on's is the same mover with that put right
        # (tools/solver/openfoam/placedBodyMotion)
        head = {'type': 'placedSixDoFRigidBodyMotion', 'libs': Raw('libs            ("libsixDoFRigidBodyMotion_pointMeshMovers.so");')}
    else:
        # OpenFOAM 13's own mover turns the mesh between the body and the rest about another axis than the body
        # whenever the start frame is not the model's axes, and with its weights the band folds round a body that
        # turns and travels well before the re-mesh limits (tests/solver/remesh/body_flow.py --travel and --free:
        # 23 degrees and 0.118 m, 22 degrees and 0.107 m). The add-on's is the same mover with the band placed as
        # OpenFOAM 14's mover places it (tools/solver/openfoam/placedBodyMotion13)
        head = {'type': 'motionSolver', 'libs': Raw('libs            ("libsixDoFRigidBodyMotion.so");'), 'motionSolver': 'placedSixDoFRigidBodyMotion'}
    head.update(mover)
    return case_file(ctx, 'constant', 'dynamicMeshDict', {'mover': head})


def body_restraint_fields(ph, b_in):
    """The form fields of the springs and dampers (b_in: ' (in the body's system)' or '')."""
    centre = [float(x) for x in ph.get('bodyCentre', [0, 0, 0])]
    attach = ph.get('bodySpringAttach') if ph.get('bodySpringAttach') is not None else centre
    anchor = ph.get('bodySpringAnchor') if ph.get('bodySpringAnchor') is not None else attach
    n_turn = sum(bool(ph.get(x, True)) for x in ('bodyTurnX', 'bodyTurnY', 'bodyTurnZ'))
    return [
        _field('physics.bodySpringStiffness', 'Spring: stiffness', 'number', ph.get('bodySpringStiffness', 0.0), unit='N/m', min=0,
               help='Linear spring between a point fixed in space and a point on the body. The force is stiffness x (length - rest length), along the spring.'),
        _field('physics.bodySpringAnchor', 'Spring: anchor point' + b_in, 'vector', anchor, unit='m',
               help='Anchor point of the spring in space. If unchanged, it coincides with the initial position of the attachment point: the spring is initially relaxed.'),
        _field('physics.bodySpringAttach', 'Spring: attachment point on the body' + b_in, 'vector', attach, unit='m',
               help='Attachment point of the spring on the body, at its initial position. If unchanged: the centre of mass (the spring exerts no moment on the body).'),
        _field('physics.bodySpringRestLength', 'Spring: rest length', 'number', ph.get('bodySpringRestLength', 0.0), unit='m', min=0),
        _field('physics.bodySpringDamping', 'Spring: damping', 'number', ph.get('bodySpringDamping', 0.0), unit='N s/m', min=0,
               help='Damping force proportional to the velocity along the spring.'),
        _field('physics.bodyDamper', 'Translational damper', 'number', ph.get('bodyDamper', 0.0), unit='N s/m', min=0,
               help='Damping force opposing the body\'s velocity: coefficient x velocity.'),
        _field('physics.bodyTurnSpringStiffness', 'Torsional spring: stiffness', 'number', ph.get('bodyTurnSpringStiffness', 0.0), unit='N m/rad', min=0,
               help='Restores the body towards its initial orientation'
                    + (': moment = stiffness x angle, about the free axis.' if n_turn == 1 else
                       ' about its current rotation axis: moment = stiffness x sin(angle) (OpenFOAM\'s spherical spring; like stiffness x angle for small angles).' if n_turn == 3 else '. The body currently has no free rotation axis.')),
        _field('physics.bodyTurnSpringDamping', 'Torsional spring: damping', 'number', ph.get('bodyTurnSpringDamping', 0.0), unit='N m s/rad', min=0),
        _field('physics.bodyTurnDamper', 'Rotational damper', 'number', ph.get('bodyTurnDamper', 0.0), unit='N m s/rad', min=0,
               help='Damping moment opposing the angular velocity: coefficient x angular velocity.'),
    ]


def body_restraints(ph0, q0, axis_b, q_now, turned, state):
    """The springs and dampers on a body moved by the flow, as OpenFOAM's restraints (or {}).
    ph0: the body as it was at the very start (model's axes, motion_in_global); q0: the frame written at the very
    start (body_frame); axis_b: the one free axis of turning or None; q_now: the frame written now; turned: how far
    the body has turned since the very start (model's axes); state: bodyState or None.
    A spring's attachment point and the attitude a turning spring is relaxed at are where they are now: the mover
    takes the place and attitude it starts from as its own start, also after a new mesh was made on the way."""
    import numpy as np
    if not ph0.get('bodyRestraints'):
        return {}
    out = {}
    c0 = np.array([float(x) for x in ph0.get('bodyCentre', [0, 0, 0])])
    attach0 = np.array([float(x) for x in ph0['bodySpringAttach']]) if ph0.get('bodySpringAttach') is not None else c0
    anchor = np.array([float(x) for x in ph0['bodySpringAnchor']]) if ph0.get('bodySpringAnchor') is not None else attach0
    attach = attach0
    if state:
        attach = np.array([float(x) for x in state['centre']]) + turned @ (attach0 - c0)
    k, cs = float(ph0.get('bodySpringStiffness', 0) or 0), float(ph0.get('bodySpringDamping', 0) or 0)
    if k > 0 or cs > 0:
        out['spring'] = {'sixDoFRigidBodyMotionRestraint': 'linearSpring', 'anchor': vec(_tidy(anchor)), 'refAttachmentPt': vec(_tidy(attach)),
                         'stiffness': k, 'damping': cs, 'restLength': float(ph0.get('bodySpringRestLength', 0) or 0)}
    d = float(ph0.get('bodyDamper', 0) or 0)
    if d > 0:
        out['damper'] = {'sixDoFRigidBodyMotionRestraint': 'linearDamper', 'coeff': d}
    kt, ct = float(ph0.get('bodyTurnSpringStiffness', 0) or 0), float(ph0.get('bodyTurnSpringDamping', 0) or 0)
    n_turn = sum(bool(ph0.get(x, True)) for x in ('bodyTurnX', 'bodyTurnY', 'bodyTurnZ'))
    if (kt > 0 or ct > 0) and n_turn in (1, 3):
        # relaxed at the starting attitude, in the frame written now: the frame is the model's axes again after a
        # new mesh (fewer than three free axes) or carries on (three); either way W_now q0^T turned^T q0
        ref = q_now @ q0.T @ turned.T @ q0
        rq = Raw('referenceOrientation (%s);' % ' '.join(num(float(x)) for x in _tidy(ref.reshape(-1), 1.0)))
        if n_turn == 1:
            out['turnSpring'] = {'sixDoFRigidBodyMotionRestraint': 'linearAxialAngularSpring', 'axis': vec(axis_b),
                                 'stiffness': kt, 'damping': ct, 'referenceOrientation': rq}
        else:
            out['turnSpring'] = {'sixDoFRigidBodyMotionRestraint': 'sphericalAngularSpring', 'stiffness': kt, 'damping': ct, 'referenceOrientation': rq}
    dt = float(ph0.get('bodyTurnDamper', 0) or 0)
    if dt > 0 and n_turn > 0:
        out['turnDamper'] = {'sixDoFRigidBodyMotionRestraint': 'sphericalAngularDamper', 'coeff': dt}
    return out


def moved_body_motion(ph):
    """The prescribed motion of a body given by its walls, as the mesh-point condition prescribedBodyVelocity
    (tools/solver/openfoam/prescribedBodyMotion) and tools/solver/remesh.py take it. ph: along the model's axes
    (motion_in_global). With angle(t) = omega t + amplitude sin(2 pi frequency t) and
    travel(t) = velocity t + travelAmplitude sin(2 pi travelFrequency t), a point x0 of the body at time 0 is at
    origin + travel(t) + R(angle(t)) (x0 - origin) at time t, R turning about the axis."""
    osc = ph.get('rotationMotion', 'steady') == 'oscillating'
    return {'origin': [float(x) for x in ph['rotationOrigin']], 'axis': [float(x) for x in unit(ph['rotationAxis'])],
            'omega': 0.0 if osc else float(ph['rotationRpm']) * math.pi / 30.0,
            'amplitude': math.radians(float(ph.get('rotationAmplitude', 0.0))) if osc else 0.0,
            'frequency': float(ph.get('rotationFrequency', 0.0)) if osc else 0.0,
            'velocity': [float(x) for x in ph.get('rotationTravel', [0, 0, 0])],
            'travelAmplitude': [float(x) for x in ph.get('rotationTravelAmplitude', [0, 0, 0])] if osc else [0.0, 0.0, 0.0],
            'travelFrequency': float(ph.get('rotationTravelFrequency', 0.0)) if osc else 0.0}


def moved_body_place(motion, t):
    """Where the motion (moved_body_motion) has put the body at time t: (the angle it has turned by,
    the vector it has travelled by)."""
    angle = motion['omega'] * t + motion['amplitude'] * math.sin(2 * math.pi * motion['frequency'] * t)
    wave = math.sin(2 * math.pi * motion['travelFrequency'] * t)
    return angle, [v * t + a * wave for v, a in zip(motion['velocity'], motion['travelAmplitude'])]


def time_name(t):
    """A time as OpenFOAM names its directory (six significant digits)."""
    return '%.6g' % float(t)


def remesh_times(model):
    """The times at which the mesh is replaced by one made with the body where it then is: every remeshInterval,
    inside the run."""
    step = float(model['physics'].get('remeshInterval', 0) or 0)
    end = float(model['run'].get('endTime', 0) or 0)
    if step <= 0 or end <= 0:
        return []
    out, k = [], 1
    while k * step < end - 1e-9 * step and k < 100000:
        out.append(float(time_name(k * step)))
        k += 1
    return out


def moved_body_mesh_dict(ctx):
    """A body given by its walls, its motion prescribed: the mesh points on its walls move with it
    (0/pointMotionU), the points between it and the other boundaries follow a Laplace equation that is stiff near
    the body, and at the remesh times the mesh is replaced by one made beforehand with the body where it is then
    (constant/meshes/<time>, made by tools/solver/remesh.py), the fields mapped onto it."""
    ph = ctx.ph
    walls = [n for n in ph.get('rotationPatches', []) if n in [q['name'] for q in ctx.patches]]
    if int(openfoam_version()) >= 14:
        mover = {'type': 'velocityLaplacian', 'libs': Raw('libs            ("libfvMotionSolvers.so");')}
    else:
        mover = {'type': 'motionSolver', 'libs': Raw('libs            ("libfvMotionSolvers.so");'), 'motionSolver': 'velocityLaplacian'}
    mover['diffusivity'] = Raw('diffusivity     quadratic inverseDistance (%s);' % ' '.join(walls))
    body = {'mover': mover}
    times = remesh_times(ctx.m)
    if times:
        small = min(float(ctx.m['run'].get('deltaT', 1e-3) or 1e-3), float(ph['remeshInterval']))
        body['topoChanger'] = {'type': 'meshToMesh', 'libs': Raw('libs            ("libmeshToMeshTopoChanger.so");'),
                               'times': Raw('times           (%s);' % ' '.join(time_name(t) for t in times)),
                               'timeDelta': num(10.0 ** (math.floor(math.log10(small)) - 3))}
    return case_file(ctx, 'constant', 'dynamicMeshDict', body)


def point_motion_u(ctx):
    """The velocity of the mesh points for a body moved as prescribed: on its walls the rigid motion, elsewhere none."""
    mo = moved_body_motion(ctx.ph)
    moving = set(ctx.ph.get('rotationPatches', []))
    bnd = {}
    for q in ctx.patches:
        if q['type'] in CONSTRAINT_TYPES:
            bnd[q['name']] = {'type': q['type']}
        elif q['name'] in moving:
            bnd[q['name']] = {'type': 'prescribedBodyVelocity', 'origin': vec(mo['origin']), 'axis': vec(mo['axis']),
                              'omega': num(mo['omega']), 'amplitude': num(mo['amplitude']), 'frequency': num(mo['frequency']),
                              'velocity': vec(mo['velocity']), 'travelAmplitude': vec(mo['travelAmplitude']),
                              'travelFrequency': num(mo['travelFrequency']), 'value': uniform([0, 0, 0])}
        else:
            bnd[q['name']] = {'type': 'fixedValue', 'value': uniform([0, 0, 0])}
    return foam_file('pointVectorField', '0', 'pointMotionU', {
        'dimensions': '[0 1 -1 0 0 0 0]', 'internalField': uniform([0, 0, 0]), 'boundaryField': bnd})


def dynamic_mesh_dict(ctx):
    """The cells of the rotating zone turn as a solid body (OpenFOAM 13 and 14 name the mover differently)."""
    ph = ctx.ph
    if ctx.body:
        return body_mesh_dict(ctx)
    if ctx.moved_body:
        return moved_body_mesh_dict(ctx)
    if ctx.free_rotation:
        # A rigid body held to turning about the axis through the axis point; the fluid's force on its
        # walls drives it. The turning region is joined to the rest of the mesh through the sliding
        # interface only, so the mover's distance from the body never reaches the standing region: with
        # an inner distance larger than the region all of it moves with the body and nothing else does.
        a = unit(ph['rotationAxis'])
        inertia = float(ph.get('rotationInertia', 0.01))
        w0 = float(ph['rotationRpm']) * math.pi / 30.0
        walls = [q['name'] for q in ctx.patches if ctx.role(q) == 'wall' and bvalues(ctx, q).get('motion') == 'frame']
        big = 1e3 * max(1.0, max(abs(x) for b in ctx.quality.get('bounds', [[1, 1, 1]]) for x in b))
        mover = {'patches': walls, 'innerDistance': big, 'outerDistance': 1.01 * big, 'mass': 1,
                 'centreOfMass': vec(ph['rotationOrigin']), 'momentOfInertia': vec([inertia] * 3),
                 'angularMomentum': vec([inertia * w0 * x for x in a]),
                 'rho': 'rhoInf', 'rhoInf': ctx.rho, 'report': True, 'accelerationRelaxation': automatic.body_relaxation(ctx)['value'],
                 'solver': {'type': 'Newmark'},
                 'constraints': {
                     'fixedPoint': {'sixDoFRigidBodyMotionConstraint': 'point', 'centreOfRotation': vec(ph['rotationOrigin'])},
                     'fixedAxis': {'sixDoFRigidBodyMotionConstraint': 'axis', 'axis': vec(a)}}}
        damping = float(ph.get('rotationDamping', 0.0))
        if damping > 0:
            mover['restraints'] = {'load': {'sixDoFRigidBodyMotionRestraint': 'sphericalAngularDamper', 'coeff': damping}}
        if int(openfoam_version()) >= 14:
            head = {'type': 'sixDoFRigidBodyMotion', 'libs': Raw('libs            ("libsixDoFRigidBodyMotion_pointMeshMovers.so");')}
        else:
            head = {'type': 'motionSolver', 'libs': Raw('libs            ("libsixDoFRigidBodyMotion.so");'),
                    'motionSolver': 'sixDoFRigidBodyMotion'}
        head.update(mover)
        return case_file(ctx, 'constant', 'dynamicMeshDict', {'mover': head})
    if ctx.oscillating:
        # OpenFOAM takes the amplitude as angles about x, y and z in degrees: the angle about the
        # axis, for an axis along one of them (checked in problems())
        a = unit(ph['rotationAxis'])
        kind = 'oscillatingRotatingMotion'
        motion = {'origin': vec(ph['rotationOrigin']), 'amplitude': vec([float(ph['rotationAmplitude']) * x for x in a]),
                  'omega': num(2.0 * math.pi * float(ph['rotationFrequency']))}
    else:
        kind = 'rotatingMotion'
        motion = {'origin': vec(ph['rotationOrigin']), 'axis': vec(unit(ph['rotationAxis'])),
                  'omega': num(float(ph['rotationRpm']) * math.pi / 30.0)}
    if int(openfoam_version()) >= 14:
        mover = {'type': 'solidBody', 'libs': Raw('libs            ("libpointMeshMovers.so");'),
                 'cellZone': ph['rotationZone'], 'solidBodyMotionFunction': dict(type=kind, **motion)}
    else:
        mover = {'type': 'motionSolver', 'libs': Raw('libs            ("libfvMotionSolvers.so");'),
                 'motionSolver': 'solidBody', 'cellZone': ph['rotationZone'], 'solidBodyMotionFunction': kind}
        mover.update(motion)
    return case_file(ctx, 'constant', 'dynamicMeshDict', {'mover': mover})


def solid_values(ctx, region):
    """A solid region's values with the defaults filled in."""
    v = dict(SOLIDS['steel'], T=300.0, material='steel', boundaries={})
    v.update(ctx.m.get('solids', {}).get(region, {}))
    return v


def solid_files(ctx, region):
    """The files of one solid region: temperature, material, schemes and solver settings."""
    v = solid_values(ctx, region)
    T0 = float(v['T'])
    bnd = {}
    for q in read_patches(ctx.case, region):
        b = dict({'thermal': 'adiabatic', 'T': 300.0, 'h': 10.0, 'Ta': 300.0, 'q': 0.0}, **v['boundaries'].get(q['name'], {}))
        if is_coupled(q):
            bnd[q['name']] = {'type': 'coupledTemperature', 'value': uniform(T0)}
        elif q['type'] in CONSTRAINT_TYPES:
            bnd[q['name']] = {'type': q['type']}
        elif b['thermal'] == 'temperature':
            bnd[q['name']] = {'type': 'fixedValue', 'value': uniform(float(b['T']))}
        elif b['thermal'] == 'convection':
            bnd[q['name']] = {'type': 'externalTemperature', 'h': Raw('h               uniform %s;' % num(float(b['h']))),
                              'Ta': Raw('Ta              constant %s;' % num(float(b['Ta']))), 'value': uniform(T0)}
        elif b['thermal'] == 'flux':
            bnd[q['name']] = {'type': 'externalTemperature', 'q': Raw('q               uniform %s;' % num(float(b['q']))), 'value': uniform(T0)}
        else:
            bnd[q['name']] = {'type': 'zeroGradient'}
    steady = ctx.steady
    scheme = ctx.m['numerics'].get('timeScheme', 'Euler')
    files = {
        '0/%s/T' % region: case_file(ctx, '0/' + region, 'T', {
            'dimensions': '[0 0 0 1 0 0 0]', 'internalField': uniform(T0), 'boundaryField': bnd}, 'volScalarField'),
        'constant/%s/physicalProperties' % region: case_file(ctx, 'constant/' + region, 'physicalProperties', {
            'thermoType': 'constSolidThermo',
            'rho': {'type': 'uniform', 'value': float(v['rho'])}, 'Cv': {'type': 'uniform', 'value': float(v['Cp'])},
            'kappa': {'type': 'uniform', 'value': float(v['kappa'])}}),
        'system/%s/fvSchemes' % region: case_file(ctx, 'system/' + region, 'fvSchemes', {
            'ddtSchemes': {'default': 'steadyState' if steady else scheme}, 'gradSchemes': {'default': 'Gauss linear'},
            'divSchemes': {'default': 'none'}, 'laplacianSchemes': {'default': 'Gauss linear corrected'},
            'interpolationSchemes': {'default': 'linear'}, 'snGradSchemes': {'default': 'corrected'}}),
        'system/%s/fvSolution' % region: case_file(ctx, 'system/' + region, 'fvSolution', {
            'solvers': {'"e.*"': {'solver': 'PCG', 'preconditioner': 'DIC', 'tolerance': 1e-10, 'relTol': 0 if not steady else 0.01}},
            'PIMPLE': {'nNonOrthogonalCorrectors': 1},
            'relaxationFactors': {'equations': {'".*"': 1}}}),
    }
    return files


def point_displacement(ctx):
    """OpenFOAM 13's rigid-body mover works on a displacement of the points and wants the field."""
    bnd = {}
    moving = set(ctx.ph.get('bodyPatches', [])) if ctx.body else None
    for q in ctx.patches:
        if q['type'] in CONSTRAINT_TYPES:
            bnd[q['name']] = {'type': q['type']}
        elif moving is not None and q['name'] not in moving:
            bnd[q['name']] = {'type': 'fixedValue', 'value': uniform([0, 0, 0])}
        else:
            bnd[q['name']] = {'type': 'calculated', 'value': uniform([0, 0, 0])}
    return foam_file('pointVectorField', '0', 'pointDisplacement', {
        'dimensions': '[0 1 0 0 0 0 0]', 'internalField': uniform([0, 0, 0]), 'boundaryField': bnd})


def mrf_properties(ctx):
    ph = ctx.ph
    zone = ph['rotationZone'] if ph['rotationZone'] in ctx.zones else 'all'
    omega = float(ph['rotationRpm']) * math.pi / 30.0
    ramp = rotation_ramp(ctx.m)
    # the gentle start: the speed as a table of the iteration (the time of a steady run), from a tenth of it at 0 to
    # the full speed at the end of the ramp, held after it (OpenFOAM 13 and 14 read omega as a Function1 of time)
    speed = 'table ((0 %s) (%d %s))' % (num(float('%.6g' % (0.1 * omega))), ramp, num(omega)) if ramp else num(omega)
    body = {'rotatingFrame': {'cellZone': zone, 'origin': vec(ph['rotationOrigin']), 'axis': vec(unit(ph['rotationAxis'])),
                              'omega': speed}}
    return case_file(ctx, 'constant', 'MRFProperties', body)


# ----------------------------------------------------------------- system --
def shock_schemes(ctx):
    q, tail, _ = ctx.non_orth()
    acc = ctx.m['numerics']['accuracy']
    first = acc == 'robust'
    # Minmod (balanced) is the more dissipative second-order limiter: it survives strong
    # shocks on polyhedral cells where vanLeer (accurate) can fail
    lim = 'upwind' if first else ('vanLeer' if acc == 'accurate' else 'Minmod')
    body = {
        'fluxScheme': DENSITY_FLUX_SCHEMES.get(ctx.density_flux, 'Kurganov'),
        'ddtSchemes': {'default': 'localEuler' if ctx.pseudo else 'Euler'},
        # limited gradients: the second-order limiters take their slope from the cell gradient,
        # and on polyhedral cells behind a strong bow shock an unlimited one overshoots until
        # a temperature goes negative (Mach 3 sphere: failed after 22 steps, runs with this)
        'gradSchemes': {'default': 'Gauss linear' if first else 'cellLimited Gauss linear 1'},
        'divSchemes': {'default': 'none'},
        'laplacianSchemes': {'default': 'Gauss linear ' + tail},
        'interpolationSchemes': {'default': 'linear', 'reconstruct(rho)': lim, 'reconstruct(U)': lim + ('' if first else 'V'),
                                 'reconstruct(T)': lim},
        'snGradSchemes': {'default': tail},
    }
    if ctx.density_flux == 'ausm':
        # AUSM+-up scales its dissipation at low Mach with the reference Mach number (Liou 2006)
        body['AUSMPlusUpCoeffs'] = {'MachInf': float('%.4g' % density_mach_ref(ctx))}
    if ctx.density_implicit and not first:
        # the implicit step with second-order states: densityFluid's smooth cell-based reconstruction. With the face
        # limiters the residual of a steady run with shocks stops falling at a few per cent of its start (they keep
        # switching at the shock); with this one it falls to rounding (Mach 2 ramp: 1e-6 within 250 steps).
        # Robust (first order) keeps the first-order states.
        body['reconstruction'] = 'Venkatakrishnan'
        body['VenkatakrishnanCoeffs'] = {'rangeFraction': VENKATAKRISHNAN_RANGE}
        body['gradSchemes']['grad(reconstruction)'] = 'leastSquares'
    if ctx.turbulent:
        conv = 'Gauss upwind' if (first or acc == 'balanced') else 'Gauss limitedLinear 1'
        body['divSchemes'] = dict({'default': 'none'}, **{'div(phi,%s)' % f: conv for f in ctx.tfields})
        body['wallDist'] = {'method': 'meshWave'}
    return case_file(ctx, 'system', 'fvSchemes', body)


def emptied(ctx):
    """Can the pseudo time step take all the gas out of a cell? In a closed box what the masses of all cells lack or have too
    much is put into the cell that holds the pressure level: it then only loses (or gains). The local step is 2 Co times its
    content over the flow through its faces, so its density becomes 1 - 2 Co of what it was: 0 at Co 0.5, and p/rho stops the
    run (annulus, Rayleigh number 1e4, step 2; at 0.3 it runs)."""
    n = ctx.m['numerics']
    return ctx.pseudo and ctx.compressible and not ctx.density_based and not ctx.fixes_pressure() \
        and max(float(n.get('pseudoCo', 0.5)), float(n.get('pseudoCoMax', 0.0))) >= 0.45


def pseudo_ramp(model):
    """(iterations before the rise, Courant number at the start, Courant number after it) for a run that marches
    in pseudo time with the pressure-based solver, or None where the Courant number stays as it is."""
    ph, n = model['physics'], model['numerics']
    if ph.get('time') != 'pseudo' or ph.get('flow') == 'supersonic':
        return None
    co, top = float(n.get('pseudoCo', 0.5)), float(n.get('pseudoCoMax', 0.0))
    return (max(1, int(n.get('pseudoRampAfter', 200))), co, top) if top > co else None


def gentle_start(model):
    """Is the gentle start on (numerics.gentleStart): a steady run with the pressure-based solver (SIMPLE-type, the
    only one with relaxation factors) that holds the gentle relaxation factors for the whole run?"""
    ph = model['physics']
    return ph.get('time') == 'steady' and ph.get('flow') not in ('supersonic', 'vof') and \
        str(model['numerics'].get('gentleStart', 'off')) == 'on'


def simplec(model):
    """Does the steady run use SIMPLEC (numerics.steadyCoupling)? Incompressible flow only, and not together with the
    gentle start, whose low factors want plain SIMPLE."""
    ph = model['physics']
    return ph.get('time') == 'steady' and ph.get('flow') == 'incompressible' and not gentle_start(model) and \
        str(model['numerics'].get('steadyCoupling', 'SIMPLE')) == 'SIMPLEC'


def rotation_ramp(model):
    """Iterations over which the rotating frame comes up to its speed under the gentle start (0: none). Only for a
    rotating frame (MRF) of incompressible flow: with a gas the add-on rotatingFrameWork (the frame's work on the
    energy) reads a fixed speed, and would add the work of the full speed while the frame is still slower."""
    ph = model['physics']
    if not gentle_start(model) or ph.get('flow') != 'incompressible' or not ph.get('rotation') \
            or ph.get('rotationMethod', 'frame') in ('slidingMesh', 'walls') or not float(ph.get('rotationRpm') or 0):
        return 0
    return max(0, int(model['numerics'].get('rotationRamp', 200) or 0))


def shock_passes(ctx):
    """How often the density-based solver goes through a time step: the number of the form in real time, but two where the single
    forward step is not stable (see shock_solution)."""
    least = 2 if ctx.rotating or ctx.upwind_flux else 1
    return least if ctx.pseudo else max(least, int(ctx.m['numerics']['outerCorrectors']))


def shock_solution(ctx):
    body = {'solvers': {
        '"(rho|rhoU|rhoE).*"': {'solver': 'diagonal'},
        '"U.*"': {'solver': 'smoothSolver', 'smoother': 'GaussSeidel', 'nSweeps': 2, 'tolerance': 1e-9, 'relTol': 0.01},
        '"e.*"': {'solver': 'smoothSolver', 'smoother': 'GaussSeidel', 'nSweeps': 2, 'tolerance': 1e-10, 'relTol': 0.01},
    }}
    if ctx.tfields:                                 # (none with the LES models that only give an eddy viscosity)
        body['solvers']['"(%s).*"' % '|'.join(ctx.tfields)] = {'solver': 'PBiCGStab', 'preconditioner': 'DILU', 'tolerance': 1e-10, 'relTol': 0.01}
    body['PIMPLE'] = {'maxCo': float(ctx.m['numerics']['pseudoCo']), 'maxDeltaT': 1} if ctx.pseudo else {}
    if ctx.density_implicit:
        # densityFluid's implicit step: one backward-Euler step per iteration, its Courant number set by the solver
        # from cflStart on, between cflMin and cflMax (docs/design/density_based_solver.md). maxCo = cflMin for a
        # solver that does not know the three. No two stages: the implicit step does not use them.
        n = ctx.m['numerics']
        cst, cmin, cmax = (float(n.get(k, d)) for k, d in (('cflStart', 5.0), ('cflMin', 1.0), ('cflMax', 100.0)))
        body['PIMPLE'].update({'maxCo': cmin, 'implicit': 'yes', 'cflStart': cst, 'cflMin': cmin, 'cflMax': cmax,
                               'maxUpdate': float(n.get('cflMaxUpdate', 0.2)),
                               'rDeltaTSmoothingCoeff': 0.5})
    elif shock_passes(ctx) > 1:
        # Two stages per step: in a frame that moves faster than sound the single forward step lets waves
        # that travel round the annulus grow (ring test: 7 % of the pressure in 8000 steps, none with two).
        # The upwind fluxes get them in any frame: with second-order reconstruction the single forward step
        # lets the long waves of a smooth subsonic field grow (Mach 0.1 bump, HLLC: |U| up to 4 times the
        # inflow within 2400 steps; tests/solver/density_based).
        # The local time step may grow by half from cell to cell (the default, 2 %, holds a mesh with a
        # 100-fold range of cell sizes to a few times its smallest cell's step everywhere).
        body['PIMPLE'].update({'nOuterCorrectors': shock_passes(ctx)})
        if ctx.pseudo:
            body['PIMPLE'].update({'rDeltaTSmoothingCoeff': 0.5})
    return case_file(ctx, 'system', 'fvSolution', body)


def joined_rotor_stator(case):
    """Whether the case is a rotor and a stator joined from two meshed cases by tools/solver/sliding.py (a sliding mesh
    or a rotating frame on the two meshes): its system/meshDict says so (assembledFrom ... sliding.py)."""
    try:
        return 'tools/solver/sliding.py' in (Path(case) / 'system' / 'meshDict').read_text()
    except OSError:
        return False


def limited_gradient(n, gscheme, glim):
    """The limited gradient of U and the turbulence fields: cellLimited (OpenFOAM's minmod-type cell limiter, the
    default) or cellLimited<Venkatakrishnan> (smooth: it limits less where the solution is smooth, as STAR-CCM+'s
    default limiter does; registered for scalars and vectors in OpenFOAM 13 and 14). No limiter at coefficient 0."""
    if not glim > 0:
        return gscheme
    kind = 'cellLimited<Venkatakrishnan>' if n.get('limiterType') == 'venkatakrishnan' else 'cellLimited'
    return '%s %s %g' % (kind, gscheme, glim)


def gradient_choice(ctx):
    """The gradient scheme of the form with 'auto' resolved: least squares for incompressible flow, Gauss linear for
    compressible flow and for a joined rotor and stator. On the cut-cell propeller rotor joined to its stator (2.5
    million cells, 2026-12-10) least squares stopped before the first iteration with a floating-point exception in
    leastSquaresVectors::calcLeastSquaresVectors (a singular matrix where a cell's neighbours across the
    non-conformal interface or a cut face lie nearly in one plane); Gauss linear ran on both meshes."""
    g = ctx.m['numerics'].get('gradient', 'auto')
    if g != 'auto':
        return g
    return 'gaussLinear' if ctx.compressible or joined_rotor_stator(ctx.case) else 'leastSquares'


def fv_schemes(ctx):
    if ctx.density_based:
        return shock_schemes(ctx)
    if ctx.vof:
        return vof_schemes(ctx)
    n = ctx.m['numerics']
    acc = n['accuracy']
    les = ctx.turb['kind'] == 'LES'
    b = 'bounded ' if ctx.steady else ''
    q, tail, _ = ctx.non_orth()
    if ctx.steady:
        ddt = 'steadyState'
    elif ctx.pseudo:
        ddt = 'localEuler'
    else:
        ddt = 'backward' if n['timeScheme'] == 'backward' or les else 'Euler'
    if acc == 'robust':
        mom = b + 'Gauss upwind'
        scalar = b + 'Gauss upwind'
        energy = b + 'Gauss upwind'
    elif acc == 'accurate':
        # LUST (three quarters central, one quarter linearUpwind) for the velocity: on a cut-cell mesh linearUpwind
        # with the cell-limited gradient makes total-pressure loss outside the boundary layer where the cell size
        # steps (NACA 0012 at 10 degrees: drag 0.0183 with linearUpwind, 0.0140 with LUST, measured 0.0117); on a
        # body-fitted grid the two give the same drag. It takes 1.3 to 2 times the iterations.
        mom = (b + 'Gauss LUST grad(U)') if les else (b + 'Gauss LUST limited')
        scalar = b + 'Gauss limitedLinear 1'
        energy = b + 'Gauss linearUpwind limited'
    else:
        mom = (b + 'Gauss LUST grad(U)') if les else (b + 'Gauss linearUpwind limited')
        scalar = b + 'Gauss upwind'
        energy = b + 'Gauss linearUpwind limited'
    div = {'default': 'Gauss linear', 'div(phi,U)': mom}
    for f in ctx.tfields:
        div['div(phi,%s)' % f] = scalar
    if ctx.compressible:
        for term in ('div(phi,h)', 'div(phi,e)', 'div(phi,K)', 'div(phi,Ekp)'):
            div[term] = energy
        div['div(phiv,p)'] = b + 'Gauss upwind' if acc == 'robust' else b + 'Gauss linearUpwind limited'
        div['div(((rho*nuEff)*dev2(T(grad(U)))))'] = 'Gauss linear'
    else:
        div['div((nuEff*dev2(T(grad(U)))))'] = 'Gauss linear'
    # Gauss linear gradients are first order where cells change size or shape (cut cells, refinement
    # steps), least squares stay second order there. Measured on the wall-resolved NACA 0012 at 8
    # degrees, same mesh: drag +13.6 % -> +7.1 %, lift -1.6 % -> -0.6 %; flat plate and laminar pipe
    # unchanged or a little better. 'auto' takes least squares for incompressible flow and leaves
    # compressible and supersonic flow on Gauss linear, where it has not been compared; a joined rotor and stator
    # too (gradient_choice).
    gchoice = gradient_choice(ctx)
    gscheme = 'leastSquares' if gchoice == 'leastSquares' else 'Gauss linear'
    glim = float(n.get('gradientLimiter', 1.0))
    grad = {'default': gscheme, 'limited': limited_gradient(n, gscheme, glim), 'grad(U)': '$limited'}
    for f in ctx.tfields:
        grad['grad(%s)' % f] = '$limited'
    if gscheme == 'leastSquares':
        # The pressure's gradient stays Gauss linear. The explicit non-orthogonal part of the pressure equation
        # (snGrad "corrected") takes the cell gradient of p, and least squares there is unstable where thin wall
        # cells wrap round a convex corner (the blunt base of a NACA 0012 from the 2D mesher, layers on the base
        # and the sides): a cell 7 um by 5 mm gets its along-wall gradient from two neighbours 3 to 5 mm away, one of
        # them round the corner in the other stack, and there it differs from the Gauss gradient by its own size.
        # Measured 2026-11-26 on that mesh (48 245 cells, first cell 7e-6, 8 degrees): with least squares for p
        # and the full correction every run diverged within 45 to 170 iterations (continuity error over 1, then a
        # floating-point exception in the pressure solve), laminar and first-order convection too; with Gauss
        # linear for p (least squares for U and the turbulence kept) it converges, as it does with the
        # correction limited or left out. With wall-function layers (first cell 2.6e-4) on the same section least
        # squares for p did not diverge but settled on a wrong state: a jet of 370 m/s through the base cells, lift
        # 1.158 instead of 0.905. OpenFOAM's own tutorials keep p on Gauss linear. The drag gain of least squares
        # comes from grad(U): wall-resolved, Cd 0.01441 all Gauss, 0.01275 with least squares for U and turbulence.
        # 2026-11-27: limited instead (cellLimited leastSquares 1, as U and the turbulence fields: the usual OpenFOAM
        # choice on meshes with irregular cells). Gauss linear for p doubled the pressure drag of the 3D airfoil with
        # wall-function offset layers (8 degrees, against Ladson's tripped data: lift -0.5 %, drag +35 %; least
        # squares unlimited +5.1 % / +15.6 %; cell-limited +6.0 % / +10.6 %, the same mesh). The limiter removes the
        # overshoot in the thin corner cells that made least squares diverge: the small blunt-base case of
        # tests/solver/wall_layers_corner runs (unlimited: floating-point exception at iteration 120), and the 2D
        # wall-resolved airfoil at 10 degrees converges (lift +4.3 %, drag +0.9 % against the test data; with Gauss
        # linear +7.2 % / +18 %). The limiter is applied even where none is asked for (gradientLimiter 0): without
        # it least squares for p is the setting that diverged.
        # 2026-11-29: Gauss linear again unless asked for (numerics.pressureGradient leastSquaresLimited). The
        # cell-limited least-squares gradient of p, the default for two days, was run on the other validation
        # cases, same meshes, against their runs with Gauss linear:
        #   cylinder Re 40, 2D            drag  +1.0 % -> -50.8 %  (never settles: 122 000 iterations against 29 000;
        #                                                            the viscous force along the flow comes out negative)
        #   the same, larger domain       drag  -0.5 % -> -762 %
        #   propeller, coarse, MRF        thrust -17.7 % -> -65.6 %; with offset layers +5.6 % -> -86.1 %
        #                                 (no steady state in 4000 iterations; before: at iteration 770 and 822)
        #   NACA 0012 at Re 1000, snapped drag  -0.2 % -> -8.1 %;  cut cells -0.3 % -> -0.9 %
        #   turbulent pipe, three meshes  unchanged
        # A limiter on the pressure gradient takes the pressure force out of the momentum balance wherever it acts.
        # The user's decision the same day: a setting that makes one airfoil case right and four other cases wrong
        # is not offered. It is no field of the form; the airfoil cases at Re 6 million run with Gauss linear like
        # everything else and report the drag they get.
        grad['grad(p)'] = 'cellLimited leastSquares 1' if n.get('pressureGradient') == 'leastSquaresLimited' else 'Gauss linear'
    body = {
        'ddtSchemes': {'default': ddt},
        'gradSchemes': grad,
        'divSchemes': div,
        'laplacianSchemes': {'default': 'Gauss linear ' + tail},
        'interpolationSchemes': {'default': 'linear'},
        'snGradSchemes': {'default': tail},
        'wallDist': {'method': 'meshWave'},
    }
    return case_file(ctx, 'system', 'fvSchemes', body)


def residuals_yield_to_forces(model):
    """Does a steady run end on its monitored forces instead of its residuals? With the steady stop on and walls
    whose force is monitored: the solver's own residual stop (residualControl) is then left out."""
    run, mon = model.get('run') or {}, model.get('monitors') or {}
    return bool(run.get('steadyStop', True)) and bool(mon.get('forcePatches'))


def step_relaxation(ctx, pressure):
    """The relaxation factors of a time-dependent run (numerics.stepRelax*). Only with more than one outer corrector:
    with one there is nothing to iterate, and a factor below 1 would falsify the step.

    The factors hold in the last corrector too. On a flat cut mesh whose cells meet in one point at the wall (ring
    0.05 to 0.1 m, non-orthogonality 78 degrees; 2026-12-29) the run blew up without them; with 0.7 for the velocity and
    5 correctors it stands, and with the last corrector left whole the velocity still ran away (Courant number 26)."""
    n = ctx.m['numerics']
    out = {'equations': {'".*"': 1}}
    if max(1, int(n['outerCorrectors'])) < 2:
        return out
    u, p, other = (float(n.get(k, 1.0)) for k in ('stepRelaxU', 'stepRelaxP', 'stepRelaxTurbulence'))
    rest = list(ctx.tfields) + ([ctx.energy] if ctx.compressible else [])
    # (of several patterns that fit, OpenFOAM takes the last)
    if other != 1 and rest:
        out['equations']['"(%s)(Final)?"' % '|'.join(rest)] = other
    if u != 1:
        out['equations']['"U(Final)?"'] = u
    if p != 1:
        out = dict({'fields': {'"%s(Final)?"' % pressure: p}}, **out)
    return out


def passes_stop(ctx, control):
    """Adds OpenFOAM's test that ends the outer correctors of a time step early. Pressure, velocity and energy are asked, not
    every field: the flux correction after a change of the mesh always starts at a residual of 1."""
    n = ctx.m['numerics']
    if n.get('outerStop') and control.get('nOuterCorrectors', 1) > 1 and not ctx.regions:
        control['outerCorrectorResidualControl'] = {'"(p|p_rgh|U|h|e)"': {
            'tolerance': float(n.get('outerStopResidual', 1e-4)), 'relTol': float(n.get('outerStopDrop', 0.1))}}
    return control


def passes_fields(ctx, help):
    """How often the equations of a time step are solved, and when to stop before that."""
    n = ctx.m['numerics']
    many = int(n['outerCorrectors']) > 1 and not ctx.regions and not ctx.density_based
    stop = many and bool(n.get('outerStop'))
    return [
        _field('numerics.outerCorrectors', 'Passes per time step (outer correctors)', 'number', n['outerCorrectors'], min=1, integer=True,
               help=help + ' Any whole number from 1 up; every pass costs about as much as a time step with one. Gains usually end after 3 to 5: '
                    'more only help while the residuals still fall from pass to pass.'),
    ] + ([_field('numerics.outerStop', 'End the passes early when converged', 'bool', bool(n.get('outerStop')),
                 help='The number above is then the maximum. If the residuals level off before they reach the limits below, all passes are run.')] if many else []) + ([
        _field('numerics.outerStopResidual', 'Converged below residual', 'number', n.get('outerStopResidual', 1e-4), min=0,
               help='Initial residual of pressure, velocity and energy at the start of a pass. Each of them must be below this value or below the share in the next field.'),
        _field('numerics.outerStopDrop', 'or below this share of the first pass', 'number', n.get('outerStopDrop', 0.1), min=0, max=1,
               help='0.1: the residual has fallen to a tenth of its value in the first pass of the time step. 0: not used.'),
    ] if stop else [])


def step_relaxation_fields(ctx):
    """Their fields in the form."""
    n = ctx.m['numerics']
    if int(n['outerCorrectors']) < 2 or ctx.density_based:
        return []
    rest = bool(ctx.tfields) or ctx.compressible
    return [
        _field('numerics.stepRelaxU', 'Outer-corrector relaxation, velocity', 'number', n.get('stepRelaxU', 1.0), min=0.01, max=1,
               help='Under-relaxation factor for velocity in each outer corrector. 1: no under-relaxation (standard). Where a run diverges in a few highly '
                    'non-orthogonal cells (above 75 degrees), 0.7 with 5 or more outer correctors stabilises it. With too few correctors the time step is not '
                    'converged and the flow lags behind: check that the residuals fall by a factor of ten or more inside a step.'),
        _field('numerics.stepRelaxP', 'Outer-corrector relaxation, pressure', 'number', n.get('stepRelaxP', 1.0), min=0.01, max=1,
               help='The same for pressure. 1 is the standard value; 0.5 with 0.8 for velocity and 6 or more outer correctors is the robust setting.'),
    ] + ([_field('numerics.stepRelaxTurbulence', 'Outer-corrector relaxation, turbulence' + (' and energy' if ctx.compressible else ''), 'number',
                 n.get('stepRelaxTurbulence', 1.0), min=0.01, max=1, help='The same for the other equations. 1 is the standard value.')] if rest else [])


def free_stream_start(ctx):
    """Is the start a potential flow round a body in a free stream (far field), of a fluid of one density?"""
    return bool(ctx.m['initial'].get('potentialFlow')) and not ctx.compressible and not ctx.vof \
        and any(ctx.role(p) == 'farField' for p in ctx.patches)


def fv_solution(ctx):
    if ctx.density_based:
        return shock_solution(ctx)
    if ctx.vof:
        return vof_solution(ctx)
    n = ctx.m['numerics']
    _, _, ncorr = ctx.non_orth()
    target = float(n['residualTarget'])
    others = ['U'] + ([ctx.energy] if ctx.compressible else []) + list(ctx.tfields)
    group = '"(%s)"' % '|'.join(others)
    group_final = '"(%s)Final"' % '|'.join(others)
    solvers = {}
    if ctx.compressible:
        # At most 50 cycles per solve. A slow gas flow at 1e5 Pa has pressure differences near the rounding
        # of the level; the solver then cannot reduce the residual by the factor asked and, without a limit,
        # runs its 1000 cycles in every solve (a heated pipe at 7 cm/s: 470 of 630 solves, 1.6 s per iteration).
        solvers['p'] = {'solver': 'GAMG', 'smoother': 'GaussSeidel', 'tolerance': 1e-9, 'relTol': 0.01, 'maxIter': 50}
        final = 0
        if ctx.iterating and not ctx.liquid:
            # A run that iterates to a steady state (steady, or marching in pseudo time): stabilised
            # conjugate gradients with multigrid as the preconditioner, each solve down by a factor 10, the
            # last solve of an iteration by 100. Measured on a venturi with wall layers (173 000 cells, pseudo
            # time, 300 iterations, the same mass flow to six digits each time): multigrid alone at 0.01:
            # 29 cycles per solve, 0.338 s per iteration; at 0.1: 0.225 s; preconditioned at 0.1: 0.198 s;
            # with the last solve at 0.01 instead of to the end: 0.160 s. A time-accurate run keeps the
            # settings above and solves its last corrector to the end.
            solvers['p'] = {'solver': 'PBiCGStab',
                            'preconditioner': {'preconditioner': 'GAMG', 'smoother': 'GaussSeidel', 'tolerance': 1e-5, 'relTol': 0},
                            'tolerance': 1e-9, 'relTol': 0.1, 'maxIter': 50}
            final = 0.01
        if ctx.liquid:
            # constant density: the pressure equation is the incompressible one (symmetric)
            solvers['p'] = {'solver': 'PCG',
                            'preconditioner': {'preconditioner': 'GAMG', 'smoother': 'DICGaussSeidel',
                                               'tolerance': 1e-5, 'relTol': 0},
                            'tolerance': 1e-8, 'relTol': 0.01}
        solvers['pFinal'] = {'$p': Raw('$p;'), 'relTol': final}
        solvers['"rho.*"'] = {'solver': 'diagonal'}
        solvers[group] = {'solver': 'PBiCGStab', 'preconditioner': 'DILU', 'tolerance': 1e-10, 'relTol': 0.1, 'minIter': 1}
        solvers[group_final] = {'solver': 'PBiCGStab', 'preconditioner': 'DILU', 'tolerance': 1e-10, 'relTol': 0,
                                'minIter': 1}
    else:
        # Conjugate gradients with multigrid as the preconditioner. Plain GAMG with a Gauss-Seidel smoother
        # needed 74 cycles per solve on a pipe with wall-resolved layers (cells several hundred times longer
        # than thick, which multigrid smooths badly): 3.2 s per iteration on 16 processes. With multigrid
        # inside conjugate gradients 6 cycles and 1.4 s, the same residual history (2026-11-23).
        solvers['p'] = {'solver': 'PCG',
                        'preconditioner': {'preconditioner': 'GAMG', 'smoother': 'DICGaussSeidel',
                                           'tolerance': 1e-5, 'relTol': 0},
                        'tolerance': 1e-8, 'relTol': 0.01}
        if ctx.steady:
            solvers['p']['relTol'] = min(max(float(n.get('pressureRelTol', 0.01)), 0.0), 0.9)
        solvers['pFinal'] = {'$p': Raw('$p;'), 'relTol': 0}
        solvers['Phi'] = {'$p': Raw('$p;')}
        if solvers['p']['relTol'] != 0.01:
            solvers['Phi']['relTol'] = 0.01         # (the potential-flow start is solved once, not again and again)
        if ctx.ph['rotation'] and ctx.ph.get('rotationMethod', 'frame') == 'frame':
            # a rotor at full speed from the first iteration: from a flow solved to 0.01 a 14 million cell propeller
            # ran away within 6 iterations, from this one it ran (2026-12-26); 85 s on 32 processes
            solvers['Phi'].update({'tolerance': 1e-8, 'relTol': 0, 'maxIter': 25})
        elif free_stream_start(ctx):
            solvers['Phi'].update({'tolerance': 1e-12, 'relTol': 0.001})        # (79 s for 21 million cells on 32 processes)
        # minIter 1: with a wall-resolved first cell (1e-5 m) omega in the wall cells is 1e9 to 1e10 1/s, which
        # scales the residual of the whole field below the absolute tolerance, and omega was then never solved
        # again after iteration 10 (propeller, 14 layers, 2026-12-11). One sweep is always done.
        solvers[group] = {'solver': 'smoothSolver', 'smoother': 'symGaussSeidel', 'tolerance': 1e-9, 'relTol': 0.1,
                          'minIter': 1}
        solvers[group_final] = {'solver': 'smoothSolver', 'smoother': 'symGaussSeidel', 'tolerance': 1e-9, 'relTol': 0,
                                'minIter': 1}
    body = {'solvers': solvers}
    turb_group = '"(%s)"' % '|'.join(list(ctx.tfields) + ([ctx.energy] if ctx.compressible else [])) if (ctx.tfields or ctx.compressible) else None
    if ctx.steady:
        control = {'nNonOrthogonalCorrectors': ncorr, 'residualControl': {'p': target, 'U': target}}
        if turb_group:
            control['residualControl'][turb_group] = target
        if residuals_yield_to_forces(ctx.m):
            # the forces are watched (run.watch_steady): the run ends when they are steady, not on residuals,
            # which fell below 1e-5 while the lift still moved in its third digit (NACA 0012 at 4 degrees, G31)
            del control['residualControl']
        if ctx.compressible:
            control['transonic'] = bool(ctx.ph['transonic'])
            body['PIMPLE'] = control
        else:
            control['consistent'] = simplec(ctx.m)
            body['SIMPLE'] = control
        # the gentle start: its own (lower) factors for the whole run, with the same SIMPLE (consistent no) - low
        # explicit factors without SIMPLEC is the robust form; SIMPLEC wants factors near 1 to gain anything
        g = 'gentleRelax' if gentle_start(ctx.m) else 'relax'
        gd = {'U': 0.3, 'P': 0.1, 'Turbulence': 0.4} if g == 'gentleRelax' else {}
        relax = {'fields': {'p': float(n.get(g + 'P', gd.get('P')))}, 'equations': {'U': float(n.get(g + 'U', gd.get('U')))}}
        if simplec(ctx.m):
            del relax['fields']         # the pressure is taken whole
        if ctx.compressible:
            relax['fields']['rho'] = 0.05
        if turb_group:
            factor = float(n.get(g + 'Turbulence', gd.get('Turbulence')))
            energy = energy_relaxation(ctx, factor) if ctx.compressible else factor
            if energy == factor:
                relax['equations'][turb_group] = factor
            else:
                if ctx.tfields:
                    relax['equations']['"(%s)"' % '|'.join(ctx.tfields)] = factor
                relax['equations'][ctx.energy] = energy
        body['relaxationFactors'] = relax
    elif ctx.pseudo:
        # (the step may grow by 2 % per iteration when the Courant number is raised after the start)
        control = {'momentumPredictor': True, 'nOuterCorrectors': 1, 'nCorrectors': max(1, int(n['pressureCorrectors'])),
                   'nNonOrthogonalCorrectors': ncorr, 'maxCo': float(n['pseudoCo']), 'rDeltaTSmoothingCoeff': 0.1,
                   'rDeltaTDampingCoeff': 0.02 if pseudo_ramp(ctx.m) else 1, 'maxDeltaT': 1}
        if ctx.compressible:
            control['transonic'] = bool(ctx.ph['transonic'])
        body['PIMPLE'] = control
        body['relaxationFactors'] = {'equations': {'".*"': 1}}
    else:
        outer = max(1, int(n['outerCorrectors']))
        control = passes_stop(ctx, {'momentumPredictor': True, 'nOuterCorrectors': outer, 'nCorrectors': max(1, int(n['pressureCorrectors'])),
                                    'nNonOrthogonalCorrectors': ncorr})
        if ctx.compressible:
            control['transonic'] = bool(ctx.ph['transonic'])
        if ctx.sliding or ctx.body or ctx.moved_body:
            # the fluxes are made to fit the moved mesh before each step
            control.update({'correctPhi': True, 'correctMeshPhi': True})
            if ctx.moved_body:
                solvers['"cellMotionU.*"'] = {'solver': 'PCG', 'preconditioner': 'DIC', 'tolerance': 1e-8, 'relTol': 0}
            if ctx.body:
                control['moveMeshOuterCorrectors'] = True      # the body is moved in every outer corrector
            solvers['"pcorr.*"'] = {'$p': Raw('$p;'), 'tolerance': 1e-2, 'relTol': 0}
            solvers['MeshPhi'] = {'solver': 'smoothSolver', 'smoother': 'symGaussSeidel', 'tolerance': 1e-2, 'relTol': 0}
        body['PIMPLE'] = control
        body['relaxationFactors'] = step_relaxation(ctx, 'p')
    if (ctx.liquid or not ctx.compressible) and not ctx.fixes_pressure():
        # a closed box (of liquid, or of incompressible fluid: a lid-driven cavity): the pressure level is free, pin
        # it in one cell. Before 2026-11-26 only the liquid got this, and incompressibleFluid stopped at once in a
        # closed box ("Unable to set reference cell for field p") although the form said p would be pinned.
        key = 'PIMPLE' if 'PIMPLE' in body else 'SIMPLE'
        body[key].update({'pRefCell': 0, 'pRefValue': ctx.p_file(ctx.m['initial']['p'])})
    body['potentialFlow'] = {'nNonOrthogonalCorrectors': max(ncorr, 3)}
    if free_stream_start(ctx):
        # (no boundary holds the velocity potential then, see free_stream_potential in run.py)
        body['potentialFlow'].update({'PhiRefCell': 0, 'PhiRefValue': 0})
    return case_file(ctx, 'system', 'fvSolution', body)


def fv_constraints(ctx):
    body = {
        'limitPressure': {'type': 'limitPressure', 'minFactor': 0.1, 'maxFactor': 10},
        'limitTemperature': {'type': 'limitTemperature', 'cellZone': 'all', 'min': 50, 'max': 5000},
    }
    if ctx.density_based or ctx.liquid:
        # the density-based solver has no pressure equation to limit (the temperature limit is a
        # safety net for the first steps of an impulsive start); a liquid's pressure is a level only
        body.pop('limitPressure')
    elif not ctx.fixes_pressure():
        # no boundary gives a reference pressure (a closed box): limits as pressures
        p0 = float(ctx.m['initial']['p'])
        body['limitPressure'] = {'type': 'limitPressure', 'min': 0.1 * p0, 'max': 10 * p0}
    if not ctx.compressible:
        body = {}
    body.update(px.gather(ctx, 'fv_constraints'))
    return case_file(ctx, 'system', 'fvConstraints', body)


# ---------------------------------------------------------------- monitors --
MONITOR_KINDS = {'force': 'Force and moment', 'surface': 'Surface value', 'volume': 'Volume value',
                 'probe': 'Point probe'}
MONITOR_OPERATIONS = {
    'surface': [['areaAverage', 'Average'], ['min', 'Minimum'], ['max', 'Maximum'], ['areaIntegrate', 'Surface integral']],
    'volume': [['volAverage', 'Average'], ['min', 'Minimum'], ['max', 'Maximum'], ['volIntegrate', 'Volume integral']],
}
MONITOR_ID = re.compile(r'^m[0-9]{1,4}$')


def monitor_regions(ctx):
    """[[value, label]]: '' is the fluid, the others the solid regions."""
    return [['', 'Fluid']] + [[r, 'Solid ' + r] for r in ctx.regions]


def monitor_field_options(ctx, kind, region=''):
    """The quantities a monitor of this kind can follow there: [[field, label]]."""
    if region:
        return [['T', 'Temperature']]
    out = [['p', 'Pressure']]
    if ctx.compressible:
        out.append(['T', 'Temperature'])
    if kind == 'probe':
        out.append(['U', 'Velocity'])
    elif kind == 'volume':
        out.append(['magU', 'Speed'])
    import extras
    out += [[f, 'Transported scalar ' + f] for f in extras.carried(ctx.m)]
    return px.through(ctx, 'monitor_fields', out, kind)


def averaged(patches):
    """The patches a value can be taken over: not those a coupling makes (nonConformalCyclic_on_..., nonConformalError_on_...,
    processor), and not the front and back of a mesh one cell thick (empty, wedge), where nothing is solved: OpenFOAM
    records nothing on an empty patch."""
    return [q['name'] for q in patches if not str(q.get('type', '')).startswith(('nonConformal', 'processor', 'empty', 'wedge', 'internal'))]


def monitor_items(ctx):
    """The further monitors of the setup, each with what it lacks filled in and what left the case taken out."""
    mon = ctx.m['monitors']
    names = averaged(ctx.patches)
    walls = [p['name'] for p in ctx.patches if ctx.role(p) == 'wall']
    regions = [r[0] for r in monitor_regions(ctx)]
    items = mon.get('items') or {}
    out = []
    for mid in sorted(items, key=lambda x: (len(x), x)):
        it = items[mid]
        kind = it.get('kind') if isinstance(it, dict) else None
        if kind not in MONITOR_KINDS or not MONITOR_ID.match(mid):
            continue
        d = {'id': mid, 'kind': kind, 'name': str(it.get('name') or mid)}
        if kind == 'force':
            d['patches'] = [p for p in it.get('patches', []) if p in walls]
            d['origin'] = [float(x) for x in it.get('origin', mon['forceOrigin'])]
        elif kind == 'surface':
            d['patches'] = [p for p in it.get('patches', []) if p in names]
            d['region'] = ''
        else:
            d['region'] = it.get('region') if it.get('region') in regions else ''
            if kind == 'probe':
                d['point'] = [float(x) for x in it.get('point', [0.0, 0.0, 0.0])]
        if kind != 'force':
            fields = [o[0] for o in monitor_field_options(ctx, kind, d['region'])]
            d['field'] = it.get('field') if it.get('field') in fields else fields[0]
        if kind in MONITOR_OPERATIONS:
            ops = [o[0] for o in MONITOR_OPERATIONS[kind]]
            d['operation'] = it.get('operation') if it.get('operation') in ops else ops[0]
        out.append(d)
    return out


def monitor_edit(case, model, action, kind=None, mid=None):
    """Add a monitor of a kind, or remove one. Returns the new model; the old one is not changed."""
    model = copy.deepcopy(model)
    items = model['monitors'].setdefault('items', {})
    if action == 'add':
        if kind not in MONITOR_KINDS:
            raise SetupError('unknown kind of monitor %s' % kind)
        n = 1
        while 'm%d' % n in items:
            n += 1
        ctx = Ctx(case, model)
        word = {'force': 'part', 'surface': 'surface', 'volume': 'volume', 'probe': 'point'}[kind]
        item = {'kind': kind, 'name': '%s %d' % (word, 1 + sum(1 for v in items.values() if v.get('kind') == kind))}
        if kind == 'force':
            item.update(patches=[], origin=[float(x) for x in model['monitors']['forceOrigin']])
        elif kind == 'surface':
            item.update(patches=[], field='T' if ctx.compressible else 'p', operation='areaAverage')
        elif kind == 'volume':
            region = list(ctx.regions)[0] if ctx.regions else ''
            item.update(region=region, field='T' if (region or ctx.compressible) else 'p', operation='volAverage')
        else:
            item.update(region='', point=[0.0, 0.0, 0.0], field='T' if ctx.compressible else 'p')
        items['m%d' % n] = item
    elif action == 'remove':
        if mid not in items:
            raise SetupError('no monitor %s here' % mid)
        del items[mid]
    else:
        raise SetupError('unknown action %s' % action)
    return model


# --------------------------------------------- a steady run in stages, and a sweep --
# The plan is made here (stage_plan), the run goes through it in tools/solver/stages.py: each stage is an ordinary
# run of its own setup (stage_model) that goes on from the result of the stage before.
STAGE_ID = re.compile(r'^s[0-9]{1,3}$')
STAGE_KEYS = ('p', 'p0', 'T0', 'T', 'massFlow', 'speed', 'alpha')
STAGE_ROLES = ('velocityInlet', 'massFlowInlet', 'totalPressureInlet', 'pressureOutlet', 'farField', 'supersonicInlet')


def stage_targets(ctx):
    """The boundary values a stage or a sweep can set: [['<patch>.<key>', label]] (numbers of open boundaries that
    apply: a far field's speed and angle of attack only where it is given by them)."""
    out = []
    for p in ctx.patches:
        r = ctx.role(p)
        if r not in STAGE_ROLES:
            continue
        b = bvalues(ctx, p)
        for f in boundary_fields(ctx, r):
            if f['when'] is not None and not f['when'](b):
                continue
            if f['type'] == 'number' and f['key'] in STAGE_KEYS:
                out.append(['%s.%s' % (p['name'], f['key']), '%s: %s%s' % (p['name'], f['label'],
                                                                         ' (%s)' % f['unit'] if f.get('unit') else '')])
    return out


def stage_items(model):
    """The stages of the staged start in their order: [(id, stage)]."""
    items = (model['run'].get('stages') or {})
    return [(k, items[k]) for k in sorted((k for k in items if STAGE_ID.match(k)), key=lambda k: int(k[1:]))]


def stage_number(v):
    """A stage's value as a number; None for an empty one (or one that is not a number)."""
    if v is None or (isinstance(v, str) and not v.strip()):
        return None
    try:
        x = float(v)
    except (TypeError, ValueError):
        return None
    return x if math.isfinite(x) else None


def sweep_values(model):
    """The values of the sweep, in order (numbers separated by spaces, commas or semicolons)."""
    text = str(model['run'].get('sweepValues') or '').strip()
    out = []
    for word in re.split(r'[\s,;]+', text) if text else []:
        try:
            x = float(word)
        except ValueError:
            raise SetupError('the sweep\'s values must be numbers: "%s" is not one' % word)
        if not math.isfinite(x):
            raise SetupError('the sweep\'s values must be finite numbers')
        out.append(x)
    return out


def stage_plan(case, model):
    """The stages a run goes through, in order: those of the staged start, then one per value of the sweep (at the
    speed of the last stage). Each: {'index', 'kind' (stage | point), 'id', 'label', 'speed' (% of the setup's rpm),
    'rpm' (None without rotation), 'target', 'value' (the boundary value it runs with: an empty stage value keeps the
    one before, the first the boundary's own), 'iterations', 'steady'}. [] for a transient run or with neither on."""
    run, ph = model['run'], model['physics']
    if ph.get('time') not in ('steady', 'pseudo') or not (run.get('staged') or run.get('sweep')):
        return []
    ctx = Ctx(case, model)
    rotation = bool(ph.get('rotation'))
    rpm = float(ph.get('rotationRpm', 0.0) or 0.0)
    target = run.get('stageTarget') or ''
    value = None
    if target:
        patch, _, key = target.partition('.')
        q = next((x for x in ctx.patches if x['name'] == patch), None)
        if q is None:
            raise SetupError('the boundary value of the stages, %s, names no patch of this case' % target)
        value = stage_number(bvalues(ctx, q).get(key))
    plan, speed = [], 100.0
    if run.get('staged'):
        for sid, s in stage_items(model):
            speed = float(s.get('speed', 100.0)) if rotation else 100.0
            v = stage_number(s.get('value')) if target else None
            value = v if v is not None else value
            plan.append({'kind': 'stage', 'id': sid, 'speed': speed, 'value': value if target else None,
                         'iterations': max(1, int(s.get('iterations', 500))), 'steady': bool(s.get('steady', False))})
    if run.get('sweep') and target:
        for v in sweep_values(model):
            plan.append({'kind': 'point', 'id': None, 'speed': speed, 'value': v,
                         'iterations': max(1, int(run.get('sweepIterations', 2500))), 'steady': bool(run.get('sweepSteady', True))})
    for i, s in enumerate(plan, 1):
        s.update(index=i, target=target or None, rpm=rpm * s['speed'] / 100.0 if rotation else None)
        words = []
        if rotation:
            words.append('%g %% speed' % s['speed'])
        if target and s['value'] is not None:
            words.append('%s = %g' % (target, s['value']))
        s['label'] = '%s %d%s' % ('stage' if s['kind'] == 'stage' else 'point', i if s['kind'] == 'stage' else
                                  i - sum(1 for x in plan if x['kind'] == 'stage'), (': ' + ', '.join(words)) if words else '')
    return plan


def stage_model(model, stage, start):
    """The setup of one stage: the rotor speed and the boundary value of the stage, run from iteration `start` for the
    stage's iterations and saved at its end (and when the steady stop ends it; that only if the stage asks for it)."""
    m = copy.deepcopy(model)
    if stage.get('rpm') is not None and m['physics'].get('rotation'):
        m['physics']['rotationRpm'] = float(stage['rpm'])
    if stage.get('target') and stage.get('value') is not None:
        patch, _, key = stage['target'].partition('.')
        m['boundaries'].setdefault(patch, {})[key] = float(stage['value'])
        if m['boundaries'][patch].get('role') == 'farField':
            # a far field given by speed and angle: its velocity, and the drag and lift directions when they follow it
            freestream_from_angle(m, patch)
    end = int(round(float(start))) + int(stage['iterations'])
    m['run'].update(iterations=end, writeEvery=end, steadyStop=bool(stage.get('steady')), staged=False, sweep=False)
    return m


def sweep_keep(model):
    """Which saved results of a staged run stay: 'all', or 'last' (each finished stage's or point's result is deleted
    once the next one has finished; the record keeps its numbers). run.sweepKeep 'auto' (or not set): 'last' for a
    sweep of a far field's angle of attack (a polar: one result per angle is rarely looked at), else 'all'."""
    run = model['run']
    keep = run.get('sweepKeep') or 'auto'
    if keep in ('all', 'last'):
        return keep
    return 'last' if run.get('sweep') and str(run.get('stageTarget') or '').endswith('.alpha') else 'all'


def sweep_speed(model):
    """The rotor speed of the sweep's points, in % of the setup's: that of the last stage of the staged start (100
    without one or without rotation)."""
    if not model['physics'].get('rotation') or not model['run'].get('staged'):
        return 100.0
    items = stage_items(model)
    return float(items[-1][1].get('speed', 100.0)) if items else 100.0


def stage_edit(case, model, action, sid=None):
    """The list of stages of a staged start: add one (as the last, or 100 % speed and 500 iterations) or remove one."""
    model = copy.deepcopy(model)
    items = model['run'].setdefault('stages', {})
    if action == 'add':
        n = 1
        while 's%d' % n in items:
            n += 1
        last = stage_items(model)[-1][1] if stage_items(model) else {}
        items['s%d' % n] = {'speed': 100.0, 'value': '', 'iterations': int(last.get('iterations', 500)),
                            'steady': bool(last.get('steady', False))}
        model['run']['staged'] = True
    elif action == 'remove':
        if sid not in items:
            raise SetupError('no stage %s here' % sid)
        del items[sid]
    else:
        raise SetupError('unknown action %s' % action)
    return model


def stage_list(value):
    """A whole list of stages at once (the assistant's run.stageList): [{speed, value, iterations, steady}, ...]."""
    if not isinstance(value, (list, tuple)):
        raise SetupError('run.stageList takes a list of stages: [{"speed": 20, "iterations": 400}, ...]')
    out = {}
    for i, s in enumerate(value, 1):
        if not isinstance(s, dict):
            raise SetupError('stage %d: give {"speed": %%, "value": number or "", "iterations": n, "steady": true|false}' % i)
        unknown = set(s) - {'speed', 'value', 'iterations', 'steady'}
        if unknown:
            raise SetupError('stage %d: unknown key(s) %s' % (i, ', '.join(sorted(unknown))))
        try:
            speed, iterations = float(s.get('speed', 100.0)), int(s.get('iterations', 500))
        except (TypeError, ValueError):
            raise SetupError('stage %d: speed and iterations must be numbers' % i)
        if not math.isfinite(speed) or speed < 0 or iterations < 1:
            raise SetupError('stage %d: the speed must be 0 %% or more and the iterations at least 1' % i)
        v = s.get('value', '')
        if stage_number(v) is None and str(v if v is not None else '').strip():
            raise SetupError('stage %d: the value must be a number, or empty' % i)
        out['s%d' % i] = {'speed': speed, 'value': '' if stage_number(v) is None else stage_number(v),
                          'iterations': iterations, 'steady': bool(s.get('steady', False))}
    return out


def stage_problems(ctx, add):
    run = ctx.m['run']
    if not (run.get('staged') or run.get('sweep')):
        return
    if not ctx.iterating:
        add('warning', 'run.staged' if run.get('staged') else 'run.sweep', 'a staged start and a sweep are for steady runs: this '
            'transient run ignores them')
        return
    targets = [t[0] for t in stage_targets(ctx)]
    target = run.get('stageTarget') or ''
    if target and target not in targets:
        add('error', 'run.stageTarget', 'the boundary value of the stages, %s, is not a number of an open boundary of this case: '
            'choose another' % target)
    if run.get('staged'):
        items = stage_items(ctx.m)
        if not items:
            add('warning', 'run.staged', 'the staged start has no stages yet: add them under Run control')
        for k, (sid, s) in enumerate(items, 1):
            v = s.get('value', '')
            if str(v if v is not None else '').strip() and stage_number(v) is None:
                add('error', 'run.stages.%s.value' % sid, 'stage %d: the value must be a number, or empty (keeps the previous value)' % k)
        if not ctx.ph['rotation'] and not target:
            add('warning', 'run.stageTarget', 'without rotation the stages have no effect: choose the boundary value they set')
    if run.get('sweep'):
        if not target:
            add('error', 'run.stageTarget', 'choose the boundary value to sweep (for example the back pressure of a speed line)')
        try:
            values = sweep_values(ctx.m)
        except SetupError as e:
            add('error', 'run.sweepValues', str(e))
        else:
            if not values:
                add('error', 'run.sweepValues', 'specify the sweep values in the order in which they are run')
        if int(run.get('keepLast', 0) or 0) > 0 and sweep_keep(ctx.m) == 'all':
            add('warning', 'run.keepLast', '"keep only the last saved results" deletes the result of each earlier point of the sweep: '
                'set it to 0 to keep one saved result per point')
        if ctx.ph['rotation'] and abs(sweep_speed(ctx.m) - 100.0) > 1e-9:
            add('warning', 'run.sweep', 'the sweep runs at the rotor speed of the last stage, %g %% of %g rpm, not at full speed: '
                'add a last stage at 100 %% to sweep at full speed' % (sweep_speed(ctx.m), float(ctx.ph.get('rotationRpm', 0.0) or 0.0)))


def stage_form_fields(ctx):
    """The staged start and the sweep in the Run control section (steady runs)."""
    run = ctx.m['run']
    rotation = bool(ctx.ph['rotation'])
    rpm = float(ctx.ph.get('rotationRpm', 0.0) or 0.0)
    targets = stage_targets(ctx)
    target = run.get('stageTarget') or ''
    if target not in [t[0] for t in targets]:
        target = ''
    label = dict(targets).get(target, '')
    out = [_field('run.staged', 'Staged start', 'bool', bool(run.get('staged')),
                  help='The run works through a list of stages, each continuing from the result of the previous one: the rotor speed is raised '
                       'in steps (a compressor started at full speed often diverges), or a boundary value is changed in steps. Each stage runs '
                       'its number of iterations, or ends earlier when steady if selected. The run monitor shows the active stage; each finished '
                       'stage is recorded (rotor speed, value, iterations, converged or not, mass flow) in .solver/stages.json.')]
    if run.get('staged') or run.get('sweep'):
        out.append(_field('run.stageTarget', 'Staged boundary value', 'choice', target,
                          options=[['', 'None (rotor speed only)' if rotation else 'None']] + targets,
                          help='The boundary value varied by the stages and the sweep, such as the static pressure at the outlet (the '
                               'back pressure). The value in the setup is not changed; it is replaced only while a stage runs.'))
    if run.get('staged'):
        for k, (sid, s) in enumerate(stage_items(ctx.m), 1):
            base = 'run.stages.%s.' % sid
            out.append(_field(None, 'Stage %d' % k, 'info', '', heading=True, action='stage-remove:' + sid, actionLabel='Remove'))
            if rotation:
                out.append(_field(base + 'speed', 'Rotor speed', 'number', float(s.get('speed', 100.0)), unit='%% of %g rpm' % rpm, min=0,
                                  help='Percentage of the speed set in the Rotation section: 100 is that speed.'))
            if target:
                v = s.get('value', '')
                out.append(_field(base + 'value', label.split(': ', 1)[-1], 'text', '' if stage_number(v) is None else '%g' % stage_number(v),
                                  help='The value of %s in this stage. Empty: as in the previous stage (first stage: as set on the boundary).' % target))
            out.append(_field(base + 'iterations', 'Iterations', 'number', int(s.get('iterations', 500)), min=1, integer=True,
                              help='Number of iterations of this stage (the maximum, if the stage may end when steady).'))
            out.append(_field(base + 'steady', 'End stage when steady', 'bool', bool(s.get('steady', False)),
                              help='The stage also ends when the monitored values are steady, according to the stopping criterion above (window '
                                   'and tolerance). A stage shorter than twice the window always runs all its iterations.'))
        n = len(stage_items(ctx.m))
        out.append(_field(None, 'Stages', 'info', '%d stage%s' % (n, '' if n == 1 else 's'), action='stage-add', actionLabel='Add a stage'))
    out.append(_field('run.sweep', 'Sweep a boundary value', 'bool', bool(run.get('sweep')),
                      help='After the staged start (or from the beginning), the boundary value above is set to each value of a list in turn, '
                           'each point continuing from the result of the previous one: the back pressure of a speed line, or the angle of '
                           'attack of a far field given by speed and angle (a polar). Saved results sets whether the last result of each point '
                           'is kept. One row per point is recorded in .solver/stages.json with its mass flow; with a far field also lift, drag '
                           '(pressure and friction parts), moment coefficient and wall y+; where tools/post/turbo.py is available, pressure '
                           'ratio and efficiency. The sweep runs at the rotor speed of the last stage.'))
    if run.get('sweep'):
        if rotation:
            sp = sweep_speed(ctx.m)
            out.append(_field(None, 'Rotor speed of the sweep', 'info', '%g %% (%g rpm)%s' % (
                sp, rpm * sp / 100.0, '' if abs(sp - 100.0) < 1e-9 else ': that of the last stage, not full speed'),
                help='Every point of the sweep runs at the rotor speed of the last stage of the staged start (100 % without one). '
                     'To sweep at full speed, end the staged start with a stage at 100 %.'))
        angle = target.endswith('.alpha')
        out += [
            _field('run.sweepValues', 'Sweep values' + (' of ' + label if label else ''), 'text', str(run.get('sweepValues') or ''),
                   help=('Angles of attack in the order in which they are run, separated by spaces or commas: 0 4 8 10 12. Each angle starts '
                         'from the solution of the previous one; with "Align drag and lift with the free stream" the coefficients of each point are in wind axes.')
                   if angle else
                   ('Values in the order in which they are run, separated by spaces or commas: 100000 110000 116000 120000. Raise a back '
                    'pressure point by point: each point starts from the solution of the previous one.')),
            _field('run.sweepIterations', 'Iterations per point', 'number', int(run.get('sweepIterations', 2500)), min=1, integer=True,
                   help='Maximum number per point; with "End point when steady" a point usually ends earlier.'),
            _field('run.sweepSteady', 'End point when steady', 'bool', bool(run.get('sweepSteady', True)),
                   help='A point ends when the monitored values are steady, according to the stopping criterion above (window and tolerance).'),
            _field('run.sweepKeep', 'Saved results', 'choice', run.get('sweepKeep') or 'auto',
                   options=[['auto', 'Automatic (%s)' % ('last point only' if sweep_keep(dict(ctx.m, run=dict(run, sweepKeep='auto'))) == 'last' else 'every point')],
                            ['all', 'Keep every point'], ['last', 'Last point only']],
                   help='Last point only: the result of each stage and point is deleted when the next one has finished (its row in '
                        '.solver/stages.json keeps the forces, coefficients and y+), so a polar of many angles needs the disk space of one '
                        'result. Automatic: last point only for an angle-of-attack sweep, every point otherwise (the operating points of a '
                        'speed line are examined individually).'),
        ] + ([
            _field('run.pointPictures', 'Save Cp and y+ plots for every point', 'bool', bool(run.get('pointPictures', False)),
                   help='Cp and y+ along the chord at each point, saved as pictures/point<N>_<value>_cp_yplus.png and .csv when the point '
                        'ends, before "Last point only" deletes its fields: the plots of an intermediate angle do not need its saved result.'),
        ] if any(ctx.role(p) == 'farField' for p in ctx.patches) and (ctx.m.get('monitors') or {}).get('forcePatches') else [])
    if any(ctx.role(p) == 'farField' for p in ctx.patches):
        # the other way to a polar: the geometry turned and meshed anew for each angle (tools/solver/study.py)
        out.append(_field(None, 'Polar with rotated geometry', 'info', 'one mesh per angle, free stream along x', action='study',
                          actionLabel='Study…',
                          help='For each angle in a list the surface is rotated nose-up about the moment point, meshed with the mesher settings '
                               'of this case and solved with this setup and the free stream along x; lift, drag, moment and y+ of each angle are '
                               'recorded in .solver/study.json and plotted in Results, External aerodynamics. The far field must be circular '
                               'about the moment point (a disk or a sphere centred on it). Slower than the sweep of the angle above (one mesh), '
                               'but the mesh stays aligned with the free stream.'))
    return out


def force_function(ctx, patches, origin):
    f = {'type': 'forces', 'libs': Raw('libs            ("libforces.so");'), 'patches': patches,
         'CofR': vec(origin), 'writeControl': 'timeStep', 'writeInterval': 1, 'log': False}
    if ctx.vof:
        # two fluids: the pressure is in Pa already; the viscous stress takes the density of the mixture in each cell
        f['rho'] = 'rho'
    elif not ctx.compressible:
        f['rho'] = 'rhoInf'
        f['rhoInf'] = ctx.rho
    return f


def item_functions(ctx):
    """The function objects of the further monitors: mon_<id> each (and magU, the speed, where one needs it)."""
    funcs = {}
    lib = Raw('libs            ("libfieldFunctionObjects.so");')
    every = {'writeControl': 'timeStep', 'writeInterval': 1, 'log': False}
    for it in monitor_items(ctx):
        name = 'mon_' + it['id']
        if it['kind'] == 'force':
            if it['patches']:
                funcs[name] = force_function(ctx, it['patches'], it['origin'])
        elif it['kind'] == 'surface':
            if it['patches']:
                funcs[name] = dict({'type': 'surfaceFieldValue', 'libs': lib, 'select': 'patches', 'patches': it['patches'],
                                    'fields': [it['field']], 'operation': it['operation'], 'writeFields': False}, **every)
        elif it['kind'] == 'volume':
            field = it['field']
            if field == 'magU':
                # the speed: the size of the velocity, worked out every step for this monitor only
                funcs.setdefault('magU', {'type': 'mag', 'libs': lib, 'field': 'U', 'result': 'magU',
                                          'executeControl': 'timeStep', 'writeControl': 'none'})
            f = dict({'type': 'volFieldValue', 'libs': lib, 'cellZone': 'all', 'fields': [field],
                      'operation': it['operation'], 'writeFields': False}, **every)
            if it['region']:
                f['region'] = it['region']
            funcs[name] = f
        else:
            f = dict({'type': 'probes', 'libs': Raw('libs            ("libsampling.so");'),
                      'probeLocations': Raw('probeLocations  ((%s));' % ' '.join(num(x) for x in it['point'])),
                      'fields': [it['field']]}, **every)
            if it['region']:
                f['region'] = it['region']
            funcs[name] = f
    return funcs


def monitor_functions(ctx):
    mon = ctx.m['monitors']
    names = {p['name'] for p in ctx.patches}
    funcs = {}
    walls = [p for p in mon['forcePatches'] if p in names]
    if walls:
        funcs['forces'] = force_function(ctx, walls, mon['forceOrigin'])
    funcs.update(item_functions(ctx))
    if mon['flowRates']:
        for p in ctx.patches:
            if ctx.role(p) in ctx.open_roles:
                funcs['flow_' + p['name']] = {
                    'type': 'surfaceFieldValue', 'libs': Raw('libs            ("libfieldFunctionObjects.so");'),
                    'select': 'patch', 'patch': p['name'], 'fields': [ctx.flux], 'operation': 'sum',
                    'writeFields': False, 'writeControl': 'timeStep', 'writeInterval': 1, 'log': False}
    for name in [n for n in mon.get('pressurePatches', []) if n in averaged(ctx.patches)]:
        funcs['pressure_' + name] = {
            'type': 'surfaceFieldValue', 'libs': Raw('libs            ("libfieldFunctionObjects.so");'),
            'select': 'patch', 'patch': name, 'fields': ['p'], 'operation': 'areaAverage',
            'writeFields': False, 'writeControl': 'timeStep', 'writeInterval': 1, 'log': False}
    if ctx.vof:
        # the volume of fluid 1 in the domain, every step: constant in a closed box (a check of conservation), the
        # inflow less the outflow otherwise
        funcs['fluidVolume'] = {'type': 'volFieldValue', 'libs': Raw('libs            ("libfieldFunctionObjects.so");'),
                                'cellZone': 'all', 'fields': [ctx.alpha], 'operation': 'volIntegrate',
                                'writeFields': False, 'writeControl': 'timeStep', 'writeInterval': 1, 'log': False}
    if mon['yPlus'] and ctx.turbulent:
        funcs['yPlus'] = {'type': 'yPlus', 'libs': Raw('libs            ("libfieldFunctionObjects.so");'),
                          'executeControl': 'writeTime', 'writeControl': 'writeTime'}
    if ctx.cht:
        # heating and cooling over time: the mean temperature of each solid, the mean temperature of each
        # wall shared with a solid, and the heat that flows through those walls
        lib = Raw('libs            ("libfieldFunctionObjects.so");')
        every = {'writeFields': False, 'writeControl': 'timeStep', 'writeInterval': 1, 'log': False}
        for r in ctx.regions:
            # the whole region: 'cellZone all' (OpenFOAM 13 and 14 both take it; 'select all' is deprecated in both and
            # warns in the log)
            funcs['T_' + r] = dict({'type': 'volFieldValue', 'libs': lib, 'region': r, 'cellZone': 'all', 'fields': ['T'],
                                    'operation': 'volAverage'}, **every)
        shared = [p['name'] for p in ctx.patches if is_coupled(p)]
        for name in shared:
            funcs['Twall_' + name] = dict({'type': 'surfaceFieldValue', 'libs': lib, 'select': 'patch', 'patch': name,
                                           'fields': ['T'], 'operation': 'areaAverage'}, **every)
        if shared:
            funcs['wallHeatFlux'] = {'type': 'wallHeatFlux', 'libs': lib, 'patches': shared, 'objects': Raw('objects         ();'),
                                     'writeControl': 'timeStep', 'writeInterval': 1, 'log': False}
    if getattr(ctx, 'fluid_region', None):
        # the fluid is a named region: its function objects say so (the solids' already name theirs)
        for f in funcs.values():
            f.setdefault('region', ctx.fluid_region)
    return funcs


# ---------------------------------------------------------- recorded views --
# A recorded view ("scene") is a picture set up in the Results tab (plane cuts, iso-surfaces, walls coloured by a
# quantity, arrows on a plane; with the camera and the colours) that the run samples at a fixed interval as small
# surface files: OpenFOAM's surfaces function object, one per scene, writes postProcessing/scene_<name>/<time>/
# layer<i>.vtk (legacy VTK, binary, point values; one merged file per time in a parallel run). The quantities the
# picture needs are computed by function objects of their own before it (Q, Lambda2, vorticity, wall shear stress,
# the magnitude of a vector whose iso-surface is shown). model['scenes'] = {name: scene}; a scene:
#   record    True: written into the case (False keeps it without recording)
#   every     'steps' (every <steps> time steps or iterations) | 'time' (every <interval> seconds of solution time)
#   layers    [{kind: slice | iso | patches | vectors, field: the colouring quantity (a Results-tab id: p, U, U:x,
#              alpha.water, Q, pTotal, ...), slice and vectors: origin, normal; iso: of, value; patches: patches}]
#   view      what the Results tab needs to draw it again (camera, colour map, ranges, names): kept as given
#   bytesPerFrame  the size of one frame's files, measured on the view when it was saved (tools/post/scenes.py)
# Without scenes (no 'scenes' key, or none recorded) nothing is written: the case files stay as they were.
SCENE_NAME = re.compile(r'^[A-Za-z][A-Za-z0-9_]{0,39}$')
SCENE_KINDS = ('slice', 'iso', 'patches', 'vectors', 'particles')
SCENE_KIND_NAME = {'slice': 'plane cut', 'iso': 'iso-surface', 'patches': 'surface', 'vectors': 'arrows', 'particles': 'particles'}
# quantities OpenFOAM computes from the velocity (function object type, the vector ones)
SCENE_COMPUTED = {'Q': 'Q', 'Lambda2': 'Lambda2', 'vorticity': 'vorticity', 'wallShearStress': 'wallShearStress'}
SCENE_VECTORS = {'U', 'vorticity', 'wallShearStress'}


def scenes_of(model, recorded=False):
    out = {n: s for n, s in (model.get('scenes') or {}).items() if isinstance(s, dict)}
    return {n: s for n, s in out.items() if s.get('record', True)} if recorded else out


def scene_known(ctx):
    """The OpenFOAM fields a scene can sample in this setup."""
    if getattr(ctx, 'no_flow', False):              # (a solid: no velocity, no pressure)
        return set(ctx.fields) | set(px.gather(ctx, 'results'))
    known = set(ctx.fields) | {'p'} | set(SCENE_COMPUTED) | set(px.gather(ctx, 'results'))
    if ctx.compressible or ctx.vof:
        known.add('rho')
    if ctx.vof:
        known.add('p_rgh')
        known.add('alpha.' + ctx.phase2)       # (1 minus the fraction of fluid 1)
    if ctx.vof:
        known.discard('wallShearStress')        # (not offered for two fluids: not tried with their transport model)
    return known


def scene_sampled(ctx, fid):
    """The OpenFOAM fields a Results-tab quantity is made of (tools/post/fields.py values())."""
    name = fieldnames.parts(fid)[0]
    if name == 'pTotal':
        return ['p', 'U'] + (['T'] if ctx.compressible and not ctx.liquid and not ctx.vof else []) + (['rho'] if ctx.vof else [])
    if ctx.vof and name == 'alpha.' + ctx.phase2 and name not in ctx.fields:
        return [ctx.alpha]
    if name == 'Cp':
        return ['p']
    if name == 'Ma':
        return ['U', 'T']
    if name == 'rho' and ctx.compressible and not ctx.density_based:
        return ['p', 'T', 'rho']
    return [name]


def scene_vector(name):
    """Is this field a vector? (The velocity of a phase, U.air, is one too.)"""
    return name in SCENE_VECTORS or str(name).startswith('U.')


def scene_velocity(ctx, field):
    """The velocity the arrows of a layer show: U; with a velocity per phase that of the phase it is coloured by."""
    if 'U' in ctx.fields:
        return 'U'
    own = 'U.' + fieldnames.parts(field)[0].partition('.')[2]
    return own if own in ctx.fields else next((f for f in ctx.fields if f.startswith('U.')), 'U')


def scene_iso(ctx, of, value):
    """The field an iso-surface is taken of in OpenFOAM, the value in its units, and the vector whose magnitude must
    be computed first (or None). A quantity that is not one field (a component, total pressure, ...) -> (None, ...)."""
    of = str(of)
    if fieldnames.parts(of)[1] or of in ('pTotal', 'Cp', 'Ma') or (of == 'rho' and ctx.compressible and not ctx.density_based):
        return None, None, None
    if scene_vector(of):
        return 'mag_' + of, float(value), of
    v = float(value)
    if ctx.vof and of == 'alpha.' + ctx.phase2 and of not in ctx.fields:
        return ctx.alpha, 1.0 - v, None
    if of == 'p' and not ctx.compressible and not ctx.vof:
        v = v / ctx.rho if ctx.rho > 0 else v          # (an incompressible solver's pressure is divided by density)
    return of, v, None


def scene_function_name(name, i, solid=None):
    """The function object of layer i (from 1), with a separate name for each solid region sampled."""
    base = 'scene_%s_%d' % (name, i)
    return base + '_' + solid if solid else base


def scene_patch_names(ctx):
    return {None: {p['name'] for p in ctx.patches},
            **{r: {p['name'] for p in read_patches(ctx.case, r)} for r in ctx.regions}}


def scene_targets(ctx, layer, patch_names):
    """(Solid region or None for the fluid, patch names) for each mesh sampled by the layer."""
    temperature = layer.get('field') == 'T'
    kind = layer.get('kind')
    if kind == 'slice' and temperature:
        return [(r, None) for r in [None, *ctx.regions]]
    if kind != 'patches':
        return [(None, None)]
    groups = {}
    for full in layer.get('patches') or []:
        region, sep, patch = full.partition(':')
        region, patch = (region, patch) if sep else (None, region)
        if (region is None or temperature) and patch in patch_names.get(region, ()):
            groups.setdefault(region, []).append(patch)
    return list(groups.items())


def scene_turn_rpm(ctx):
    """The speed (rpm, unsigned) a scene recorded 'every so many degrees' turns with: that of a region or body that
    really turns (sliding mesh, a body given by its walls) or a rotating frame; 0 without one."""
    ph = ctx.m['physics']
    if not ph.get('rotation') or ph.get('rotationMotion', 'steady') in ('oscillating', 'free'):
        return 0.0
    try:
        return abs(float(ph.get('rotationRpm') or 0.0))
    except (TypeError, ValueError):
        return 0.0


def scene_control(ctx, s):
    """(writeControl, writeInterval) of a scene."""
    every = s.get('every', 'steps')
    if every == 'degrees' and not ctx.iterating and scene_turn_rpm(ctx) > 0:
        # a turn of the rotor: in whole time steps when each step turns it by a fixed angle (Run control, "Turn per
        # time step"), else as an interval of solution time
        deg = float(s.get('degrees', 10.0) or 10.0)
        per = float(ctx.m['run'].get('degreesPerStep') or 0.0)
        if per > 0 and not ctx.m['run']['adjustTimeStep']:
            return 'timeStep', max(1, int(round(deg / per)))
        return ('adjustableRunTime' if ctx.m['run']['adjustTimeStep'] else 'runTime'), deg / (6.0 * scene_turn_rpm(ctx))
    if every == 'time' and not ctx.iterating:
        return ('adjustableRunTime' if ctx.m['run']['adjustTimeStep'] else 'runTime'), float(s.get('interval', 0.01))
    return 'timeStep', max(1, int(s.get('steps', 10)))


def scene_plane_point(ctx, L):
    """The point of a recorded plane cut. Where cells are split during the run the plane can come to lie in the faces between
    them (halfway through a flat mesh): rounding then puts corners of one face on both sides of it, and OpenFOAM's cut has
    holes. It is moved a millionth of the mesh towards the middle."""
    at, n = [float(x) for x in L.get('origin', [0, 0, 0])], [float(x) for x in L.get('normal', [0, 0, 1])]
    b = mesh_bounds(ctx) if ctx.px('refine').get('on') else None
    if not b or not mag(n) > 0:
        return at
    inward = sum(((b[0][k] + b[1][k]) / 2.0 - at[k]) * n[k] for k in range(3)) >= 0
    off = (1e-6 if inward else -1e-6) * mag([b[1][k] - b[0][k] for k in range(3)]) / mag(n)
    return [at[k] + off * n[k] for k in range(3)]


def scene_functions(ctx):
    """The function objects of the recorded scenes, in the order they must run: the computed quantities first."""
    faults = scene_faults(ctx)
    scenes = {n: s for n, s in scenes_of(ctx.m, recorded=True).items() if n not in faults}
    if not scenes:
        return {}
    known = scene_known(ctx)
    patch_names = scene_patch_names(ctx)
    lib_f = Raw('libs            ("libfieldFunctionObjects.so");')
    need, mags, surfaces = {}, {}, {}
    for name, s in sorted(scenes.items()):
        ctl = scene_control(ctx, s)
        for i, L in enumerate(s.get('layers') or [], 1):
            kind = L.get('kind')
            if kind not in SCENE_KINDS:
                continue
            if kind == 'particles':             # (the add-on particleRecord: tools/solver/openfoam)
                surfaces[scene_function_name(name, i)] = {'type': 'particleRecord', 'file': 'layer%d' % i, 'writeControl': ctl[0], 'writeInterval': ctl[1]}
                continue
            sampled = scene_sampled(ctx, L.get('field', 'p')) + ([scene_velocity(ctx, L.get('field'))] if kind == 'vectors' else [])
            if kind == 'slice' or kind == 'vectors':
                d = {'type': 'cutPlane', 'planeType': 'pointAndNormal', 'point': vec(scene_plane_point(ctx, L)),
                     'normal': vec(L.get('normal', [0, 0, 1])), 'interpolate': True}
            elif kind == 'iso':
                iso, value, vector = scene_iso(ctx, L.get('of', 'p'), L.get('value', 0.0))
                if iso is None:
                    continue
                if vector:
                    mags[vector] = mags.get(vector, set()) | {ctl}
                need_iso = vector or iso
                if need_iso in SCENE_COMPUTED:
                    need[need_iso] = need.get(need_iso, set()) | {ctl}
                d = {'type': 'isoSurface', 'isoField': iso, 'isoValue': value, 'interpolate': True}
            else:
                d = {'type': 'patch', 'interpolate': True}
            fields = []
            for f in sampled:
                if f in known and f not in fields:
                    fields.append(f)
                    if f in SCENE_COMPUTED:
                        need[f] = need.get(f, set()) | {ctl}
            for solid, patches in scene_targets(ctx, L, patch_names):
                # OpenFOAM samples one region per object. The reader combines the pieces of a layer.
                surface = dict(d, patches=patches) if patches is not None else d
                obj = {
                    'type': 'surfaces', 'libs': Raw('libs            ("libsampling.so");'),
                    'writeControl': ctl[0], 'writeInterval': ctl[1],
                    'surfaceFormat': 'vtk', 'writeFormat': 'binary', 'interpolationScheme': 'cellPoint',
                    'fields': ['T'] if solid else fields, 'surfaces': {'layer%d' % i: surface}}
                if solid:
                    obj['region'] = solid
                surfaces[scene_function_name(name, i, solid)] = obj
    for v in mags:
        if v in SCENE_COMPUTED:
            need[v] = need.get(v, set()) | mags[v]

    def when(ctls):
        # computed as often as the scenes that use it are written (every step when they differ)
        ctl = next(iter(ctls)) if len(ctls) == 1 else ('timeStep', 1)
        return {'executeControl': ctl[0], 'executeInterval': ctl[1], 'writeControl': 'none'}

    funcs = {}
    for f in SCENE_COMPUTED:
        if f in need:
            funcs['scene_' + f] = dict({'type': SCENE_COMPUTED[f], 'libs': lib_f}, **when(need[f]))
            if f == 'wallShearStress':
                funcs['scene_' + f]['log'] = False
    for v in sorted(mags):
        funcs['scene_mag_' + v] = dict({'type': 'mag', 'libs': lib_f, 'field': v, 'result': 'mag_' + v}, **when(mags[v]))
    funcs.update(surfaces)
    if getattr(ctx, 'fluid_region', None):
        for f in funcs.values():
            f.setdefault('region', ctx.fluid_region)
    return funcs


def scene_findings(ctx, add):
    """add(view, level, where, message) for every finding about the recorded views; an error: the view cannot be recorded."""
    scenes = scenes_of(ctx.m)
    if not scenes:
        return
    known = scene_known(ctx)
    patch_names = scene_patch_names(ctx)
    for name, s in scenes.items():
        where = 'scenes.%s.record' % name
        if not SCENE_NAME.match(name):
            add(name, 'error', where, 'the recorded view "%s" needs a name of letters, digits and _ (starting with a letter)' % name)
            continue
        if not s.get('record', True):
            continue
        if s.get('every', 'steps') == 'time' and not ctx.iterating and not float(s.get('interval', 0)) > 0:
            add(name, 'error', 'scenes.%s.interval' % name, 'the recorded view %s: the interval must be above 0 s' % name)
        if s.get('every', 'steps') == 'degrees' and not ctx.iterating and not scene_turn_rpm(ctx) > 0:
            add(name, 'error', 'scenes.%s.every' % name, 'the recorded view %s is recorded at an angular interval, but nothing rotates '
                                                         'at a constant speed (Rotation: a speed in rpm)' % name)
        if s.get('every', 'steps') == 'degrees' and not ctx.iterating and not float(s.get('degrees', 0) or 0) > 0:
            add(name, 'error', 'scenes.%s.degrees' % name, 'the recorded view %s: the angular interval must be above 0 degrees' % name)
        if s.get('every', 'steps') in ('time', 'degrees') and ctx.iterating:
            add(name, 'warning', 'scenes.%s.every' % name, 'the recorded view %s: a steady run has no solution time; it is recorded every %d iterations'
                % (name, max(1, int(s.get('steps', 10)))))
        layers = [L for L in s.get('layers') or [] if isinstance(L, dict)]
        if not layers:
            add(name, 'error', where, 'the recorded view %s is empty' % name)
        for i, L in enumerate(layers, 1):
            what = 'the recorded view %s, %s %d' % (name, SCENE_KIND_NAME.get(L.get('kind'), 'layer'), i)
            if L.get('kind') not in SCENE_KINDS:
                add(name, 'error', where, '%s: %s cannot be recorded during the run (only plane cuts, iso-surfaces, surfaces, arrows and particles)' % (what, L.get('kind')))
                continue
            if L.get('kind') == 'particles':
                if not px.gather_list(ctx, 'clouds'):
                    add(name, 'error', where, '%s: there are no particles in this setup' % what)
                elif not (addon_dir() / 'libparticleRecord.so').exists():
                    add(name, 'error', where, '%s: recording particles needs the add-on libparticleRecord.so for OpenFOAM %s: '
                        'OPENFOAM_VERSION=%s tools/solver/openfoam/build.sh' % (what, openfoam_version(), openfoam_version()))
                elif ctx.iterating:
                    add(name, 'error', where, '%s: a steady run keeps no particles between two iterations; their paths are saved with the results' % what)
                continue
            for f in scene_sampled(ctx, L.get('field', 'p')):
                if f not in known:
                    add(name, 'error', where, '%s: %s is not computed in this setup' % (what, L.get('field')))
            if L.get('kind') == 'iso':
                iso, _, vector = scene_iso(ctx, L.get('of', 'p'), L.get('value', 0.0))
                if iso is None:
                    add(name, 'error', where, '%s: an iso-surface of %s cannot be recorded (choose a field itself, such as p, Q or a phase fraction)' % (what, L.get('of')))
                elif (vector or iso) not in known:
                    add(name, 'error', where, '%s: %s is not computed in this setup' % (what, L.get('of')))
            if L.get('kind') == 'patches' and not scene_targets(ctx, L, patch_names):
                add(name, 'error', where, '%s: no selected patch carries %s (solid patches carry temperature)' % (what, L.get('field')))


def scene_faults(ctx):
    """The names of the recorded views that cannot be recorded in this setup: the run goes on without them."""
    bad = set()
    scene_findings(ctx, lambda name, level, where, text: bad.add(name) if level == 'error' else None)
    return bad


def scene_problems(ctx, add):
    scene_findings(ctx, lambda name, level, where, text: add(
        'risk' if level == 'error' else level, where, text + ('; the run continues without this view' if level == 'error' else '')))


def scene_frames(ctx, s):
    """(number of frames of a whole run, exact or not)."""
    ctl = scene_control(ctx, s)
    run = ctx.m['run']
    if ctx.iterating:
        return int(run['iterations']) // ctl[1] + 1, True
    end = float(run['endTime'])
    if ctl[0] != 'timeStep':
        return int(math.floor(end / ctl[1] + 1e-9)) + 1, True
    steps = end / max(float(run['deltaT']), 1e-300)
    return int(steps // ctl[1]) + 1, not run['adjustTimeStep']


def saved_time_bytes(ctx):
    """The size of one saved time of the full fields: measured on the last saved time, else estimated from the cells
    (8 bytes per value in binary, the face flux counted as three values per cell). -> (bytes, measured)"""
    from_dirs = sorted((d for d in ctx.case.iterdir() if d.is_dir() and re.match(r'^\d+(\.\d+)?([eE][+-]?\d+)?$', d.name) and float(d.name) > 0),
                       key=lambda d: float(d.name)) if ctx.case.is_dir() else []
    if from_dirs:
        return sum(f.stat().st_size for f in from_dirs[-1].rglob('*') if f.is_file()), True
    cells = ctx.quality.get('cells') or 0
    comps = sum(3 if f == 'U' else 1 for f in ctx.fields) + (1 if ctx.vof else 0) + 3
    return int(cells * comps * 8), False


def human_bytes(n):
    n = float(n)
    for u in ('bytes', 'kB', 'MB', 'GB'):
        if n < 1000 or u == 'GB':
            return ('%d %s' % (n, u)) if u == 'bytes' else ('%.3g %s' % (n, u))
        n /= 1000.0


def scene_disk_text(ctx, s):
    frames, exact = scene_frames(ctx, s)
    per = s.get('bytesPerFrame')
    full, measured = saved_time_bytes(ctx)
    tail = '; one saved time of the full fields: %s%s' % ('' if measured else 'about ', human_bytes(full)) if full else ''
    if not per:
        return '%s%d frames; size not measured (save the view again in the Results tab)%s' % ('' if exact else 'about ', frames, tail)
    return '%s per frame x %s%d frames = %s%s%s' % (
        human_bytes(per), '' if exact else 'about ', frames, '' if exact else 'about ', human_bytes(per * frames),
        (' (if the step stays at the first step, %s s)' % num(float(ctx.m['run']['deltaT']))) if not exact and not ctx.iterating else '') + tail


def scene_form_fields(ctx):
    out = []
    for name, s in sorted(scenes_of(ctx.m).items()):
        base = 'scenes.%s.' % name
        layers = [L for L in s.get('layers') or [] if isinstance(L, dict)]
        what = ', '.join(('%s of %s' % (SCENE_KIND_NAME.get(L.get('kind'), '?'), L.get('of')) if L.get('kind') == 'iso'
                          else '%s' % SCENE_KIND_NAME.get(L.get('kind'), '?')) + ', coloured by %s' % L.get('field', '?') for L in layers)
        out.append(_field(None, name, 'info', what or 'empty', action='scene-remove:' + name, actionLabel='Remove',
                          help='Set up in the Results tab ("Record this view during the run"); change the picture there and save it again under the same name.'))
        out.append(_field(base + 'record', 'Record %s during the run' % name, 'bool', bool(s.get('record', True))))
        if not s.get('record', True):
            continue
        turning = scene_turn_rpm(ctx) > 0
        every = s.get('every', 'steps')
        if not ctx.iterating:
            out.append(_field(base + 'every', 'Recording interval', 'choice', every,
                              options=[['steps', 'Time steps'], ['time', 'Solution time']]
                              + ([['degrees', 'Rotor angle (degrees)']] if turning or every == 'degrees' else []),
                              help='Solution time gives evenly spaced frames (with adaptive time stepping the time step is slightly reduced to match them). Time steps records every N-th step of the run. Rotor angle records one frame each time the rotor has rotated by that angle (with a fixed rotation per time step, every N-th step).'))
        if ctx.iterating or every == 'steps':
            out.append(_field(base + 'steps', 'Interval', 'number', max(1, int(s.get('steps', 10))), unit='iterations' if ctx.iterating else 'time steps', min=1, integer=True))
        elif every == 'degrees':
            out.append(_field(base + 'degrees', 'Interval', 'number', float(s.get('degrees', 10.0)), unit='deg', min=0))
        else:
            out.append(_field(base + 'interval', 'Interval', 'number', float(s.get('interval', 0.01)), unit='s', min=0))
        out.append(_field(None, 'Disk space', 'info', scene_disk_text(ctx, s)))
    return out


# A snapshot set up in the Simulation tab (no saved result needed): model['sceneDraft'] holds what the form shows,
# "Add this snapshot" turns it into a recorded view (scene_from_draft). Its camera is a named view of the case
# (pictures/views.json, kept from the Results or Mesh tab) or a direction ('iso', 'axis', 'side') that
# tools/post/scene_frames.py fits round what is drawn.
SNAPSHOT_SHOW = [['walls', 'Walls, coloured by field'], ['wallsCut', 'Walls and a plane cut'],
                 ['wallsIso', 'Walls and Q-criterion iso-surface (vortices)'], ['cut', 'Plane cut only']]
SNAPSHOT_CAMERAS = [['iso', 'Fit to view, oblique'], ['axis', 'Fit to view, along the rotation axis (from upstream)'],
                    ['side', 'Fit to view, from the side']]


def snapshot_draft(ctx):
    """The draft snapshot with its defaults filled in."""
    ph = ctx.m['physics']
    walls = [p['name'] for p in ctx.patches if ctx.role(p) == 'wall']
    mon = [p for p in ctx.m['monitors'].get('forcePatches') or [] if p in walls]
    axis = [float(x) for x in ph.get('rotationAxis') or [0, 0, 1]]
    normal = [1.0, 0.0, 0.0] if abs(axis[2]) > 0.9 * mag(axis) else [0.0, 0.0, 1.0]
    omega = scene_turn_rpm(ctx) * math.pi / 30.0
    d = {'name': 'spin' if scene_turn_rpm(ctx) else 'view1', 'show': 'walls', 'walls': mon or walls, 'field': 'p',
         'cutOrigin': [float(x) for x in ph.get('rotationOrigin') or [0, 0, 0]], 'cutNormal': normal,
         'isoValue': float('%.3g' % (omega * omega)) if omega else 1000.0, 'rangeMin': 0.0, 'rangeMax': 0.0,
         'camera': 'iso', 'every': 'degrees' if scene_turn_rpm(ctx) and not ctx.iterating else 'steps', 'steps': 10,
         'interval': 0.01, 'degrees': 10.0, 'record': True, 'meshLines': False}
    d.update(px.gather(ctx, 'snapshot'))
    d.update({k: v for k, v in (ctx.m.get('sceneDraft') or {}).items() if k in d})
    return d


def snapshot_views(case):
    try:
        v = json.loads((Path(case) / 'pictures' / 'views.json').read_text())
        return v if isinstance(v, dict) else {}
    except (OSError, ValueError):
        return {}


def snapshot_form_fields(ctx):
    """The fields of a new snapshot: what is shown, coloured how, seen from where, how often."""
    d = snapshot_draft(ctx)
    base = 'sceneDraft.'
    walls = [p['name'] for p in ctx.patches if ctx.role(p) == 'wall']
    fields_ = [['p', 'Pressure'], ['U', 'Velocity (magnitude)'], ['U:x', 'Velocity x'], ['U:y', 'Velocity y'], ['U:z', 'Velocity z']]
    if 'vorticity' in scene_known(ctx):
        fields_.append(['vorticity', 'Vorticity (magnitude)'])
    if 'k' in ctx.fields:
        fields_.append(['k', 'Turbulent kinetic energy'])
    if getattr(ctx, 'no_flow', False):
        fields_ = [['T', 'Temperature']] + [[k, v[0]] for k, v in px.gather(ctx, 'results').items() if k != 'T']
    elif 'U' not in ctx.fields:           # (every phase has its own velocity: the module names them)
        fields_ = fields_[:1]
    fields_ += [[f, label] for f, (label, _) in px.gather(ctx, 'results').items() if f not in [x[0] for x in fields_]]
    views = snapshot_views(ctx.case)
    out = [_field(None, 'New snapshot', 'info', '', heading=True, action='scene-add', actionLabel='Add this snapshot',
                  help='Surface data written by the solver during the run (small files), rendered as frames and a video afterwards (Results, Video). No saved result is needed to define a snapshot.'),
           _field(base + 'name', 'Name', 'text', d['name'], help='Letters, digits and _, starting with a letter. The frames go to pictures/<name>/ and the video to pictures/<name>.mp4 (or .avi).'),
           _field(base + 'show', 'Content', 'choice', d['show'], options=[s for s in SNAPSHOT_SHOW if 'U' in ctx.fields or s[0] != 'wallsIso'])]
    if d['show'] != 'cut':
        out.append(_field(base + 'walls', 'Walls', 'patches', [w for w in d['walls'] if w in walls], options=walls))
    out.append(_field(base + 'field', 'Coloured by', 'choice', d['field'] if d['field'] in [f[0] for f in fields_] else fields_[0][0], options=fields_))
    if d['show'] in ('cut', 'wallsCut'):
        out += [_field(base + 'cutOrigin', 'Plane origin', 'vector', d['cutOrigin'], unit='m'),
                _field(base + 'cutNormal', 'Plane normal', 'vector', d['cutNormal']),
                _field(base + 'meshLines', 'Mesh lines', 'bool', bool(d['meshLines']), help='Draw the edges of the cells cut by the plane.')]
    if d['show'] == 'wallsIso':
        out.append(_field(base + 'isoValue', 'Q iso-value', 'number', d['isoValue'], unit='1/s2', min=0,
                          help='Q (second invariant of the velocity gradient) is positive where rotation dominates strain, that is in vortices. A value near the square of the rotor\'s angular velocity shows the tip and hub vortices; a higher value shows fewer structures.'))
    out += [_field(base + 'rangeMin', 'Colour range, minimum', 'number', d['rangeMin']),
            _field(base + 'rangeMax', 'to', 'number', d['rangeMax'],
                   help='Fixed for the whole video, so that colours are comparable between frames. Both 0: the range over the recorded frames (determined when the video is made).'),
            _field(base + 'camera', 'Camera view', 'choice', d['camera'] if d['camera'] in [c[0] for c in SNAPSHOT_CAMERAS] + ['view:' + n for n in views] else 'iso',
                   options=SNAPSHOT_CAMERAS + [['view:' + n, 'Named view: ' + n] for n in sorted(views)],
                   help='A named view is one saved with "Views…" in the Results or Mesh tab (pictures/views.json). The "Fit to view" options frame all displayed objects.')]
    if not ctx.iterating:
        turning = scene_turn_rpm(ctx) > 0
        out.append(_field(base + 'every', 'Recording interval', 'choice', d['every'] if (d['every'] != 'degrees' or turning) else 'steps',
                          options=[['steps', 'Time steps'], ['time', 'Solution time']] + ([['degrees', 'Rotor angle']] if turning else [])))
    every = d['every'] if not ctx.iterating else 'steps'
    if every == 'degrees' and scene_turn_rpm(ctx) > 0:
        out.append(_field(base + 'degrees', 'Interval', 'number', d['degrees'], unit='deg', min=0))
    elif every == 'time':
        out.append(_field(base + 'interval', 'Interval', 'number', d['interval'], unit='s', min=0))
    else:
        out.append(_field(base + 'steps', 'Interval', 'number', d['steps'], unit='iterations' if ctx.iterating else 'time steps', min=1, integer=True))
    return out


def scene_from_draft(case, model):
    """The draft snapshot added as a recorded view (set_scene). Returns the new model."""
    ctx = Ctx(case, model)
    d = snapshot_draft(ctx)
    layers = []
    if d['show'] != 'cut':
        if not d['walls']:
            raise SetupError('select the walls shown in the snapshot')
        layers.append({'kind': 'patches', 'field': d['field'], 'patches': list(d['walls']), 'name': 'walls'})
    if d['show'] in ('cut', 'wallsCut'):
        layers.append({'kind': 'slice', 'field': d['field'], 'origin': d['cutOrigin'], 'normal': d['cutNormal'], 'name': 'plane cut'})
    if d['show'] == 'wallsIso':
        if not float(d['isoValue']) > 0:
            raise SetupError('Q at the iso-surface must be above 0')
        layers.append({'kind': 'iso', 'field': d['field'], 'of': 'Q', 'value': float(d['isoValue']), 'name': 'Q iso-surface'})
    cam = d['camera']
    views = snapshot_views(case)
    camera = dict(views[cam[5:]]) if cam.startswith('view:') and cam[5:] in views else {'preset': cam if cam in ('iso', 'axis', 'side') else 'iso',
                                                                                         'axis': [float(x) for x in model['physics'].get('rotationAxis') or [0, 0, 1]]}
    if 'preset' in camera and any(L['kind'] == 'slice' for L in layers):
        camera['normal'] = [float(x) for x in next(L for L in layers if L['kind'] == 'slice')['normal']]
    view = {'camera': camera, 'cmap': 'turbo', 'label': {'pos': 'top-left', 'title': d['name']}}
    if d['meshLines'] and any(L['kind'] == 'slice' for L in layers):
        view['layers'] = [{'meshLines': True} if L['kind'] == 'slice' else {} for L in layers]
    lo, hi = float(d['rangeMin'] or 0), float(d['rangeMax'] or 0)
    # a range given is kept for every frame; none: the span over the run without the extreme 1 % at each end (a few
    # cells at sharp edges would otherwise take the whole colour scale)
    view['ranges'] = {d['field']: {'mode': 'fixed', 'min': lo, 'max': hi} if hi > lo else {'mode': 'robust'}}
    scene = {'record': True, 'every': d['every'] if not ctx.iterating else 'steps', 'steps': int(d['steps']),
             'interval': float(d['interval']), 'degrees': float(d['degrees']), 'layers': layers, 'view': view}
    return set_scene(case, model, d['name'], scene)


def set_scene(case, model, name, scene):
    """Add or replace a recorded view (as the Results tab saves it). Returns the new model."""
    name = str(name).strip()
    if not SCENE_NAME.match(name):
        raise SetupError('the name of the recorded view must consist of letters, digits and _ and start with a letter (at most 40)')
    layers = []
    for L in scene.get('layers') or []:
        kind = L.get('kind')
        if kind not in SCENE_KINDS:
            raise SetupError('%s cannot be recorded during the run: only plane cuts, iso-surfaces, surfaces and arrows' % (L.get('kind') or 'that layer'))
        out = {'kind': kind, 'field': str(L.get('field', 'p'))}
        try:
            if kind in ('slice', 'vectors'):
                out['origin'] = [float(x) for x in L['origin']][:3]
                out['normal'] = [float(x) for x in L['normal']][:3]
                if len(out['origin']) != 3 or len(out['normal']) != 3 or mag(out['normal']) == 0:
                    raise ValueError
                if kind == 'vectors':
                    out['count'], out['scale'] = int(L.get('count', 1500)), float(L.get('scale', 1.0))
            elif kind == 'iso':
                out['of'], out['value'] = str(L['of']), float(L['value'])
            elif kind == 'particles':
                out['size'] = float(L.get('size') or 5)
            else:
                out['patches'] = [str(p) for p in L.get('patches') or []]
        except (KeyError, TypeError, ValueError):
            raise SetupError('a %s of the view is not complete (plane, value or patches missing)' % SCENE_KIND_NAME[kind])
        if L.get('name'):
            out['name'] = str(L['name'])[:80]
        layers.append(out)
    if not layers:
        raise SetupError('the view contains nothing to record')
    every = scene.get('every', 'steps')
    if every not in ('steps', 'time', 'degrees'):
        raise SetupError('record every: steps, time or degrees')
    s = {'record': bool(scene.get('record', True)), 'every': every, 'steps': max(1, int(scene.get('steps', 10))),
         'interval': float(scene.get('interval', 0.01)), 'layers': layers, 'view': scene.get('view') or {}}
    if every == 'time' and not s['interval'] > 0:
        raise SetupError('the interval must be above 0 s')
    if every == 'degrees' or scene.get('degrees') is not None:
        s['degrees'] = float(scene.get('degrees', 10.0))
        if every == 'degrees' and not s['degrees'] > 0:
            raise SetupError('the angular interval must be above 0 degrees')
    if scene.get('bytesPerFrame'):
        s['bytesPerFrame'] = int(scene['bytesPerFrame'])
    model = copy.deepcopy(model)
    model.setdefault('scenes', {})[name] = s
    return model


def remove_scene(model, name):
    model = copy.deepcopy(model)
    (model.get('scenes') or {}).pop(name, None)
    if 'scenes' in model and not model['scenes']:
        del model['scenes']
    return model


def control_dict(ctx):
    run = ctx.m['run']
    body = {'solver': ctx.solver, 'startFrom': 'latestTime', 'startTime': 0, 'stopAt': 'endTime'}
    if ctx.cht:
        # one solver per region (foamMultiRun): the fluid is the case's own mesh
        body = {'regionSolvers': dict([(ctx.fluid_region or 'region0', ctx.solver)] + [(r, 'solid') for r in ctx.regions]),
                'startFrom': 'latestTime', 'startTime': 0, 'stopAt': 'endTime'}
    if ctx.region_solvers:
        # the regions of a module of tools/solver/physics (films, solids by themselves): {region: solver}
        body = {'regionSolvers': dict(ctx.region_solvers), 'startFrom': 'latestTime', 'startTime': 0, 'stopAt': 'endTime'}
    if ctx.iterating:
        body.update({'endTime': int(run['iterations']), 'deltaT': 1, 'writeControl': 'timeStep',
                     'writeInterval': max(1, int(run['writeEvery']))})
    else:
        body.update({'endTime': float(run['endTime']), 'deltaT': float(run['deltaT']),
                     'writeControl': 'adjustableRunTime' if run['adjustTimeStep'] else 'runTime',
                     'writeInterval': float(run['writeInterval']),
                     'adjustTimeStep': bool(run['adjustTimeStep']), 'maxCo': float(run['maxCo'])})
        if ctx.vof:
            # (OpenFOAM's VoF solver reads it whenever it adjusts the step)
            body['maxAlphaCo'] = float(run.get('maxAlphaCo', 1.0))
            limit = automatic.longest_step(ctx)
            if limit:
                # (13 and 14 read it whenever they adjust the step)
                body['maxDeltaT'] = limit
    body.update({'purgeWrite': int(run['keepLast']), 'writeFormat': run['writeFormat'], 'writePrecision': 8,
                 'writeCompression': 'off', 'timeFormat': 'general', 'timePrecision': 8, 'runTimeModifiable': True})
    funcs = monitor_functions(ctx)
    funcs.update(scene_functions(ctx))
    if funcs:
        body['functions'] = funcs
    libs = addon_libs(ctx)
    if libs:
        body['libs'] = Raw('libs              (%s);' % ' '.join('"%s"' % addon_path(l) for l in libs))
    return case_file(ctx, 'system', 'controlDict', body)


def decompose_dict(ctx):
    n = max(1, int(ctx.m['run']['cores']))
    return case_file(ctx, 'system', 'decomposeParDict', {'numberOfSubdomains': n, 'method': 'scotch'})


# ---------------------------------------------------------------- generate --
def ph_turb(model):
    return model['physics'].get('turbulence', 'laminar')


VOF_NAME = re.compile(r'^[A-Za-z][A-Za-z0-9_]*$')


def vof_problems(ctx, roles, add):
    """What does not go with two fluids and a free surface in this first version, and what is wrong in its inputs."""
    ph, ini = ctx.ph, ctx.m['initial']
    if ph['time'] != 'transient':
        add('error', 'physics.time', 'two fluids with a free surface need a transient run (OpenFOAM\'s VoF solver has no steady or '
                                     'pseudo-time algorithm): choose Transient; a steady free surface is the final state of the transient run')
    if ph['rotation'] or ctx.m['physics'].get('bodyMotion'):
        add('error', 'physics.rotation' if ph['rotation'] else 'physics.bodyMotion',
            'two fluids with a free surface are not available together with a rotating frame, a sliding or moving mesh or a '
            'flow-driven body in this version (combination not validated): switch the motion off')
    if ctx.cht:
        add('error', 'physics.flow', 'the flow model for two fluids with a free surface has no energy equation: heat conduction in a solid needs a flow model with energy')
    on_offer = px.own_roles(ctx) + ['constraint', 'unassigned']
    for name, r in roles.items():
        if r not in on_offer and not ctx.physics:
            alt = {'farField': 'use "Atmosphere (open boundary)" for a boundary open to the air',
                   'massFlowInlet': 'specify the velocity instead (velocity inlet)',
                   'totalPressureInlet': 'use "Atmosphere (open boundary)" (total pressure with inflow of the lighter fluid) or a velocity inlet'}.get(r, '')
            add('error', 'boundaries.' + name, '%s: %s is not available with two fluids%s' % (name, ROLES.get(r, {}).get('label', r).lower(), (': ' + alt) if alt else ''))
    for key, label in (('phase1', 'fluid 1'), ('phase2', 'fluid 2')):
        if not VOF_NAME.match(str(ph.get(key, ''))):
            add('error', 'physics.' + key, 'the name of %s must consist of letters, digits and _ and start with a letter (it is used in OpenFOAM\'s file names)' % label)
    if str(ph.get('phase1')) == str(ph.get('phase2')):
        add('error', 'physics.phase2', 'the two fluids must have different names')
    if min(ctx.rho1, ctx.rho2, ctx.mu1, ctx.mu2) <= 0:
        add('error', 'physics.rho1', 'the densities and viscosities of both fluids must be above zero')
    if float(ph.get('sigma', 0)) < 0:
        add('error', 'physics.sigma', 'the surface tension cannot be negative (0: none)')
    if mag(ph.get('gravity', [0, 0, 0])) == 0:
        add('warning', 'physics.gravity', 'gravity is zero: there is no buoyancy; the fill level and the reference height are then measured along z')
    if ini.get('fill', 'level') == 'level' and ctx.rho1 < ctx.rho2:
        add('warning', 'initial.fillLevel', 'fluid 1 below the fill level is the lighter one: it will rise through fluid 2')
    for i, r in enumerate(vof_regions(ctx), 1):
        where = 'initial.region%d.shape' % i
        if r['shape'] not in VOF_SHAPES:
            add('error', where, 'region %d: the shape is a box, a sphere or a cylinder' % i)
        elif r['shape'] == 'box' and any(float(a) >= float(b) for a, b in zip(r['min'], r['max'])):
            add('error', 'initial.region%d.max' % i, 'region %d: each coordinate of the maximum corner of the box must be above that of its minimum corner' % i)
        elif r['shape'] in ('sphere', 'cylinder') and float(r['radius']) <= 0:
            add('error', 'initial.region%d.radius' % i, 'region %d: the radius must be above zero' % i)
        elif r['shape'] == 'cylinder' and mag([float(a) - float(b) for a, b in zip(r['point1'], r['point2'])]) == 0:
            add('error', 'initial.region%d.point2' % i, 'region %d: the two ends of the cylinder\'s axis must differ' % i)
    surface_step_problems(ctx, add)
    if not ctx.m['run'].get('adjustTimeStep', True):
        add('warning', 'run.adjustTimeStep', 'with a fixed time step the interface Courant number is not limited: too large a time step '
                                             'smears the interface or makes the run diverge')
    if ctx.m['initial'].get('potentialFlow'):
        add('warning', 'initial.potentialFlow', 'potential-flow initialisation is not used with two fluids')


def nothing_out(ctx, roles):
    """The inlets when no boundary lets the fluid out again ([]: something does, nothing comes in, or a boundary or a source
    of its own makes it uncertain)."""
    if ctx.fixes_pressure() or ctx.m['physics']['flow'] not in ('incompressible', 'compressible', 'buoyant', 'species', 'flame', 'vof', 'multiphase_vof', 'compressible_vof', 'dense') or \
            any(x.get('on', True) for x in ctx.m.get('extras') or []) or ctx.m.get('extraFiles'):
        return []
    # (a channel's outlet, but for one with a held level, lets out what the pressure of another boundary allows, and is none by itself)
    shut = ('wall', 'symmetry', 'periodic', 'slidingInterface', 'velocityInlet', 'massFlowInlet', 'channelInlet', 'channelOutlet', 'unassigned')
    into = []
    for q in ctx.patches:
        r = roles[q['name']]
        if r not in shut and q['type'] not in CONSTRAINT_TYPES and not is_coupled(q):
            return []
        if r in ('velocityInlet', 'massFlowInlet', 'channelInlet', 'channelOutlet'):
            b = bvalues(ctx, q)
            if r == 'channelOutlet':
                if b['outlet'] == 'mean':
                    return []
                flow = 0.0
            elif r in ('massFlowInlet', 'channelInlet'):
                flow = float(b['massFlow' if r == 'massFlowInlet' else 'flow'])
            elif b.get('specify') == 'components':
                n = inlet_normal(ctx.case, q['name'])
                flow = sum(x * float(y) for x, y in zip(n, b['velocity'])) if n else 0.0
            else:
                flow = float(b['speed'])
            if flow < 0:
                return []
            into += [q['name']] if flow > 0 else []
    return into


def periodic_problems(ctx, roles, add):
    """The periodic sides of a sector: a side not joined yet stops the setup (written as it stands it would be a
    wall), as does a sliding interface that is joined to nothing; names that look like such a pair are pointed out."""
    by_name = {q['name']: q for q in ctx.patches}
    pairs = periodic_pairs_of(ctx.patches)
    paired = {a: b for a, b in pairs} | {b: a for a, b in pairs}
    told = set()
    for q in ctx.patches:
        name, r = q['name'], roles[q['name']]
        if r == 'slidingInterface' and not is_joined(ctx.patches, q):
            hint = (' %s and %s appear to be the periodic boundaries of a sector: choose "Periodic (rotational)" for both and '
                    'join them (Rotation, "Periodic sides").' % tuple(sorted((name, paired[name])))) if name in paired else (
                ' For the periodic boundaries of a sector choose "Periodic (rotational)" and join them (Rotation, "Periodic sides"); '
                'a rotating region is joined with "Sliding mesh from two cases".')
            add('risk', 'boundaries.%s.role' % name, '%s is a sliding interface but is not coupled to another patch: at present it '
                                                     'acts as a frictionless wall.%s' % (name, hint))
        elif r == 'periodic':
            partner = bvalues(ctx, q).get('partner') or ''
            if not partner or partner == name or partner not in by_name:
                add('error', 'boundaries.%s.partner' % name, 'periodic boundary %s: choose its periodic partner' % name)
            elif roles.get(partner) != 'periodic' or (bvalues(ctx, by_name[partner]).get('partner') or name) != name:
                add('error', 'boundaries.%s.partner' % name, 'periodic boundary %s: its partner %s must be a periodic boundary paired with it' % (name, partner))
            elif partner not in told:
                told.add(name)
                add('error', 'boundaries.%s.role' % name, '%s and %s are the periodic boundaries of a sector but are not coupled yet: press "Join '
                                                          'the periodic sides" (Rotation section, or the patch under Boundaries). They have no '
                                                          'boundary condition until then.'
                    % (name, partner))
    for a, b in pairs:
        # (a pair set as anything but a wall or nothing is taken to be what it is set as: two inlets, say)
        if any(roles.get(n) not in ('unassigned', 'wall', 'symmetry') for n in (a, b)):
            continue
        if any(q['type'] == 'empty' for q in ctx.patches) and not (PERIODIC_WORD.search(a) or SECTOR_WORD.search(a)):
            continue                                    # (a flat mesh with a left and a right side is no sector)
        add('warning', 'boundaries.%s.role' % a, '%s and %s appear to be the periodic boundaries of a sector: if so, choose '
                                                 '"Periodic (rotational)" for them and join them (Rotation, "Periodic sides")' % (a, b))


def own_file_problems(ctx, add):
    """A file kept by hand (Case files) that lacks what the chosen turbulence model needs: the solver would stop at once."""
    if 'system/fvSolution' not in ctx.m.get('manualFiles', []):
        return
    try:
        text = re.sub(r'//[^\n]*|/\*.*?\*/', '', (Path(ctx.case) / 'system' / 'fvSolution').read_text(errors='replace'), flags=re.S)
    except OSError:
        return
    m = re.search(r'\bsolvers\s*\{', text)
    if not m or '#' in text:
        return                                      # (included or computed entries are not followed)
    depth, keys, at = 1, [], m.end()
    for t in re.finditer(r'("[^"]*"|[\w.*$]+)\s*(?=\{)|[{}]', text[at:]):
        if t.group(0) == '{':
            depth += 1
        elif t.group(0) == '}':
            depth -= 1
            if not depth:
                break
        elif depth == 1:
            keys.append(t.group(1))

    def covered(field):
        for k in keys:
            try:
                if k.strip('"') == field or (k.startswith('"') and re.fullmatch(k.strip('"'), field)):
                    return True
            except re.error:
                return True
        return False
    lacking = [f for f in ctx.fields if f in ('U',) + tuple(ctx.tfields) and not covered(f)]
    if lacking:
        add('error', 'physics.turbulence', 'system/fvSolution is user-edited and has no solver entry for %s: add %s there, or return the file to the setup (Case files)' % (', '.join(lacking), 'it' if len(lacking) == 1 else 'them'))


def transition_problems(ctx, roles, add):
    where = 'physics.turbulence'
    if ctx.vof:
        add('error', where, 'the transition models are for one fluid: choose k-omega SST for two fluids with a free surface')
    elif ctx.model_name == 'kkLOmega' and ctx.compressible:
        add('error', where, 'k-kL-omega is for incompressible flow only: choose k-omega SST with transition')
    if ctx.model_name == 'kOmegaSSTLM' and (ctx.sliding or ctx.body or ctx.moved_body):
        add('warning', where, 'on a moving mesh this model uses the absolute velocity for the turbulence reaching a moving wall, so '
                              'transition is predicted too early there; in a rotating frame it uses the relative velocity')
    walls = {p['name']: bvalues(ctx, p) for p in ctx.patches if roles[p['name']] == 'wall'}
    far = [n for n, b in walls.items() if b.get('motion') != 'slip' and b.get('wallTreatment', 'functions') == 'functions']
    if far:
        add('warning', where, 'transition cannot be predicted on %s: wall functions assume a turbulent boundary layer. Where transition '
                              'matters choose "Low y+, wall-resolved" or "All y+", with the first cell centre below y+ 4' % ', '.join(far))
    if ctx.ph.get('holdTurbulence', True) and not held_turbulence(ctx):
        add('warning', 'physics.holdTurbulence', 'the ambient turbulence is not sustained: this needs a velocity inlet or a far field, with the '
                                                 'same turbulence on all of them. The turbulence decays before it reaches the body')


def energy_relaxation(ctx, turbulence):
    """The under-relaxation factor of the energy equation of a steady run (numerics.relaxEnergy; 0: automatic).

    Automatic: 1 with solids in the case and for a liquid, otherwise the factor of the turbulence equations. A factor
    below 1 acts like a time step: heat that has to spread through a block or a porous region then takes many hundreds
    of iterations, with small residuals. CPU water block (250 W, 0.65 million cells): with 0.7 the cold plate was still
    0.1 K short after 1000 iterations and rising, with 1 it was there after 150. A heated aluminium block in an air
    stream: the same temperature to 0.001 K with 0.7, 0.9 and 1, in 400, 200 and 100 iterations.
    With startup ramping, or a factor for the energy in the list of all models, the factor below holds as before."""
    own = float(ctx.m['numerics'].get('relaxEnergy') or 0)
    if own > 0 and not gentle_start(ctx.m):
        return min(own, 1.0)
    if (ctx.regions or ctx.liquid) and not gentle_start(ctx.m) and energy_factor(ctx) is None:
        return 1.0
    return turbulence


def energy_factor(ctx):
    """The relaxation factor of the energy from the list of all models, or None."""
    for x in ctx.m.get('extras') or []:
        path = x.get('path') or []
        if x.get('on', True) and path[:1] == ['relaxationFactors'] and re.search(r'\b[he]\b|\.\*', str(path[-1])):
            try:
                return float(x.get('value'))
            except (TypeError, ValueError):
                pass
    return None


def relaxed_energy(ctx):
    """Is the relaxation factor of the energy nearly 1 (its own field, automatic, or in the list of all models)?"""
    own = energy_factor(ctx)
    return (energy_relaxation(ctx, 0.0) if own is None else own) >= 0.95


def driven(ctx, roles):
    """Does something move the fluid that the roles of the boundaries do not show: pressures that differ or vary, a start that is
    not even or not at rest, a source or condition from the list of all models, particles, walls that move?"""
    levels = {round(float(bvalues(ctx, q).get('p') or 0), 9) for q in ctx.patches if roles[q['name']] in ctx.pressure_roles}
    added = [x for x in ctx.m.get('extras') or [] if x.get('on', True)]
    return bool(len(levels) > 1 or any(float(u) for u in ctx.m['initial']['U'])
                or any(x.get('vary') or x.get('start') or x.get('patch') or x.get('table') in ('fvModel', 'fvPatchField') for x in added)
                or any(q.__name__.split('.')[-1] in ('particles', 'dense', 'meshmotion', 'bodies') for q in ctx.active))


def problems(case, model):
    """What stops the setup from being written or run (level error: only what the solver cannot start with), and what
    deserves a second look (level warning)."""
    ctx = Ctx(case, model)
    out = []

    def add(level, where, text):
        # 'risk': a warning the Run dialog repeats (the solver can start, the result may not be what was meant)
        out.append({'level': 'warning' if level == 'risk' else level, 'where': where, 'message': text, **({'risk': True} if level == 'risk' else {})})

    if not ctx.patches:
        add('error', 'case', 'this case has no mesh (constant/polyMesh/boundary)')
        return out
    roles = {p['name']: ctx.role(p) for p in ctx.patches}
    for name, r in roles.items():
        if r == 'unassigned':
            add('error', 'boundaries.' + name, 'patch %s has no boundary condition yet' % name)
    periodic_problems(ctx, roles, add)
    if slices.reference_warning(ctx):
        add('risk', 'monitors.referenceArea', slices.reference_warning(ctx))
    if slices.gravity_warning(ctx):
        add('risk', *slices.gravity_warning(ctx))
    missing = [l for l in addon_libs(ctx) if not (addon_dir() / l).exists()]
    if ctx.density_based and ctx.density_flux not in DENSITY_FLUX_SCHEMES:
        add('error', 'numerics.densityFlux', 'unknown face flux %s: central, ausm, hllc or roe' % ctx.density_flux)
    if ctx.density_implicit:
        n = model['numerics']
        cst, cmin, cmax = (float(n.get(k, d)) for k, d in (('cflStart', 5.0), ('cflMin', 1.0), ('cflMax', 100.0)))
        if cmin <= 0:
            add('error', 'numerics.cflMin', 'the minimum Courant number must be above 0')
        if cst < cmin:
            add('risk', 'numerics.cflStart', 'the initial Courant number (%g) is below the minimum (%g): the run starts with the minimum' % (cst, cmin))
        if not 0 <= float(n.get('cflMaxUpdate', 0.2)) < 1:
            add('error', 'numerics.cflMaxUpdate', 'the maximum change per iteration is a fraction of the value: from 0 (no limit) to below 1; 0.2 is recommended')
        if cmax < max(cst, cmin):
            add('risk', 'numerics.cflMax', 'the maximum Courant number (%g) is below the %s (%g): the maximum is used for both' % (cmax, 'initial one' if cst >= cmin else 'lowest', max(cst, cmin)))
    elif ctx.density_based and not ctx.pseudo and str(model['numerics'].get('densityStepping', 'explicit')) == 'implicit':
        add('warning', 'numerics.densityStepping', 'the implicit formulation is for steady runs: this transient run uses the explicit formulation')
    if missing:
        lib_where = 'numerics.densityFlux' if ctx.upwind_flux else 'numerics.densityStepping'
        add('error', 'physics.turbulence' if missing == ['libtransitionModels.so'] else 'physics.rotation' if ctx.rotating else (lib_where if missing == ['libdensityFluid.so'] else 'physics.flow'),
            'this setup needs the compiled OpenFOAM add-ons (%s), which are not built for OpenFOAM %s yet: '
            'run OPENFOAM_VERSION=%s tools/solver/openfoam/build.sh'
            % (', '.join(missing), openfoam_version(), openfoam_version()))
    own_file_problems(ctx, add)
    if (mesh_cells(case) or 1000) < 20 and model['physics']['flow'] != 'species':
        add('risk', 'case', 'this mesh has %d cells: too few for the multigrid solver of the pressure, the run can stop at once with "No coarse levels created". '
            'Take a finer mesh, or PCG for p under Linear solvers' % mesh_cells(case))
    if model['physics']['time'] == 'steady' and ctx.compressible and not ctx.density_based and float(ctx.ph.get('Pr') or 0) >= 100 and not relaxed_energy(ctx):
        # (Prandtl number 13,000 with 0.7: 1.4 K after 6000 iterations where 3.97 K is right, and small residuals)
        add('warning', 'physics.Pr', 'heat diffuses slowly in a fluid with a Prandtl number of %g: with the default relaxation of the energy equation a steady run appears '
                                     'converged long before it is. Set "Under-relaxation, energy" to 1, and monitor the wall heat flux until it is constant' % float(ctx.ph['Pr']))
    if emptied(ctx):
        add('risk', 'numerics.pseudoCo', 'closed domain with pseudo-time marching at a Courant number of %g: at 0.5 a single step can remove all the gas from the pressure '
                                         'reference cell, and the run stops. Use 0.3' % max(float(ctx.m['numerics']['pseudoCo']), float(ctx.m['numerics'].get('pseudoCoMax', 0.0))))
    lost = capped_turbulence(ctx, roles)
    if lost:
        add('warning', 'numerics.nutMaxCoeff', 'atmospheric boundary layer? At the height of this mesh the turbulent viscosity ratio is about %.0e, and OpenFOAM limits it to %.0e: the '
                                               'turbulence of the wind would decay along the domain. Set "Maximum turbulent viscosity ratio" under Numerics to 1e8' % (lost, float(ctx.m['numerics'].get('nutMaxCoeff', NUT_MAX))))
    if ctx.transition:
        transition_problems(ctx, roles, add)
    if ctx.density_based and ctx.rotating and not ctx.frame_everywhere:
        add('error', 'physics.rotationZone', 'the density-based solver takes one rotating frame over the whole mesh, not a cell zone')
    shut = nothing_out(ctx, roles)
    if shut:
        gas = ctx.compressible and not ctx.liquid
        add('warning' if gas and not ctx.steady else 'risk', 'boundaries', 'inflow at %s but no outlet: %s' % (', '.join(shut), (
            'the gas collects in the vessel and its pressure rises' + ('; there is no steady solution. Use a pressure outlet, or a transient run' if ctx.steady else ''))
            if gas else 'OpenFOAM stops at the first step. Set one boundary to a pressure outlet, or remove the same flow at another inlet (negative normal velocity)'))
    for p in ctx.patches:
        b = bvalues(ctx, p) if roles[p['name']] == 'totalPressureInlet' else {}
        if b.get('direction') == 'vector' and mag(b['vector']) > 0:
            n = inlet_normal(ctx.case, p['name'])
            if n is not None and sum(x * float(y) for x, y in zip(n, b['vector'])) < 0.02 * mag(b['vector']):
                add('risk', 'boundaries.%s.vector' % p['name'], '%s: the flow direction is tangential to the boundary or points out of the domain: OpenFOAM divides by zero or the flow is reversed. The inward normal is (%s)' % (p['name'], ' '.join('%.3g' % (x if abs(x) > 1e-6 else 0) for x in n)))
    inflow = [n for n, r in roles.items() if r in ('velocityInlet', 'massFlowInlet', 'totalPressureInlet', 'farField', 'supersonicInlet')]
    pressure = [n for n, r in roles.items() if r in ctx.pressure_roles]
    for p in ctx.patches:
        if roles[p['name']] in ('supersonicInlet', 'supersonicOutlet') and not ctx.density_based:
            add('error', 'boundaries.' + p['name'], '%s: supersonic boundaries need the supersonic flow type' % p['name'])
        if roles[p['name']] == 'atmosphere' and not ctx.vof and not ctx.physics:
            add('error', 'boundaries.' + p['name'], '%s: "Atmosphere (open boundary)" is for two fluids with a free surface; use a far field or a pressure outlet' % p['name'])
    if ctx.vof:
        vof_problems(ctx, roles, add)
    elif not inflow and not ctx.driven and not ctx.ph['rotation'] and all(bvalues(ctx, p).get('motion', 'stationary') in ('stationary', 'slip')
                                                      for p in ctx.patches if roles[p['name']] == 'wall') and not driven(ctx, roles):
        add('warning', 'boundaries', 'the flow has no driving condition: no inlet, far field, moving wall or rotation')
    if not pressure and not ctx.pascal:
        add('warning', 'boundaries', 'no boundary specifies the pressure level; the solver will fix it in one reference cell')
    if ctx.rho <= 0 or (ctx.mu <= 0 and not ctx.inviscid):
        add('error', 'physics', 'density and viscosity must be positive')
    if ctx.compressible and not ctx.liquid and ctx.Cp <= ctx.Rgas:
        add('error', 'physics', 'Cp must be larger than the gas constant R = %.1f J/(kg K)' % ctx.Rgas)
    if ctx.cht:
        if not ctx.compressible or ctx.density_based:
            add('error', 'physics.flow', 'heat conduction in a solid needs a flow model with energy: choose "Compressible gas (with '
                                         'energy)" (for a liquid, with Density "constant"); the incompressible solver has no energy equation')
        for r in ctx.regions:
            v = solid_values(ctx, r)
            if min(float(v['rho']), float(v['Cp']), float(v['kappa'])) <= 0:
                add('error', 'solids.%s.kappa' % r, 'solid %s: density, specific heat and conductivity must be positive' % r)
    if ctx.body:
        import numpy as np
        ph_ = ctx.ph
        walls_ = [q['name'] for q in ctx.patches if roles[q['name']] == 'wall']
        chosen = [n for n in ph_.get('bodyPatches', []) if n in walls_]
        if ctx.iterating:
            add('error', 'physics.time', 'a flow-driven body needs a transient run')
        if ctx.compressible:
            add('error', 'physics.flow', 'a flow-driven body is currently available for incompressible flow only' + px.instead(ctx, 'bodies', ', with one body'))
        if ph_['rotation']:
            add('error', 'physics.rotation', 'a flow-driven body together with a prescribed rotation is not available: switch one of them off')
        if not chosen:
            add('error', 'physics.bodyPatches', 'choose the walls of the flow-driven body')
        if float(ph_.get('bodyMass', 0)) <= 0:
            add('error', 'physics.bodyMass', 'the mass of the body must be above zero')
        if np.linalg.eigvalsh(body_inertia(ph_)[2]).min() <= 0:
            add('error', 'physics.bodyInertia', 'the inertia matrix must be positive definite: moments above zero and products sufficiently small in comparison')
        if not 0 < float(ph_.get('bodyInner', 0)) < float(ph_.get('bodyOuter', 0)):
            add('error', 'physics.bodyInner', 'specify the inner distance, within which the mesh moves with the body, and a larger outer distance, beyond which it is stationary')
        else:
            band_ = body_band(ctx)
            if band_['drawn'] and not band_['outer'] - band_['inner'] > 0:
                add('error', 'physics.bodyOuter', 'boundary %s is %.3g m from the body: there is no room for a deforming mesh region between them; '
                                                  'increase the distance between the body and the boundary' % (band_['patch'], band_['gap']))
            elif band_['drawn'] and band_['cell'] and band_['outer'] - band_['inner'] < BAND_CELLS * band_['cell']:
                add('warning', 'physics.bodyOuter', '%s; the remaining deforming region (%.3g m) is thinner than %g cells of the local size of %.3g m: its '
                                                    'cells degrade after little motion, so remeshing is frequent (translation limit %.3g m). Move the body '
                                                    'further from %s or refine the mesh between them'
                    % (body_band_text(band_), band_['outer'] - band_['inner'], BAND_CELLS, band_['cell'], body_remesh_limits(ph_, band_)[1], band_['patch']))
        err_ = body_constraints(ph_)[1]
        if err_:
            add('error', 'physics.bodyTurnX', err_)
        if not err_:
            _, q_, _, pi_, v_ = body_frame(ph_)
            w_given = np.array([float(x) for x in ph_.get('bodyAngularVelocity', [0, 0, 0])])
            v_given = np.array([float(x) for x in ph_.get('bodyVelocity', [0, 0, 0])])
            w_kept = q_ @ (np.array(pi_) / np.array(body_frame(ph_)[0]))
            if np.linalg.norm(v_given - np.array(v_)) > 1e-9 * max(np.linalg.norm(v_given), 1e-300):
                add('warning', 'physics.bodyVelocity', 'the initial velocity has a component along a fixed direction of the body: that component is ignored')
            if np.linalg.norm(w_given - w_kept) > 1e-9 * max(np.linalg.norm(w_given), 1e-300):
                add('warning', 'physics.bodyAngularVelocity', 'the initial angular velocity has a component about a fixed axis of the body: that component is ignored')
        if ph_.get('bodyRestraints'):
            n_move_ = sum(bool(ph_.get(x, True)) for x in ('bodyFreeX', 'bodyFreeY', 'bodyFreeZ'))
            n_turn_ = sum(bool(ph_.get(x, True)) for x in ('bodyTurnX', 'bodyTurnY', 'bodyTurnZ'))
            vals_ = {x: float(ph_.get(x, 0) or 0) for x in ('bodySpringStiffness', 'bodySpringDamping', 'bodySpringRestLength', 'bodyDamper',
                                                             'bodyTurnSpringStiffness', 'bodyTurnSpringDamping', 'bodyTurnDamper')}
            for x, v in vals_.items():
                if v < 0:
                    add('error', 'physics.' + x, 'springs and dampers: %s must not be negative' % x)
            if not any(v > 0 for k_, v in vals_.items() if k_ != 'bodySpringRestLength'):
                add('warning', 'physics.bodyRestraints', 'springs and dampers are switched on but all of them are 0: none is written')
            if (vals_['bodySpringStiffness'] > 0 or vals_['bodyDamper'] > 0) and n_move_ == 0:
                add('warning', 'physics.bodySpringStiffness', 'the body has no free translation: the spring and the translational damper have no effect'
                    + (' on its translation; the spring only exerts a moment (its attachment point is off the centre of mass)' if vals_['bodySpringStiffness'] > 0 and ph_.get('bodySpringAttach') is not None else ''))
            if (vals_['bodyTurnSpringStiffness'] > 0 or vals_['bodyTurnDamper'] > 0) and n_turn_ == 0:
                add('warning', 'physics.bodyTurnSpringStiffness', 'the body has no free rotation: the torsional spring and the rotational damper have no effect')
        if int(ctx.m['numerics'].get('outerCorrectors', 1)) < 2:
            add('warning', 'numerics.outerCorrectors', 'flow-driven body: use 2 or more outer correctors per time step (a '
                                                       'light body in a dense fluid needs more); otherwise the motion and the '
                                                       'flow are not converged with each other')
        rx_ = automatic.body_relaxation(ctx)
        if rx_['ratio'] is not None and rx_['value'] * (1 + automatic.FELT * rx_['ratio']) > 1.8:
            add('warning', 'physics.bodyRelax', 'the added mass is about %.2g times the mass of the body: with a relaxation of %s the corrections within a '
                                                'time step converge poorly or diverge; 0 (automatic) uses %s' % (rx_['ratio'], num(rx_['value']), num(rx_['auto'])))
        if ph_.get('bodyRemesh', True) and not (ctx.case / 'system' / 'meshDict').exists():
            add('warning', 'physics.bodyRemesh', 'remeshing during motion is not possible: the case was not meshed here (no system/meshDict). The '
                                                 'motion of the body is then limited by the deformation of the mesh (about 50 degrees of rotation)')
        if not ph_.get('bodyRemesh', True):
            add('warning', 'physics.bodyRemesh', 'remeshing during motion is off: the motion of the body is limited by the deformation '
                                                 'of the mesh (about 50 degrees of rotation; translation of about the difference '
                                                 'between the two distances); the run fails beyond that')
    if ctx.moved_body:
        ph_ = ctx.ph
        walls_ = [q['name'] for q in ctx.patches if roles[q['name']] == 'wall']
        if ctx.iterating:
            add('error', 'physics.time', 'a moving body needs a transient run')
        if ctx.compressible:
            add('error', 'physics.flow', 'a body defined by its walls is currently available for incompressible flow only' + px.instead(ctx, 'motion'))
        if ctx.m['physics'].get('bodyMotion'):
            add('error', 'physics.bodyMotion', 'a prescribed motion together with a flow-driven body is not available: switch one of them off')
        if not [n for n in ph_.get('rotationPatches', []) if n in walls_]:
            add('error', 'physics.rotationPatches', 'choose the walls of the moving body')
        if ph_.get('rotationMotion', 'steady') == 'free':
            add('error', 'physics.rotationMotion', 'flow-driven rotation of a body defined by its walls is set with "Flow-driven body (6-DoF, DFBI)": switch that on instead')
        mo_ = moved_body_motion(ph_)
        if mo_['omega'] == 0 and mo_['amplitude'] * mo_['frequency'] == 0 and mag(mo_['velocity']) == 0 and mag(mo_['travelAmplitude']) * mo_['travelFrequency'] == 0:
            add('warning', 'physics.rotationRpm', 'the body has no prescribed motion: neither rotation nor translation')
        step_ = float(ph_.get('remeshInterval', 0) or 0)
        if step_ > 0:
            dt_ = float(ctx.m['run'].get('deltaT', 0) or 0)
            if not ctx.m['run'].get('adjustTimeStep') and dt_ > 0 and abs(step_ / dt_ - round(step_ / dt_)) > 1e-6:
                add('error', 'physics.remeshInterval', 'with a fixed time step the mesh can only be replaced after a whole number of '
                                                       'steps: the interval must be a multiple of the time step (%s s)' % num(dt_))
            missing_ = [time_name(t) for t in remesh_times(ctx.m)
                        if not (ctx.case / 'constant' / 'meshes' / time_name(t) / 'polyMesh' / 'owner').exists()]
            if missing_:
                add('error', 'physics.remeshInterval', 'the replacement meshes for the later body positions have not been generated yet (%d of %d missing, '
                                                       'the first for time %s): run tools/solver/remesh.py meshes <case>' % (len(missing_), len(remesh_times(ctx.m)), missing_[0]))
        else:
            add('warning', 'physics.remeshInterval', 'mesh replacement is off: the motion of the body is limited by the deformation of the '
                                                     'mesh (about the thickness of the cells around it); specify an interval for larger motion')
    if ctx.sliding:
        if ctx.iterating:
            add('error', 'physics.time', 'a sliding mesh needs a transient run (for a steady solution use the rotating frame)')
        if ctx.compressible:
            add('error', 'physics.flow', 'the sliding mesh is currently available for incompressible flow only' + px.instead(ctx, 'motion', ', which rotates a cell zone'))
        if ctx.ph['rotationZone'] not in ctx.zones:
            add('error', 'physics.rotationZone', 'a sliding mesh needs a rotating cell zone: choose the zone of the rotating region')
        if not any(q['type'] == 'nonConformalCyclic' for q in ctx.patches):
            add('error', 'physics.rotationMethod', 'the mesh has no sliding interface: mesh the rotating region and the rest '
                'separately and join them with tools/solver/sliding.py')
        if not any(bvalues(ctx, q).get('motion') == 'frame' for q in ctx.patches if roles[q['name']] == 'wall'):
            add('warning', 'boundaries', 'no wall is set to "Moves with the rotating region": the walls inside the region need this wall motion')
    if ctx.frame_everywhere:
        walls_ =[q['name'] for q in ctx.patches if roles[q['name']] == 'wall']
        if walls_ and not any(bvalues(ctx, q).get('motion') == 'frame' for q in ctx.patches if roles[q['name']] == 'wall'):
            add('warning', 'boundaries', 'the rotating frame covers the whole mesh but no wall rotates with it: blades and hub need the wall '
                                         'motion "Moves with the rotating frame" (select them in the view or the list, Ctrl adds to the '
                                         'selection, and set it for all at once)')
    if ctx.ph['rotation'] and mag(ctx.ph['rotationAxis']) == 0:
        add('error', 'physics.rotationAxis', 'the rotation axis has zero length')
    for prefix_, on_ in (('rotation', ctx.ph['rotation']), ('body', ctx.body)):
        raw_ = ctx.m['physics']
        if on_ and raw_.get(prefix_ + 'Axes', 'global') == 'body':
            e_ = axes_matrix(raw_.get(prefix_ + 'AxesX', [1, 0, 0]), raw_.get(prefix_ + 'AxesY', [0, 1, 0]))[1]
            if e_:
                add('error', 'physics.%sAxesX' % prefix_, 'the body-fixed coordinate system: ' + e_)
    if ctx.free_rotation:
        if float(ctx.ph.get('rotationInertia', 0)) <= 0:
            add('error', 'physics.rotationInertia', 'a flow-driven region needs a moment of inertia about its axis (kg m2) above zero')
        if not any(bvalues(ctx, q).get('motion') == 'frame' for q in ctx.patches if roles[q['name']] == 'wall'):
            add('error', 'boundaries', 'a flow-driven region is driven by the fluid forces on its walls: set them to "Moves with the rotating region"')
        if int(ctx.m['numerics'].get('outerCorrectors', 1)) < 2:
            add('warning', 'numerics.outerCorrectors', 'a body driven by the flow: use 2 or more outer correctors per time step '
                                                       '(a light body in a dense fluid needs more), otherwise the motion and '
                                                       'the flow are not converged with each other')
    if ctx.oscillating:
        a = unit(ctx.ph['rotationAxis']) if mag(ctx.ph['rotationAxis']) > 0 else [0, 0, 0]
        if sum(1 for x in a if abs(x) > 1e-9) > 1:
            add('error', 'physics.rotationAxis', 'an oscillating region can only rotate about x, y or z: align the axis with one of them')
        if float(ctx.ph['rotationAmplitude']) <= 0 or float(ctx.ph['rotationFrequency']) <= 0:
            add('error', 'physics.rotationAmplitude', 'the oscillation needs an amplitude (degrees) and a frequency (Hz) above zero')
    elif ctx.ph['rotation'] and float(ctx.ph['rotationRpm']) == 0 and not ctx.free_rotation and not ctx.moved_body:
        add('warning', 'physics.rotationRpm', 'rotation is on but the speed is 0 rpm')
    if shock_in_time(model) and model['run'].get('adjustTimeStep') and float(model['run'].get('maxCo') or 0) > 0.5:
        add('risk', 'run.maxCo', 'the supersonic solver takes explicit time steps: above a Courant number of 0.5 the run usually diverges. 0.2 is recommended')
    if shock_in_time(model) and model['run'].get('adjustTimeStep') and any(p['type'] == 'wedge' for p in ctx.patches):
        # (its Courant number sums the sound through all faces of a cell; a jet with cells of 0.2 mm ran at a mean of 0.002)
        add('warning', 'run.adjustTimeStep', 'on an axisymmetric wedge the supersonic solver chooses a time step much smaller than needed (20 to 60 times, observed for a jet): '
                                             'it also takes into account the two wedge planes, which are close together near the axis. A fixed step is much faster: 0.2 x the '
                                             'cell size / (speed + speed of sound)')
    if ctx.turb['kind'] == 'LES' and ctx.iterating:
        add('risk', 'physics.time', 'LES and DES models are intended for transient runs: a steady run does not resolve the large eddies')
    for p in ctx.patches:
        b, r = bvalues(ctx, p), roles[p['name']]
        if ctx.absolute:
            for key in ('p', 'p0'):
                if key in b and float(b[key]) <= 0:
                    add('error', 'boundaries.%s.%s' % (p['name'], key), '%s: compressible flow needs an absolute pressure above zero' % p['name'])
        if r == 'wall' and b.get('motion') == 'rotating' and mag(b['axis']) == 0:
            add('error', 'boundaries.%s.axis' % p['name'], '%s: the rotation axis has zero length' % p['name'])
    if ctx.steady and ctx.compressible and any(r == 'totalPressureInlet' for r in roles.values()) and mag(model['initial']['U']) == 0:
        add('warning', 'physics.time', 'a steady compressible run with a total-pressure inlet usually fails when started from rest; choose pseudo-time marching (or specify an initial velocity)')
    if ctx.compressible and mag(model['initial']['U']) == 0 and any(
            roles[p['name']] == 'totalPressureInlet' and bvalues(ctx, p)['direction'] == 'vector' for p in ctx.patches):
        add('warning', 'initial.U', 'a total-pressure inlet with a specified direction needs an initial velocity for compressible flow (Initial conditions, Velocity); from rest the run fails in the first steps')
    q = ctx.quality.get('maxNonOrtho')
    if q is not None and q > 85:
        add('warning', 'numerics', 'the mesh has non-orthogonality up to %.0f degrees; expect a difficult startup (use Robust accuracy first)' % q)
    if q is not None and q > 75 and not ctx.iterating and not ctx.density_based:
        n_ = model['numerics']
        if int(n_['outerCorrectors']) < 2 or min(float(n_.get('stepRelaxU', 1)), float(n_.get('stepRelaxP', 1))) >= 1:
            add('warning', 'numerics.outerCorrectors', 'non-orthogonality up to %.0f degrees: if this transient run diverges in a few cells, use 5 or more outer '
                                                       'correctors and an outer-corrector relaxation of 0.7 for velocity' % q)
    if model['monitors']['forcePatches'] and model['monitors'].get('coefficients'):
        if mag(model['monitors']['dragDirection']) == 0:
            add('error', 'monitors.dragDirection', 'the drag direction has zero length')
        reference_issue = ctx.force_reference()[3]
        if reference_issue:
            add('warning', *reference_issue)
    for it in monitor_items(ctx):
        if it['kind'] in ('force', 'surface') and not it['patches']:
            add('warning', 'monitors.items.%s.patches' % it['id'],
                'monitor "%s" has no %s selected: it records nothing' % (it['name'], 'walls' if it['kind'] == 'force' else 'patches'))
    scene_problems(ctx, add)
    try:
        wall_treatment_problems(ctx, add)
    except Exception:                               # noqa: BLE001  (an estimate only: never in the way of a setup)
        pass
    run_ = ctx.m['run']
    if ctx.iterating and not (run_.get('staged') or run_.get('sweep')) and int(run_['iterations']) % max(1, int(run_['writeEvery'])):
        # (OpenFOAM saves only at the save interval: a run that ends between two saves loses its last iterations)
        add('warning', 'run.writeEvery', 'the run ends at iteration %d, which is not a multiple of "save results every" (%d): the '
            'iterations after the last save are not saved' % (int(run_['iterations']), int(run_['writeEvery'])))
    stage_problems(ctx, add)
    px.standard_problems(ctx, roles, add)
    if model.get('extras'):
        import extras
        extras.problems(ctx, add)
        out = extras.answered(ctx, out)
    return out


def generate(case, model):
    """All case files as {relative path: text}. Raises SetupError when a patch has no condition."""
    ctx = Ctx(case, model)
    errs = [p['message'] for p in problems(case, model) if p['level'] == 'error']
    if errs:
        raise SetupError('; '.join(errs))
    files = {}
    for f in ctx.fields:
        files['0/' + f] = field_file(ctx, f)
    files['constant/momentumTransport'] = momentum_transport(ctx)
    if ctx.vof:
        files['constant/phaseProperties'] = phase_properties(ctx)
        files['constant/physicalProperties.' + ctx.phase1] = phase_physical_properties(ctx, 1)
        files['constant/physicalProperties.' + ctx.phase2] = phase_physical_properties(ctx, 2)
        files['constant/g'] = gravity_file(ctx)
        files['constant/hRef'] = reference_height_file(ctx)
    else:
        files['constant/physicalProperties'] = physical_properties(ctx)
    if ctx.rotating:
        files['constant/MRFProperties'] = mrf_properties(ctx)
    if ctx.sliding or ctx.body or ctx.moved_body:
        files['constant/dynamicMeshDict'] = dynamic_mesh_dict(ctx)
    if ctx.moved_body:
        files['0/pointMotionU'] = point_motion_u(ctx)
    if (ctx.free_rotation or ctx.body) and int(openfoam_version()) < 14:
        files['0/pointDisplacement'] = point_displacement(ctx)
    if frame_work(ctx) or px.gather(ctx, 'fv_models'):
        files['constant/fvModels'] = fv_models(ctx)
    files['system/controlDict'] = control_dict(ctx)
    files['system/fvSchemes'] = fv_schemes(ctx)
    files['system/fvSolution'] = fv_solution(ctx)
    files['system/decomposeParDict'] = decompose_dict(ctx)
    if ctx.vof:
        files['system/setFieldsDict'] = set_fields_dict(ctx)
    if ctx.compressible or px.gather(ctx, 'fv_constraints'):
        files['system/fvConstraints'] = fv_constraints(ctx)
    px.each(ctx, 'files', files)                    # what the modules of tools/solver/physics add, change or take out
    if ctx.fluid_region:
        # the fluid's files in its region's folders (0/fluid, constant/fluid, system/fluid); system/fvSchemes and
        # fvSolution stay at the top as well, for the tools that read the case's own mesh
        fr = ctx.fluid_region
        moved = {}
        for name, text in files.items():
            top, _, rest = name.partition('/')
            if name in ('system/controlDict', 'system/decomposeParDict'):
                moved[name] = text
            elif top in ('0', 'constant', 'system'):
                moved['%s/%s/%s' % (top, fr, rest)] = text.replace('location    "%s"' % top, 'location    "%s/%s"' % (top, fr))
                if top == 'system':
                    moved[name] = text
            else:
                moved[name] = text
        files = moved
        files['system/%s/decomposeParDict' % fr] = files['system/decomposeParDict'].replace('location    "system"', 'location    "system/%s"' % fr)
    for r in ctx.regions:
        files.update(solid_files(ctx, r))
        files['system/%s/decomposeParDict' % r] = files['system/decomposeParDict'].replace('location    "system"', 'location    "system/%s"' % r)
    px.each(ctx, 'region_files', files)             # (the same once the files of every region are in their folders)
    if model.get('extras'):
        # what was added beyond the form ("More models and settings"): it wins over the form
        import extras
        try:
            files = extras.merge(ctx, files)
        except extras.ExtrasError as e:
            raise SetupError(str(e))
    for name in model.get('manualFiles', []):
        files.pop(name, None)
    return files


def fluid_region_files(case, files):
    """The paths of a named fluid region's files (generate) as they would stand for the unnamed region: those that
    a write for the named region leaves stale at the top."""
    fr = named_fluid(case)
    if not fr:
        return []
    out = []
    for name in files:
        parts = name.split('/')
        if len(parts) >= 3 and parts[1] == fr and parts[0] in ('0', 'constant'):
            out.append('/'.join([parts[0]] + parts[2:]))
    return out


def link_fluid_region(case):
    """For a case whose fluid runs as a named region: constant/<fluid> holds links to the case's own mesh (and the
    non-conformal couples' faces), and the solids' couples name that region as their neighbour."""
    case = Path(case)
    fr = named_fluid(case)
    if not fr:
        return False
    d = case / 'constant' / fr
    d.mkdir(exist_ok=True)
    for name in ('polyMesh', 'fvMesh'):
        if (case / 'constant' / name).exists() and not (d / name).exists():
            os.symlink(os.path.join('..', name), d / name)
    for r in read_regions(case):
        b = case / 'constant' / r / 'polyMesh' / 'boundary'
        text = b.read_text(errors='replace')
        new = re.sub(r'(\bneighbourRegion\s+)region0(\s*;)', lambda m: m.group(1) + fr + m.group(2), text)
        if new != text:
            b.write_text(new)
    return True


def patch_type_changes(case, model):
    """{patch: (type now, type needed)} for patches whose role needs another mesh patch type."""
    ctx = Ctx(case, model)
    out = {}
    for p in ctx.patches:
        want = ROLE_PATCH_TYPE.get(ctx.role(p))
        if want is None or p['type'] == want:
            continue
        if is_coupled(p) and want == 'wall':
            continue                                # a wall shared with a solid keeps its mapped type
        out[p['name']] = (p['type'], want)
    return out


def set_patch_types(case, changes):
    """Rewrite the type of the given patches in constant/polyMesh/boundary (and drop their inGroups)."""
    if not changes:
        return
    f = Path(case) / 'constant' / 'polyMesh' / 'boundary'
    text = f.read_text(errors='replace')
    for name, (_, want) in changes.items():
        m = re.search(r'(^|\n)(\s*)' + re.escape(name) + r'\s*\{[^{}]*\}', text)
        if not m:
            raise SetupError('patch %s not found in polyMesh/boundary' % name)
        block = m.group(0)
        new = re.sub(r'\btype\s+\w+\s*;', 'type            %s;' % want, block, count=1)
        new = re.sub(r'\n\s*inGroups[^;]*;', '', new)
        text = text[:m.start()] + new + text[m.end():]
    f.write_text(text)


def match_patch_types(boundary, wanted):
    """Give the patches of a polyMesh/boundary file the types in wanted {name: type} where they differ (and drop the
    inGroups of those changed). -> the names changed. For the meshes a run switches to (constant/meshes/<time>):
    they come from the mesher with the types of the surface, the case's own mesh has those of its boundary
    conditions."""
    f = Path(boundary)
    text = f.read_text(errors='replace')
    changed = []
    for name, want in wanted.items():
        m = re.search(r'(^|\n)(\s*)' + re.escape(name) + r'\s*\{[^{}]*\}', text)
        if not m:
            continue
        block = m.group(0)
        have = re.search(r'\btype\s+(\w+)\s*;', block)
        if not have or have.group(1) == want:
            continue
        new = re.sub(r'\btype\s+\w+\s*;', 'type            %s;' % want, block, count=1)
        new = re.sub(r'\n\s*inGroups[^;]*;', '', new)
        text = text[:m.start()] + new + text[m.end():]
        changed.append(name)
    if changed:
        f.write_text(text)
    return changed


def stale_files(case, model, files=None):
    """Files a previous setup wrote that this one does not use (fields of another model). Only the setup's own: see
    foreign_files for the others. files: those this setup writes, where the caller has them (names of a flow of
    tools/solver/physics can be another flow's too)."""
    known = CF.record(case)
    return [n for n in unused_files(case, model, files) if CF.written_by_setup(case, n, known)]


def foreign_files(case, model, files=None):
    """Files this setup does not use and did not write: they stay, and OpenFOAM may read them."""
    known = CF.record(case)
    return [n for n in unused_files(case, model, files) if not CF.written_by_setup(case, n, known)]


def unused_files(case, model, files=None):
    """Files of another setup, whoever wrote it, that this one does not use."""
    if model.get('keep'):
        return []
    ctx = Ctx(case, model)
    case = Path(case)
    out = []
    known = set(DIMENSIONS) | {'p'}
    # what a setup for two fluids wrote (it alone writes constant/phaseProperties)
    was_vof = (case / 'constant' / 'phaseProperties').exists()
    for f in sorted((case / '0').glob('*')) if (case / '0').is_dir() else []:
        if f.is_file() and f.name in known and f.name not in ctx.fields:
            out.append('0/' + f.name)
        elif f.is_file() and (ctx.vof or was_vof) and (f.name == 'p_rgh' or f.name.startswith('alpha.')) and f.name not in ctx.fields:
            out.append('0/' + f.name)
    if was_vof or ctx.vof:
        kept = {'constant/physicalProperties.' + ctx.phase1, 'constant/physicalProperties.' + ctx.phase2} if ctx.vof else set()
        for f in sorted((case / 'constant').glob('physicalProperties.*')):
            if f.is_file() and 'constant/' + f.name not in kept:
                out.append('constant/' + f.name)
        for name in ('constant/phaseProperties', 'constant/g', 'constant/hRef', 'system/setFieldsDict'):
            if not ctx.vof and (case / name).exists():
                out.append(name)
        if ctx.vof and (case / 'constant' / 'physicalProperties').exists():
            out.append('constant/physicalProperties')
    for name, used in (('constant/MRFProperties', ctx.rotating), ('constant/dynamicMeshDict', ctx.sliding or ctx.body or ctx.moved_body),
                       ('0/pointMotionU', ctx.moved_body),
                       ('0/pointDisplacement', (ctx.free_rotation or ctx.body) and int(openfoam_version()) < 14),
                       ('system/fvConstraints', ctx.compressible),
                       ('constant/fvModels', ctx.rotating and ctx.compressible and not ctx.density_based)):
        if (case / name).exists() and not used:
            out.append(name)
    # what the modules of tools/solver/physics leave behind; some of their files have the names of another flow's
    out += [n for n in px.left_over(ctx) if n not in out]
    out += [n for n in px.gather_list(ctx, 'old_files') if (case / n).is_file() and n not in out]
    if out and files is None:
        files = generate(case, model)
    out = [n for n in out if n not in files]
    if model.get('extras') or model.get('extraFiles'):
        import extras
        out = extras.stale(ctx, out)
    return [n for n in out if n not in model.get('manualFiles', [])]


def review(case, model):
    """What write() would do: each file as new / changed / same, patch types to change, files to remove."""
    case = Path(case)
    if model.get('keep'):
        return {'files': [], 'patchTypes': {}, 'remove': [], 'foreign': [], 'byHand': [], 'manual': [], 'keep': True}
    files = generate(case, model)
    rows = []
    known = CF.record(case)
    for name, text in files.items():
        f = case / name
        state = 'new' if not f.exists() else ('same' if f.read_text(errors='replace') == text else 'changed')
        rows.append({'file': name, 'state': state})
    remove = [n for n in stale_files(case, model, files) if n not in files]
    # what a person wrote or changed since the last write: replaced or removed all the same, and said so
    hand = [r['file'] for r in rows if r['state'] == 'changed'] + remove
    return {'files': rows, 'patchTypes': {k: list(v) for k, v in patch_type_changes(case, model).items()},
            'remove': remove, 'foreign': foreign_files(case, model, files), 'manual': list(model.get('manualFiles', [])),
            'byHand': [n for n in hand if not CF.untouched(case, n, known)] if known is not None else
                      [n for n in hand if not CF.has_our_head(case / n)]}


def write(case, model):
    """Write the case files. Copies of what is replaced or removed stay in .solver/before (casefiles.py)."""
    case = Path(case)
    if model.get('keep'):                           # the case as it is: the form writes nothing
        save(case, model)
        return review(case, model)
    px.put_back(case, model)
    files = generate(case, model)
    r = review(case, model)
    remove = list(r['remove'])
    if link_fluid_region(case):
        # the fluid's files of an earlier write for the unnamed region would lie beside the region's: removed
        for name in fluid_region_files(case, files):
            f = case / name
            if f.is_file() and name not in files and name not in remove:
                remove.append(name)
    changes = patch_type_changes(case, model)
    r['kept'] = CF.put(case, files, remove, 'Write files', keep=CF.record(case) is None and CF.not_ours(case),
                       extra=(['constant/polyMesh/boundary'] if changes else []) + [n for n in px.gather_list(Ctx(case, model), 'mesh_files') if not changes or n != 'constant/polyMesh/boundary'])
    set_patch_types(case, changes)
    # the meshes the run switches to (a body moved by its walls) take the same patch types
    wanted = {q['name']: q['type'] for q in read_patches(case)}
    for b in sorted((case / 'constant' / 'meshes').glob('*/polyMesh/boundary')) if (case / 'constant' / 'meshes').is_dir() else []:
        match_patch_types(b, wanted)
    if model.get('extras') or model.get('extraFiles'):
        import extras
        model = extras.recorded(case, model, files)
    save(case, model)
    px.each(Ctx(case, model), 'written')
    return r


# -------------------------------------------------------------------- form --
def section(sections, name):
    """The section of the form with this id (physics, fluid, rotation, initial, numerics, run, monitors, scenes)."""
    return next(s for s in sections if s['id'] == name)


def insert_section(sections, after, new):
    """Put a new section {'id', 'title', 'fields'} behind the one named; the page draws it there. (Several phases take the
    standard section "rotation" out of the form: behind the one before it then.)"""
    standard = ('physics', 'fluid', 'rotation', 'initial', 'numerics', 'run', 'monitors', 'scenes')
    while after in standard[1:] and all(s['id'] != after for s in sections):
        after = standard[standard.index(after) - 1]
    sections.insert(sections.index(section(sections, after)) + 1, new)


def drop_fields(sec, *paths):
    """Take fields out of a section by their paths (one that is not there: nothing happens)."""
    sec['fields'] = [f for f in sec['fields'] if f.get('path') not in paths]


def _field(path, label, type, value, **kw):
    d = {'path': path, 'label': label, 'type': type, 'value': value}
    d.update({k: v for k, v in kw.items() if v is not None})
    if 'help' not in d and type != 'info' and path in FIELD_HELP:
        d['help'] = FIELD_HELP[path]
    return d


def surface_step_problems(ctx, add):
    """The warning that the time step may grow past what surface tension allows."""
    allowed = automatic.capillary_step(ctx)
    if allowed:
        fixed, limit = not ctx.m['run'].get('adjustTimeStep', True), automatic.longest_step(ctx)
        # (a step within 10 % of it is a matter of rounding)
        if (fixed and float(ctx.m['run']['deltaT']) > 1.1 * allowed) or (not fixed and (limit is None or limit > 1.1 * allowed)):
            add('warning', 'run.deltaT' if fixed else 'run.surfaceStep', 'the time step may exceed the capillary time-step limit of this mesh (%.2g s): the motion of drops, bubbles and capillary waves is then underpredicted. %s' % (allowed,
                'Use a smaller time step, or adaptive time stepping' if fixed else 'Choose "Capillary time-step limit", or specify a smaller value'))


def surface_step_fields(ctx):
    """With a free surface: the longest time step, held to what surface tension allows on this mesh."""
    run, allowed, out = ctx.m['run'], automatic.capillary_step(ctx), []
    if run['adjustTimeStep']:
        how = run.get('surfaceStep', 'tension')
        out.append(_field('run.surfaceStep', 'Maximum time step', 'choice', how,
                          options=[['tension', 'Capillary time-step limit'], ['given', 'User-defined'], ['free', 'No limit (Courant numbers only)']],
                          help='Surface tension creates capillary waves that must be resolved in time. In slow flow the Courant numbers alone allow too large a time '
                               'step: a rising bubble was then 10 % too slow, with this limit 2.5 %. The capillary limit uses half of the value allowed by the small '
                               'cells of the mesh. It increases the number of time steps on a fine mesh: without small drops, bubbles or capillary rise "No limit" is often sufficient.'))
        if how == 'given':
            out.append(_field('run.maxDeltaT', 'Maximum time step value', 'number', run.get('maxDeltaT', 1e-4), unit='s', min=1e-15))
    if allowed:
        limit = automatic.longest_step(ctx)
        small, whole = automatic.cell_sizes(ctx.case)
        refined = px.ask(ctx, 'smallest_cell')
        if refined and refined < small:
            small, whole = refined, None
        # (cells sliced by a wall can be far smaller than those of the grid: which of the two sets the step is worth knowing)
        rest = '. The small cells are cut cells or wall layers; the finest regular cells (%.3g mm) allow %.2g s' % (1000 * whole, allowed * (whole / small) ** 1.5) \
            if whole and whole > 1.3 * small else ''
        out.append(_field(None, 'Capillary time-step limit', 'info', ('steps up to %.2g s on the ' + ('refined cells' if refined == small else 'small cells of this mesh') + ' (%.3g mm)%s%s')
                          % (allowed, 1000 * small, '; limited to %.2g s' % limit if limit else '', rest)))
    return out


def form(case, model):
    """What a client shows: sections of fields (with the current values and only the fields
    that apply), the boundaries, the problems and a few derived numbers."""
    ctx = Ctx(case, model)
    ph, ini, nm, run, mon = model['physics'], model['initial'], model['numerics'], model['run'], model['monitors']
    comp = ctx.compressible
    pres_unit = 'Pa abs' if ctx.absolute else 'Pa gauge'
    sections = []

    physics = [
        _field('physics.flow', 'Flow type', 'choice', ph['flow'], options=[['incompressible', 'Incompressible (constant density)'], ['compressible', 'Compressible gas (with energy)'],
                                                                   ['supersonic', 'Supersonic gas, shock capturing (density-based)'],
                                                                   ['vof', 'Two-phase flow with a free surface (VOF)']] + px.flow_options(),
               help='Incompressible: liquids, and gases below about Mach 0.3. Compressible: also solves for density and temperature, up to transonic flow. Supersonic: density-based solver with shock-capturing fluxes (shockFluid) for flow with shocks; inviscid, laminar or turbulent. Two fluids with a free surface: water and air (or any two immiscible fluids), each incompressible, with gravity and surface tension (OpenFOAM\'s incompressibleVoF); transient only. Selecting it sets the run to transient and laminar.' + px.flow_help()),
        _field('physics.time', 'Time', 'choice', ph['time'], options=[o for o in [['steady', 'Steady'], ['pseudo', 'Steady, pseudo-time marching (robust startup)'], ['transient', 'Transient']]
                                                                       if o[0] in (px.times(ctx) or (o[0],)) or o[0] == ph['time']],
               help='Steady iterates to one converged state. Pseudo-time marching reaches the same state with a local time step in every cell: slower per iteration, but robust for difficult startups (pressure-driven inlets, compressible flow from rest). Transient is time-accurate.'),
        _field('physics.inviscid', 'Inviscid (Euler equations, slip walls)', 'bool', bool(ph.get('inviscid'))) if ph['flow'] == 'supersonic' else None,
        _field('physics.turbulence', 'Turbulence', 'choice', ph['turbulence'],
               # (the transition models are for one fluid, k-kL-omega for one of constant density: see transition_problems)
               options=[[k, v['label']] for k, v in TURBULENCE.items() if k == ph['turbulence'] or not v.get('own')
                        or not (ctx.vof or k == 'kkLOmega' and ctx.compressible)],
               help='k-omega SST is the general-purpose choice. The two transition models predict laminar-turbulent transition of the boundary '
                    'layer (model-scale propellers and wings, Reynolds numbers up to about a million); they need the first cell centre below '
                    'y+ 4. SST with transition tolerates a layer growth ratio of 1.24, k-kL-omega needs 1.1. LES and DES models need a '
                    'transient run and a fine mesh.'),
    ]
    if ctx.transition:
        held = held_turbulence(ctx)
        physics.append(_field('physics.holdTurbulence', 'Sustain ambient turbulence', 'bool', bool(ph.get('holdTurbulence', True)),
                              help='Turbulence specified at an inlet decays before it reaches the body, and transition depends on the '
                                   'turbulence level there. When sustained, the intensity and eddy viscosity ratio at the body are those '
                                   'specified at the inlet. Off: the turbulence decays.'))
        if held:
            physics.append(_field(None, 'Sustained values', 'info', '%s = %.3g m2/s2, omega = %.3g 1/s' % (('kt' if ctx.model_name == 'kkLOmega' else 'k',) + held)))
    if comp and not ctx.density_based:
        physics.append(_field('physics.densityLaw', 'Density', 'choice', ph.get('densityLaw', 'perfectGas'),
                              options=[['perfectGas', 'Perfect gas'], ['constant', 'Constant (liquid)']],
                              help='Perfect gas: density from pressure and temperature. Constant: a liquid with heat transfer (water cooling, conjugate heat transfer); only pressure differences then matter.'))
    if comp and not ctx.liquid:
        physics.append(_field('physics.transonic', 'Transonic or supersonic regions', 'bool', bool(ph['transonic']),
                              help='Switch on when the local Mach number reaches about 0.8 or more.'))
    if ctx.vof:
        physics.append(_field('physics.gravity', 'Gravity', 'vector', ph.get('gravity', [0.0, 0.0, -9.81]), unit='m/s2',
                              help='Its direction also defines the vertical: the fill level and the pressure reference height are measured against gravity (for 0 0 -9.81: the z coordinate).'))
    physics += px.addition_fields(ctx, _field)
    sections.append({'id': 'physics', 'title': 'Physics', 'fields': [f for f in physics if f]})

    fluid = [_field('physics.fluid', 'Fluid', 'choice', ph['fluid'], options=[[k, v['label']] for k, v in FLUIDS.items()],
                    help='Selecting a fluid sets the properties below; if one of them is changed, the fluid becomes Custom.')]
    if ctx.vof:
        fluid = []
        for i, what in ((1, 'the phase whose volume fraction is solved (alpha = 1: only this fluid), normally the liquid'), (2, 'the other phase, normally the gas')):
            fluid += [
                _field('physics.phase%d' % i, 'Fluid %d: name' % i, 'text', ph.get('phase%d' % i),
                       help='Fluid %d is %s. The name may contain letters, digits and _; it is used in file names, e.g. alpha.%s.' % (i, what, ph.get('phase1'))),
                _field('physics.phase%dFluid' % i, 'Fluid %d' % i, 'choice', ph.get('phase%dFluid' % i, 'custom'),
                       options=[[k, v['label']] for k, v in FLUIDS.items()],
                       help='Selecting a fluid sets its density and viscosity; if either is changed, the fluid becomes Custom.'),
                _field('physics.rho%d' % i, 'Fluid %d: density' % i, 'number', ph.get('rho%d' % i), unit='kg/m3', min=0),
                _field('physics.mu%d' % i, 'Fluid %d: dynamic viscosity' % i, 'number', ph.get('mu%d' % i), unit='Pa s', min=0),
            ]
        fluid += [
            _field('physics.sigma', 'Surface tension coefficient', 'number', ph.get('sigma', 0.07), unit='N/m', min=0,
                   help='Water and air about 0.07 N/m at 20 C; 0 switches it off. It is relevant where the radius of curvature of the surface is a few millimetres or less (drops, capillary rise, small bubbles).'),
            _field(None, 'Derived', 'info', 'density ratio %.4g; kinematic viscosities %.3g and %.3g m2/s'
                   % (ctx.rho1 / ctx.rho2 if ctx.rho2 > 0 else float('inf'), ctx.mu1 / ctx.rho1 if ctx.rho1 > 0 else 0, ctx.mu2 / ctx.rho2 if ctx.rho2 > 0 else 0)),
        ]
    elif comp:
        fluid += [
            *([_field('physics.rho', 'Density', 'number', ph['rho'], unit='kg/m3', min=0)] if ctx.liquid else []),
            _field('physics.molWeight', 'Molar mass', 'number', ph['molWeight'], unit='kg/kmol', min=0),
            _field('physics.Cp', 'Specific heat Cp', 'number', ph['Cp'], unit='J/(kg K)', min=0),
            None if ctx.liquid else _field('physics.viscosityLaw', 'Viscosity', 'choice', ph['viscosityLaw'], options=[['constant', 'Constant'], ['sutherland', 'Sutherland\'s law (air, temperature-dependent)']]),
        ]
        fluid = [x for x in fluid if x]
        if ctx.liquid or ph['viscosityLaw'] == 'constant':   # (a liquid is always written with a constant viscosity)
            fluid += [_field('physics.mu', 'Dynamic viscosity', 'number', ph['mu'], unit='Pa s', min=0),
                      _field('physics.Pr', 'Prandtl number', 'number', ph['Pr'], unit='-', min=0)]
        fluid.append(_field(None, 'Derived', 'info', 'kinematic viscosity = %.3g m2/s, conductivity = %.3g W/(m K)'
                            % (ctx.nu, ctx.mu * ctx.Cp / ctx.Pr if ctx.Pr > 0 else 0) if ctx.liquid else
                            'gas constant R = %.1f J/(kg K), gamma = %.3f' % (ctx.Rgas, ctx.gamma)))
    else:
        fluid += [
            _field('physics.rho', 'Density', 'number', ph['rho'], unit='kg/m3', min=0),
            _field('physics.mu', 'Dynamic viscosity', 'number', ph['mu'], unit='Pa s', min=0),
            _field(None, 'Derived', 'info', 'kinematic viscosity = %.3g m2/s' % ctx.nu),
        ]
    sections.append({'id': 'fluid', 'title': 'Fluids' if ctx.vof else 'Fluid', 'fields': fluid})

    for r in ctx.regions:
        v = solid_values(ctx, r)
        base = 'solids.%s.' % r
        fs = [
            _field(None, 'Mesh', 'info', '%d cells, conformal interface with the fluid (%s)' % (
                region_cells(case, r), ', '.join(q['name'] for q in ctx.patches if q.get('neighbourRegion') == r) or 'no shared wall found')),
            _field(base + 'material', 'Material', 'choice', v['material'], options=[[k, m['label']] for k, m in SOLIDS.items()],
                   help='Selecting a material sets the properties below; if one of them is changed, the material becomes Custom.'),
            _field(base + 'rho', 'Density', 'number', v['rho'], unit='kg/m3', min=0),
            _field(base + 'Cp', 'Specific heat', 'number', v['Cp'], unit='J/(kg K)', min=0),
            _field(base + 'kappa', 'Thermal conductivity', 'number', v['kappa'], unit='W/(m K)', min=0),
            _field(None, 'Derived', 'info', 'thermal diffusivity = %.3g m2/s' % (float(v['kappa']) / max(float(v['rho']) * float(v['Cp']), 1e-300))),
            _field(base + 'T', 'Initial temperature', 'number', v['T'], unit='K', min=0),
        ]
        for q in read_patches(case, r):
            if is_coupled(q) or q['type'] in CONSTRAINT_TYPES:
                continue
            b = dict({'thermal': 'adiabatic', 'T': 300.0, 'h': 10.0, 'Ta': 300.0, 'q': 0.0}, **v['boundaries'].get(q['name'], {}))
            pb = base + 'boundaries.%s.' % q['name']
            fs.append(_field(pb + 'thermal', 'Surface ' + q['name'], 'choice', b['thermal'],
                             options=[['adiabatic', 'Adiabatic'], ['temperature', 'Fixed temperature'],
                                      ['convection', 'Convection to ambient'], ['flux', 'Heat flux']],
                             help='Outer surface %s of the solid (%d faces).' % (q['name'], q['faces'])))
            if b['thermal'] == 'temperature':
                fs.append(_field(pb + 'T', 'Temperature', 'number', b['T'], unit='K', min=0))
            elif b['thermal'] == 'convection':
                fs.append(_field(pb + 'h', 'Heat transfer coefficient', 'number', b['h'], unit='W/(m2 K)', min=0))
                fs.append(_field(pb + 'Ta', 'Ambient temperature', 'number', b['Ta'], unit='K', min=0))
            elif b['thermal'] == 'flux':
                fs.append(_field(pb + 'q', 'Heat flux into the solid', 'number', b['q'], unit='W/m2'))
        sections.append({'id': 'solid_' + r, 'title': 'Solid: ' + r, 'fields': fs})

    def axes_fields(prefix, what):
        # the axes the motion's numbers are given in; the body's coordinate system shows only when chosen
        chosen = ph.get(prefix + 'Axes', 'global')
        out = [_field('physics.%sAxes' % prefix, 'Coordinate system', 'choice', chosen,
                      options=[['global', 'Global (model axes)'], ['body', 'Body-fixed (local coordinate system)']], help=what)]
        if chosen == 'body':
            out += [
                _field('physics.%sAxesOrigin' % prefix, 'Body-fixed system: origin', 'vector', ph.get(prefix + 'AxesOrigin', [0.0, 0.0, 0.0]), unit='m',
                       help='Initial position of the origin of the body-fixed coordinate system in the model.'),
                _field('physics.%sAxesX' % prefix, 'Body-fixed system: x axis', 'vector', ph.get(prefix + 'AxesX', [1.0, 0.0, 0.0]),
                       help='Initial direction of the body-fixed x axis in the model. The vector is normalised.'),
                _field('physics.%sAxesY' % prefix, 'Body-fixed system: x-y plane direction', 'vector', ph.get(prefix + 'AxesY', [0.0, 1.0, 0.0]),
                       help='A second direction that defines the body-fixed y axis: it is made orthogonal to x, and z completes the right-handed system (x cross y).'),
            ]
        return out

    rot_axes_help = ('The axis point and the axis direction are given along x, y, z of the model, or in a body-fixed coordinate system defined by its origin in the model, its x axis and a second '
                     'direction for its y axis. Useful for an inclined shaft: the rotation axis is then simply an axis of the body-fixed system.')
    rot_body = ph.get('rotationAxes', 'global') == 'body'
    rot_in = ' (body-fixed)' if rot_body else ''
    walls_rbm = [q['name'] for q in ctx.patches if ctx.role(q) == 'wall']
    # (named after the method chosen: a rotating frame is no rigid-body motion, the mesh stands still)
    rot_label = ('Prescribed motion (RBM)' if not ph['rotation'] else
                 {'frame': 'Rotation (rotating frame, MRF)', 'slidingMesh': 'Prescribed motion (RBM: sliding mesh)',
                  'walls': 'Prescribed motion (RBM: body defined by its walls)'}.get(ph.get('rotationMethod', 'frame'), 'Prescribed motion (RBM)'))
    rot = [_field('physics.rotation', rot_label, 'bool', bool(ph['rotation']),
                  help='Prescribed motion. A rotor: either a frame that rotates with it (frozen rotor, steady) or a region of the mesh that rotates (sliding mesh, transient); blades and hub are then walls that move with it, casing walls stay stationary. Or a body defined by its walls that rotates and translates, without limit: the surrounding mesh moves with it and is replaced by a new one at set times.')]
    relax_fields = []
    if ctx.body or ctx.free_rotation:
        rx = automatic.body_relaxation(ctx)
        relax_fields = [
            _field('physics.bodyRelax', 'Relaxation of the body\'s acceleration', 'number', ph.get('bodyRelax', 0.0), min=0, max=1,
                   help='Under-relaxation factor for the acceleration in each correction within a time step. 0: automatic. For a light body in a dense fluid the added '
                        'mass is significant, and with too high a factor the corrections oscillate or diverge. The optimum is about 1 / (1 + 0.5 x added mass / mass of '
                        'the body); 0.9 is typical for a heavy body.' + ('' if ctx.body else ' For a rotating part: added moment of inertia / moment of inertia.')),
            _field(None, 'Relaxation used', 'info', '%s%s' % (num(rx['value']), '' if rx['ratio'] is None else ': the added mass is about %.2g times the mass of the body' % rx['ratio']))]
    if ph['rotation']:
        zones = [['all', 'Whole domain']] + [[z, 'Cell zone ' + z] for z in ctx.zones]
        rot += [
            _field('physics.rotationMethod', 'Method', 'choice', ph.get('rotationMethod', 'frame'),
                   options=[['frame', 'Rotating frame (MRF, frozen rotor)'], ['slidingMesh', 'Sliding mesh (rotating region)'],
                            ['walls', 'Body defined by its walls (rotation and translation; moving mesh with remeshing)']],
                   help='Rotating frame: the mesh is stationary and the Coriolis and centrifugal terms are added in the zone; steady runs, one blade position. Sliding mesh: the cells of the zone rotate and exchange flow with the rest through a sliding interface; transient, incompressible. The mesh must consist of two regions joined by tools/solver/sliding.py.'),
            (_field('physics.rotationPatches', 'Walls of the body', 'patches', [n for n in ph.get('rotationPatches', []) if n in walls_rbm], options=walls_rbm,
                    help='The walls that form the body. They move with it; no further wall settings are needed. Keep the body away from the other boundaries: the mesh between them absorbs the motion.')
             if ctx.moved_body else
             _field('physics.rotationZone', 'Rotating zone', 'choice', ph['rotationZone'] if ph['rotationZone'] in [z[0] for z in zones] else 'all', options=zones)),
            *axes_fields('rotation', rot_axes_help),
            _field('physics.rotationOrigin', 'Axis point' + rot_in, 'vector', ph['rotationOrigin'], unit='m'),
            _field('physics.rotationAxis', 'Axis direction' + rot_in, 'vector', ph['rotationAxis']),
        ]
        walls_osc = ctx.moved_body and ph.get('rotationMotion', 'steady') == 'oscillating'
        if ctx.moved_body:
            rot.append(_field('physics.rotationMotion', 'Motion', 'choice', ph.get('rotationMotion', 'steady') if ph.get('rotationMotion', 'steady') != 'free' else 'steady',
                              options=[['steady', 'Steady: constant rotational speed and constant translation velocity'],
                                       ['oscillating', 'Oscillating: rotation and translation about the initial position (plus a constant translation velocity)']],
                              help='Steady: angle = speed x time, displacement = velocity x time. Oscillating: angle = amplitude x sin(2 pi frequency x time), displacement = velocity x time + translation amplitude x sin(2 pi translation frequency x time): a pitching and heaving foil, a valve.'))
        if ctx.sliding:
            rot.append(_field('physics.rotationMotion', 'Motion', 'choice', ph.get('rotationMotion', 'steady'),
                              options=[['steady', 'Constant rotational speed'], ['oscillating', 'Oscillating rotation'],
                                       ['free', 'Flow-driven rotation (1 DoF)']],
                              help='Oscillating: the region rotates about the axis by the angle amplitude x sin(2 pi frequency x time): a valve, a rudder, a pitching foil. The axis must be along x, y or z. Flow-driven: the region and its walls are a rigid body on a fixed axis, accelerated or decelerated by the fluid torque: a turbine wheel, a wind turbine, a flow meter.'))
        if ctx.free_rotation:
            rot += [
                _field('physics.rotationInertia', 'Moment of inertia', 'number', ph.get('rotationInertia', 0.01), unit='kg m2', min=0,
                       help='Moment of inertia of the rotating body about the axis.'),
                _field('physics.rotationRpm', 'Initial rotational speed', 'number', ph['rotationRpm'], unit='rpm',
                       help='0 starts from rest. Positive is counter-clockwise when viewed from the tip of the axis vector.'),
                _field('physics.rotationDamping', 'Load torque coefficient', 'number', ph.get('rotationDamping', 0.0), unit='N m s/rad', min=0,
                       help='Braking torque proportional to the speed (a generator, friction): torque = coefficient x angular velocity. 0: no load.'),
                *relax_fields,
            ]
        elif ctx.oscillating or walls_osc:
            rot += [
                _field('physics.rotationAmplitude', 'Rotation amplitude', 'number', ph.get('rotationAmplitude', 10.0), unit='deg', min=0,
                       help='Maximum angle to either side.'),
                _field('physics.rotationFrequency', 'Oscillation frequency', 'number', ph.get('rotationFrequency', 1.0), unit='Hz', min=0),
            ]
        else:
            rot.append(_field('physics.rotationRpm', 'Rotational speed', 'number', ph['rotationRpm'], unit='rpm',
                              help='Positive is counter-clockwise when viewed from the tip of the axis vector.'))
        if ctx.moved_body:
            made = [t for t in remesh_times(model) if (Path(case) / 'constant' / 'meshes' / time_name(t) / 'polyMesh' / 'owner').exists()]
            rot.append(_field('physics.rotationTravel', 'Translation velocity' + rot_in, 'vector', ph.get('rotationTravel', [0.0, 0.0, 0.0]), unit='m/s',
                              help='Constant velocity of the body and of its axis point. Its direction is fixed in space.'))
            if walls_osc:
                rot += [
                    _field('physics.rotationTravelAmplitude', 'Oscillating translation: amplitude' + rot_in, 'vector', ph.get('rotationTravelAmplitude', [0.0, 0.0, 0.0]), unit='m'),
                    _field('physics.rotationTravelFrequency', 'Oscillating translation: frequency', 'number', ph.get('rotationTravelFrequency', 0.0), unit='Hz', min=0),
                ]
            rot += [
                _field('physics.remeshInterval', 'Mesh replacement interval', 'number', ph.get('remeshInterval', 0.0), unit='s', min=0,
                       help='Between two replacements the mesh around the body deforms; it can absorb a motion of about the thickness of the cells around the body. At each interval the mesh is replaced by one generated beforehand for the body position at that time, and the solution is mapped onto it. 0: never (small motions). The meshes are generated by tools/solver/remesh.py meshes <case> (the mesher runs once per time).'),
                _field(None, 'Replacement meshes', 'info',
                       ('%d of %d generated' % (len(made), len(remesh_times(model)))) if remesh_times(model) else 'none needed',
                       action='remesh' if len(made) < len(remesh_times(model)) else None, actionLabel='Generate meshes',
                       help='The mesher runs once for each mesh replacement, with the body at its position at that time. The meshes go to constant/meshes/<time>.'),
            ]
    # a body moved by the flow (DFBI): its fields show only when it is ticked
    walls_all = [q['name'] for q in ctx.patches if ctx.role(q) == 'wall']
    couple = any(q['type'] == 'nonConformalCyclic' for q in ctx.patches) and bool(ctx.zones)
    rot.append(_field('physics.bodyMotion', 'Flow-driven body (6-DoF, DFBI)', 'bool', bool(ph.get('bodyMotion')),
                      help='Rigid body moved by the fluid forces on its walls: up to six degrees of freedom (translation along x, y, z and rotation about x, y, z), each of which can be fixed. Transient, incompressible. Requires the walls of the body, its mass, centre of mass and inertia matrix.'))
    if ph.get('bodyMotion'):
        kinds = [['walls', 'Body defined by its walls (moving and deforming mesh)']] + (
            [['zone', 'Region inside a sliding interface (rotation about a fixed axis)']] if couple or ph.get('bodyKind') == 'zone' else [])
        rot.append(_field('physics.bodyKind', 'Moving part', 'choice', ph.get('bodyKind', 'walls'), options=kinds,
                          help='A body defined by its walls can translate and rotate in all its free directions as far as the deforming mesh allows (moderate motion). A region inside a sliding interface rotates without limit about one fixed axis.'))
        if ph.get('bodyKind', 'walls') == 'zone':
            zones = [[z, 'Cell zone ' + z] for z in ctx.zones]
            rot += [
                _field('physics.rotationZone', 'Rotating zone', 'choice', ph['rotationZone'] if ph['rotationZone'] in ctx.zones else (ctx.zones[0] if ctx.zones else ''), options=zones),
                *axes_fields('rotation', rot_axes_help),
                _field('physics.rotationOrigin', 'Axis point' + rot_in, 'vector', ph['rotationOrigin'], unit='m'),
                _field('physics.rotationAxis', 'Axis direction' + rot_in, 'vector', ph['rotationAxis']),
                _field('physics.rotationInertia', 'Moment of inertia about the axis', 'number', ph.get('rotationInertia', 0.01), unit='kg m2', min=0),
                _field('physics.rotationRpm', 'Initial rotational speed', 'number', ph['rotationRpm'], unit='rpm', help='0 starts from rest.'),
                _field('physics.rotationDamping', 'Load torque coefficient', 'number', ph.get('rotationDamping', 0.0), unit='N m s/rad', min=0,
                       help='Braking torque proportional to the speed: torque = coefficient x angular velocity. 0: no load.'),
                *relax_fields,
                _field(None, 'Walls', 'info', 'set the walls of the region to "Moves with the rotating region" (Boundaries)'),
            ]
        else:
            b_body = ph.get('bodyAxes', 'global') == 'body'
            b_in = ' (body-fixed)' if b_body else ''
            b_ax = 'the body-fixed ' if b_body else ''
            rot += [
                _field('physics.bodyPatches', 'Walls of the body', 'patches', [n for n in ph.get('bodyPatches', []) if n in walls_all], options=walls_all,
                       help='The walls that form the body. They move with it; no further wall settings are needed.'),
                _field('physics.bodyDensity', 'Density of the body', 'number', ph.get('bodyDensity', 0.0), unit='kg/m3', min=0,
                       help='Density of the body\'s material: the mass, centre of mass and inertia matrix are computed from the volume enclosed by its walls in the mesh (homogeneous body) and entered below. 0: the values below are user-defined. Changing one of them manually resets this to 0.'),
                *axes_fields('body', 'The centre of mass, the inertia matrix, the free directions and the initial velocities are given along x, y, z of the model, '
                                     'or in a body-fixed coordinate system (as a CAD system reports the mass properties of a part) defined by its origin in the '
                                     'model, its x axis and a second direction for its y axis. The acceleration on the body (gravity) is always along the model\'s axes.'),
                _field('physics.bodyMass', 'Mass', 'number', ph.get('bodyMass', 1.0), unit='kg', min=0),
                _field('physics.bodyCentre', 'Centre of mass' + b_in, 'vector', ph.get('bodyCentre', [0.0, 0.0, 0.0]), unit='m'),
                _field('physics.bodyInertia', 'Moments of inertia Ixx, Iyy, Izz' + b_in, 'vector', ph.get('bodyInertia', [1.0, 1.0, 1.0]), unit='kg m2',
                       help='The inertia matrix about the centre of mass, in the directions x, y, z of ' + ('the body-fixed system' if b_body else 'the model')
                            + ': the three moments here, the three products below.'),
                _field('physics.bodyInertiaProducts', 'Products of inertia Ixy, Ixz, Iyz', 'vector', ph.get('bodyInertiaProducts', [0.0, 0.0, 0.0]), unit='kg m2',
                       help='Off-diagonal entries of the inertia matrix, with the sign they have in the matrix (for a body symmetric about the coordinate planes: 0).'),
                _field('physics.bodyFreeX', 'Free translation along ' + b_ax + 'x', 'bool', bool(ph.get('bodyFreeX', True))),
                _field('physics.bodyFreeY', 'Free translation along ' + b_ax + 'y', 'bool', bool(ph.get('bodyFreeY', True))),
                _field('physics.bodyFreeZ', 'Free translation along ' + b_ax + 'z', 'bool', bool(ph.get('bodyFreeZ', True))),
                _field('physics.bodyTurnX', 'Free rotation about ' + b_ax + 'x', 'bool', bool(ph.get('bodyTurnX', True))),
                _field('physics.bodyTurnY', 'Free rotation about ' + b_ax + 'y', 'bool', bool(ph.get('bodyTurnY', True))),
                _field('physics.bodyTurnZ', 'Free rotation about ' + b_ax + 'z', 'bool', bool(ph.get('bodyTurnZ', True)),
                       help='Rotation is about the centre of mass. One axis free, all three, or none; two is not available. Directions given along the model axes '
                            'are fixed in space. In the body-fixed system the free translation axes rotate with the body (a body free along its own x keeps '
                            'moving along its own x as it rotates): a compiled add-on solver handles this (tools/solver/openfoam).'),
                _field('physics.bodyVelocity', 'Initial velocity' + b_in, 'vector', ph.get('bodyVelocity', [0.0, 0.0, 0.0]), unit='m/s'),
                _field('physics.bodyAngularVelocity', 'Initial angular velocity' + b_in, 'vector', ph.get('bodyAngularVelocity', [0.0, 0.0, 0.0]), unit='rad/s'),
                _field('physics.bodyGravity', 'Body acceleration (model axes)' if b_body else 'Body acceleration', 'vector', ph.get('bodyGravity', [0.0, 0.0, 0.0]), unit='m/s2',
                       help='Gravity on the body\'s mass, for example 0 0 -9.81. The flow is solved without gravity, so it exerts no buoyancy on the body: for a body in a liquid specify weight minus buoyancy as an acceleration (g times 1 minus fluid density over body density).'),
                _field('physics.bodyRestraints', 'Springs and dampers', 'bool', bool(ph.get('bodyRestraints')),
                       help='Restrain the body with a linear spring (a mooring, a suspension), damp its translation or rotation, or restore it towards '
                            'its initial orientation with a torsional spring. Each is off at 0.'),
                *(body_restraint_fields(ph, b_in) if ph.get('bodyRestraints') else []),
                *relax_fields,
                _field('physics.bodyRemesh', 'Remeshing during motion', 'bool', bool(ph.get('bodyRemesh', True)),
                       help='The mesh between the two distances below deforms as the body moves and becomes invalid at about 50 degrees of rotation (measured: non-orthogonality 45 degrees at the start, 61 after 35 degrees, 76 after 53, then the run fails). With remeshing the run pauses automatically in time, a new mesh is generated for the current body position, the solution is mapped onto it and the run continues: the motion is unlimited. The case must have been meshed here.'),
                *([_field('physics.bodyRemeshAngle', 'Remesh after a rotation of', 'number', ph.get('bodyRemeshAngle', 25.0), unit='deg', min=0,
                          help=('Where a nearby boundary reduces the deforming region, this limit is scaled in proportion (now %s degrees): remeshing is '
                                'more frequent near a wall.' % num(round(body_remesh_limits(ph, body_band(ctx))[0], 3)))
                          if body_band(ctx)['drawn'] else None),
                   _field('physics.bodyRemeshTravel', 'Remesh after a translation of', 'number', ph.get('bodyRemeshTravel', 0.0), unit='m', min=0,
                          help='0: half the width of the deforming region between the two distances (%s m). Rotation and translation are combined: a body that does both is remeshed before either limit is reached (at about 0.7 of each when both contribute equally).%s'
                          % (num(body_remesh_limits(ph, body_band(ctx))[1]),
                             ' Where a nearby boundary reduces the deforming region, the translation is limited to half its remaining width, whatever is '
                             'specified here, and the angle limit is scaled in proportion: remeshing is more frequent near a wall.' if body_band(ctx)['drawn'] else ''))]
                  if ph.get('bodyRemesh', True) else []),
                _field('physics.bodyTest', 'Motion preview without fluid forces', 'bool', bool(ph.get('bodyTest')),
                       help='The fluid forces on the body are neglected and only the acceleration above moves it: a check of the motion, its limits and the surrounding mesh before the coupled run.'),
                *([_field(None, 'Continues from', 'info', 'the body position at %s s, on a mesh generated for it (tools/solver/remesh.py continue)' % num(ph['bodyState'].get('time', 0)))]
                  if ph.get('bodyState') else []),
                _field('physics.bodyInner', 'Mesh motion: inner distance', 'number', ph.get('bodyInner', 0.0), unit='m', min=0,
                       help='Cells closer to the body than this move rigidly with it: the boundary-layer mesh should lie within this distance.'),
                _field('physics.bodyOuter', 'Mesh motion: outer distance', 'number', ph.get('bodyOuter', 0.0), unit='m', min=0,
                       help='Beyond this distance the mesh is stationary; between the two distances it deforms. The wider this deforming region, the further the body can move before the cells '
                            'degrade. It must end before any other boundary: where another boundary (one the body does not touch) is closer, the outer distance is reduced to %g of its distance '
                            'from the body, measured at every new mesh.' % BAND_SHARE),
                *([_field(None, 'Reduced deforming region', 'info', body_band_text(body_band(ctx)),
                          help='Remeshing is more frequent near a wall: the limits follow the thinner deforming region, here %s degrees of rotation and %s m of '
                               'translation (the angle in proportion to its remaining width, the translation half of it), so that the safety margin is unchanged.'
                               % tuple(num(round(x, 4)) for x in body_remesh_limits(ph, body_band(ctx))))] if body_band(ctx)['drawn'] else []),
            ]
    sections.append({'id': 'rotation', 'title': 'Motion', 'fields': rot})

    tv = ctx.turbulence_values()
    initial = [
        _field('initial.U', 'Velocity', 'vector', ini['U'], unit='m/s'),
        _field('initial.p', 'Pressure', 'number', ini['p'], unit=pres_unit),
    ] + ([_field('initial.T', 'Temperature', 'number', ini['T'], unit='K', min=0)] if comp else [])
    speed_help = 'Sets the scale for force coefficients.'
    if ctx.turbulent:
        speed_help = 'Sets the scale for force coefficients and the initial turbulence.'
    initial.append(_field('initial.referenceSpeed', 'Reference speed', 'number', ini['referenceSpeed'], unit='m/s', min=0,
                          help=speed_help + ' Set 0 to use the highest initial velocity, inlet velocity or free stream.'))
    if ctx.turbulent:
        initial += [
            _field('initial.intensity', 'Turbulence intensity', 'number', ini['intensity'], unit='-', min=0),
            _field('initial.viscosityRatio', 'Eddy viscosity ratio', 'number', ini['viscosityRatio'], unit='-', min=0),
            _field(None, 'Initial turbulence fields', 'info', ', '.join('%s = %.3g' % (f, tv[f]) for f in ctx.tfields) or 'no turbulence fields'),
        ]
    if ctx.vof:
        initial = [initial[0], _field('initial.p', 'Pressure at the reference height', 'number', ini['p'], unit=pres_unit,
                                      help='In a closed domain the pressure is fixed at this value in the highest cell.')] + initial[2:]
        initial += vof_initial_fields(ctx)
    else:
        initial.append(_field('initial.potentialFlow', 'Start from a potential-flow solution', 'bool', bool(ini['potentialFlow']),
                              help='Solves an inviscid potential flow first, so that the run starts from a velocity field that already follows the geometry. It is an initial condition, not a result: its pressure is inaccurate on curved walls. With a rotating frame it is solved to a tighter tolerance and only the velocity is used: the pressure of an inviscid flow around sharp blade edges is far too low as an initial condition.'))
    sources = start_sources(case)
    chosen = str(ini.get('fromCase') or '')
    if sources or chosen:
        initial.append(_field('initial.fromCase', 'Initialise from the result of', 'choice', chosen,
                              options=[['', 'None (use the values above)']] + [[n, '%s (time %s%s)' % (n, t, '' if same else ', another mesh')] for n, t, same in sources]
                              + ([[chosen, chosen + ' (no saved result found)']] if chosen and chosen not in [q[0] for q in sources] else []),
                              help='Another case in the same folder: its latest saved result is the initial solution of a new run here, with the boundary conditions of this setup. From another mesh of the same domain each cell takes the values of the nearest source cell; this is the first step of the run (a minute or two on a mesh of 10 million cells), and the flow then needs some iterations to adapt to the new mesh. A rigid-body-motion run of a propeller starts from its rotating-frame (MRF) result this way: the velocity there is the absolute one, as here. Used when the run starts from time 0 (Start fresh), not when it continues from saved results.'))
    sections.append({'id': 'initial', 'title': 'Initial conditions', 'fields': initial})

    q, tail, ncorr, why = ctx.non_orth(why=True)
    numerics = [
        _field('numerics.accuracy', 'Accuracy', 'choice', nm['accuracy'], options=[['robust', 'Robust (first order)'], ['balanced', 'Balanced (second-order flow, first-order turbulence)'], ['accurate', 'Accurate (second order throughout, low-dissipation velocity scheme: best for drag)']],
               help='Start a difficult case with Robust, then switch to Balanced and continue the run.'),
    ]
    if ctx.density_based:
        # the density-based solver's own settings: face flux, stepping and the implicit step's Courant numbers
        numerics += [
            _field('numerics.densityFlux', 'Convective flux scheme', 'choice', nm.get('densityFlux', 'central'),
                   options=[['central', 'Central (Kurganov; OpenFOAM\'s shockFluid)'], ['ausm', 'AUSM+-up (upwind, all speeds)'], ['hllc', 'HLLC (upwind)'],
                            ['roe', 'Roe (upwind flux-difference splitting, entropy fix)']],
                   help='Numerical flux at each face, computed from the states on its two sides. Central is OpenFOAM\'s own shock-capturing flux: robust for strong shocks, but its dissipation scales with the speed of sound, which smears contacts and boundary layers (laminar flat plate at Mach 0.3: skin friction 50 % high). The upwind fluxes preserve a stationary contact exactly and give the skin friction of the plate to within 1 %. AUSM+-up stays accurate at low Mach (below about 0.3). Roe (Fluent\'s default) and HLLC give the same results on smooth flow and weak shocks and converge faster with implicit steps; Roe is corrected for its known sonic-point and bow-shock failures (entropy fix, a more dissipative flux next to strong shocks). They need the add-on densityFluid (tools/solver/openfoam/build.sh) and take two stages per step.'),
        ]
        if ctx.density_flux == 'ausm':
            numerics.append(_field('numerics.densityMachRef', 'Reference Mach number', 'number', nm.get('densityMachRef', 0.0), min=0,
                                   help='AUSM+-up scales its dissipation at low speed with this number: the free-stream Mach number. 0 takes it from the highest inlet, far-field or initial velocity (and the frame speed at the outermost point of the mesh), not below 0.1: now %.3g.' % density_mach_ref(ctx)))
        if ctx.density_module and not (ctx.rotating or ctx.sliding or getattr(ctx, 'moved_body', False)):
            numerics.append(_field('numerics.densityOpenBoundaries', 'Acoustic boundary treatment', 'choice',
                                   nm.get('densityOpenBoundaries', 'fixed'),
                                   options=[['fixed', 'Reflecting (fixed values)'], ['characteristic', 'Non-reflecting (characteristic; experimental)']],
                                   help='Treatment of acoustic waves at pressure outlets, velocity inlets and total-pressure inlets. Non-reflecting: a wave reaching the boundary leaves the domain (the reflection of a pressure pulse in a duct is 1 to 2 % of its amplitude, against 100 % with fixed values), and the specified pressure, velocity or total conditions are met exactly once the flow is steady, so a steady run converges where fixed values sustain acoustic oscillations in a channel (Mach 0.1 bump: converged in 1900 iterations against never). Reflecting: the standard fixed-value conditions. Not in a rotating frame.'))
        if ctx.pseudo:
            # the implicit step and its automatic Courant number (steady runs only)
            numerics.append(_field('numerics.densityStepping', 'Time integration', 'choice', nm.get('densityStepping', 'explicit'),
                                   options=[['explicit', 'Explicit (OpenFOAM time stepping, Courant number below 1)'], ['implicit', 'Implicit (large steps, automatic Courant number)']],
                                   help='Time integration towards the steady state. Explicit uses small steps (the Courant number below 1) and needs many thousands of iterations. Implicit solves all cells simultaneously and uses steps 20 to 100 times larger, so a steady run converges in hundreds to a few thousand iterations; the solver sets the Courant number itself within the limits below. It also reconstructs the face states with a smooth limiter (Venkatakrishnan), with which the residual falls to round-off where standard limiters stall it at a few per cent (shocks) or a few tenths of a per cent (low speed). Needs the add-on densityFluid (tools/solver/openfoam/build.sh).'))
            if ctx.density_implicit:
                numerics += [
                    _field('numerics.cflStart', 'Initial Courant number', 'number', nm.get('cflStart', 5.0), min=0,
                           help='Courant number of the first iterations. The solver then raises it towards the maximum automatically, as fast as the residual falls, and reduces it when a step is too large (too many cells require too large a change, the residual jumps, rises or stalls, or falls much more slowly than at a lower value). 5 is typical; use a lower value if the initial conditions are far from the solution.'),
                    _field('numerics.cflMin', 'Minimum Courant number', 'number', nm.get('cflMin', 1.0), min=0,
                           help='Lower limit for the Courant number when the solver reduces it. 1 is typical.'),
                    _field('numerics.cflMax', 'Maximum Courant number', 'number', nm.get('cflMax', 100.0), min=0,
                           help='Target of the solver: the higher the value, the fewer iterations to convergence. Where only a lower value is stable, the solver stays there and tries a higher one from time to time. 100 is typical.'),
                    _field('numerics.cflMaxUpdate', 'Maximum change per iteration', 'number', nm.get('cflMaxUpdate', 0.2), min=0, max=0.99,
                           help='Maximum change of density or pressure in a cell per iteration, as a fraction of its value. A larger change is scaled back in that cell, and when more than one cell in a thousand exceeds the limit, the solver lowers the Courant number in proportion; when that many exceed half of the limit, the Courant number is kept constant. 0.2 is recommended; 0 switches the limit off (changes are then limited only to keep density and pressure positive).'),
                ]
    numerics += [
        _field('numerics.gradient', 'Gradient scheme', 'choice', nm.get('gradient', 'auto'), options=[['auto', 'Automatic (now: %s)' % ('least squares' if gradient_choice(ctx) == 'leastSquares' else 'Gauss linear')
                         if nm.get('gradient', 'auto') == 'auto' else 'Automatic'], ['gaussLinear', 'Gauss linear'], ['leastSquares', 'Least squares']],
               help='Gauss linear is only first-order accurate where cells change size or shape (cut cells, refinement steps); least squares stays second order there (airfoil drag error halved on the same mesh). Automatic: least squares for incompressible flow; Gauss linear for compressible flow and for a rotor joined to a stator from two meshed cases (least squares stopped there with a floating-point exception in leastSquaresVectors on the cut-cell propeller). The pressure gradient itself is always Gauss linear.'),
        _field('numerics.gradientLimiter', 'Gradient limiter', 'number', nm.get('gradientLimiter', 1.0), min=0, max=1,
               help='cellLimited coefficient: 1 is full limiting (robust, diffusive), 0 switches the limiter off.'),
        _field('numerics.limiterType', 'Limiter type', 'choice', nm.get('limiterType', 'minmod'),
               options=[['minmod', 'Minmod (OpenFOAM\'s cellLimited)'], ['venkatakrishnan', 'Venkatakrishnan (smooth)']],
               help='Limits the gradients of velocity and turbulence where they would create a new extremum on a face. Minmod '
                    '(OpenFOAM\'s standard cellLimited) clips the gradient at every extremum: robust, but it also flattens '
                    'smooth peaks. Venkatakrishnan (cellLimited<Venkatakrishnan>) limits smoothly and less in smooth flow; it '
                    'is STAR-CCM+\'s default limiter. The pressure gradient is never limited.'),
        *([_field('numerics.nutMaxCoeff', 'Maximum turbulent viscosity ratio', 'number', nm.get('nutMaxCoeff', NUT_MAX), unit='x laminar', min=1,
                  help='OpenFOAM limits the turbulent viscosity to 100,000 times the laminar viscosity in every RAS model. This is far above the values in external '
                       'flow or in machines. In the atmospheric boundary layer the ratio exceeds one million: set 1e8 there, otherwise the turbulence decays.')] if ctx.turb['kind'] == 'RAS' else []),
        _field('numerics.nonOrthCorrectors', 'Non-orthogonal correctors', 'number', nm['nonOrthCorrectors'], min=-1, integer=True,
               help='-1: automatic, from the mesh quality. Additional pressure solves per step that correct for mesh non-orthogonality. A time-marching run (transient or pseudo-time) uses at least one with the automatic setting: it solves the pressure once per step, and without a corrector a spurious pressure spot can form in fine wall layers (2D cylinder at Re 40: drag 20 times too high).'),
        _field('numerics.nonOrthCorrection', 'Non-orthogonal correction', 'choice', nm.get('nonOrthCorrection', 'auto'),
               options=[['auto', 'Automatic (mesh-based, now: %s)' % tail if nm.get('nonOrthCorrection', 'auto') == 'auto' else 'Automatic (mesh-based)'],
                        ['corrected', 'Full (corrected)'], ['limited05', 'Limited, 0.5 (limited corrected 0.5)'],
                        ['limited033', 'Limited, 0.33 (limited corrected 0.33)'], ['uncorrected', 'None (uncorrected)']],
               help='Treatment of non-orthogonal faces in the diffusion terms and the pressure equation. Full is the most accurate and is safe up '
                    'to about 60 degrees. Limited restricts the correction on each face to a half or a third of the orthogonal part: it only acts '
                    'on faces that are non-orthogonal enough to reach the limit, so the rest of the mesh keeps the full correction; use it when a '
                    'run diverges in a few highly non-orthogonal cells (above 70 to 80 degrees). None is the most robust and first-order accurate '
                    'on every non-orthogonal face: for starting a difficult run. Automatic: full below 60 degrees maximum non-orthogonality in '
                    'the mesh check, a half to 75, a third above.'),
        _field(None, 'Automatic (mesh-based)', 'info', ('max non-orthogonality %.0f degrees' % q if q is not None else 'no checkMesh log in the case') + ': %d corrector%s%s, Laplacian "%s"%s' % (ncorr, '' if ncorr == 1 else 's', ' (%s)' % why if why else '', tail, '' if nm.get('nonOrthCorrection', 'auto') == 'auto' else ' (user-defined)')),
    ]
    if ctx.steady:
        gentle = gentle_start(model)
        numerics += [
            _field('numerics.residualTarget', 'Residual convergence criterion', 'number', nm['residualTarget'], min=0),
            _field('numerics.gentleStart', 'Startup ramping', 'choice', nm.get('gentleStart', 'off'),
                   options=[['off', 'Off (factors below)'], ['on', 'On (low under-relaxation factors for the whole run' + (', ramped rotational speed)' if ctx.rotating else ')')]]),
        ]
        if gentle:
            numerics += [
                _field('numerics.gentleRelaxU', 'Under-relaxation, velocity', 'number', nm.get('gentleRelaxU', 0.3), min=0, max=1),
                _field('numerics.gentleRelaxP', 'Under-relaxation, pressure', 'number', nm.get('gentleRelaxP', 0.1), min=0, max=1),
            ] + ([_field('numerics.gentleRelaxTurbulence', 'Under-relaxation, turbulence' + (' and energy' if comp else ''), 'number',
                         nm.get('gentleRelaxTurbulence', 0.4), min=0, max=1)] if (ctx.tfields or comp) else [])
            if ctx.rotating:
                numerics.append(_field('numerics.rotationRamp', 'Rotational speed ramp', 'number', nm.get('rotationRamp', 200), unit='iterations', min=0, integer=True)
                                if rotation_ramp(model) or not comp else
                                _field(None, 'Rotational speed ramp', 'info', 'not available for a gas: the rotating frame runs at full speed from the first iteration (the add-on that adds the '
                                       'work of the frame to the energy equation needs a constant speed)'))
        else:
            numerics += ([_field('numerics.steadyCoupling', 'Pressure-velocity coupling', 'choice', nm.get('steadyCoupling', 'SIMPLE'),
                         options=[['SIMPLE', 'SIMPLE (robust)'], ['SIMPLEC', 'SIMPLEC (fewer iterations)']],
                         help='SIMPLE applies a third of each pressure update and needs thousands of iterations where a wake has to '
                              'develop. SIMPLEC applies all of it: set the velocity and turbulence factors to 0.8 to 0.9 with it. It '
                              'usually converges in a half to a third of the iterations; return to SIMPLE, or to lower factors, if '
                              'the run oscillates or diverges.')] if not comp else []) + [
                _field('numerics.relaxU', 'Under-relaxation, velocity', 'number', nm['relaxU'], min=0, max=1),
            ] + ([] if simplec(model) else [_field('numerics.relaxP', 'Under-relaxation, pressure', 'number', nm['relaxP'], min=0, max=1)]) + ([_field('numerics.relaxTurbulence', 'Under-relaxation, turbulence', 'number', nm['relaxTurbulence'], min=0, max=1)] if ctx.tfields else []) + (
                [_field('numerics.relaxEnergy', 'Under-relaxation, energy', 'number', nm.get('relaxEnergy', 0.0), min=0, max=1)] if comp else [])
        if not comp and not ctx.vof:
            numerics.append(_field('numerics.pressureRelTol', 'Pressure solver relative tolerance', 'number', nm.get('pressureRelTol', 0.01),
                                   min=0, max=0.9, unit='of initial residual'))
    elif ctx.pseudo:
        numerics += ([] if ctx.density_implicit else [      # (the implicit step has its own three numbers)
            _field('numerics.pseudoCo', 'Pseudo-time Courant number', 'number', nm['pseudoCo'], min=0,
                   help='Lower is more robust and slower. 0.3 to 1 is typical.' + ('' if ctx.ph.get('flow') == 'supersonic' else ' This is the initial value of the run.')),
        ]) + ([] if ctx.ph.get('flow') == 'supersonic' else [
            _field('numerics.pseudoCoMax', 'Pseudo-time Courant number after startup', 'number', nm.get('pseudoCoMax', 0.0), min=0,
                   help='0: the Courant number stays constant. Larger than the initial value: after the startup the pseudo-time Courant number is raised to this value (by 2 % per iteration). Starting from rest needs the low value; the rest of the run can converge several times faster with a larger one, but the limit depends on the case, and too large a value does not always make the run diverge: it can converge to a wrong solution. Measured on a venturi: with wall layers and turbulence 5 converged in 1600 iterations where 6000 at 0.5 did not; inviscid, 1.5 converged and 2 reached the solution and then departed from it. Check the mass flow and the forces after the increase.'),
        ] + ([_field('numerics.pseudoRampAfter', 'Raise Courant number after', 'number', nm.get('pseudoRampAfter', 200), unit='iterations', min=1, integer=True)]
             if float(nm.get('pseudoCoMax', 0.0)) > float(nm['pseudoCo']) else [])) + [
            _field('numerics.pressureCorrectors', 'Pressure correctors', 'number', nm['pressureCorrectors'], min=1, integer=True),
        ]
    elif ctx.vof:
        numerics += [
            *passes_fields(ctx, '1 is the standard value for two fluids: the time step is limited by the interface Courant number.'),
            *step_relaxation_fields(ctx),
            _field('numerics.pressureCorrectors', 'Pressure correctors', 'number', nm['pressureCorrectors'], min=1, integer=True, help='3 is the standard value for two fluids (set when the flow type is selected).'),
            _field(None, 'Free surface', 'info', 'phase fraction by MULES with interface compression (vanLeer, 1), 2 corrections per step; '
                   'Euler in time; no momentum predictor (as OpenFOAM\'s damBreak tutorials, 13 and 14)'),
        ]
    else:
        numerics += [
            _field('numerics.timeScheme', 'Time scheme', 'choice', nm['timeScheme'], options=[['Euler', 'Euler (first order, robust)'], ['backward', 'Backward (second order)']]),
            *passes_fields(ctx, 'How often a time step is gone through. 1 is a plain forward step; 2 is more accurate and more stable, and is the least that is '
                                'used in a rotating frame and with the upwind fluxes.' if ctx.density_based else
                           'How often the equations are solved within a time step, so that pressure, velocity and density agree with each other. More than 1 allows larger time steps (Courant number above 1) and is more accurate: with 1 the decay rate of a vortex is 1 to 2 % too low; 3 reduce this error to below 0.5 %.'),
            *step_relaxation_fields(ctx),
        ] + ([] if ctx.density_based else [         # (the density-based solver has no pressure equation)
            _field('numerics.pressureCorrectors', 'Pressure correctors', 'number', nm['pressureCorrectors'], min=1, integer=True),
        ])
    sections.append({'id': 'numerics', 'title': 'Numerics', 'fields': numerics})

    if ctx.iterating:
        steady = automatic.steady_test(case, model)
        runf = [
            _field('run.iterations', 'Iterations', 'number', run['iterations'], min=1, integer=True),
            _field('run.writeEvery', 'Save results every', 'number', run['writeEvery'], unit='iterations', min=1, integer=True),
            _field('run.steadyStop', 'Stop when the monitored values are steady', 'bool', bool(run.get('steadyStop', True)),
                   help='The run also ends, with its results saved, once every monitored force, moment, average pressure, temperature and heat flow rate is constant within the tolerance below. It needs at least one of those monitors (Monitors, below). The flow through the open boundaries counts only where it is a result: with pressures specified at the inlet and the outlet, not with a specified inflow. Residuals often stall before they reach their target although the forces have long converged; this criterion then ends the run.'),
        ] + ([
            _field('run.steadyWindow', 'Steady-state window', 'number', run.get('steadyWindow', 0), unit='iterations', min=0, integer=True,
                   help='0: automatic. 300 is typical; with local pseudo-time stepping (supersonic flow, pseudo-time marching) it grows with the number of '
                        'cells across the mesh over the Courant number: a shock moves by a fraction of a cell per iteration, and over a short span the forces '
                        'look steady while it is still on its way. The run must be at least twice this long.'),
            _field('run.steadyBand', 'Steady-state tolerance', 'number', run.get('steadyBand', 0.0), unit='%', min=0,
                   help='0: automatic, 0.05 %, in supersonic flow 0.03 %. Maximum change over the window, as a percentage of the magnitude of the quantity: of each force coefficient\'s own value where the forces have reference values (Monitors), else of the whole force for its components; of the pressure differences for pressures.'),
        ] + ([
            _field('run.steadyLift', 'Absolute tolerance, lift and moment coefficients', 'number', run.get('steadyLift', 1e-4), min=0,
                   help='Absolute change over the window that also counts as steady for the lift, side-force and moment coefficients: a lift near zero (a symmetric section at 0 degrees) cannot converge to a percentage of its own magnitude.'),
            _field('run.steadyDrag', 'Absolute tolerance, drag coefficient', 'number', run.get('steadyDrag', 1e-5), min=0,
                   help='The same for the drag coefficient (1e-5 is 0.1 drag count).'),
        ] if mon.get('coefficients') and mon.get('forcePatches') else []) + [
            _field(None, 'Steady-state criterion', 'info', 'less than %s %% over %d iterations%s' % (num(steady[1]), steady[0],
                   '' if int(run['iterations']) >= 2 * steady[0] else ': this run is shorter than twice the window and continues to its last iteration')),
        ] if run.get('steadyStop', True) else [])
    else:
        runf = []
        rpm_turn = abs(float(ph.get('rotationRpm') or 0)) if ph.get('rotation') and ph.get('rotationMethod', 'frame') in ('slidingMesh', 'walls') \
            and ph.get('rotationMotion', 'steady') == 'steady' else 0.0
        if rpm_turn > 0:
            # a rotor that really turns: the step from the turn per step, the end from the number of revolutions
            deg, rev = float(run.get('degreesPerStep') or 0), float(run.get('revolutions') or 0)
            runf += [
                _field('run.degreesPerStep', 'Rotation per time step', 'number', deg, unit='deg', min=0,
                       help='Time step expressed as rotor angle: time step = angle / (6 x rpm). 1 to 2 degrees is typical for forces, 0.5 or less for the wake and noise. Setting it fixes the time step (no adaptive time stepping). 0: the time step below is used.'),
                _field('run.revolutions', 'Number of revolutions', 'number', rev, unit='turns', min=0,
                       help='Number of rotor revolutions from time 0: end time = revolutions x 60 / rpm. The forces become periodic after a few revolutions; the propeller coefficients are averaged over the last one. 0: the end time below is used.'),
                _field(None, 'Resulting time step', 'info', '%s s per step, %s steps per revolution, end at %s s (%s revolutions)' % (
                    num(float('%.6g' % float(run['deltaT']))), num(round(360.0 / (6.0 * rpm_turn * float(run['deltaT'])), 1)) if float(run['deltaT']) > 0 else '?',
                    num(float('%.6g' % float(run['endTime']))), num(round(float(run['endTime']) * rpm_turn / 60.0, 3)))),
            ]
        runf += [
            _field('run.endTime', 'End time', 'number', run['endTime'], unit='s', min=0),
            _field('run.deltaT', 'Time step' + (' (first)' if run['adjustTimeStep'] else ''), 'number', run['deltaT'], unit='s', min=0),
            _field('run.adjustTimeStep', 'Adaptive time stepping', 'bool', bool(run['adjustTimeStep'])),
        ] + ([_field('run.maxCo', 'Maximum Courant number', 'number', run['maxCo'], min=0)] if run['adjustTimeStep'] else []) + (
            [_field('run.maxAlphaCo', 'Maximum interface Courant number', 'number', run.get('maxAlphaCo', 1.0), min=0,
                    help='Courant number in the cells that contain the free surface. The time step is limited by both numbers. 1 keeps a sharp interface and is standard (the damBreak tutorials); reduce it (0.2 to 0.5) where surface tension dominates (small drops, capillary rise).')]
            if run['adjustTimeStep'] and ctx.vof else []) + (surface_step_fields(ctx) if ctx.vof else []) + [
            _field('run.writeInterval', 'Save results every', 'number', run['writeInterval'], unit='s', min=0),
        ]
    runf += [
        _field('run.cores', 'Processor cores', 'number', run['cores'], min=1, max=os.cpu_count() or 1, integer=True,
               help='More than 1 splits the mesh and runs in parallel. This machine has %d logical processors%s. Small meshes run fastest on few cores: use about 20 000 cells per core or more.'
               % (os.cpu_count() or 1, '' if (os.cpu_count() or 1) <= physical_cores() else ' (%d physical cores; above that the second thread of each core is used)' % physical_cores())),
        _field('run.keepLast', 'Number of saved results to keep', 'number', run['keepLast'], min=0, integer=True, help='Only the latest ones are kept. 0 keeps all.'),
    ]
    if ctx.iterating:
        runf += stage_form_fields(ctx)
    sections.append({'id': 'run', 'title': 'Run control', 'fields': runf})

    walls = [p['name'] for p in ctx.patches if ctx.role(p) == 'wall']
    all_patches = averaged(ctx.patches)
    monitors = [
        _field('monitors.forcePatches', 'Force and moment on (all selected walls combined)', 'patches', [p for p in mon['forcePatches'] if p in walls], options=walls,
               help='Select the walls of the whole body. Their force Fx, Fy, Fz (N) and moment Mx, My, Mz (N m) are recorded every step, each split into its '
                    'pressure and friction parts. For an individual part (a fin, a nose tip, a base) add a "Force and moment" monitor below.'),
    ]
    if slices.info(ctx.case):
        monitors.insert(0, _field(None, 'Mesh type', 'info', slices.in_words(slices.info(ctx.case))))
    coefficients = bool(mon.get('coefficients'))
    if mon['forcePatches']:
        monitors += [
            _field('monitors.forceOrigin', 'Moment point', 'vector', mon['forceOrigin'], unit='m'),
            _field('monitors.coefficients', 'Plot drag and lift coefficients', 'bool', coefficients,
                   help='Forces and moments are always recorded in newtons and newton metres and can be converted to coefficients afterwards '
                        '(Export CSV in the run monitor). Switch this on to see Cd and Cl during the run: they are computed from the '
                        'recorded forces with the reference values below when the plot is drawn, so changing a reference value does not need a new run.'),
        ]
    default_density = 'the density of Fluid 1' if ctx.vof else ('the setup reference density' if comp else 'the fluid density')
    if mon['forcePatches'] and coefficients:
        monitors += [
            _field('monitors.dragDirection', 'Drag direction', 'vector', mon['dragDirection']),
            _field('monitors.liftDirection', 'Lift direction', 'vector', mon['liftDirection']),
            _field('monitors.referenceArea', 'Reference area', 'number', mon['referenceArea'], unit='m2', min=0),
            _field('monitors.referenceLength', 'Reference length', 'number', mon['referenceLength'], unit='m', min=0),
        ] + slices.reference_fields(ctx, _field)
    if coefficients:
        monitors.append(_field('monitors.referenceDensity', 'Reference density', 'number', mon.get('referenceDensity', 0.0),
                               unit='kg/m3', min=0, help='Sets the density used for force coefficients. Set 0 to use %s (%.4g kg/m³).' % (default_density, ctx.rho)))
    # the further monitors: one block each
    for it in monitor_items(ctx):
        base = 'monitors.items.%s.' % it['id']
        monitors.append(_field(None, MONITOR_KINDS[it['kind']], 'info', '', heading=True, action='monitor-remove:' + it['id'], actionLabel='Remove'))
        monitors.append(_field(base + 'name', 'Name', 'text', it['name'], help='Name of this monitor in the plots and in the exported file.'))
        if it['kind'] == 'force':
            monitors += [
                _field(base + 'patches', 'Walls', 'patches', it['patches'], options=walls,
                       help='The walls of this part. Its force and moment are recorded separately, in addition to the total above.'),
                _field(base + 'origin', 'Moment point', 'vector', it['origin'], unit='m',
                       help='Reference point for the moment of this part (for a fin: its hinge or root).'),
            ]
            continue
        regions = monitor_regions(ctx)
        if it['kind'] != 'surface' and len(regions) > 1:
            monitors.append(_field(base + 'region', 'Region', 'choice', it['region'], options=regions,
                                   help='The fluid, or one of the solids (conjugate heat transfer).'))
        monitors.append(_field(base + 'field', 'Quantity', 'choice', it['field'],
                               options=monitor_field_options(ctx, it['kind'], it['region'])))
        if it['kind'] in MONITOR_OPERATIONS:
            monitors.append(_field(base + 'operation', 'Report type', 'choice', it['operation'], options=MONITOR_OPERATIONS[it['kind']],
                                   help='Average, minimum, maximum or integral over the %s; recorded every step.'
                                        % ('selected patches' if it['kind'] == 'surface' else 'cells of the region')))
        if it['kind'] == 'surface':
            monitors.append(_field(base + 'patches', 'Patches', 'patches', it['patches'], options=all_patches,
                                   help='The patches are combined into one surface.'))
        elif it['kind'] == 'probe':
            monitors.append(_field(base + 'point', 'Point', 'vector', it['point'], unit='m',
                                   help='x y z of the point, in metres. It must lie inside the mesh of the chosen region; the value of the cell that holds it is recorded.'))
    monitors.append(_field(None, 'Add a monitor', 'add', '', options=[[k, v] for k, v in MONITOR_KINDS.items()],
                           help='Force and moment: on a separate group of walls (a fin, a nose tip, the base). Surface value: average, minimum, maximum '
                                'or integral of pressure or temperature over patches. Volume value: the same over the cells of the fluid or of a solid '
                                '(the maximum or mean temperature of a part). Point probe: the value at one point.'))
    monitors += [
        _field('monitors.flowRates', 'Mass flow through inlets and outlets', 'bool', bool(mon['flowRates'])),
        _field('monitors.pressurePatches', 'Average pressure on', 'patches', [n for n in mon.get('pressurePatches', []) if n in all_patches],
               options=all_patches, help='Select patches whose area-averaged pressure is recorded every step (for example an inlet, to follow the pressure drop).'),
    ] + ([_field('monitors.yPlus', 'Wall y+ with each saved result', 'bool', bool(mon['yPlus']))] if ctx.turbulent else [])
    if ctx.vof:
        monitors.append(_field(None, 'Volume of fluid 1', 'info', 'the volume of %s in the domain is recorded every step: it stays constant in a closed domain (a check of mass conservation)' % ctx.phase1))
    sections.append({'id': 'monitors', 'title': 'Monitors', 'fields': monitors})
    # snapshots: the recorded views (set up here or in the Results tab) and a new one
    sections.append({'id': 'scenes', 'title': 'Snapshots (recorded views)', 'fields': scene_form_fields(ctx) + snapshot_form_fields(ctx)})

    # (the modules of tools/solver/physics see the sections once the standard ones are made)
    px.sections(ctx, sections)

    boundaries, words = [], px.ask(ctx, 'role_words') or {}
    for p in ctx.patches:
        role = ctx.role(p)
        b = bvalues(ctx, p)
        fixed = role == 'constraint'
        fields = []
        for f in boundary_fields(ctx, role):
            if f['when'] is not None and not f['when'](b):
                continue
            if is_coupled(p) and f['key'] in ('thermal', 'T'):
                continue                            # its heat is the solid's on the other side
            options = f.get('options')
            if role == 'periodic' and f['key'] == 'partner':
                options = [o for o in options if o[0] != p['name']]
            fields.append(_field('boundaries.%s.%s' % (p['name'], f['key']), f['label'], f['type'], b[f['key']],
                                 unit=f.get('unit'), help=f.get('help'), options=options, min=f.get('min')))
        # (a note and a button under the patch's inputs: not fields, they set nothing)
        extra = {}
        if fixed and p['type'] == 'cyclic':
            fields, extra = jumps.form(ctx, p, _field)
        elif role == 'periodic':
            extra = {'note': 'Not joined yet: the periodic interface is created on the mesh, with the angle and the order of the two sides measured on it.',
                     'action': 'periodic-join:' + p['name'], 'actionLabel': 'Join the periodic sides…'}
        elif role == 'slidingInterface' and p.get('coupleSide') == 'cyclic':
            couple = next((q['name'] for q in ctx.patches if q.get('originalPatch') == p['name'] and q['type'] == 'nonConformalCyclic'), '')
            extra = {'note': 'Joined' + (' by %s' % couple if couple else '') + ': these faces are not covered by the other side; they act as a wall (moving with the frame if it covers the '
                     'whole mesh, otherwise frictionless).'}
        elif role == 'massFlowInlet' and slices.info(ctx.case):
            extra = {'note': 'Mass flow rate of this mesh, not of the full geometry: it is ' + slices.in_words(slices.info(ctx.case)) + '.'}
        boundaries.append({
            'patch': p['name'], 'meshType': p['type'], 'faces': p['faces'], 'role': role,
            'roleLabel': words.get(role, ROLES[role]['label']) + (' (%s)' % p['type'] if fixed else '')
            + (', heat to solid ' + p.get('neighbourRegion', '') if is_coupled(p) else ''), 'colour': ROLES[role]['colour'],
            'fixed': fixed, 'fields': fields, 'coupledTo': p.get('neighbourRegion') if is_coupled(p) else None, **extra,
        })
    offered = px.own_roles(ctx)
    roles = [[k, words.get(k, v['label'])] for k, v in ROLES.items() if k not in ('constraint', 'unassigned') and k in offered]
    probs = problems(case, model)
    return {
        'sections': sections, 'boundaries': boundaries, 'roles': roles, 'problems': probs,
        'cellZones': list(ctx.zones), 'solids': list(ctx.regions), 'solidMaterials': [[k, v['label']] for k, v in SOLIDS.items() if k != 'custom'],
        'ready': not any(p['level'] == 'error' for p in probs),
        'summary': {
            'solver': ctx.solver, 'fields': ctx.fields, 'cells': ctx.quality.get('cells'),
            'bounds': ctx.quality.get('bounds'), 'referenceSpeed': ctx.reference_speed(),
            'pressureUnit': pres_unit, 'saved': is_saved(case),
        },
    }


def vof_initial_fields(ctx):
    """Where the two fluids are at the start: a fill level, and up to VOF_REGIONS regions of one fluid or the other."""
    ini = ctx.m['initial']
    out = [
        _field('initial.fill', 'Initial phase distribution', 'choice', ini.get('fill', 'level'),
               options=[['level', 'Fluid 1 below a fill level'], ['none', 'Fluid 1 only in the regions below']],
               help='Fill level: the domain below that height (against gravity) is initially filled with fluid 1 (%s), the rest with fluid 2 (%s); a cell intersected by the '
                    'level gets the corresponding volume fraction. The regions are applied afterwards, each overwriting the previous ones.' % (ctx.phase1, ctx.phase2)),
    ]
    if ini.get('fill', 'level') == 'level':
        out.append(_field('initial.fillLevel', 'Fill level', 'number', ini.get('fillLevel', 0.0), unit='m',
                          help='Height measured against gravity (for gravity along -z: the z coordinate). It is also the reference height of the pressure: p_rgh is p there.'))
    out.append(_field('initial.regions', 'Number of initial phase regions', 'number', ini.get('regions', 0), min=0, max=VOF_REGIONS, integer=True,
                      help='Boxes, spheres or cylinders filled with fluid 1 or fluid 2: a water column, a drop, a bubble (up to %d).' % VOF_REGIONS))
    for i, r in enumerate(vof_regions(ctx), 1):
        b = 'initial.region%d.' % i
        out += [
            _field(b + 'shape', 'Region %d' % i, 'choice', r['shape'], options=[['box', 'Box'], ['sphere', 'Sphere'], ['cylinder', 'Cylinder']]),
            _field(b + 'fluid', 'Region %d: phase' % i, 'choice', 'phase2' if r.get('fluid') == 'phase2' else 'phase1',
                   options=[['phase1', 'Fluid 1 (%s)' % ctx.phase1], ['phase2', 'Fluid 2 (%s)' % ctx.phase2]]),
        ]
        if r['shape'] == 'box':
            out += [_field(b + 'min', 'Region %d: minimum corner' % i, 'vector', r['min'], unit='m'),
                    _field(b + 'max', 'Region %d: maximum corner' % i, 'vector', r['max'], unit='m')]
        elif r['shape'] == 'sphere':
            out += [_field(b + 'centre', 'Region %d: centre' % i, 'vector', r['centre'], unit='m'),
                    _field(b + 'radius', 'Region %d: radius' % i, 'number', r['radius'], unit='m', min=0)]
        else:
            out += [_field(b + 'point1', 'Region %d: axis start point' % i, 'vector', r['point1'], unit='m'),
                    _field(b + 'point2', 'Region %d: axis end point' % i, 'vector', r['point2'], unit='m'),
                    _field(b + 'radius', 'Region %d: radius' % i, 'number', r['radius'], unit='m', min=0)]
    return out


def _find_field(case, model, path):
    f = form(case, model)
    for s in f['sections']:
        for fld in s['fields']:
            if fld.get('path') == path:
                return fld
    for b in f['boundaries']:
        for fld in b['fields']:
            if fld.get('path') == path:
                return fld
    return None


def _coerce(fld, value):
    t = fld['type']
    if t == 'number':
        try:
            v = float(value)
        except (TypeError, ValueError):
            raise SetupError('%s needs a number' % fld['label'])
        if v != v or v in (float('inf'), float('-inf')):
            raise SetupError('%s needs a finite number' % fld['label'])
        if fld.get('min') is not None and v < fld['min']:
            raise SetupError('%s cannot be below %g' % (fld['label'], fld['min']))
        if fld.get('max') is not None and v > fld['max']:
            raise SetupError('%s cannot be above %g' % (fld['label'], fld['max']))
        return int(round(v)) if fld.get('integer') else v
    if t == 'vector':
        if isinstance(value, str):
            value = re.split(r'[\s,;]+', value.strip().strip('()'))
        try:
            v = [float(x) for x in value]
        except (TypeError, ValueError):
            raise SetupError('%s needs three numbers' % fld['label'])
        if len(v) != 3:
            raise SetupError('%s needs three numbers' % fld['label'])
        return v
    if t == 'bool':
        return value in (True, 1, 'true', 'on', 'yes')
    if t == 'choice':
        if value not in [o[0] for o in fld['options']]:
            raise SetupError('%s: unknown choice %s' % (fld['label'], value))
        return value
    if t == 'patches':
        return [p for p in (value or []) if p in fld['options']]
    if t == 'text':
        return str(value).strip()
    return value


def freestream_from_angle(model, patch):
    """A far field given by speed and angle of attack: its velocity vector, and (if asked) the drag and lift
    directions of the monitors, follow from them."""
    b = model['boundaries'].get(patch) or {}
    if b.get('given') != 'angle':
        return
    V, a = float(b.get('speed', 1.0)), math.radians(float(b.get('alpha', 0.0)))
    c, sn = math.cos(a), math.sin(a)
    c, sn = (0.0 if abs(c) < 1e-15 else c), (0.0 if abs(sn) < 1e-15 else sn)
    xz = b.get('alphaPlane', 'xy') == 'xz'
    b['velocity'] = [V * c, 0.0, V * sn] if xz else [V * c, V * sn, 0.0]
    if b.get('forcesFollow', 'yes') == 'yes':
        model['monitors']['dragDirection'] = [c, 0.0, sn] if xz else [c, sn, 0.0]
        model['monitors']['liftDirection'] = [-sn, 0.0, c] if xz else [-sn, c, 0.0]


def gauge_or_absolute(model, absolute):
    """Move the pressures of the setup across when they come to be counted from vacuum (absolute) or no longer."""
    if absolute and float(model['initial']['p']) <= 0:
        model['initial']['p'] = 101325.0
    if not absolute and float(model['initial']['p']) >= 50000:
        model['initial']['p'] = 0.0
    for b in model['boundaries'].values():
        for key in ('p', 'p0'):
            if key in b:
                if absolute and float(b[key]) < 50000:
                    b[key] = float(b[key]) + 101325.0
                elif not absolute and float(b[key]) >= 50000:
                    b[key] = float(b[key]) - 101325.0


# The largest Courant number a run starts with: usual, and with the density-based solver in real time. Its steps are explicit:
# on a box of 1728 cells 0.5 held and 0.7 broke off when the first pressure wave met the outlet; OpenFOAM's examples take 0.2.
SHOCK_CO = (1.0, 0.2)


def shock_in_time(model):
    return model['physics'].get('flow') == 'supersonic' and model['physics'].get('time') == 'transient'


def set_value(case, model, path, value):
    """Change one value (path as in the form). Returns the new model; the old one is not changed."""
    own = px.set_value(case, model, path, value)    # (a value of a region that is set up as a case of its own)
    if own is not None:
        return own
    model = copy.deepcopy(model)
    parts = path.split('.')
    if parts[0] == 'boundaries' and len(parts) == 3 and parts[2] == 'role':
        names = {p['name']: p for p in read_patches(case)}
        if parts[1] not in names:
            raise SetupError('no patch named %s' % parts[1])
        if value not in ROLES or value in ('constraint',):
            raise SetupError('unknown boundary type %s' % value)
        if names[parts[1]]['type'] in CONSTRAINT_TYPES and names[parts[1]]['type'] not in ('symmetry', 'symmetryPlane'):
            raise SetupError('%s is a %s patch: its condition is defined by the mesh' % (parts[1], names[parts[1]]['type']))
        if is_coupled(names[parts[1]]) and value != 'wall':
            raise SetupError('%s is the wall shared with a solid region: it stays a wall' % parts[1])
        if value == 'periodic' and names[parts[1]].get('coupleSide'):
            raise SetupError('%s is joined already (it holds the uncovered faces of a coupled interface)' % parts[1])
        model['boundaries'].setdefault(parts[1], {})['role'] = value
        if value == 'periodic':
            # the other side: the one named before, else the one whose name pairs with this one; it becomes a periodic
            # side paired with this one
            partner = periodic_partner(Ctx(case, model), parts[1])
            if partner and partner in names and partner != parts[1]:
                model = _pair_periodic(case, model, parts[1], partner)
        back_to_rest(case, model)
        return model
    if parts[0] == 'boundaries' and len(parts) == 3 and parts[2] == 'partner' and value:
        fld = _find_field(case, model, path)
        if fld is None:
            raise SetupError('no setting %s here' % path)
        return _pair_periodic(case, model, parts[1], _coerce(fld, value))
    if path == 'run.stageList':
        # the whole list of stages at once (the assistant): it also switches the staged start on (off for an empty list)
        model['run']['stages'] = stage_list(value)
        model['run']['staged'] = bool(model['run']['stages'])
        return model
    if path == 'numerics.relaxTurbulence' and _find_field(case, model, path) is None and _find_field(case, model, 'numerics.relaxEnergy') is not None:
        path, parts = 'numerics.relaxEnergy', ['numerics', 'relaxEnergy']       # (one factor for both in earlier versions: a laminar run has only the energy)
    if path == 'run.sweepValues' and isinstance(value, (list, tuple)):
        try:
            value = ' '.join('%.10g' % float(x) for x in value)
        except (TypeError, ValueError):
            raise SetupError('the sweep\'s values must be numbers')
    if path in ('monitors.dragDirection', 'monitors.liftDirection', 'monitors.referenceArea', 'monitors.referenceLength',
                'monitors.referenceDensity'):
        # a reference value is given: the coefficients are wanted (their inputs are shown only then)
        model['monitors']['coefficients'] = True
    fld = _find_field(case, model, path)
    if fld is None:
        raise SetupError('no setting %s here' % path)
    v = _coerce(fld, value)
    old_flow = model['physics'].get('flow')
    was_shock = shock_in_time(model)
    was_frame = path in ('physics.rotation', 'physics.rotationMethod', 'physics.rotationZone') and frame_everywhere(case, model)
    node = model
    for k in parts[:-1]:
        node = node.setdefault(k, {})
    node[parts[-1]] = v
    # consequences
    if path in ('physics.rotation', 'physics.rotationMethod', 'physics.rotationZone') and not was_frame and frame_everywhere(case, model):
        walls_turn_with_frame(case, model)
    if path == 'physics.rotationMethod' and v == 'walls':
        # the other way: what the frame set on the walls goes with the frame
        for b in model['boundaries'].values():
            if b.get('motion') == 'frame':
                del b['motion']
    if parts[0] == 'boundaries' and len(parts) == 3 and parts[2] in ('given', 'speed', 'alpha', 'alphaPlane', 'forcesFollow'):
        freestream_from_angle(model, parts[1])
    if path == 'physics.fluid' and v in FLUIDS and v != 'custom':
        for k in ('rho', 'mu', 'Cp', 'Pr', 'molWeight'):
            model['physics'][k] = FLUIDS[v][k]
    elif path in ('physics.rho', 'physics.mu', 'physics.Cp', 'physics.Pr', 'physics.molWeight'):
        model['physics']['fluid'] = 'custom'
    elif path in ('physics.bodyDensity', 'physics.bodyPatches', 'physics.bodyAxes', 'physics.bodyAxesOrigin', 'physics.bodyAxesX',
                  'physics.bodyAxesY') and float(model['physics'].get('bodyDensity', 0) or 0) > 0 \
            and model['physics'].get('bodyPatches'):
        # the mass properties from the body's shape: filled in, to be changed by hand afterwards if need be
        r = body_shape_properties(case, model['physics']['bodyPatches'], float(model['physics']['bodyDensity']))
        if r['open'] > 1e-6:
            raise SetupError('the selected walls do not enclose the body (open by %.2g of their area): the mass properties '
                             'cannot be computed from them; enter them manually, with the density set to 0' % r['open'])
        if model['physics'].get('bodyAxes', 'global') == 'body':
            import numpy as np
            b_, e_ = axes_matrix(model['physics'].get('bodyAxesX', [1, 0, 0]), model['physics'].get('bodyAxesY', [0, 1, 0]))
            if b_ is None:
                raise SetupError('the body-fixed coordinate system: ' + e_)
            i_ = np.array([[r['inertia'][0], r['products'][0], r['products'][1]], [r['products'][0], r['inertia'][1], r['products'][2]],
                           [r['products'][1], r['products'][2], r['inertia'][2]]])
            i_ = b_.T @ i_ @ b_
            r['centre'] = [float(x) for x in b_.T @ (np.array(r['centre']) - np.array([float(x) for x in model['physics'].get('bodyAxesOrigin', [0, 0, 0])]))]
            r['inertia'], r['products'] = [float(i_[0, 0]), float(i_[1, 1]), float(i_[2, 2])], [float(i_[0, 1]), float(i_[0, 2]), float(i_[1, 2])]
        sig = lambda x: float('%.6g' % x)                # noqa: E731
        small = 1e-9 * r['volume'] ** (1.0 / 3.0)
        r['centre'] = [0.0 if abs(x) < small else x for x in r['centre']]
        model['physics'].update(bodyMass=sig(r['mass']), bodyCentre=[sig(x) for x in r['centre']],
                                bodyInertia=[sig(x) for x in r['inertia']],
                                bodyInertiaProducts=[sig(x) if abs(x) > 1e-9 * max(r['inertia']) else 0.0 for x in r['products']])
    elif path in ('physics.bodyMass', 'physics.bodyCentre', 'physics.bodyInertia', 'physics.bodyInertiaProducts'):
        model['physics']['bodyDensity'] = 0.0             # given by hand from here on
    elif parts[0] == 'solids' and len(parts) == 3 and parts[2] == 'material' and v in SOLIDS and v != 'custom':
        for k in ('rho', 'Cp', 'kappa'):
            model['solids'][parts[1]][k] = SOLIDS[v][k]
    elif parts[0] == 'solids' and len(parts) == 3 and parts[2] in ('rho', 'Cp', 'kappa'):
        model['solids'][parts[1]]['material'] = 'custom'
    elif path in ('physics.flow', 'physics.densityLaw'):
        # pressure changes meaning between gauge and absolute (a gas with energy): move the values across.
        # A liquid with energy keeps gauge pressure: at 1e5 Pa a slow liquid flow's pressure differences
        # are lost in rounding and the pressure solver stalls (a pipe at 7 cm/s: 1000 cycles per solve).
        ph = model['physics']
        absolute = px.absolute(model)
        if absolute is None:
            absolute = ph['flow'] == 'supersonic' or (ph['flow'] == 'compressible' and ph.get('densityLaw', 'perfectGas') != 'constant')
        gauge_or_absolute(model, absolute)
    elif path == 'physics.turbulence' and TURBULENCE[v]['kind'] == 'LES' and model['physics']['time'] != 'transient':
        model['physics']['time'] = 'transient'
    elif re.match(r'^physics\.phase[12]Fluid$', path) and v in FLUIDS and v != 'custom':
        i = path[len('physics.phase')]
        model['physics']['rho' + i], model['physics']['mu' + i] = FLUIDS[v]['rho'], FLUIDS[v]['mu']
    elif re.match(r'^physics\.(rho|mu)[12]$', path):
        model['physics']['phase%sFluid' % path[-1]] = 'custom'
    if path == 'physics.flow':
        vof_switch(model, v)
        allowed = px.times(Ctx(case, model))
        if allowed and model['physics']['time'] not in allowed:
            model['physics']['time'] = allowed[0]
        px.switch(case, model, old_flow, v)
    if shock_in_time(model) != was_shock and model['run'].get('maxCo') == (SHOCK_CO[was_shock]):
        model['run']['maxCo'] = SHOCK_CO[not was_shock]     # (a value somebody chose stays)
    px.changed(case, model, path, v)
    if path in ('run.deltaT', 'run.adjustTimeStep'):
        model['run']['degreesPerStep'] = 0.0             # the time step given by hand from here on
    if path == 'run.endTime':
        model['run']['revolutions'] = 0.0
    if path in ('run.degreesPerStep', 'run.revolutions', 'physics.rotationRpm'):
        turn_steps(model)
    if parts[0] == 'initial' and len(parts) == 2 and parts[1] in INFLOW_START:
        typed = model.setdefault('initialTyped', [])
        if parts[1] not in typed:
            typed.append(parts[1])
    if parts[0] == 'boundaries':
        if v in ('vector', 'components'):
            into_the_domain(case, model, path, v)
        try:
            initial_from_inflow(case, model)
        except Exception:                           # noqa: BLE001  (a start value is a convenience, never an error)
            pass
    return model


# the starting values that follow the inflow until the user types them (Starting values)
INFLOW_START = ('U', 'p', 'T', 'intensity')
_INLET_NORMALS = {}


def inlet_normal(case, patch):
    """The unit normal into the domain of a patch (its faces' area vectors summed, turned inwards), or None."""
    import numpy as np
    owner = Path(case) / 'constant' / 'polyMesh' / 'owner'
    try:
        key = (str(case), patch, owner.stat().st_mtime)
    except OSError:
        return None
    if key in _INLET_NORMALS:
        return _INLET_NORMALS[key]
    import sys as _sys
    here = str(Path(__file__).resolve().parents[1] / 'summary')
    if here not in _sys.path:
        _sys.path.insert(0, here)
    from layer_report import Mesh
    m = Mesh(str(case))
    out = None
    for q in m.patches:
        if q['name'] == patch and q['n']:
            s = np.zeros(3)
            for f_ in range(q['start'], q['start'] + q['n']):
                pts = m.P[m.fIdx[m.fOff[f_]:m.fOff[f_ + 1]]]
                c = pts.mean(0)
                for i in range(len(pts)):
                    s += 0.5 * np.cross(pts[i] - c, pts[(i + 1) % len(pts)] - c)
            n = float(np.linalg.norm(s))
            out = [float(-x / n) for x in s] if n > 0 else None      # (boundary faces point out of the domain)
            break
    _INLET_NORMALS[key] = out
    return out


_BOUNDS = {}


def mesh_bounds(ctx):
    """[lowest corner, highest corner] of the mesh: from its check, or from its points where it was never checked. None without a mesh."""
    if ctx.quality.get('bounds'):
        return ctx.quality['bounds']
    points = Path(ctx.case) / 'constant' / 'polyMesh' / 'points'
    try:
        key = (str(points), points.stat().st_mtime)
        if key not in _BOUNDS:
            import sys as _sys
            here = str(Path(__file__).resolve().parents[1] / 'summary')
            if here not in _sys.path:
                _sys.path.insert(0, here)
            from layer_report import Mesh
            P = Mesh(str(ctx.case)).P
            _BOUNDS[key] = [[float(x) for x in P.min(0)], [float(x) for x in P.max(0)]]
        return _BOUNDS[key]
    except Exception:                                   # noqa: BLE001  (a mesh that cannot be read is said elsewhere)
        return None


def lowest_face(case, patch, up):
    """The height (along up) of the lowest face centre of a patch, or None."""
    import numpy as np
    if inlet_normal(case, patch) is None:               # (reads the mesh, and says that there is one)
        return None
    key = (str(case), patch, (Path(case) / 'constant' / 'polyMesh' / 'owner').stat().st_mtime, tuple(up))
    if key not in _INLET_NORMALS:
        from layer_report import Mesh
        m = Mesh(str(case))
        q = next(q for q in m.patches if q['name'] == patch)
        _INLET_NORMALS[key] = min(float(m.P[m.fIdx[m.fOff[f]:m.fOff[f + 1]]].mean(0) @ np.array(up)) for f in range(q['start'], q['start'] + q['n']))
    return _INLET_NORMALS[key]


def into_the_domain(case, model, path, value):
    """A direction or a velocity vector chosen for an inlet starts along the way into the domain (it stood along x, whatever way
    the inlet faced; OpenFOAM divides by zero when a given direction lies in the face)."""
    name, key = path[len('boundaries.'):].rsplit('.', 1)
    b = model['boundaries'].get(name) or {}
    ask = {('direction', 'vector'): ('totalPressureInlet', 'vector', 1.0), ('specify', 'components'): ('velocityInlet', 'velocity', b.get('speed'))}.get((key, value))
    if ask is None or ask[2] is None or b.get('role') != ask[0] or [float(x) for x in b.get(ask[1]) or [1, 0, 0]] != [1.0, 0.0, 0.0]:
        return
    try:
        n = inlet_normal(case, name)
    except Exception:                                   # noqa: BLE001  (a first value is a convenience, never an error)
        n = None
    if n is not None:
        b[ask[1]] = [0.0 if abs(x) < 1e-6 else float('%.6g' % (float(ask[2]) * x)) for x in n]


def back_to_rest(case, model):
    """Two fluids: a starting velocity that came from an inlet goes with the last inlet, unless it was typed. (1 m/s,
    left over from a boundary called "inlet" that was made a pressure boundary, shot the water of a capillary tube out
    at its top.)"""
    if model.get('initialFromInflow') and 'U' not in (model.get('initialTyped') or []):
        ctx = Ctx(case, model)
        if ctx.vof and not any(ctx.role(p) in ('velocityInlet', 'farField') for p in ctx.patches):
            model['initial']['U'] = [0.0, 0.0, 0.0]
            del model['initialFromInflow']


def initial_from_inflow(case, model):
    """The starting values the user has not typed (model['initialTyped']) taken from the inflow: the velocity of the
    first velocity inlet or far field (a speed normal to an inlet along the inlet's inward normal), the pressure of a
    pressure outlet, the temperature and turbulence intensity of the inlet. -> the values changed."""
    typed = set(model.get('initialTyped') or [])
    ctx = Ctx(case, model)
    ini = model['initial']
    changed = {}
    inflow = next(((p, ctx.role(p)) for p in ctx.patches if ctx.role(p) in ('velocityInlet', 'farField')), None)
    if inflow is not None:
        p, role = inflow
        b = bvalues(ctx, p)
        U = None
        if role == 'farField' or b.get('specify') in ('vector', 'components'):
            U = [float(x) for x in b.get('velocity') or [0, 0, 0]]
        elif b.get('specify') == 'normal':
            n = inlet_normal(case, p['name'])
            if n is not None:
                U = [float('%.6g' % (float(b['speed']) * x)) for x in n]
                U = [0.0 if abs(x) < 1e-9 * max(1.0, abs(float(b['speed']))) else x for x in U]
        if U is not None and 'U' not in typed and U != ini.get('U'):
            ini['U'] = changed['U'] = U
            model['initialFromInflow'] = True
        if 'T' not in typed and b.get('T') is not None and ctx.compressible:
            ini['T'] = changed['T'] = float(b['T'])
        if 'intensity' not in typed and b.get('intensity') is not None and ctx.turbulent:
            ini['intensity'] = changed['intensity'] = float(b['intensity'])
    out = next((p for p in ctx.patches if ctx.role(p) == 'pressureOutlet'), None)
    if out is not None and 'p' not in typed:
        b = bvalues(ctx, out)
        if b.get('p') is not None:
            ini['p'] = changed['p'] = float(b['p'])
    return changed


def mesh_cells(case):
    """The number of cells of a case's mesh (the 'note' of constant/polyMesh/owner), or None."""
    try:
        with open(Path(case) / 'constant' / 'polyMesh' / 'owner', 'rb') as f:
            head = f.read(2048).decode('latin-1')
    except OSError:
        return None
    m = re.search(r'nCells:\s*(\d+)', head)
    return int(m.group(1)) if m else None


_COUNTED = {}


def counted_cells(case):
    """The number of cells of a case's mesh, also where its owner file has no note (as the mesher writes it): then the
    highest label of owner and neighbour, counted once per mesh (0.5 s for 14 million cells). None without a mesh."""
    n = mesh_cells(case)
    pm = Path(case) / 'constant' / 'polyMesh'
    if n is not None or not (pm / 'owner').is_file():
        return n
    s = (pm / 'owner').stat()
    key = (str(pm.resolve()), s.st_mtime_ns, s.st_size)
    if key not in _COUNTED:
        import numpy as np
        top = -1
        for name in ('owner', 'neighbour'):
            f = pm / name
            if not f.is_file():
                continue
            with open(f, 'rb') as g:
                head = g.read(4000)
            m = re.search(rb'\n\s*(\d+)\s*\(', head[head.find(b'}'):])
            if not m:
                continue
            at = head.find(b'}') + m.end()
            if re.search(rb'format\s+binary', head):
                kind = '<i8' if b'label=64' in head else '<i4'
                v = np.memmap(f, kind, 'r', at, (int(m.group(1)),)) if int(m.group(1)) else np.empty(0, int)
            else:
                raw = f.read_bytes()
                v = np.array(raw[at:raw.index(b')', at)].split(), dtype=np.int64)
            top = max(top, int(v.max()) if len(v) else -1)
        _COUNTED[key] = top + 1 if top >= 0 else None
    return _COUNTED[key]


def result_cells(case, when):
    """The number of cells of the mesh a saved result belongs to, from the head of its fields; else its mesh's."""
    for name in ('U', 'p', 'T', 'p_rgh'):
        try:
            with open(Path(case) / when / name, 'rb') as f:
                m = re.search(rb'internalField\s+nonuniform\s+List<\w+>\s*(\d+)', f.read(4000))
        except OSError:
            continue
        if m:
            return int(m.group(1))
    return counted_cells(case)


def saved_times(case):
    """The saved times above 0 of a case (joined ones), in order."""
    out = []
    try:
        for d in Path(case).iterdir():
            if d.is_dir() and re.match(r'^\d+(\.\d+)?([eE][+-]?\d+)?$', d.name) and float(d.name) > 0:
                out.append(d.name)
    except OSError:
        return []
    return sorted(out, key=float)


def start_sources(case):
    """[(case name, its latest saved time, on the same mesh)] of the cases beside this one with a saved result: what a
    run can start from (initial.fromCase). The same number of cells counts as the same mesh; from another mesh the
    result is carried over to the nearest cells (carry.py). Those on the same mesh come first."""
    case = Path(case)
    if not (case / 'constant' / 'polyMesh' / 'owner').is_file() or not case.parent.is_dir():
        return []
    cells, out = None, []
    try:
        siblings = sorted(case.parent.iterdir())
    except OSError:
        return []
    for d in siblings:
        if d == case or not d.is_dir() or not (d / 'constant' / 'polyMesh').is_dir():
            continue
        t = saved_times(d)
        n = result_cells(d, t[-1]) if t else None
        if n:
            cells = cells or counted_cells(case)
            out.append((d.name, t[-1], n == cells))
    return sorted(out, key=lambda q: not q[2])


def turbulence_source(field, latest, model_name):
    """(field, factor): which field of a saved time gives this one under the turbulence model model_name. k and kt stand
    for each other; the omega of k-kL-omega is KKL_OMEGA times the one of the k-omega models."""
    has = lambda f: (Path(latest) / f).is_file()        # noqa: E731
    was_kkl, now_kkl = has('kt') and not has('k'), model_name == 'kkLOmega'
    if field in ('k', 'kt') and not has(field):
        return ('kt' if field == 'k' else 'k'), 1.0
    if field == 'omega' and was_kkl != now_kkl:
        return field, KKL_OMEGA if now_kkl else 1.0 / KKL_OMEGA
    return field, 1.0


def start_from_case(case, model, files=None):
    """At a fresh start: the internal fields of the latest saved time of initial.fromCase (a case beside this one on
    the same mesh) put into this case's 0/ files, keeping this setup's boundary conditions. -> {field: source file}
    of the fields taken; nothing without initial.fromCase, and nothing from another mesh: that takes minutes on a large
    one and is the run script's first step (carry.py)."""
    name = str((model.get('initial') or {}).get('fromCase') or '')
    if not name:
        return {}
    case = Path(case)
    src = case.parent / name
    if not src.is_dir() or '/' in name or name.startswith('.'):
        raise SetupError('the case %s to start from is not in the same folder as this one' % name)
    times = saved_times(src)
    if not times:
        raise SetupError('the case %s has no saved result to start from' % name)
    if result_cells(src, times[-1]) != counted_cells(case):
        return {}
    latest = src / times[-1]
    kind = str((model.get('physics') or {}).get('turbulence') or '')
    import sys as _sys
    _sys.path.insert(0, str(Path(__file__).resolve().parents[1] / 'post'))
    import fields as F
    taken = {}
    for f in sorted((case / '0').iterdir()):
        source, factor = turbulence_source(f.name, latest, kind)
        if not f.is_file() or not (latest / source).is_file():
            continue
        # this setup's boundary entries (the run's 0/ file as written), put into the source's field file
        own = f.read_bytes()
        spans = F.patch_entry_spans(own)
        if not spans:
            continue
        entries = {name.decode(): own[a:z] for a, z, name in spans}
        raw, done = F.replace_patch_entries((latest / source).read_bytes(), entries)
        if set(done) != set(entries):
            continue                        # a field whose patches do not match: this setup's own start is kept
        if factor != 1.0:
            raw = scaled_field(raw, factor)
        if source != f.name:
            raw = re.sub(rb'(object\s+)[^;]+;', lambda m: m.group(1) + f.name.encode() + b';', raw[:1000], count=1) + raw[1000:]
        f.write_bytes(raw)
        taken[f.name] = str(latest / source)
    return taken


def scaled_field(raw, factor):
    """A field file (bytes) with its internal values multiplied; ascii or binary, uniform or not."""
    import numpy as np
    m = re.search(rb'internalField\s+nonuniform\s+List<scalar>\s*(\d+)\s*\(', raw)
    if not m:
        return re.sub(rb'(internalField\s+uniform\s+)([^;\s]+)', lambda q: q.group(1) + ('%.10g' % (float(q.group(2)) * factor)).encode(), raw, count=1)
    n = int(m.group(1))
    if re.search(rb'format\s+binary', raw[:1000]):
        size = 4 if re.search(rb'scalar=32', raw[:1000]) else 8
        v = np.frombuffer(raw, '<f%d' % size, n, m.end()) * factor
        return raw[:m.end()] + v.astype('<f%d' % size).tobytes() + raw[m.end() + n * size:]
    z = raw.index(b')', m.end())
    v = np.array(raw[m.end():z].split(), dtype=float) * factor
    return raw[:m.end()] + b'\n' + '\n'.join('%.10g' % x for x in v).encode() + b'\n' + raw[z:]


def switch_turbulence(case, model, previous=None):
    """Before a run goes on from its latest saved time with another turbulence model: that time's turbulence fields made to
    fit. Fields the new model has and the result has not come from the ones it has (k <-> kt, omega to the new model's
    definition) or, without one, start with this setup's values; all turbulence fields and nut take this setup's boundary
    entries. Velocity, pressure and flux stay byte for byte. previous: the model the result was made with, when known.
    -> {field: where it came from}, empty when the model is the same."""
    ctx = Ctx(case, model)
    times = saved_times(case)
    if not times or not ctx.turbulent:
        return {}
    import sys as _sys
    _sys.path.insert(0, str(Path(__file__).resolve().parents[1] / 'post'))
    import fields as F
    region = ctx.fluid_region or ''
    latest, own = Path(case) / times[-1] / region, Path(case) / '0' / region
    names = [f for f in ctx.fields if f in ctx.tfields or f in ('nut', 'alphat')]
    if (previous is None or previous == ctx.model_name) and all((latest / f).is_file() for f in names):
        return {}
    was_kkl = previous == 'kkLOmega' if previous else (latest / 'kt').is_file() and not (latest / 'k').is_file()
    now_kkl = ctx.model_name == 'kkLOmega'
    out, new = {}, {}
    for f in names:
        source, factor = f, 1.0
        if f in ('k', 'kt') and not (latest / f).is_file():
            source = 'kt' if f == 'k' else 'k'
        if f == 'omega' and was_kkl != now_kkl:
            factor = KKL_OMEGA if now_kkl else 1.0 / KKL_OMEGA
        start = (own / f).read_bytes()
        raw = (latest / source).read_bytes() if (latest / source).is_file() else None
        if raw is not None:
            entries = {name.decode(): start[a:z] for a, z, name in F.patch_entry_spans(start) or []}
            raw, done = F.replace_patch_entries(raw, entries)
            if set(done) != set(entries):
                raise SetupError('%s of the saved time %s has other patches than this setup: start fresh' % (source, times[-1]))
            if factor != 1.0:
                raw = scaled_field(raw, factor)
            out[f] = source if factor == 1.0 else '%s x %.3g' % (source, factor)
        else:
            raw, out[f] = start, 'the initial value of the setup'
        head = re.sub(rb'(object\s+)[^;]+;', lambda m: m.group(1) + f.encode() + b';', raw[:1000], count=1)
        new[f] = re.sub(rb'(location\s+)[^;]+;', lambda m: m.group(1) + ('"%s"' % '/'.join(x for x in (times[-1], region) if x)).encode() + b';',
                        head, count=1) + raw[1000:]
    for f, raw in new.items():
        (latest / f).write_bytes(raw)
    return out


_WALL_CELLS = {}
WALL_ESTIMATE_CELLS = 1000000       # the largest mesh read for the first-cell y+ estimate (about 4 s)


def wall_cells(case):
    """{patch: {'yc': median distance of the wall-adjacent cell centres from the wall (m), 'area': m2, 'centres': up to
    2000 face centres}} of the walls of a case's mesh (read once per mesh)."""
    import numpy as np
    owner = Path(case) / 'constant' / 'polyMesh' / 'owner'
    key = (str(case), owner.stat().st_mtime)
    if key in _WALL_CELLS:
        return _WALL_CELLS[key]
    import sys as _sys
    here = str(Path(__file__).resolve().parents[1] / 'summary')
    if here not in _sys.path:
        _sys.path.insert(0, here)
    from layer_report import Mesh
    m = Mesh(str(case))
    out = {}
    for q in m.patches:
        if q.get('type') != 'wall' or not q['n']:
            continue
        f = np.arange(q['start'], q['start'] + q['n'])
        n = m.fArea[f] / np.maximum(m.fMag[f], 1e-300)[:, None]
        d = np.abs(((m.cCentre[m.own[f]] - m.fCentre[f]) * n).sum(axis=1))
        step = max(1, len(f) // 2000)
        out[q['name']] = {'yc': float(np.median(d)), 'area': float(m.fMag[f].sum()), 'centres': m.fCentre[f][::step]}
    _WALL_CELLS.clear()
    _WALL_CELLS[key] = out
    return out


def wall_yplus_estimate(ctx, name, b):
    """Estimated y+ of the first cell centre of a wall: flat-plate friction (Schlichting) at the speed past it (the
    reference speed; with the tip speed at 0.7 of the radius added for a wall that turns) over a length of the square
    root of its area. -> {'yPlus', 'yc', 'speed'} or None."""
    import numpy as np
    w = wall_cells(ctx.case).get(name)
    if not w or not ctx.nu > 0:
        return None
    try:
        U = float(ctx.reference_speed(fallback=None) or 0.0)
    except Exception:                               # noqa: BLE001
        U = 0.0
    ph = ctx.ph
    if ph.get('rotation') and b.get('motion') in ('frame', 'rotating'):
        rpm = float(b.get('rpm') or 0) if b.get('motion') == 'rotating' else float(ph.get('rotationRpm') or 0)
        axis = np.asarray(b.get('axis') if b.get('motion') == 'rotating' else ph.get('rotationAxis') or [0, 0, 1], float)
        axis = axis / (np.linalg.norm(axis) or 1.0)
        o = np.asarray(b.get('origin') if b.get('motion') == 'rotating' else ph.get('rotationOrigin') or [0, 0, 0], float)
        r = w['centres'] - o
        rmax = float(np.sqrt(((r - np.outer(r @ axis, axis)) ** 2).sum(axis=1)).max())
        U = math.hypot(U, abs(rpm) * math.pi / 30.0 * 0.7 * rmax)
    if U <= 0:
        return None
    L = math.sqrt(slices.whole_area(slices.info(ctx.case), w['area']))        # (a mesh one cell thick: of the whole body, or of 1 m of it)
    Re = max(U * L / ctx.nu, 1e3)
    cf = (2.0 * math.log10(Re) - 0.65) ** -2.3
    return {'yPlus': w['yc'] * U * math.sqrt(cf / 2.0) / ctx.nu, 'yc': w['yc'], 'speed': U}


def wall_treatment_problems(ctx, add):
    """A warning where a wall's near-wall treatment does not suit the estimated y+ of its first cell."""
    if not (ctx.turbulent and k_based(ctx)):
        return                                      # (transition models: also transition_problems)
    cells = mesh_cells(ctx.case)
    if not cells or cells > WALL_ESTIMATE_CELLS:
        return                                      # (reading a large mesh for a hint would slow every look at the setup)
    for p in ctx.patches:
        if ctx.role(p) != 'wall':
            continue
        b = bvalues(ctx, p)
        if b.get('motion') == 'slip':
            continue
        e = wall_yplus_estimate(ctx, p['name'], b)
        if not e:
            continue
        y, how = e['yPlus'], b.get('wallTreatment', 'functions')
        said = '%s: the first cell centre is about %.2g m from the wall, y+ about %.3g at %.3g m/s (estimated)' % (p['name'], e['yc'], y, e['speed'])
        if how == 'functions' and y < 15:
            add('warning', 'boundaries.%s.wallTreatment' % p['name'], said + ': too fine for wall functions (y+ 30 to 100); choose "Low y+, wall-resolved"%s' % ('' if y < 5 else ', "All y+", or make the first cell larger'))
        elif how == 'blended' and y > 300:
            add('warning', 'boundaries.%s.wallTreatment' % p['name'], said + ': above the log layer (y+ 300); make the first cell smaller')
        elif how == 'resolved' and y > 5:
            add('warning', 'boundaries.%s.wallTreatment' % p['name'], said + ': too coarse to resolve the wall (y+ about 1); choose "High y+ wall functions"%s' % (' or make the first cell smaller' if y < 30 else ''))


def turn_steps(model):
    """A rotor that really turns, with the turn per time step or the number of revolutions given (Run control): the
    time step (fixed) and the end time from them and the speed."""
    ph, run = model['physics'], model['run']
    try:
        rpm = abs(float(ph.get('rotationRpm') or 0))
    except (TypeError, ValueError):
        return
    if not rpm:
        return
    deg = float(run.get('degreesPerStep') or 0)
    if deg > 0:
        run['deltaT'] = float('%.6g' % (deg / (6.0 * rpm)))
        run['adjustTimeStep'] = False
    rev = float(run.get('revolutions') or 0)
    if rev > 0:
        run['endTime'] = float('%.8g' % (rev * 60.0 / rpm))


def _pair_periodic(case, model, a, b):
    """Make a and b the two periodic sides of one sector, each the other's partner; a side either was paired with
    before loses that pairing."""
    names = {p['name']: p for p in read_patches(case)}
    if b not in names or b == a:
        raise SetupError('%s: the periodic partner must be another patch of the mesh' % a)
    if names[b]['type'] in CONSTRAINT_TYPES or is_coupled(names[b]) or names[b].get('coupleSide'):
        raise SetupError('%s cannot be a periodic boundary (its condition is defined by the mesh, or it is joined already)' % b)
    bs = model['boundaries']
    for n in (a, b):
        old = (bs.get(n) or {}).get('partner')
        if old and old not in (a, b) and (bs.get(old) or {}).get('partner') == n:
            bs[old].pop('partner', None)
    bs.setdefault(a, {}).update(role='periodic', partner=b)
    bs.setdefault(b, {}).update(role='periodic', partner=a)
    return model


def frame_everywhere(case, model):
    """A rotating frame over the whole mesh (a rotor passage): rotation on, method frame, no cell zone."""
    ph = model['physics']
    return bool(ph.get('rotation')) and ph.get('rotationMethod', 'frame') == 'frame' and \
        not ph.get('bodyMotion') and ph.get('rotationZone', 'all') not in read_cell_zones(case)


def walls_turn_with_frame(case, model):
    """When a rotating frame over the whole mesh is switched on: the walls whose motion was never chosen turn with
    the frame (blades and hub; the casing is then set to stationary by hand). -> the walls changed."""
    changed = []
    ctx = Ctx(case, model)
    for p in ctx.patches:
        b = model['boundaries'].get(p['name']) or {}
        if ctx.role(p) == 'wall' and 'motion' not in b and not is_coupled(p):
            model['boundaries'].setdefault(p['name'], {})['motion'] = 'frame'
            changed.append(p['name'])
    return changed


def vof_switch(model, flow):
    """What changes with the flow type to or from two fluids with a free surface: such a run is transient, laminar to
    start with (a turbulence model at a free surface needs damping there, which this version does not write), with 3
    pressure correctors (the VoF tutorials); a far field becomes the open boundary to the atmosphere and back."""
    ph = model['physics']
    if flow == 'vof' or getattr(px.flow_of(model), 'FREE_SURFACE', False):
        ph['time'] = 'transient'
        ph['turbulence'] = 'laminar'
        if int(model['numerics'].get('pressureCorrectors', 2)) < 3:
            model['numerics']['pressureCorrectors'] = 3
        swap = ('farField', 'atmosphere')
    else:
        swap = ('atmosphere', 'farField')
    for b in model['boundaries'].values():
        if b.get('role') == swap[0]:
            b['role'] = swap[1]


def set_many(case, model, patches, key, value):
    """The same boundary value on several patches (role or one input)."""
    for p in patches:
        model = set_value(case, model, 'boundaries.%s.%s' % (p, key), value)
    return model


px.load()                           # (last: the modules use what is defined above)
