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
    'custom': dict(label='Custom'),
}

# turbulence models: kind, the transported fields, the wall treatment of nut
TURBULENCE = {
    'laminar': dict(label='Laminar (no model)', kind='laminar', fields=()),
    'kOmegaSST': dict(label='k-omega SST', kind='RAS', fields=('k', 'omega')),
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
    'atmosphere': dict(label='Open to the atmosphere', colour='#9fd8ff'),
    'supersonicInlet': dict(label='Supersonic inlet', colour='#9be15d'),
    'supersonicOutlet': dict(label='Supersonic outlet', colour='#ff9f43'),
    'slidingInterface': dict(label='Sliding interface', colour='#c77dff'),
    'symmetry': dict(label='Symmetry', colour='#f2c14e'),
    'constraint': dict(label='Set by the mesh', colour='#b08cff'),
    'unassigned': dict(label='Not set', colour='#ff4fd8'),
}
# patch types the mesh fixes: the boundary condition follows the type
CONSTRAINT_TYPES = ('cyclic', 'cyclicAMI', 'cyclicSlip', 'empty', 'wedge', 'processor', 'processorCyclic',
                    'nonConformalCyclic', 'nonConformalError', 'symmetryPlane', 'symmetry')
# the patch type each role needs in polyMesh/boundary
ROLE_PATCH_TYPE = {'supersonicInlet': 'patch', 'supersonicOutlet': 'patch', 'wall': 'wall', 'velocityInlet': 'patch', 'massFlowInlet': 'patch', 'totalPressureInlet': 'patch',
                   'pressureOutlet': 'patch', 'farField': 'patch', 'symmetry': 'symmetry', 'slidingInterface': 'patch',
                   'atmosphere': 'patch'}
# Two fluids with a free surface (physics.flow 'vof', OpenFOAM's incompressibleVoF): the boundary roles it takes, and
# how many regions of one fluid or the other can be placed at the start (initial.region1 .. region4)
VOF_ROLES = ('wall', 'velocityInlet', 'pressureOutlet', 'atmosphere', 'symmetry', 'constraint', 'unassigned')
VOF_REGIONS = 4
VOF_SHAPES = ('box', 'sphere', 'cylinder')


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
    return 'unassigned'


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
        'version': 1,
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
            'residualTarget': 1e-5,
            'relaxU': 0.7, 'relaxP': 0.3, 'relaxTurbulence': 0.7,
            'timeScheme': 'Euler',              # Euler | backward
            'outerCorrectors': 1, 'pressureCorrectors': 2, 'pseudoCo': 0.5,
            # pseudo-time marching with the pressure-based solver: the Courant number can be raised to
            # pseudoCoMax once the start is over (after pseudoRampAfter iterations; by the run's watcher, the
            # step then growing 2 % per iteration). The start from rest needs the low number. Off unless asked
            # for (0, or at or under pseudoCo): how far it can go depends on the case. A nozzle with wall
            # layers converged in 1600 iterations with 5 where 6000 at 0.5 were not enough; the same nozzle
            # inviscid converged with 1.5, and with 2 reached its state and then left it.
            'pseudoCoMax': 0.0, 'pseudoRampAfter': 200,
        },
        'run': {
            'iterations': 1000, 'writeEvery': 100,
            # a steady run also ends when what is monitored (forces, moments, average pressures, temperatures,
            # heat) has stopped changing: by less than steadyBand percent of its size over steadyWindow
            # iterations. Without such a monitor nothing is watched.
            'steadyStop': True, 'steadyWindow': 300, 'steadyBand': 0.05,
            'endTime': 1.0, 'deltaT': 1e-3, 'adjustTimeStep': True, 'maxCo': 1.0, 'writeInterval': 0.1,
            # flow 'vof': the largest Courant number of the interface (the flow through the cells the interface is in)
            'maxAlphaCo': 1.0,
            'cores': suggested_cores(case), 'keepLast': 0, 'writeFormat': 'binary',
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
    if f.exists():
        try:
            saved = json.loads(f.read_text())
        except ValueError:
            raise SetupError('%s is not readable JSON' % f)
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
        self.compressible = ph['flow'] in ('compressible', 'supersonic')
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

    def fixes_pressure(self):
        """Does a boundary set the pressure level?"""
        return any(self.role(q) in ('pressureOutlet', 'totalPressureInlet', 'farField', 'supersonicInlet') for q in self.patches)

    # pressure as the solver wants it (two fluids: in Pa, as the density changes across the interface)
    def p_file(self, pascal):
        return float(pascal) if self.compressible or self.vof else float(pascal) / self.rho

    def boundary(self, name):
        return self.m['boundaries'].get(name, {'role': 'unassigned'})

    def role(self, patch):
        if patch['type'] in CONSTRAINT_TYPES and patch['type'] not in ('symmetry', 'symmetryPlane'):
            return 'constraint'
        return self.boundary(patch['name']).get('role', 'unassigned')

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
        return {'k': k, 'omega': omega, 'epsilon': eps, 'nuTilda': nut, 'nut': nut}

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
        of about 1.5; with one corrector it does not form. A number given (0 or more) is used as given."""
        q = self.quality.get('maxNonOrtho')
        n = int(self.m['numerics']['nonOrthCorrectors'])
        if q is None:
            tail, auto = 'limited corrected 0.5', 1
        elif q < 60:
            tail, auto = 'corrected', 0
        elif q < 75:
            tail, auto = 'limited corrected 0.5', 1
        else:
            tail, auto = 'limited corrected 0.33', 2
        raised = n < 0 and auto < 1 and self.marched()
        ncorr = n if n >= 0 else (max(auto, 1) if self.marched() else auto)
        if not why:
            return q, tail, ncorr
        if n >= 0:
            reason = 'as given'
        elif self.density_based:
            reason = ''                              # no pressure equation: the number is not written
        elif raised:
            reason = 'a run marched in time gets at least one'
        elif q is None:
            reason = 'one without a mesh check'
        elif q < 60:
            reason = 'none below 60 degrees in a steady run'
        elif q < 75:
            reason = 'one from 60 to 75 degrees'
        else:
            reason = 'two above 75 degrees'
        return q, tail, ncorr, reason


# ------------------------------------------------- boundary inputs per role --

# Help shown with a field that has none of its own (by the field's path in the form, or by the key and
# label of a boundary field): every field says what it is for.
FIELD_HELP = {
    'physics.rho': 'Mass per volume of the fluid, kg/m3. Air at 15 C: 1.225; water at 20 C: 998.',
    'physics.mu': 'How thick the fluid is, Pa s. Air: 1.8e-5; water: 1.0e-3. With the density and a speed it sets the Reynolds number.',
    'physics.molWeight': 'Mass of one mole of the gas, g/mol. Air: 28.96. It sets the density through the ideal-gas law.',
    'physics.Cp': 'Heat needed to warm 1 kg by 1 K at constant pressure, J/(kg K). Air: 1005.',
    'physics.Pr': 'Ratio of momentum to heat diffusion. Air: 0.71; water: 7.',
    'physics.viscosityLaw': 'Constant, or Sutherland\'s law, which makes a gas thicker as it gets hotter (use it for high-speed or heated flow).',
    'physics.inviscid': 'Leaves out viscosity: walls slip and no boundary layer forms. For a first look at a supersonic flow.',
    'physics.rotationZone': 'The cell zone that turns: the cells inside the part of the mesh made for it.',
    'physics.rotationOrigin': 'A point on the axis of rotation, x y z in metres.',
    'physics.rotationAxis': 'The direction of the axis. The part turns counter-clockwise seen from the tip of this arrow for a positive speed.',
    'physics.rotationFrequency': 'Swings per second.',
    'physics.rotationTravelAmplitude': 'How far the part travels each way, x y z in metres.',
    'physics.rotationTravelFrequency': 'Trips to and fro per second.',
    'physics.rotationInertia': 'Resistance of the part to being spun up about its axis, kg m2.',
    'physics.bodyMass': 'Mass of the body, kg.',
    'physics.bodyCentre': 'Where the body\'s mass is centred, x y z in metres.',
    'physics.bodyVelocity': 'The body\'s velocity at the start, m/s.',
    'physics.bodyAngularVelocity': 'The body\'s rate of turning at the start, rad/s about x, y, z.',
    'physics.bodySpringRestLength': 'Length at which the spring pulls with no force, m.',
    'physics.bodyTurnSpringDamping': 'Resistance of the turning spring to the rate of turning, N m s/rad.',
    'initial.U': 'The velocity every cell starts with, x y z in m/s. A value near the inflow speed shortens the start; zero is safe.',
    'initial.p': 'The pressure every cell starts with.',
    'initial.T': 'The temperature every cell starts with, K.',
    'initial.intensity': 'Strength of the turbulence the cells start with, as a share of the reference speed (0.05 is 5 %). It matters little for the end result of a steady run.',
    'initial.viscosityRatio': 'Turbulent over molecular viscosity at the start. 1 to 10 for an external flow, 10 to 100 inside ducts and machines.',
    'numerics.residualTarget': 'The run stops when every equation\'s residual (how far it is from being satisfied, scaled) is below this. 1e-5 is usual; the monitored values being steady is the better sign.',
    'numerics.relaxU': 'Share of each new velocity that is taken per iteration (0 to 1). Lower is steadier and slower; 0.7 is usual, 0.5 for a difficult start.',
    'numerics.relaxP': 'Share of each new pressure that is taken per iteration. 0.3 is usual; lower it if the pressure swings.',
    'numerics.relaxTurbulence': 'Share of each new turbulence value that is taken per iteration. 0.7 is usual.',
    'numerics.pseudoRampAfter': 'Iterations at the starting step before it is raised.',
    'numerics.pressureCorrectors': 'Pressure solves per time step. 2 is usual; 3 for large time steps.',
    'numerics.timeScheme': 'Euler is first order in time and robust; backward and Crank-Nicolson are second order (needed for vortex shedding and other unsteady flow to be accurate).',
    'run.iterations': 'The most iterations the run makes. A steady case usually needs a few hundred to a few thousand; the run stops earlier when it is steady (below).',
    'run.writeEvery': 'The whole solution is saved every this many iterations. Each save takes disk space: the last one is what Results shows.',
    'run.endTime': 'The simulated time at which the run ends, s.',
    'run.deltaT': 'The time step, s. With "adjust" below it is only the first step.',
    'run.adjustTimeStep': 'Lets the solver choose each time step so that the Courant number stays below the limit: robust, and usually faster.',
    'run.maxCo': 'How many cells the flow may cross in one step. 1 is accurate; 5 to 10 is faster where only the settled state matters.',
    'run.writeInterval': 'Simulated time between saved solutions, s.',
    'monitors.dragDirection': 'The direction counted as drag: the direction of the oncoming flow, x y z. At an angle of attack a: cos a, sin a, 0.',
    'monitors.liftDirection': 'The direction counted as lift: at right angles to the oncoming flow. At an angle of attack a: -sin a, cos a, 0.',
    'monitors.forceOrigin': 'The point the moment is taken about, x y z in metres (an airfoil: the quarter chord).',
    'monitors.referenceArea': 'Area the force coefficients are divided by, m2. A wing: chord times span.',
    'monitors.referenceLength': 'Length the moment coefficient is divided by, m. A wing: the chord.',
    'monitors.flowRates': 'Writes the mass flow through every inlet and outlet as the run goes: they must settle and balance.',
    'monitors.yPlus': 'Writes y+ on the walls with each saved solution, and plots its smallest, average and largest value on every wall in the run monitor: it tells whether the first cell suits the wall treatment (about 1 for resolved layers, 30 to 300 for wall functions).',
}
BOUNDARY_HELP = {
    ('p0', 'Total pressure'): 'The pressure the flow would have if brought to rest: static pressure plus dynamic pressure. The flow rate follows from it.',
    ('p', 'Static pressure'): 'The pressure at this boundary. Zero gauge at the outlet is usual for incompressible flow: only pressure differences matter there.',
    ('p', 'Free-stream pressure'): 'The pressure far from the body.',
    ('p', 'Pressure at the reference height'): 'The pressure at the height where the hydrostatic part is zero.',
    ('velocity', 'Velocity'): 'The velocity at this boundary, x y z in m/s.',
    ('velocity', 'Free-stream velocity'): 'The velocity far from the body, x y z in m/s. For an angle of attack a at speed V: V cos a, V sin a, 0. The boundary lets flow in where this points inward and out where it points outward.',
    ('velocity', 'Wall velocity'): 'The velocity of the wall itself, x y z in m/s (a moving belt or lid).',
    ('specify', 'Velocity given as'): 'A speed at right angles to the boundary, or the three components (for a flow that enters at an angle).',
    ('intensity', 'Turbulence intensity'): 'Strength of the turbulence in the incoming flow as a share of its speed. 0.001 for a quiet wind tunnel or free air, 0.05 for a duct.',
    ('lengthScale', 'Turbulence length scale'): 'Size of the eddies in the incoming flow, m. About 7 % of a duct\'s diameter.',
    ('viscosityRatio', 'Eddy viscosity ratio'): 'Turbulent over molecular viscosity in the incoming flow.',
    ('T', 'Temperature'): 'Temperature of the flow at this boundary, K.',
    ('T', 'Wall temperature'): 'Temperature the wall is held at, K.',
    ('T', 'Static temperature'): 'Temperature of the flow as it moves, K.',
    ('T', 'Free-stream temperature'): 'Temperature far from the body, K.',
    ('T', 'Temperature of returning flow'): 'Temperature given to flow that comes back in through the outlet, K.',
    ('T0', 'Total temperature'): 'Temperature the flow would have if brought to rest, K.',
    ('massFlow', 'Mass flow'): 'Mass entering per second, kg/s, spread evenly over the boundary.',
    ('direction', 'Flow direction'): 'At right angles to the boundary, or along a direction you give.',
    ('vector', 'Direction'): 'The direction of the incoming flow, x y z.',
    ('origin', 'Axis point'): 'A point on the axis the wall turns about, x y z in metres.',
    ('axis', 'Axis direction'): 'The direction of the axis the wall turns about.',
    ('rpm', 'Speed'): 'Turns per minute of the wall.',
    ('thermal', 'Heat'): 'Insulated (no heat through the wall), a fixed temperature, or a fixed heat flux.',
    ('contactAngle', 'Angle'): 'Angle at which the liquid surface meets the wall, degrees. Below 90: the liquid wets the wall.',
    ('level', 'Height of fluid 1 at the inlet'): 'Up to this height the inlet lets in fluid 1, above it fluid 2.',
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
    if getattr(ctx, 'vof', False):
        return vof_boundary_fields(ctx, role)
    return one_fluid_boundary_fields(ctx, role)


def vof_boundary_fields(ctx, role):
    """The roles of a case with two fluids and a free surface: those of one fluid that apply, with what the second
    fluid adds (which fluid comes in, the wall's contact angle), and the open boundary to the atmosphere."""
    if role not in ('wall', 'velocityInlet', 'pressureOutlet', 'atmosphere'):
        return []                                   # symmetry and the mesh's own types as for one fluid; others refused
    if role == 'atmosphere':
        return [F('p0', 'Total pressure', 'number', 0.0, 'Pa gauge',
                  'The pressure of the air outside. Outflow leaves at this pressure less its dynamic pressure; what flows back in '
                  'is the lighter fluid. The top of a tank or a channel open to the air.')]
    if role == 'pressureOutlet':
        return [
            F('p', 'Pressure at the reference height', 'number', 0.0, 'Pa gauge',
              'Below the reference height the pressure on the outlet grows with the depth by the weight of the fluid (hydrostatic), '
              'above it by the weight of the lighter fluid: the level downstream is held at the reference height (the fill level).'),
            F('backflow', 'If flow comes back in', 'choice', 'prevent', options=[['prevent', 'Hold it out (robust)'], ['allow', 'Let it in']],
              help='Hold it out: the face acts as a wall for returning flow, which keeps a start-up stable.'),
        ]
    out = one_fluid_boundary_fields(ctx, role)
    if role == 'wall':
        out += [
            F('wetting', 'Contact angle', 'choice', 'none', options=[['none', 'None (the surface meets the wall as the flow takes it)'], ['angle', 'Given angle']],
              help='Where the free surface meets the wall. None leaves the angle to the flow (no wetting preference). A given angle is '
                   'measured through the counted fluid (fluid 1): below 90 degrees it wets the wall and climbs it (water on glass about 20 '
                   'to 45 degrees), above 90 it is pushed off.', when=lambda b: b['motion'] != 'slip'),
            F('contactAngle', 'Angle', 'number', 90.0, 'deg', when=lambda b: b['motion'] != 'slip' and b.get('wetting') == 'angle', min=0),
        ]
    elif role == 'velocityInlet':
        out[3:3] = [
            F('fluid', 'Fluid coming in', 'choice', 'phase1', options=[['phase1', 'Fluid 1 (%s)' % ctx.phase1], ['phase2', 'Fluid 2 (%s)' % ctx.phase2],
                                                                      ['level', 'Fluid 1 below a height, fluid 2 above']],
              help='Below a height: the faces of the inlet below that height (against gravity) bring fluid 1, those above fluid 2, '
                   'all at the velocity above (a channel inlet with the water up to that height).'),
            F('level', 'Height of fluid 1 at the inlet', 'number', 0.0, 'm', 'Measured against gravity, as the fill level.',
              when=lambda b: b.get('fluid') == 'level'),
        ]
    return out


def one_fluid_boundary_fields(ctx, role):
    """Input fields of one role for one fluid (all flow types but two fluids with a free surface)."""
    comp, turb = ctx.compressible, ctx.turbulent
    absp = comp and not ctx.liquid                  # a liquid's pressure is a level only: gauge
    pres_unit = 'Pa abs' if absp else 'Pa gauge'
    turb_fields = [
        F('intensity', 'Turbulence intensity', 'number', 0.05, '-', 'Velocity fluctuation over mean speed. 0.01 quiet stream, 0.05 pipe or duct, 0.1 strongly disturbed.', min=0),
        F('lengthScale', 'Turbulence length scale', 'number', 0.01, 'm', 'Size of the energy-carrying eddies; about 7 percent of the pipe or duct width.', min=0),
    ] if turb else []
    if role == 'wall':
        motions = [['stationary', 'Stationary'], ['moving', 'Sliding (given velocity)'], ['rotating', 'Rotating'], ['slip', 'Slip (no friction)']]
        if ctx.ph['rotation']:
            motions.insert(1, ['frame', 'Turns with the rotating region' if ctx.sliding else 'Turns with the rotating frame'])
        out = [
            F('motion', 'Wall motion', 'choice', 'stationary', options=motions,
              help='Stationary: no-slip, at rest in the fixed frame. With a rotating frame, choose "turns with the rotating frame" for blades and hub.'),
            F('velocity', 'Wall velocity', 'vector', [0.0, 0.0, 0.0], 'm/s', when=lambda b: b['motion'] == 'moving'),
            F('origin', 'Axis point', 'vector', [0.0, 0.0, 0.0], 'm', when=lambda b: b['motion'] == 'rotating'),
            F('axis', 'Axis direction', 'vector', [1.0, 0.0, 0.0], when=lambda b: b['motion'] == 'rotating'),
            F('rpm', 'Speed', 'number', 0.0, 'rpm', when=lambda b: b['motion'] == 'rotating'),
        ]
        if turb and k_based(ctx):
            # The k-based wall function's own y+ (Cmu^0.25 sqrt(k) y / nu) is what OpenFOAM's yPlus reports on
            # it: in the viscous sublayer k goes to zero and that y+ with it (turbulent pipe, first cell at
            # y+ about 1 from the friction: reported mean 0.024). nutLowReWallFunction keeps nut 0 at the wall,
            # as the k-based one does below y+ 11, and its y+ comes from the wall shear.
            out.append(F('wallTreatment', 'Near-wall cells', 'choice', 'functions',
                         options=[['functions', 'Wall functions (first cell centre at y+ 30 to 100)'],
                                  ['resolved', 'Resolved to the wall (first cell centre at y+ about 1)']],
                         help='Resolved: no wall function (eddy viscosity 0 at the wall); the reported y+ is then '
                              'taken from the wall shear stress. Wall functions: the k-based wall function, whose '
                              'y+ is too small in cells inside the viscous sublayer.',
                         when=lambda b: b['motion'] != 'slip'))
        if comp:
            out += [
                F('thermal', 'Heat', 'choice', 'adiabatic', options=[['adiabatic', 'Adiabatic (no heat flow)'], ['temperature', 'Fixed temperature']]),
                F('T', 'Wall temperature', 'number', 300.0, 'K', when=lambda b: b['thermal'] == 'temperature', min=0),
            ]
        return out
    if role == 'velocityInlet':
        return [
            F('specify', 'Velocity given as', 'choice', 'normal', options=[['normal', 'Speed, normal to the face'], ['components', 'Vector']]),
            F('speed', 'Speed', 'number', 1.0, 'm/s', when=lambda b: b['specify'] == 'normal', help='Positive flows into the domain.'),
            F('velocity', 'Velocity', 'vector', [1.0, 0.0, 0.0], 'm/s', when=lambda b: b['specify'] == 'components'),
        ] + ([F('T', 'Temperature', 'number', 288.15, 'K', min=0)] if comp else []) + turb_fields
    if role == 'massFlowInlet':
        return [
            F('massFlow', 'Mass flow', 'number', 1.0, 'kg/s', 'Total over the patch, into the domain.', min=0),
        ] + ([F('T', 'Temperature', 'number', 288.15, 'K', min=0)] if comp else []) + turb_fields
    if role == 'totalPressureInlet':
        return [
            F('p0', 'Total pressure', 'number', 101325.0 if absp else 0.0, pres_unit),
            F('direction', 'Flow direction', 'choice', 'normal', options=[['normal', 'Normal to the face'], ['vector', 'Given direction']]),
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
            F('backflow', 'If flow comes back in', 'choice', 'prevent', options=[['prevent', 'Hold it out (robust)'], ['allow', 'Let it in']],
              help='Hold it out: the face acts as a wall for returning flow, which keeps a start-up stable. '
                   'Not with the density-based add-on (upwind flux or implicit steps): there returning flow keeps the '
                   'speed of the cell beside the face and only its sideways components are held at 0.'),
        ] + ([F('T', 'Temperature of returning flow', 'number', 288.15, 'K', min=0)] if comp else [])
    if role == 'farField':
        return [
            F('given', 'Free stream given as', 'choice', 'vector', options=[['vector', 'Velocity vector'], ['angle', 'Speed and angle of attack']],
              help='A vector, or a speed and an angle of attack: the same mesh then serves every angle (the body stays where it is, the stream turns).'),
            F('velocity', 'Free-stream velocity', 'vector', [1.0, 0.0, 0.0], 'm/s', when=lambda b: b.get('given', 'vector') != 'angle'),
            F('speed', 'Speed', 'number', 1.0, 'm/s', when=lambda b: b.get('given') == 'angle', help='The speed of the free stream.', min=0),
            F('alpha', 'Angle of attack', 'number', 0.0, 'deg', when=lambda b: b.get('given') == 'angle',
              help='The stream comes along x at 0 degrees and turns towards the second axis of the plane below as the angle grows: at an angle a the velocity is speed times (cos a, sin a).'),
            F('alphaPlane', 'Plane of the angle', 'choice', 'xy', options=[['xy', 'x towards y'], ['xz', 'x towards z']], when=lambda b: b.get('given') == 'angle',
              help='The plane the stream turns in: the plane of the wing section.'),
            F('forcesFollow', 'Drag and lift follow the stream', 'choice', 'yes', options=[['yes', 'Yes: drag along the stream, lift across it'], ['no', 'No: keep the directions under Monitors']], when=lambda b: b.get('given') == 'angle',
              help='With yes, the drag and lift directions under Monitors are set from the angle whenever it changes, so the coefficients are the usual ones at every angle.'),
            F('p', 'Free-stream pressure', 'number', 101325.0 if absp else 0.0, pres_unit),
        ] + ([F('T', 'Free-stream temperature', 'number', 288.15, 'K', min=0)] if comp else []) + ([
            F('intensity', 'Turbulence intensity', 'number', 0.01, '-', min=0),
            F('viscosityRatio', 'Eddy viscosity ratio', 'number', 5.0, '-', 'Turbulent over molecular viscosity in the free stream; 1 to 10 for external flow.', min=0),
        ] if turb else [])
    return []


def bvalues(ctx, patch):
    """The boundary's values with the role's defaults filled in."""
    b = dict(ctx.boundary(patch['name']))
    role = ctx.role(patch)
    b['role'] = role
    for f in boundary_fields(ctx, role):
        if f['key'] not in b or b[f['key']] is None:
            b[f['key']] = copy.deepcopy(f['default'])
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


def patch_plane(ctx, name):
    """Is a patch a plane, and which way does it face?  -> {'planar': the share of its area that faces the
    patch's own direction within 2 degrees, 'normal': that direction, pointing into the domain} or None.

    A cut or snapped mesh leaves some faces of a flat inlet tilted along its edges; on a thin slab they
    can be a quarter of its area. A velocity "normal to the face" blows sideways there."""
    if name in ctx._patch_plane:
        return ctx._patch_plane[name]
    out = None
    try:
        import sys
        import numpy as np
        here = str(Path(__file__).resolve().parents[1] / 'summary')
        if here not in sys.path:
            sys.path.insert(0, here)
        from layer_report import Mesh
        if ctx._mesh is None:
            ctx._mesh = Mesh(str(ctx.case))
        m = ctx._mesh
        q = [x for x in m.patches if x['name'] == name]
        if q and q[0]['n'] > 0:
            f = np.arange(q[0]['start'], q[0]['start'] + q[0]['n'])
            A, mag = m.fArea[f], np.maximum(m.fMag[f], 1e-300)
            unit = A / mag[:, None]
            mean = A.sum(0) / max(np.linalg.norm(A.sum(0)), 1e-300)
            near = unit @ mean > 0.9                           # the faces that face roughly the patch's way
            if near.any():
                n = np.median(unit[near], axis=0)
                n[np.abs(n) < 1e-6] = 0.0                      # an axis direction stays exactly one
                n /= max(np.linalg.norm(n), 1e-300)
                share = float(mag[unit @ n > np.cos(np.radians(2.0))].sum() / mag.sum())
                out = {'planar': share, 'normal': [float(-x) for x in n]}      # face normals point out of the domain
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
    return libs


class Raw(str):
    """A line written as it is (directives)."""


def fmt(d, indent=0):
    pad = '    ' * indent
    lines = []
    width = max([len(str(k)) for k, v in d.items() if not isinstance(v, (dict, Raw))] + [0])
    width = min(max(width + 1, 16), 32)
    for k, v in d.items():
        if isinstance(v, Raw):
            lines.append(pad + v)
        elif isinstance(v, dict):
            lines += [pad + str(k), pad + '{'] + fmt(v, indent + 1) + [pad + '}']
            if indent == 0:
                lines.append('')
        elif isinstance(v, (list, tuple)):
            lines.append(pad + str(k).ljust(width) + '(' + ' '.join(num(x) for x in v) + ');')
        else:
            lines.append(pad + str(k).ljust(width) + num(v) + ';')
    return lines


def foam_file(cls, location, obj, body):
    text = HEADER % (cls, location, obj)
    text += ('\n'.join(fmt(body)) if isinstance(body, dict) else body).rstrip() + '\n\n'
    return text + '// ************************************************************************* //\n'


# ------------------------------------------------------------------ fields --
DIMENSIONS = {
    'U': '[0 1 -1 0 0 0 0]', 'T': '[0 0 0 1 0 0 0]', 'k': '[0 2 -2 0 0 0 0]', 'omega': '[0 0 -1 0 0 0 0]',
    'epsilon': '[0 2 -3 0 0 0 0]', 'nut': '[0 2 -1 0 0 0 0]', 'nuTilda': '[0 2 -1 0 0 0 0]', 'alphat': '[1 -1 -1 0 0 0 0]',
}


def uniform(v):
    return 'uniform ' + (vec(v) if isinstance(v, (list, tuple)) else num(float(v)))


def k_based(ctx):
    return 'k' in ctx.tfields


def field_bc(ctx, field, patch, init):
    """The boundary entry of one field on one patch."""
    b = bvalues(ctx, patch)
    role = b['role']
    tv = ctx.turbulence_values()
    scalar_init = init[field]
    if role == 'constraint':
        return {'type': patch['type']}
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
            return {'type': 'zeroGradient'}
        if motion == 'slip':
            return {'type': 'calculated', 'value': uniform(0)} if field in ('nut', 'alphat') else {'type': 'zeroGradient'}
        if field == 'k':
            return {'type': 'kqRWallFunction', 'value': uniform(scalar_init)}
        if field == 'omega':
            return {'type': 'omegaWallFunction', 'value': uniform(scalar_init)}
        if field == 'epsilon':
            return {'type': 'epsilonWallFunction', 'value': uniform(scalar_init)}
        if field == 'nuTilda':
            return {'type': 'fixedValue', 'value': uniform(0)}
        if field == 'nut':
            if k_based(ctx) and b.get('wallTreatment') == 'resolved':
                return {'type': 'nutLowReWallFunction', 'value': uniform(0)}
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
                if b['specify'] == 'normal':
                    # A flat inlet whose faces are not all in its plane (tilted faces along its edges):
                    # one direction for the whole patch, the plane's normal. A curved inlet, or one that
                    # is exactly flat, keeps the face-by-face normal.
                    g = patch_plane(ctx, patch['name']) if isinstance(patch, dict) and patch.get('name') else None
                    # (A flat inlet of a case whose mesh is replaced during the run as well: OpenFOAM's mapping of
                    # the fields onto the new mesh fails on the face-by-face condition in a parallel run.)
                    swapped = getattr(ctx, 'moved_body', False) and bool(remesh_times(ctx.m))
                    if g and (0.5 <= g['planar'] < 0.9999 or (swapped and g['planar'] >= 0.5)):
                        return {'type': 'fixedValue', 'value': uniform([float(b['speed']) * x for x in g['normal']])}
                    return {'type': 'surfaceNormalFixedValue', 'refValue': uniform(-float(b['speed']))}
                return {'type': 'fixedValue', 'value': uniform(b['velocity'])}
            if role == 'massFlowInlet':
                if ctx.compressible:
                    return {'type': 'flowRateInletVelocity', 'massFlowRate': num(float(b['massFlow'])), 'value': uniform([0, 0, 0])}
                return {'type': 'flowRateInletVelocity', 'volumetricFlowRate': num(float(b['massFlow']) / ctx.rho), 'value': uniform([0, 0, 0])}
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
        if field == 'k':
            return {'type': 'turbulentIntensityKineticEnergyInlet', 'intensity': num(I), 'value': uniform(scalar_init)}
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


def domain_length(ctx):
    """The largest extent of the mesh (checkMesh's bounding box, else the mesh's points), 1 m if neither is known."""
    bounds = ctx.quality.get('bounds')
    if bounds:
        return max(bounds[1][i] - bounds[0][i] for i in range(3))
    try:
        import sys
        here = str(Path(__file__).resolve().parents[1] / 'summary')
        if here not in sys.path:
            sys.path.insert(0, here)
        from layer_report import Mesh
        if ctx._mesh is None:
            ctx._mesh = Mesh(str(ctx.case))
        pts = ctx._mesh.P
        return float(max(pts.max(0) - pts.min(0)))
    except Exception:
        return 1.0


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
    if ctx.compressible and not ctx.liquid and p <= 0:
        p = 101325.0                                # a gas needs an absolute pressure; a liquid's is a level
    return {'U': [float(x) for x in ini['U']], 'p': ctx.p_file(p), 'T': float(ini['T']),
            'k': tv['k'], 'omega': tv['omega'], 'epsilon': tv['epsilon'], 'nuTilda': tv['nuTilda'],
            'nut': 0.0, 'alphat': 0.0}


def field_file(ctx, field):
    if getattr(ctx, 'vof', False):
        return vof_field_file(ctx, field)
    init = initial_values(ctx)
    dims = '[1 -1 -2 0 0 0 0]' if field == 'p' and ctx.compressible else '[0 2 -2 0 0 0 0]' if field == 'p' else DIMENSIONS[field]
    bf = {}
    for p in ctx.patches:
        bf[p['name']] = field_bc(ctx, field, p, init)
    body = {'dimensions': dims, 'internalField': uniform(init[field]), 'boundaryField': bf}
    return foam_file('volVectorField' if field == 'U' else 'volScalarField', '0', field, body)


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
        return {'type': patch['type']}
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
    dims = {'U': DIMENSIONS['U'], 'p_rgh': '[1 -1 -2 0 0 0 0]', ctx.alpha: '[0 0 0 0 0 0 0]'}.get(field) or DIMENSIONS[field]
    bf = {p['name']: vof_field_bc(ctx, field, p, init) for p in ctx.patches}
    body = {'dimensions': dims, 'internalField': uniform(init[field]), 'boundaryField': bf}
    return foam_file('volVectorField' if field == 'U' else 'volScalarField', '0', field, body)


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
    return foam_file('dictionary', 'system', 'setFieldsDict', {'defaultValues': {a: 0}, 'zones': zones})


def phase_properties(ctx):
    return foam_file('dictionary', 'constant', 'phaseProperties', {'phases': [ctx.phase1, ctx.phase2],
                                                                    'sigma': float(ctx.ph.get('sigma', 0.07))})


def phase_physical_properties(ctx, which):
    name, rho, mu = (ctx.phase1, ctx.rho1, ctx.mu1) if which == 1 else (ctx.phase2, ctx.rho2, ctx.mu2)
    body = {'viscosityModel': 'constant', 'nu': num(mu / rho if rho > 0 else 1e-6), 'rho': num(rho)}
    return foam_file('dictionary', 'constant', 'physicalProperties.' + name, body)


def gravity_file(ctx):
    return foam_file('uniformDimensionedVectorField', 'constant', 'g',
                     {'dimensions': '[0 1 -2 0 0 0 0]', 'value': vec(ctx.ph.get('gravity', [0, 0, -9.81]))})


def reference_height_file(ctx):
    return foam_file('uniformDimensionedScalarField', 'constant', 'hRef',
                     {'dimensions': '[0 1 0 0 0 0 0]', 'value': num(vof_reference_height(ctx))})


def vof_fixes_pressure(ctx):
    return any(ctx.role(q) in ('pressureOutlet', 'atmosphere') for q in ctx.patches)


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
    grad = {'default': gscheme, 'limited': ('cellLimited %s %g' % (gscheme, glim)) if glim > 0 else gscheme, 'grad(U)': '$limited'}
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
    return foam_file('dictionary', 'system', 'fvSchemes', body)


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
    control = {'momentumPredictor': False, 'nOuterCorrectors': max(1, int(n['outerCorrectors'])),
               'nCorrectors': max(1, int(n['pressureCorrectors'])), 'nNonOrthogonalCorrectors': ncorr}
    if not vof_fixes_pressure(ctx):
        # a closed box: p is pinned at the highest cell to the starting pressure
        point = vof_reference_point(ctx)
        if point is not None:
            control['pRefPoint'] = vec(point)
        else:
            control['pRefCell'] = 0
        control['pRefValue'] = ctx.p_file(ctx.m['initial']['p'])
    body = {'solvers': solvers, 'PIMPLE': control, 'relaxationFactors': {'equations': {'".*"': 1}}}
    return foam_file('dictionary', 'system', 'fvSolution', body)


# --------------------------------------------------------------- constant --
def momentum_transport(ctx):
    kind = ctx.turb['kind']
    if kind == 'laminar':
        body = {'simulationType': 'laminar'}
    elif kind == 'RAS':
        body = {'simulationType': 'RAS', 'RAS': {'model': ctx.model_name, 'turbulence': True, 'printCoeffs': True}}
    else:
        body = {'simulationType': 'LES', 'LES': {'model': ctx.model_name, 'turbulence': True, 'printCoeffs': True,
                                               'delta': 'cubeRootVol', 'cubeRootVolCoeffs': {'deltaCoeff': 1}}}
    return foam_file('dictionary', 'constant', 'momentumTransport', body)


def physical_properties(ctx):
    if not ctx.compressible:
        body = {'viscosityModel': 'constant', 'nu': '[0 2 -1 0 0 0 0] ' + num(ctx.nu)}
        return foam_file('dictionary', 'constant', 'physicalProperties', body)
    if ctx.liquid:
        body = {
            'thermoType': {'type': 'heRhoThermo', 'mixture': 'pureMixture', 'transport': 'const', 'thermo': 'eConst',
                           'equationOfState': 'rhoConst', 'specie': 'specie', 'energy': 'sensibleInternalEnergy'},
            'mixture': {'specie': {'molWeight': ctx.W}, 'equationOfState': {'rho': ctx.rho},
                        'thermodynamics': {'Cv': ctx.Cp, 'hf': 0}, 'transport': {'mu': ctx.mu, 'Pr': ctx.Pr}},
        }
        return foam_file('dictionary', 'constant', 'physicalProperties', body)
    suth = ctx.ph['viscosityLaw'] == 'sutherland'
    suth = suth and not ctx.inviscid
    transport = {'As': 1.4792e-06, 'Ts': 116.0, 'Pr': ctx.Pr} if suth else {'mu': ctx.mu, 'Pr': ctx.Pr}
    body = {
        'thermoType': {'type': 'hePsiThermo', 'mixture': 'pureMixture', 'transport': 'sutherland' if suth else 'const',
                       'thermo': 'hConst', 'equationOfState': 'perfectGas', 'specie': 'specie',
                       'energy': 'sensibleInternalEnergy' if ctx.density_based else 'sensibleEnthalpy'},
        'mixture': {'specie': {'molWeight': ctx.W}, 'thermodynamics': {'Cp': ctx.Cp, 'hf': 0}, 'transport': transport},
    }
    return foam_file('dictionary', 'constant', 'physicalProperties', body)


def fv_models(ctx):
    """The work the rotating frame does on the gas, for the pressure-based solver. OpenFOAM's rotating frame (13 and 14)
    changes the momentum equation only; the energy equation carries the absolute total enthalpy with the
    relative flow, so without this term a rotor adds no energy at steady state (OpenFOAM issue 4242)."""
    ph = ctx.ph
    body = {'rotatingFrameWork': {'type': 'rotatingFrameWork',
                                  'libs': Raw('libs            ("%s");' % addon_path('librotatingFrameWork.so')),
                                  'origin': vec(ph['rotationOrigin']), 'axis': vec(unit(ph['rotationAxis'])),
                                  'omega': num(float(ph['rotationRpm']) * math.pi / 30.0)}}
    return foam_file('dictionary', 'constant', 'fvModels', body)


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
    return ('the band is drawn in to %s m: boundary %s is %.3g m from the body%s' % (
        num(band['outer']), band['patch'], band['gap'],
        (' (the mesh moves with the body within %s m)' % num(band['inner'])) if band['inner'] < band['userInner'] else ''))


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
        err = 'turning about two axes but not the third is not available: free one axis, all three, or none'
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
             'rho': 'rhoInf', 'rhoInf': ctx.rho, 'report': True, 'accelerationRelaxation': 0.9, 'solver': solver}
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
    return foam_file('dictionary', 'constant', 'dynamicMeshDict', {'mover': head})


def body_restraint_fields(ph, b_in):
    """The form fields of the springs and dampers (b_in: ' (in the body's system)' or '')."""
    centre = [float(x) for x in ph.get('bodyCentre', [0, 0, 0])]
    attach = ph.get('bodySpringAttach') if ph.get('bodySpringAttach') is not None else centre
    anchor = ph.get('bodySpringAnchor') if ph.get('bodySpringAnchor') is not None else attach
    n_turn = sum(bool(ph.get(x, True)) for x in ('bodyTurnX', 'bodyTurnY', 'bodyTurnZ'))
    return [
        _field('physics.bodySpringStiffness', 'Spring: stiffness', 'number', ph.get('bodySpringStiffness', 0.0), unit='N/m', min=0,
               help='A spring between a point fixed in space and a point of the body. The force is stiffness x (length - rest length), along the spring.'),
        _field('physics.bodySpringAnchor', 'Spring: fixed point' + b_in, 'vector', anchor, unit='m',
               help='Where the spring is fixed. Left as it is, it is where the point on the body starts: the spring is relaxed at the start.'),
        _field('physics.bodySpringAttach', 'Spring: point on the body' + b_in, 'vector', attach, unit='m',
               help='Where the spring holds the body, where that point is at the start. Left as it is: the centre of mass (the spring does not turn the body).'),
        _field('physics.bodySpringRestLength', 'Spring: rest length', 'number', ph.get('bodySpringRestLength', 0.0), unit='m', min=0),
        _field('physics.bodySpringDamping', 'Spring: damping', 'number', ph.get('bodySpringDamping', 0.0), unit='N s/m', min=0,
               help='Against the speed along the spring.'),
        _field('physics.bodyDamper', 'Damper on the travel', 'number', ph.get('bodyDamper', 0.0), unit='N s/m', min=0,
               help='A force against the body\'s velocity: coefficient x velocity.'),
        _field('physics.bodyTurnSpringStiffness', 'Turning spring: stiffness', 'number', ph.get('bodyTurnSpringStiffness', 0.0), unit='N m/rad', min=0,
               help='Turns the body back towards its starting attitude'
                    + (': moment = stiffness x angle, about the free axis.' if n_turn == 1 else
                       ' about whichever axis it has turned: moment = stiffness x sin(angle) (OpenFOAM\'s spherical spring; like stiffness x angle for small '
                       'angles).' if n_turn == 3 else '. The body is not free to turn now.')),
        _field('physics.bodyTurnSpringDamping', 'Turning spring: damping', 'number', ph.get('bodyTurnSpringDamping', 0.0), unit='N m s/rad', min=0),
        _field('physics.bodyTurnDamper', 'Damper on the turning', 'number', ph.get('bodyTurnDamper', 0.0), unit='N m s/rad', min=0,
               help='A moment against the rate of turning: coefficient x rate.'),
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
    return foam_file('dictionary', 'constant', 'dynamicMeshDict', body)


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
                 'rho': 'rhoInf', 'rhoInf': ctx.rho, 'report': True, 'accelerationRelaxation': 0.9,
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
        return foam_file('dictionary', 'constant', 'dynamicMeshDict', {'mover': head})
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
    return foam_file('dictionary', 'constant', 'dynamicMeshDict', {'mover': mover})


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
        '0/%s/T' % region: foam_file('volScalarField', '0/' + region, 'T', {
            'dimensions': '[0 0 0 1 0 0 0]', 'internalField': uniform(T0), 'boundaryField': bnd}),
        'constant/%s/physicalProperties' % region: foam_file('dictionary', 'constant/' + region, 'physicalProperties', {
            'thermoType': 'constSolidThermo',
            'rho': {'type': 'uniform', 'value': float(v['rho'])}, 'Cv': {'type': 'uniform', 'value': float(v['Cp'])},
            'kappa': {'type': 'uniform', 'value': float(v['kappa'])}}),
        'system/%s/fvSchemes' % region: foam_file('dictionary', 'system/' + region, 'fvSchemes', {
            'ddtSchemes': {'default': 'steadyState' if steady else scheme}, 'gradSchemes': {'default': 'Gauss linear'},
            'divSchemes': {'default': 'none'}, 'laplacianSchemes': {'default': 'Gauss linear corrected'},
            'interpolationSchemes': {'default': 'linear'}, 'snGradSchemes': {'default': 'corrected'}}),
        'system/%s/fvSolution' % region: foam_file('dictionary', 'system/' + region, 'fvSolution', {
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
    body = {'rotatingFrame': {'cellZone': zone, 'origin': vec(ph['rotationOrigin']), 'axis': vec(unit(ph['rotationAxis'])),
                              'omega': num(float(ph['rotationRpm']) * math.pi / 30.0)}}
    return foam_file('dictionary', 'constant', 'MRFProperties', body)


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
    return foam_file('dictionary', 'system', 'fvSchemes', body)


def pseudo_ramp(model):
    """(iterations before the rise, Courant number at the start, Courant number after it) for a run that marches
    in pseudo time with the pressure-based solver, or None where the Courant number stays as it is."""
    ph, n = model['physics'], model['numerics']
    if ph.get('time') != 'pseudo' or ph.get('flow') == 'supersonic':
        return None
    co, top = float(n.get('pseudoCo', 0.5)), float(n.get('pseudoCoMax', 0.0))
    return (max(1, int(n.get('pseudoRampAfter', 200))), co, top) if top > co else None


def shock_solution(ctx):
    body = {'solvers': {
        '"(rho|rhoU|rhoE).*"': {'solver': 'diagonal'},
        '"U.*"': {'solver': 'smoothSolver', 'smoother': 'GaussSeidel', 'nSweeps': 2, 'tolerance': 1e-9, 'relTol': 0.01},
        '"e.*"': {'solver': 'smoothSolver', 'smoother': 'GaussSeidel', 'nSweeps': 2, 'tolerance': 1e-10, 'relTol': 0.01},
    }}
    if ctx.turbulent:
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
    elif ctx.rotating or ctx.upwind_flux:
        # Two stages per step: in a frame that moves faster than sound the single forward step lets waves
        # that travel round the annulus grow (ring test: 7 % of the pressure in 8000 steps, none with two).
        # The upwind fluxes get them in any frame: with second-order reconstruction the single forward step
        # lets the long waves of a smooth subsonic field grow (Mach 0.1 bump, HLLC: |U| up to 4 times the
        # inflow within 2400 steps; tests/solver/density_based).
        # The local time step may grow by half from cell to cell (the default, 2 %, holds a mesh with a
        # 100-fold range of cell sizes to a few times its smallest cell's step everywhere).
        body['PIMPLE'].update({'nOuterCorrectors': 2})
        if ctx.pseudo:
            body['PIMPLE'].update({'rDeltaTSmoothingCoeff': 0.5})
    return foam_file('dictionary', 'system', 'fvSolution', body)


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
    # compressible and supersonic flow on Gauss linear, where it has not been compared.
    gchoice = n.get('gradient', 'auto')
    if gchoice == 'auto':
        gchoice = 'gaussLinear' if ctx.compressible else 'leastSquares'
    gscheme = 'leastSquares' if gchoice == 'leastSquares' else 'Gauss linear'
    glim = float(n.get('gradientLimiter', 1.0))
    grad = {'default': gscheme, 'limited': ('cellLimited %s %g' % (gscheme, glim)) if glim > 0 else gscheme, 'grad(U)': '$limited'}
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
    return foam_file('dictionary', 'system', 'fvSchemes', body)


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
        solvers[group] = {'solver': 'PBiCGStab', 'preconditioner': 'DILU', 'tolerance': 1e-10, 'relTol': 0.1}
        solvers[group_final] = {'solver': 'PBiCGStab', 'preconditioner': 'DILU', 'tolerance': 1e-10, 'relTol': 0}
    else:
        # Conjugate gradients with multigrid as the preconditioner. Plain GAMG with a Gauss-Seidel smoother
        # needed 74 cycles per solve on a pipe with wall-resolved layers (cells several hundred times longer
        # than thick, which multigrid smooths badly): 3.2 s per iteration on 16 processes. With multigrid
        # inside conjugate gradients 6 cycles and 1.4 s, the same residual history (2026-11-23).
        solvers['p'] = {'solver': 'PCG',
                        'preconditioner': {'preconditioner': 'GAMG', 'smoother': 'DICGaussSeidel',
                                           'tolerance': 1e-5, 'relTol': 0},
                        'tolerance': 1e-8, 'relTol': 0.01}
        solvers['pFinal'] = {'$p': Raw('$p;'), 'relTol': 0}
        solvers['Phi'] = {'$p': Raw('$p;')}
        solvers[group] = {'solver': 'smoothSolver', 'smoother': 'symGaussSeidel', 'tolerance': 1e-9, 'relTol': 0.1}
        solvers[group_final] = {'solver': 'smoothSolver', 'smoother': 'symGaussSeidel', 'tolerance': 1e-9, 'relTol': 0}
    body = {'solvers': solvers}
    turb_group = '"(%s)"' % '|'.join(list(ctx.tfields) + ([ctx.energy] if ctx.compressible else [])) if (ctx.tfields or ctx.compressible) else None
    if ctx.steady:
        control = {'nNonOrthogonalCorrectors': ncorr, 'residualControl': {'p': target, 'U': target}}
        if turb_group:
            control['residualControl'][turb_group] = target
        if ctx.compressible:
            control['transonic'] = bool(ctx.ph['transonic'])
            body['PIMPLE'] = control
        else:
            control['consistent'] = False
            body['SIMPLE'] = control
        relax = {'fields': {'p': float(n['relaxP'])}, 'equations': {'U': float(n['relaxU'])}}
        if ctx.compressible:
            relax['fields']['rho'] = 0.05
        if turb_group:
            relax['equations'][turb_group] = float(n['relaxTurbulence'])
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
        control = {'momentumPredictor': True, 'nOuterCorrectors': outer, 'nCorrectors': max(1, int(n['pressureCorrectors'])),
                   'nNonOrthogonalCorrectors': ncorr}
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
        body['relaxationFactors'] = {'equations': {'".*"': 1}}
    if (ctx.liquid or not ctx.compressible) and not ctx.fixes_pressure():
        # a closed box (of liquid, or of incompressible fluid: a lid-driven cavity): the pressure level is free, pin
        # it in one cell. Before 2026-11-26 only the liquid got this, and incompressibleFluid stopped at once in a
        # closed box ("Unable to set reference cell for field p") although the form said p would be pinned.
        key = 'PIMPLE' if 'PIMPLE' in body else 'SIMPLE'
        body[key].update({'pRefCell': 0, 'pRefValue': ctx.p_file(ctx.m['initial']['p'])})
    body['potentialFlow'] = {'nNonOrthogonalCorrectors': max(ncorr, 3)}
    return foam_file('dictionary', 'system', 'fvSolution', body)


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
    return foam_file('dictionary', 'system', 'fvConstraints', body)


# ---------------------------------------------------------------- monitors --
MONITOR_KINDS = {'force': 'Force and moment', 'surface': 'Value on patches', 'volume': 'Value in a region',
                 'probe': 'Value at a point'}
MONITOR_OPERATIONS = {
    'surface': [['areaAverage', 'Average'], ['min', 'Smallest'], ['max', 'Largest'], ['areaIntegrate', 'Integral over the area']],
    'volume': [['volAverage', 'Average'], ['min', 'Smallest'], ['max', 'Largest'], ['volIntegrate', 'Integral over the volume']],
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
    return out


def monitor_items(ctx):
    """The further monitors of the setup, each with what it lacks filled in and what left the case taken out."""
    mon = ctx.m['monitors']
    names = [p['name'] for p in ctx.patches]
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
            if ctx.role(p) in ('velocityInlet', 'massFlowInlet', 'totalPressureInlet', 'pressureOutlet', 'farField',
                               'supersonicInlet', 'supersonicOutlet'):
                funcs['flow_' + p['name']] = {
                    'type': 'surfaceFieldValue', 'libs': Raw('libs            ("libfieldFunctionObjects.so");'),
                    'select': 'patch', 'patch': p['name'], 'fields': ['rhoPhi' if ctx.vof else 'phi'], 'operation': 'sum',
                    'writeFields': False, 'writeControl': 'timeStep', 'writeInterval': 1, 'log': False}
    for name in [n for n in mon.get('pressurePatches', []) if n in names]:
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
SCENE_KINDS = ('slice', 'iso', 'patches', 'vectors')
SCENE_KIND_NAME = {'slice': 'plane cut', 'iso': 'iso-surface', 'patches': 'surface', 'vectors': 'arrows'}
# quantities OpenFOAM computes from the velocity (function object type, the vector ones)
SCENE_COMPUTED = {'Q': 'Q', 'Lambda2': 'Lambda2', 'vorticity': 'vorticity', 'wallShearStress': 'wallShearStress'}
SCENE_VECTORS = {'U', 'vorticity', 'wallShearStress'}


def scenes_of(model, recorded=False):
    out = {n: s for n, s in (model.get('scenes') or {}).items() if isinstance(s, dict)}
    return {n: s for n, s in out.items() if s.get('record', True)} if recorded else out


def scene_known(ctx):
    """The OpenFOAM fields a scene can sample in this setup."""
    known = set(ctx.fields) | {'p'} | set(SCENE_COMPUTED)
    if ctx.compressible or ctx.vof:
        known.add('rho')
    if ctx.vof:
        known.add('p_rgh')
    if ctx.vof:
        known.discard('wallShearStress')        # (not offered for two fluids: not tried with their transport model)
    return known


def scene_sampled(ctx, fid):
    """The OpenFOAM fields a Results-tab quantity is made of (tools/post/fields.py values())."""
    name = str(fid).split(':')[0]
    if name == 'pTotal':
        return ['p', 'U'] + (['T'] if ctx.compressible and not ctx.liquid else []) + (['rho'] if ctx.vof else [])
    if name == 'Cp':
        return ['p']
    if name == 'Ma':
        return ['U', 'T']
    if name == 'rho' and ctx.compressible and not ctx.density_based:
        return ['p', 'T', 'rho']
    return [name]


def scene_iso(ctx, of, value):
    """The field an iso-surface is taken of in OpenFOAM, the value in its units, and the vector whose magnitude must
    be computed first (or None). A quantity that is not one field (a component, total pressure, ...) -> (None, ...)."""
    of = str(of)
    if ':' in of or of in ('pTotal', 'Cp', 'Ma') or (of == 'rho' and ctx.compressible and not ctx.density_based):
        return None, None, None
    if of in SCENE_VECTORS:
        return 'mag_' + of, float(value), of
    v = float(value)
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


def scene_control(ctx, s):
    """(writeControl, writeInterval) of a scene."""
    if s.get('every', 'steps') == 'time' and not ctx.iterating:
        return ('adjustableRunTime' if ctx.m['run']['adjustTimeStep'] else 'runTime'), float(s.get('interval', 0.01))
    return 'timeStep', max(1, int(s.get('steps', 10)))


def scene_functions(ctx):
    """The function objects of the recorded scenes, in the order they must run: the computed quantities first."""
    scenes = scenes_of(ctx.m, recorded=True)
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
            sampled = scene_sampled(ctx, L.get('field', 'p')) + (['U'] if kind == 'vectors' else [])
            if kind == 'slice' or kind == 'vectors':
                d = {'type': 'cutPlane', 'planeType': 'pointAndNormal', 'point': vec(L.get('origin', [0, 0, 0])),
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


def scene_problems(ctx, add):
    scenes = scenes_of(ctx.m)
    if not scenes:
        return
    known = scene_known(ctx)
    patch_names = scene_patch_names(ctx)
    for name, s in scenes.items():
        where = 'scenes.%s.record' % name
        if not SCENE_NAME.match(name):
            add('error', where, 'the recorded view "%s" needs a name of letters, digits and _ (starting with a letter)' % name)
            continue
        if not s.get('record', True):
            continue
        if s.get('every', 'steps') == 'time' and not ctx.iterating and not float(s.get('interval', 0)) > 0:
            add('error', 'scenes.%s.interval' % name, 'the recorded view %s: the interval must be above 0 s' % name)
        if s.get('every', 'steps') == 'time' and ctx.iterating:
            add('warning', 'scenes.%s.every' % name, 'the recorded view %s: a steady run has no solution time; it is recorded every %d iterations'
                % (name, max(1, int(s.get('steps', 10)))))
        layers = [L for L in s.get('layers') or [] if isinstance(L, dict)]
        if not layers:
            add('error', where, 'the recorded view %s has nothing in it' % name)
        for i, L in enumerate(layers, 1):
            what = 'the recorded view %s, %s %d' % (name, SCENE_KIND_NAME.get(L.get('kind'), 'layer'), i)
            if L.get('kind') not in SCENE_KINDS:
                add('error', where, '%s: %s cannot be recorded during the run (only plane cuts, iso-surfaces, surfaces and arrows)' % (what, L.get('kind')))
                continue
            for f in scene_sampled(ctx, L.get('field', 'p')):
                if f not in known:
                    add('error', where, '%s: %s is not computed in this setup' % (what, L.get('field')))
            if L.get('kind') == 'iso':
                iso, _, vector = scene_iso(ctx, L.get('of', 'p'), L.get('value', 0.0))
                if iso is None:
                    add('error', where, '%s: an iso-surface of %s cannot be recorded (choose a field itself, such as p, Q or a phase fraction)' % (what, L.get('of')))
                elif (vector or iso) not in known:
                    add('error', where, '%s: %s is not computed in this setup' % (what, L.get('of')))
            if L.get('kind') == 'patches' and not scene_targets(ctx, L, patch_names):
                add('error', where, '%s: no selected patch carries %s (solid patches carry temperature)' % (what, L.get('field')))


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
                          else '%s' % SCENE_KIND_NAME.get(L.get('kind'), '?')) + ' coloured by %s' % L.get('field', '?') for L in layers)
        out.append(_field(None, name, 'info', what or 'empty', action='scene-remove:' + name, actionLabel='Remove',
                          help='Set up in the Results tab ("Record this view during the run"); change the picture there and save it again under the same name.'))
        out.append(_field(base + 'record', 'Record %s during the run' % name, 'bool', bool(s.get('record', True))))
        if not s.get('record', True):
            continue
        if not ctx.iterating:
            out.append(_field(base + 'every', 'Record every', 'choice', s.get('every', 'steps'),
                              options=[['steps', 'N time steps'], ['time', 'given interval of solution time']],
                              help='A given interval of solution time gives evenly spaced frames (the time step is shortened a little to land on them when it is adjusted to the flow). Every N time steps follows the steps the run takes.'))
        if ctx.iterating or s.get('every', 'steps') == 'steps':
            out.append(_field(base + 'steps', 'Every', 'number', max(1, int(s.get('steps', 10))), unit='iterations' if ctx.iterating else 'time steps', min=1, integer=True))
        else:
            out.append(_field(base + 'interval', 'Every', 'number', float(s.get('interval', 0.01)), unit='s', min=0))
        out.append(_field(None, 'Disk', 'info', scene_disk_text(ctx, s)))
    return out


def set_scene(case, model, name, scene):
    """Add or replace a recorded view (as the Results tab saves it). Returns the new model."""
    name = str(name).strip()
    if not SCENE_NAME.match(name):
        raise SetupError('give the recorded view a name of letters, digits and _, starting with a letter (at most 40)')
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
            else:
                out['patches'] = [str(p) for p in L.get('patches') or []]
        except (KeyError, TypeError, ValueError):
            raise SetupError('a %s of the view is not complete (plane, value or patches missing)' % SCENE_KIND_NAME[kind])
        if L.get('name'):
            out['name'] = str(L['name'])[:80]
        layers.append(out)
    if not layers:
        raise SetupError('the view has nothing in it to record')
    every = scene.get('every', 'steps')
    if every not in ('steps', 'time'):
        raise SetupError('record every: steps or time')
    s = {'record': bool(scene.get('record', True)), 'every': every, 'steps': max(1, int(scene.get('steps', 10))),
         'interval': float(scene.get('interval', 0.01)), 'layers': layers, 'view': scene.get('view') or {}}
    if every == 'time' and not s['interval'] > 0:
        raise SetupError('the interval must be above 0 s')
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
    body.update({'purgeWrite': int(run['keepLast']), 'writeFormat': run['writeFormat'], 'writePrecision': 8,
                 'writeCompression': 'off', 'timeFormat': 'general', 'timePrecision': 8, 'runTimeModifiable': True})
    funcs = monitor_functions(ctx)
    funcs.update(scene_functions(ctx))
    if funcs:
        body['functions'] = funcs
    libs = addon_libs(ctx)
    if libs:
        body['libs'] = Raw('libs              (%s);' % ' '.join('"%s"' % addon_path(l) for l in libs))
    return foam_file('dictionary', 'system', 'controlDict', body)


def decompose_dict(ctx):
    n = max(1, int(ctx.m['run']['cores']))
    return foam_file('dictionary', 'system', 'decomposeParDict', {'numberOfSubdomains': n, 'method': 'scotch'})


# ---------------------------------------------------------------- generate --
def ph_turb(model):
    return model['physics'].get('turbulence', 'laminar')


VOF_NAME = re.compile(r'^[A-Za-z][A-Za-z0-9_]*$')


def vof_problems(ctx, roles, add):
    """What does not go with two fluids and a free surface in this first version, and what is wrong in its inputs."""
    ph, ini = ctx.ph, ctx.m['initial']
    if ph['time'] != 'transient':
        add('error', 'physics.time', 'two fluids with a free surface are solved in time only (OpenFOAM\'s VoF solver has no steady '
            'or pseudo-time algorithm): choose Transient; a steady free surface is where the transient run settles')
    if ph['rotation'] or ctx.m['physics'].get('bodyMotion'):
        add('error', 'physics.rotation' if ph['rotation'] else 'physics.bodyMotion',
            'two fluids with a free surface are not available together with a rotating frame, a sliding or moving mesh or a body '
            'moved by the flow in this version (not tested together): switch the motion off')
    if ctx.cht:
        add('error', 'physics.flow', 'two fluids with a free surface carry no temperature: heat conduction in a solid needs the flow with energy')
    for name, r in roles.items():
        if r not in VOF_ROLES:
            alt = {'farField': 'use "Open to the atmosphere" for a boundary open to the air',
                   'massFlowInlet': 'give the velocity instead (velocity inlet)',
                   'totalPressureInlet': 'use "Open to the atmosphere" (a total pressure with the lighter fluid flowing in) or a velocity inlet'}.get(r, '')
            add('error', 'boundaries.' + name, '%s: %s is not available with two fluids%s' % (name, ROLES.get(r, {}).get('label', r).lower(), (': ' + alt) if alt else ''))
    for key, label in (('phase1', 'fluid 1'), ('phase2', 'fluid 2')):
        if not VOF_NAME.match(str(ph.get(key, ''))):
            add('error', 'physics.' + key, 'the name of %s is a word of letters, digits and _ starting with a letter (it names OpenFOAM\'s files)' % label)
    if str(ph.get('phase1')) == str(ph.get('phase2')):
        add('error', 'physics.phase2', 'the two fluids need different names')
    if min(ctx.rho1, ctx.rho2, ctx.mu1, ctx.mu2) <= 0:
        add('error', 'physics.rho1', 'the densities and viscosities of both fluids must be above zero')
    if float(ph.get('sigma', 0)) < 0:
        add('error', 'physics.sigma', 'the surface tension cannot be negative (0: none)')
    if mag(ph.get('gravity', [0, 0, 0])) == 0:
        add('warning', 'physics.gravity', 'no gravity: nothing pulls the heavier fluid down; the fill level and the reference height are then measured along z')
    if ini.get('fill', 'level') == 'level' and ctx.rho1 < ctx.rho2:
        add('warning', 'initial.fillLevel', 'fluid 1 below the fill level is the lighter one: it will rise through fluid 2')
    for i, r in enumerate(vof_regions(ctx), 1):
        where = 'initial.region%d.shape' % i
        if r['shape'] not in VOF_SHAPES:
            add('error', where, 'region %d: the shape is a box, a sphere or a cylinder' % i)
        elif r['shape'] == 'box' and any(float(a) >= float(b) for a, b in zip(r['min'], r['max'])):
            add('error', 'initial.region%d.max' % i, 'region %d: each coordinate of the box\'s highest corner must be above that of its lowest' % i)
        elif r['shape'] in ('sphere', 'cylinder') and float(r['radius']) <= 0:
            add('error', 'initial.region%d.radius' % i, 'region %d: the radius must be above zero' % i)
        elif r['shape'] == 'cylinder' and mag([float(a) - float(b) for a, b in zip(r['point1'], r['point2'])]) == 0:
            add('error', 'initial.region%d.point2' % i, 'region %d: the two ends of the cylinder\'s axis must differ' % i)
    if not ctx.m['run'].get('adjustTimeStep', True):
        add('warning', 'run.adjustTimeStep', 'with a fixed time step the interface Courant number is not watched: a step too long for the '
            'flow at the interface smears it or breaks the run off')
    if ctx.m['initial'].get('potentialFlow'):
        add('warning', 'initial.potentialFlow', 'the start from a potential-flow solution is not used with two fluids')


def problems(case, model):
    """What stops the setup from being written or run, and what deserves a second look."""
    ctx = Ctx(case, model)
    out = []

    def add(level, where, text):
        out.append({'level': level, 'where': where, 'message': text})

    if not ctx.patches:
        add('error', 'case', 'this case has no mesh (constant/polyMesh/boundary)')
        return out
    roles = {p['name']: ctx.role(p) for p in ctx.patches}
    for name, r in roles.items():
        if r == 'unassigned':
            add('error', 'boundaries.' + name, 'patch %s has no boundary condition yet' % name)
    missing = [l for l in addon_libs(ctx) if not (addon_dir() / l).exists()]
    if ctx.density_based and ctx.density_flux not in DENSITY_FLUX_SCHEMES:
        add('error', 'numerics.densityFlux', 'unknown face flux %s: central, ausm, hllc or roe' % ctx.density_flux)
    if ctx.density_implicit:
        n = model['numerics']
        cst, cmin, cmax = (float(n.get(k, d)) for k, d in (('cflStart', 5.0), ('cflMin', 1.0), ('cflMax', 100.0)))
        if cmin <= 0:
            add('error', 'numerics.cflMin', 'the lowest Courant number must be above 0')
        if cst < cmin:
            add('error', 'numerics.cflStart', 'the starting Courant number (%g) is below the lowest (%g)' % (cst, cmin))
        if not 0 <= float(n.get('cflMaxUpdate', 0.2)) < 1:
            add('error', 'numerics.cflMaxUpdate', 'the largest change in one iteration is a share of the value: 0 (no limit) to below 1; 0.2 is usual')
        if cmax < max(cst, cmin):
            add('error', 'numerics.cflMax', 'the highest Courant number (%g) is below the %s (%g)' % (cmax, 'starting one' if cst >= cmin else 'lowest', max(cst, cmin)))
    elif ctx.density_based and not ctx.pseudo and str(model['numerics'].get('densityStepping', 'explicit')) == 'implicit':
        add('warning', 'numerics.densityStepping', 'the implicit step is for steady runs: this transient run steps explicitly')
    if missing:
        lib_where = 'numerics.densityFlux' if ctx.upwind_flux else 'numerics.densityStepping'
        add('error', 'physics.rotation' if ctx.rotating else (lib_where if missing == ['libdensityFluid.so'] else 'physics.flow'),
            'this setup needs the compiled OpenFOAM add-ons (%s), which are not built for OpenFOAM %s yet: '
            'run OPENFOAM_VERSION=%s tools/solver/openfoam/build.sh'
            % (', '.join(missing), openfoam_version(), openfoam_version()))
    if ctx.density_based and ctx.rotating and not ctx.frame_everywhere:
        add('error', 'physics.rotationZone', 'the density-based solver takes one rotating frame over the whole mesh, not a cell zone')
    inflow = [n for n, r in roles.items() if r in ('velocityInlet', 'massFlowInlet', 'totalPressureInlet', 'farField', 'supersonicInlet')]
    pressure = [n for n, r in roles.items() if r in ('pressureOutlet', 'totalPressureInlet', 'farField', 'supersonicInlet')]
    for p in ctx.patches:
        if roles[p['name']] in ('supersonicInlet', 'supersonicOutlet') and not ctx.density_based:
            add('error', 'boundaries.' + p['name'], '%s: supersonic boundaries need the supersonic flow type' % p['name'])
        if roles[p['name']] == 'atmosphere' and not ctx.vof:
            add('error', 'boundaries.' + p['name'], '%s: "open to the atmosphere" is for two fluids with a free surface; use a far field or a pressure outlet' % p['name'])
    if ctx.vof:
        vof_problems(ctx, roles, add)
    elif not inflow and not ctx.ph['rotation'] and all(bvalues(ctx, p).get('motion', 'stationary') in ('stationary', 'slip')
                                                      for p in ctx.patches if roles[p['name']] == 'wall'):
        add('warning', 'boundaries', 'nothing drives the flow: no inlet, far field, moving wall or rotation')
    if not pressure and not ctx.compressible and not ctx.vof:
        add('warning', 'boundaries', 'no boundary fixes the pressure level; the solver will pin it in one cell')
    if ctx.rho <= 0 or (ctx.mu <= 0 and not ctx.inviscid):
        add('error', 'physics', 'density and viscosity must be positive')
    if ctx.compressible and ctx.Cp <= ctx.Rgas:
        add('error', 'physics', 'Cp must be larger than the gas constant R = %.1f J/(kg K)' % ctx.Rgas)
    if ctx.cht:
        if not ctx.compressible or ctx.density_based:
            add('error', 'physics.flow', 'heat conduction in a solid needs a flow with temperature: choose "Compressible gas (with energy)" '
                '(for a liquid, with Density "constant"); the incompressible solver carries no temperature')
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
            add('error', 'physics.time', 'a body moved by the flow needs a transient run')
        if ctx.compressible:
            add('error', 'physics.flow', 'a body moved by the flow is set up for incompressible flow only so far')
        if ph_['rotation']:
            add('error', 'physics.rotation', 'a body moved by the flow together with a prescribed rotation is not available: switch one of them off')
        if not chosen:
            add('error', 'physics.bodyPatches', 'choose the walls of the body that the flow moves')
        if float(ph_.get('bodyMass', 0)) <= 0:
            add('error', 'physics.bodyMass', 'the body needs a mass above zero')
        if np.linalg.eigvalsh(body_inertia(ph_)[2]).min() <= 0:
            add('error', 'physics.bodyInertia', 'the inertia matrix must be positive: moments above zero, products small enough beside them')
        if not 0 < float(ph_.get('bodyInner', 0)) < float(ph_.get('bodyOuter', 0)):
            add('error', 'physics.bodyInner', 'give the distance within which the mesh moves with the body, and a larger one beyond which it stays')
        else:
            band_ = body_band(ctx)
            if band_['drawn'] and not band_['outer'] - band_['inner'] > 0:
                add('error', 'physics.bodyOuter', 'boundary %s is %.3g m from the body: no band is left between them in which the mesh could stretch; '
                    'move the body or the boundary apart' % (band_['patch'], band_['gap']))
            elif band_['drawn'] and band_['cell'] and band_['outer'] - band_['inner'] < BAND_CELLS * band_['cell']:
                add('warning', 'physics.bodyOuter', '%s; the band left (%.3g m) is thinner than %g cells of the %.3g m there: the cells in it degrade '
                    'after little motion, so the mesh is made anew often (travel limit %.3g m). Move the body further from %s or refine the mesh between them'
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
                add('warning', 'physics.bodyVelocity', 'part of the starting velocity is along a direction the body is held in: that part is left out')
            if np.linalg.norm(w_given - w_kept) > 1e-9 * max(np.linalg.norm(w_given), 1e-300):
                add('warning', 'physics.bodyAngularVelocity', 'part of the starting rate of turning is about an axis the body is held in: that part is left out')
        if ph_.get('bodyRestraints'):
            n_move_ = sum(bool(ph_.get(x, True)) for x in ('bodyFreeX', 'bodyFreeY', 'bodyFreeZ'))
            n_turn_ = sum(bool(ph_.get(x, True)) for x in ('bodyTurnX', 'bodyTurnY', 'bodyTurnZ'))
            vals_ = {x: float(ph_.get(x, 0) or 0) for x in ('bodySpringStiffness', 'bodySpringDamping', 'bodySpringRestLength', 'bodyDamper',
                                                             'bodyTurnSpringStiffness', 'bodyTurnSpringDamping', 'bodyTurnDamper')}
            for x, v in vals_.items():
                if v < 0:
                    add('error', 'physics.' + x, 'springs and dampers: %s must not be negative' % x)
            if not any(v > 0 for k_, v in vals_.items() if k_ != 'bodySpringRestLength'):
                add('warning', 'physics.bodyRestraints', 'springs and dampers are ticked but all of them are 0: none is written')
            if (vals_['bodySpringStiffness'] > 0 or vals_['bodyDamper'] > 0) and n_move_ == 0:
                add('warning', 'physics.bodySpringStiffness', 'the body is not free to travel: the spring and the damper on its travel do nothing'
                    + (' but turn it (the spring pulls at a point off its centre)' if vals_['bodySpringStiffness'] > 0 and ph_.get('bodySpringAttach') is not None else ''))
            if (vals_['bodyTurnSpringStiffness'] > 0 or vals_['bodyTurnDamper'] > 0) and n_turn_ == 0:
                add('warning', 'physics.bodyTurnSpringStiffness', 'the body is not free to turn: the turning spring and damper do nothing')
        if int(ctx.m['numerics'].get('outerCorrectors', 1)) < 2:
            add('warning', 'numerics.outerCorrectors', 'a body moved by the flow: use 2 or more outer correctors per time step '
                '(a light body in a dense fluid needs more), or the motion and the flow drift apart')
        if ph_.get('bodyRemesh', True) and not (ctx.case / 'system' / 'meshDict').exists():
            add('warning', 'physics.bodyRemesh', 'the mesh cannot be made anew as the body moves: the case was not meshed here (no system/meshDict). '
                'The body can then move only as far as the stretched mesh allows (about 50 degrees of turning)')
        if not ph_.get('bodyRemesh', True):
            add('warning', 'physics.bodyRemesh', 'the mesh is not made anew: the body can move only as far as the stretched mesh allows '
                '(about 50 degrees of turning, about the band between the two distances of travel); the run fails beyond')
    if ctx.moved_body:
        ph_ = ctx.ph
        walls_ = [q['name'] for q in ctx.patches if roles[q['name']] == 'wall']
        if ctx.iterating:
            add('error', 'physics.time', 'a body that moves needs a transient run')
        if ctx.compressible:
            add('error', 'physics.flow', 'a body moved by its walls is set up for incompressible flow only so far')
        if ctx.m['physics'].get('bodyMotion'):
            add('error', 'physics.bodyMotion', 'a prescribed motion together with a body moved by the flow is not available: switch one of them off')
        if not [n for n in ph_.get('rotationPatches', []) if n in walls_]:
            add('error', 'physics.rotationPatches', 'choose the walls of the body that moves')
        if ph_.get('rotationMotion', 'steady') == 'free':
            add('error', 'physics.rotationMotion', 'a body given by its walls that the flow turns is the body moved by the flow (DFBI): tick that instead')
        mo_ = moved_body_motion(ph_)
        if mo_['omega'] == 0 and mo_['amplitude'] * mo_['frequency'] == 0 and mag(mo_['velocity']) == 0 and mag(mo_['travelAmplitude']) * mo_['travelFrequency'] == 0:
            add('warning', 'physics.rotationRpm', 'the body is given no motion: neither turning nor travel')
        step_ = float(ph_.get('remeshInterval', 0) or 0)
        if step_ > 0:
            dt_ = float(ctx.m['run'].get('deltaT', 0) or 0)
            if not ctx.m['run'].get('adjustTimeStep') and dt_ > 0 and abs(step_ / dt_ - round(step_ / dt_)) > 1e-6:
                add('error', 'physics.remeshInterval', 'with a fixed time step the mesh can only be replaced at a whole number of steps: '
                    'make the interval a multiple of the time step (%s s)' % num(dt_))
            missing_ = [time_name(t) for t in remesh_times(ctx.m)
                        if not (ctx.case / 'constant' / 'meshes' / time_name(t) / 'polyMesh' / 'owner').exists()]
            if missing_:
                add('error', 'physics.remeshInterval', 'the meshes for the body\'s later places are not made yet (%d of %d missing, the first for time %s): '
                    'run tools/solver/remesh.py meshes <case>' % (len(missing_), len(remesh_times(ctx.m)), missing_[0]))
        else:
            add('warning', 'physics.remeshInterval', 'the mesh is never replaced: the body can move only as far as the stretched mesh allows '
                '(about the thickness of the cells round it); give an interval for longer motion')
    if ctx.sliding:
        if ctx.iterating:
            add('error', 'physics.time', 'a sliding mesh needs a transient run (for a steady answer use the rotating frame)')
        if ctx.compressible:
            add('error', 'physics.flow', 'the sliding mesh is set up for incompressible flow only so far')
        if ctx.ph['rotationZone'] not in ctx.zones:
            add('error', 'physics.rotationZone', 'a sliding mesh needs a cell zone that turns: choose the zone of the rotating region')
        if not any(q['type'] == 'nonConformalCyclic' for q in ctx.patches):
            add('error', 'physics.rotationMethod', 'the mesh has no sliding interface: mesh the rotating region and the rest '
                'separately and join them with tools/solver/sliding.py')
        if not any(bvalues(ctx, q).get('motion') == 'frame' for q in ctx.patches if roles[q['name']] == 'wall'):
            add('warning', 'boundaries', 'no wall is set to turn with the rotating region: the walls inside it need that motion')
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
            add('error', 'physics.rotationInertia', 'a freely turning region needs its moment of inertia about the axis (kg m2), above zero')
        if not any(bvalues(ctx, q).get('motion') == 'frame' for q in ctx.patches if roles[q['name']] == 'wall'):
            add('error', 'boundaries', 'a freely turning region is driven by the flow on its walls: set them to "turns with the rotating region"')
        if int(ctx.m['numerics'].get('outerCorrectors', 1)) < 2:
            add('warning', 'numerics.outerCorrectors', 'a body driven by the flow: use 2 or more outer correctors per time step '
                '(a light body in a dense fluid needs more), or the motion and the flow drift apart')
    if ctx.oscillating:
        a = unit(ctx.ph['rotationAxis']) if mag(ctx.ph['rotationAxis']) > 0 else [0, 0, 0]
        if sum(1 for x in a if abs(x) > 1e-9) > 1:
            add('error', 'physics.rotationAxis', 'an oscillating region turns about x, y or z: give the axis along one of them')
        if float(ctx.ph['rotationAmplitude']) <= 0 or float(ctx.ph['rotationFrequency']) <= 0:
            add('error', 'physics.rotationAmplitude', 'the oscillation needs an amplitude (degrees) and a frequency (Hz) above zero')
    elif ctx.ph['rotation'] and float(ctx.ph['rotationRpm']) == 0 and not ctx.free_rotation and not ctx.moved_body:
        add('warning', 'physics.rotationRpm', 'rotation is on but the speed is 0 rpm')
    if ctx.turb['kind'] == 'LES' and ctx.iterating:
        add('error', 'physics.time', 'LES and DES models need a transient run')
    for p in ctx.patches:
        b, r = bvalues(ctx, p), roles[p['name']]
        if ctx.compressible and not ctx.liquid:
            for key in ('p', 'p0'):
                if key in b and float(b[key]) <= 0:
                    add('error', 'boundaries.%s.%s' % (p['name'], key), '%s: compressible flow needs an absolute pressure above zero' % p['name'])
        if r == 'wall' and b.get('motion') == 'rotating' and mag(b['axis']) == 0:
            add('error', 'boundaries.%s.axis' % p['name'], '%s: the rotation axis has zero length' % p['name'])
    if ctx.steady and ctx.compressible and any(r == 'totalPressureInlet' for r in roles.values()) and mag(model['initial']['U']) == 0:
        add('warning', 'physics.time', 'a steady compressible run with a total-pressure inlet usually fails when started from rest; choose pseudo-time marching (or give a starting velocity)')
    if ctx.compressible and mag(model['initial']['U']) == 0 and any(
            roles[p['name']] == 'totalPressureInlet' and bvalues(ctx, p)['direction'] == 'vector' for p in ctx.patches):
        add('warning', 'initial.U', 'a total-pressure inlet with a given direction needs a starting velocity for compressible flow (Starting values, Velocity); from rest the run fails in the first steps')
    q = ctx.quality.get('maxNonOrtho')
    if q is not None and q > 85:
        add('warning', 'numerics', 'the mesh has non-orthogonality up to %.0f degrees; expect a difficult start (use Robust accuracy first)' % q)
    if model['monitors']['forcePatches'] and model['monitors'].get('coefficients'):
        if mag(model['monitors']['dragDirection']) == 0:
            add('error', 'monitors.dragDirection', 'the drag direction has zero length')
        reference_issue = ctx.force_reference()[3]
        if reference_issue:
            add('warning', *reference_issue)
    for it in monitor_items(ctx):
        if it['kind'] in ('force', 'surface') and not it['patches']:
            add('warning', 'monitors.items.%s.patches' % it['id'],
                'monitor "%s" has no %s ticked: it records nothing' % (it['name'], 'walls' if it['kind'] == 'force' else 'patches'))
    scene_problems(ctx, add)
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
    if ctx.rotating and ctx.compressible and not ctx.density_based:
        files['constant/fvModels'] = fv_models(ctx)
    files['system/controlDict'] = control_dict(ctx)
    files['system/fvSchemes'] = fv_schemes(ctx)
    files['system/fvSolution'] = fv_solution(ctx)
    files['system/decomposeParDict'] = decompose_dict(ctx)
    if ctx.vof:
        files['system/setFieldsDict'] = set_fields_dict(ctx)
    if ctx.compressible:
        files['system/fvConstraints'] = fv_constraints(ctx)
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


def stale_files(case, model):
    """Files a previous setup wrote that this one does not use (fields of another model)."""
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
    return [n for n in out if n not in model.get('manualFiles', [])]


def review(case, model):
    """What write() would do: each file as new / changed / same, patch types to change, files to remove."""
    case = Path(case)
    files = generate(case, model)
    rows = []
    for name, text in files.items():
        f = case / name
        state = 'new' if not f.exists() else ('same' if f.read_text(errors='replace') == text else 'changed')
        rows.append({'file': name, 'state': state})
    return {'files': rows, 'patchTypes': {k: list(v) for k, v in patch_type_changes(case, model).items()},
            'remove': stale_files(case, model), 'manual': list(model.get('manualFiles', []))}


def write(case, model):
    case = Path(case)
    files = generate(case, model)
    r = review(case, model)
    if link_fluid_region(case):
        # the fluid's files of an earlier write for the unnamed region would lie beside the region's: removed
        for name in fluid_region_files(case, files):
            f = case / name
            if f.is_file() and name not in files:
                f.unlink()
    set_patch_types(case, patch_type_changes(case, model))
    # the meshes the run switches to (a body moved by its walls) take the same patch types
    wanted = {q['name']: q['type'] for q in read_patches(case)}
    for b in sorted((case / 'constant' / 'meshes').glob('*/polyMesh/boundary')) if (case / 'constant' / 'meshes').is_dir() else []:
        match_patch_types(b, wanted)
    for name in r['remove']:
        (case / name).unlink()
    for name, text in files.items():
        f = case / name
        f.parent.mkdir(parents=True, exist_ok=True)
        f.write_text(text)
    save(case, model)
    return r


# -------------------------------------------------------------------- form --
def _field(path, label, type, value, **kw):
    d = {'path': path, 'label': label, 'type': type, 'value': value}
    d.update({k: v for k, v in kw.items() if v is not None})
    if 'help' not in d and type != 'info' and path in FIELD_HELP:
        d['help'] = FIELD_HELP[path]
    return d


def form(case, model):
    """What a client shows: sections of fields (with the current values and only the fields
    that apply), the boundaries, the problems and a few derived numbers."""
    ctx = Ctx(case, model)
    ph, ini, nm, run, mon = model['physics'], model['initial'], model['numerics'], model['run'], model['monitors']
    comp = ctx.compressible
    pres_unit = 'Pa abs' if comp and not ctx.liquid else 'Pa gauge'
    sections = []

    physics = [
        _field('physics.flow', 'Flow', 'choice', ph['flow'], options=[['incompressible', 'Incompressible (constant density)'], ['compressible', 'Compressible gas (with energy)'],
                                                                   ['supersonic', 'Supersonic gas, shock capturing (density-based)'],
                                                                   ['vof', 'Two fluids with a free surface (VOF)']],
               help='Incompressible suits liquids and gases below about Mach 0.3. Compressible solves density and temperature too, up to transonic flow. Supersonic uses a density-based solver with shock-capturing fluxes (shockFluid): for flow with shocks; inviscid, laminar or with a turbulence model. Two fluids with a free surface: water and air (or any two fluids that do not mix), each incompressible, with gravity and surface tension (OpenFOAM\'s incompressibleVoF); transient only. Choosing it sets the run transient and laminar.'),
        _field('physics.time', 'Time', 'choice', ph['time'], options=[['steady', 'Steady'], ['pseudo', 'Steady, by pseudo-time marching (robust start)'], ['transient', 'Transient']],
               help='Steady iterates to one converged state. Pseudo-time marching reaches the same state with a local time step in every cell: slower per iteration, but it survives hard starts (pressure-driven inlets, compressible flow from rest). Transient marches in real time.'),
        _field('physics.inviscid', 'Inviscid (no viscosity, walls slip)', 'bool', bool(ph.get('inviscid'))) if ph['flow'] == 'supersonic' else None,
        _field('physics.turbulence', 'Turbulence', 'choice', ph['turbulence'], options=[[k, v['label']] for k, v in TURBULENCE.items()],
               help='k-omega SST is the general-purpose choice. LES and DES models need a transient run and a fine mesh.'),
    ]
    if comp and not ctx.density_based:
        physics.append(_field('physics.densityLaw', 'Density', 'choice', ph.get('densityLaw', 'perfectGas'),
                              options=[['perfectGas', 'Perfect gas'], ['constant', 'Constant (a liquid)']],
                              help='Perfect gas: density from pressure and temperature. Constant: a liquid that carries heat (water cooling, conjugate heat transfer); pressure is then a level only.'))
    if comp and not ctx.liquid:
        physics.append(_field('physics.transonic', 'Transonic or supersonic regions', 'bool', bool(ph['transonic']),
                              help='Turn on when the flow reaches about Mach 0.8 or more anywhere.'))
    if ctx.vof:
        physics.append(_field('physics.gravity', 'Gravity', 'vector', ph.get('gravity', [0.0, 0.0, -9.81]), unit='m/s2',
                              help='Its direction also says what is up: the fill level and the reference height of the pressure are heights against gravity (for 0 0 -9.81: the z coordinate).'))
    sections.append({'id': 'physics', 'title': 'Physics', 'fields': [f for f in physics if f]})

    fluid = [_field('physics.fluid', 'Fluid', 'choice', ph['fluid'], options=[[k, v['label']] for k, v in FLUIDS.items()],
                    help='Choosing a fluid fills in the properties below; change any of them and it becomes Custom.')]
    if ctx.vof:
        fluid = []
        for i, what in ((1, 'the fluid the phase fraction counts (alpha 1: all of it), usually the liquid'), (2, 'the other fluid, usually the gas')):
            fluid += [
                _field('physics.phase%d' % i, 'Fluid %d: name' % i, 'text', ph.get('phase%d' % i),
                       help='Fluid %d is %s. The name is a word (letters, digits, _): it names the files, e.g. alpha.%s.' % (i, what, ph.get('phase1'))),
                _field('physics.phase%dFluid' % i, 'Fluid %d' % i, 'choice', ph.get('phase%dFluid' % i, 'custom'),
                       options=[[k, v['label']] for k, v in FLUIDS.items()],
                       help='Choosing a fluid fills in its density and viscosity; change either and it becomes Custom.'),
                _field('physics.rho%d' % i, 'Fluid %d: density' % i, 'number', ph.get('rho%d' % i), unit='kg/m3', min=0),
                _field('physics.mu%d' % i, 'Fluid %d: dynamic viscosity' % i, 'number', ph.get('mu%d' % i), unit='Pa s', min=0),
            ]
        fluid += [
            _field('physics.sigma', 'Surface tension between them', 'number', ph.get('sigma', 0.07), unit='N/m', min=0,
                   help='Water and air about 0.07 N/m at 20 C; 0 leaves it out. It matters where the surface is curved over a few millimetres or less (drops, capillary rise, small bubbles).'),
            _field(None, 'Derived', 'info', 'density ratio %.4g; kinematic viscosities %.3g and %.3g m2/s'
                   % (ctx.rho1 / ctx.rho2 if ctx.rho2 > 0 else float('inf'), ctx.mu1 / ctx.rho1 if ctx.rho1 > 0 else 0, ctx.mu2 / ctx.rho2 if ctx.rho2 > 0 else 0)),
        ]
    elif comp:
        fluid += [
            _field('physics.molWeight', 'Molar mass', 'number', ph['molWeight'], unit='kg/kmol', min=0),
            _field('physics.Cp', 'Specific heat Cp', 'number', ph['Cp'], unit='J/(kg K)', min=0),
            _field('physics.viscosityLaw', 'Viscosity', 'choice', ph['viscosityLaw'], options=[['constant', 'Constant'], ['sutherland', 'Sutherland law (air, changes with temperature)']]),
        ]
        if ph['viscosityLaw'] == 'constant':
            fluid += [_field('physics.mu', 'Dynamic viscosity', 'number', ph['mu'], unit='Pa s', min=0),
                      _field('physics.Pr', 'Prandtl number', 'number', ph['Pr'], unit='-', min=0)]
        fluid.append(_field(None, 'Derived', 'info', 'gas constant R = %.1f J/(kg K), gamma = %.3f' % (ctx.Rgas, ctx.gamma)))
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
            _field(None, 'Mesh', 'info', '%d cells, joined to the fluid face to face (%s)' % (
                region_cells(case, r), ', '.join(q['name'] for q in ctx.patches if q.get('neighbourRegion') == r) or 'no shared wall found')),
            _field(base + 'material', 'Material', 'choice', v['material'], options=[[k, m['label']] for k, m in SOLIDS.items()],
                   help='Choosing a material fills in the properties below; change any of them and it becomes Custom.'),
            _field(base + 'rho', 'Density', 'number', v['rho'], unit='kg/m3', min=0),
            _field(base + 'Cp', 'Specific heat', 'number', v['Cp'], unit='J/(kg K)', min=0),
            _field(base + 'kappa', 'Conductivity', 'number', v['kappa'], unit='W/(m K)', min=0),
            _field(None, 'Derived', 'info', 'thermal diffusivity = %.3g m2/s' % (float(v['kappa']) / max(float(v['rho']) * float(v['Cp']), 1e-300))),
            _field(base + 'T', 'Starting temperature', 'number', v['T'], unit='K', min=0),
        ]
        for q in read_patches(case, r):
            if is_coupled(q) or q['type'] in CONSTRAINT_TYPES:
                continue
            b = dict({'thermal': 'adiabatic', 'T': 300.0, 'h': 10.0, 'Ta': 300.0, 'q': 0.0}, **v['boundaries'].get(q['name'], {}))
            pb = base + 'boundaries.%s.' % q['name']
            fs.append(_field(pb + 'thermal', 'Surface ' + q['name'], 'choice', b['thermal'],
                             options=[['adiabatic', 'Adiabatic (no heat flow)'], ['temperature', 'Fixed temperature'],
                                      ['convection', 'Convection to surroundings'], ['flux', 'Heat flux']],
                             help='The outer surface of the solid named %s (%d faces).' % (q['name'], q['faces'])))
            if b['thermal'] == 'temperature':
                fs.append(_field(pb + 'T', 'Temperature', 'number', b['T'], unit='K', min=0))
            elif b['thermal'] == 'convection':
                fs.append(_field(pb + 'h', 'Heat transfer coefficient', 'number', b['h'], unit='W/(m2 K)', min=0))
                fs.append(_field(pb + 'Ta', 'Surroundings', 'number', b['Ta'], unit='K', min=0))
            elif b['thermal'] == 'flux':
                fs.append(_field(pb + 'q', 'Heat flux into the solid', 'number', b['q'], unit='W/m2'))
        sections.append({'id': 'solid_' + r, 'title': 'Solid: ' + r, 'fields': fs})

    def axes_fields(prefix, what):
        # the axes the motion's numbers are given in; the body's coordinate system shows only when chosen
        chosen = ph.get(prefix + 'Axes', 'global')
        out = [_field('physics.%sAxes' % prefix, 'Axes', 'choice', chosen,
                      options=[['global', 'Global: x, y, z of the model'], ['body', 'Body-fixed: a coordinate system of the body\'s own']], help=what)]
        if chosen == 'body':
            out += [
                _field('physics.%sAxesOrigin' % prefix, 'Origin of the body\'s system', 'vector', ph.get(prefix + 'AxesOrigin', [0.0, 0.0, 0.0]), unit='m',
                       help='Where the origin of the body\'s coordinate system lies in the model, at the start.'),
                _field('physics.%sAxesX' % prefix, 'Its x axis', 'vector', ph.get(prefix + 'AxesX', [1.0, 0.0, 0.0]),
                       help='The direction of the body\'s x axis in the model, at the start. Any length.'),
                _field('physics.%sAxesY' % prefix, 'Towards its y axis', 'vector', ph.get(prefix + 'AxesY', [0.0, 1.0, 0.0]),
                       help='A second direction that fixes the body\'s y axis: it is made square to x, and z completes them (x cross y).'),
            ]
        return out

    rot_axes_help = ('The axis point and the axis direction are given along x, y, z of the model, or in a coordinate system fixed to the body: '
                     'its origin in the model, its x axis and a second direction for its y axis. Useful for a shaft that stands at an angle: the axis is then simply an axis of the body\'s system.')
    rot_body = ph.get('rotationAxes', 'global') == 'body'
    rot_in = ' (in the body\'s system)' if rot_body else ''
    walls_rbm = [q['name'] for q in ctx.patches if ctx.role(q) == 'wall']
    rot = [_field('physics.rotation', 'Prescribed motion (RBM)', 'bool', bool(ph['rotation']),
                  help='A motion that is given. A rotor: either a frame that turns with it (frozen rotor, steady) or a region of the mesh that really turns (sliding mesh, transient); blades and hub are then walls that turn with it, casing walls stay stationary. Or a body given by its walls that turns and travels, any distance: the mesh round it moves with it and is replaced by a new one at set times.')]
    if ph['rotation']:
        zones = [['all', 'Whole domain']] + [[z, 'Cell zone ' + z] for z in ctx.zones]
        rot += [
            _field('physics.rotationMethod', 'Method', 'choice', ph.get('rotationMethod', 'frame'),
                   options=[['frame', 'Rotating frame (frozen rotor)'], ['slidingMesh', 'Sliding mesh (the region turns)'],
                            ['walls', 'A body given by its walls (turns and travels; the mesh is moved and re-made)']],
                   help='Rotating frame: the mesh stands still and the frame\'s forces are added in the zone; steady runs, one blade position. Sliding mesh: the cells of the zone turn and exchange flow with the rest through a sliding interface; transient, incompressible. The mesh must be made of two regions joined by tools/solver/sliding.py.'),
            (_field('physics.rotationPatches', 'Walls of the body', 'patches', [n for n in ph.get('rotationPatches', []) if n in walls_rbm], options=walls_rbm,
                    help='The walls that are the body. They move with it; nothing else has to be set on them. Keep the body away from the other boundaries: the mesh between them takes up the motion.')
             if ctx.moved_body else
             _field('physics.rotationZone', 'Where', 'choice', ph['rotationZone'] if ph['rotationZone'] in [z[0] for z in zones] else 'all', options=zones)),
            *axes_fields('rotation', rot_axes_help),
            _field('physics.rotationOrigin', 'Axis point' + rot_in, 'vector', ph['rotationOrigin'], unit='m'),
            _field('physics.rotationAxis', 'Axis direction' + rot_in, 'vector', ph['rotationAxis']),
        ]
        walls_osc = ctx.moved_body and ph.get('rotationMotion', 'steady') == 'oscillating'
        if ctx.moved_body:
            rot.append(_field('physics.rotationMotion', 'Motion', 'choice', ph.get('rotationMotion', 'steady') if ph.get('rotationMotion', 'steady') != 'free' else 'steady',
                              options=[['steady', 'Steady: turns at a constant speed, travels at a constant velocity'],
                                       ['oscillating', 'To and fro: the angle and the travel swing about the start (with a steady travel on top)']],
                              help='Steady: angle = speed x time, travel = velocity x time. To and fro: angle = amplitude x sin(2 pi frequency x time), travel = velocity x time + travel amplitude x sin(2 pi travel frequency x time): a pitching and heaving foil, a valve.'))
        if ctx.sliding:
            rot.append(_field('physics.rotationMotion', 'Motion', 'choice', ph.get('rotationMotion', 'steady'),
                              options=[['steady', 'Turns at a constant speed'], ['oscillating', 'Rocks to and fro (oscillating)'],
                                       ['free', 'Turns freely, driven by the flow']],
                              help='Oscillating: the region turns about the axis by the angle amplitude x sin(2 pi frequency x time): a valve, a rudder, a pitching foil. The axis must be along x, y or z. Driven by the flow: the region and the walls in it are a rigid body on a fixed axis that the fluid\'s torque speeds up or slows down: a turbine wheel, a windmill, a flow meter.'))
        if ctx.free_rotation:
            rot += [
                _field('physics.rotationInertia', 'Moment of inertia', 'number', ph.get('rotationInertia', 0.01), unit='kg m2', min=0,
                       help='Of the turning body about the axis.'),
                _field('physics.rotationRpm', 'Starting speed', 'number', ph['rotationRpm'], unit='rpm',
                       help='0 starts from rest. Positive turns counter-clockwise seen from the tip of the axis direction.'),
                _field('physics.rotationDamping', 'Load', 'number', ph.get('rotationDamping', 0.0), unit='N m s/rad', min=0,
                       help='A braking torque in proportion to the speed (a generator, friction): torque = load x angular speed. 0: no load.'),
            ]
        elif ctx.oscillating or walls_osc:
            rot += [
                _field('physics.rotationAmplitude', 'Amplitude', 'number', ph.get('rotationAmplitude', 10.0), unit='deg', min=0,
                       help='Largest angle to either side.'),
                _field('physics.rotationFrequency', 'Frequency', 'number', ph.get('rotationFrequency', 1.0), unit='Hz', min=0),
            ]
        else:
            rot.append(_field('physics.rotationRpm', 'Speed', 'number', ph['rotationRpm'], unit='rpm',
                              help='Positive turns counter-clockwise seen from the tip of the axis direction.'))
        if ctx.moved_body:
            made = [t for t in remesh_times(model) if (Path(case) / 'constant' / 'meshes' / time_name(t) / 'polyMesh' / 'owner').exists()]
            rot.append(_field('physics.rotationTravel', 'Velocity of travel' + rot_in, 'vector', ph.get('rotationTravel', [0.0, 0.0, 0.0]), unit='m/s',
                              help='The body, and the axis point with it, travels at this velocity. Its direction holds in space.'))
            if walls_osc:
                rot += [
                    _field('physics.rotationTravelAmplitude', 'Travel to and fro: amplitude' + rot_in, 'vector', ph.get('rotationTravelAmplitude', [0.0, 0.0, 0.0]), unit='m'),
                    _field('physics.rotationTravelFrequency', 'Travel to and fro: frequency', 'number', ph.get('rotationTravelFrequency', 0.0), unit='Hz', min=0),
                ]
            rot += [
                _field('physics.remeshInterval', 'Replace the mesh every', 'number', ph.get('remeshInterval', 0.0), unit='s', min=0,
                       help='Between two replacements the mesh round the body is stretched; it can take up a motion of about the thickness of the cells round the body. At each of these times the mesh is replaced by one made beforehand with the body where it is then, and the flow is mapped onto it. 0: never (short motions). The meshes are made by tools/solver/remesh.py meshes <case> (the mesher runs once per time).'),
                _field(None, 'Meshes for the later places', 'info',
                       ('%d of %d made' % (len(made), len(remesh_times(model)))) if remesh_times(model) else 'none needed',
                       action='remesh' if len(made) < len(remesh_times(model)) else None, actionLabel='Make the meshes',
                       help='The mesher runs once for each time the mesh is replaced, with the body where it is then. The meshes go to constant/meshes/<time>.'),
            ]
    # a body moved by the flow (DFBI): its fields show only when it is ticked
    walls_all = [q['name'] for q in ctx.patches if ctx.role(q) == 'wall']
    couple = any(q['type'] == 'nonConformalCyclic' for q in ctx.patches) and bool(ctx.zones)
    rot.append(_field('physics.bodyMotion', 'Body moved by the flow (DFBI)', 'bool', bool(ph.get('bodyMotion')),
                      help='A rigid body that the fluid\'s force on its walls moves: up to six degrees of freedom (travel along x, y, z and turning about x, y, z), each of which can be held. Transient, incompressible. Give the body\'s walls, its mass, its centre of mass and its inertia matrix.'))
    if ph.get('bodyMotion'):
        kinds = [['walls', 'A body given by its walls (the mesh round it moves and stretches)']] + (
            [['zone', 'A part behind a sliding interface (turns about a fixed axis)']] if couple or ph.get('bodyKind') == 'zone' else [])
        rot.append(_field('physics.bodyKind', 'What moves', 'choice', ph.get('bodyKind', 'walls'), options=kinds,
                          help='A body given by its walls can travel and turn in all its free directions as far as the stretched mesh allows (moderate motion). A part behind a sliding interface turns without limit about one fixed axis.'))
        if ph.get('bodyKind', 'walls') == 'zone':
            zones = [[z, 'Cell zone ' + z] for z in ctx.zones]
            rot += [
                _field('physics.rotationZone', 'The part that turns', 'choice', ph['rotationZone'] if ph['rotationZone'] in ctx.zones else (ctx.zones[0] if ctx.zones else ''), options=zones),
                *axes_fields('rotation', rot_axes_help),
                _field('physics.rotationOrigin', 'Axis point' + rot_in, 'vector', ph['rotationOrigin'], unit='m'),
                _field('physics.rotationAxis', 'Axis direction' + rot_in, 'vector', ph['rotationAxis']),
                _field('physics.rotationInertia', 'Moment of inertia about the axis', 'number', ph.get('rotationInertia', 0.01), unit='kg m2', min=0),
                _field('physics.rotationRpm', 'Starting speed', 'number', ph['rotationRpm'], unit='rpm', help='0 starts from rest.'),
                _field('physics.rotationDamping', 'Load', 'number', ph.get('rotationDamping', 0.0), unit='N m s/rad', min=0,
                       help='A braking torque in proportion to the speed. 0: no load.'),
                _field(None, 'Its walls', 'info', 'set the walls of the part to "Turns with the rotating region" (Boundaries)'),
            ]
        else:
            b_body = ph.get('bodyAxes', 'global') == 'body'
            b_in = ' (in the body\'s system)' if b_body else ''
            b_ax = 'the body\'s ' if b_body else ''
            rot += [
                _field('physics.bodyPatches', 'Walls of the body', 'patches', [n for n in ph.get('bodyPatches', []) if n in walls_all], options=walls_all,
                       help='The walls that are the body. They move with it; nothing else has to be set on them.'),
                _field('physics.bodyDensity', 'Density of the body', 'number', ph.get('bodyDensity', 0.0), unit='kg/m3', min=0,
                       help='Give the density of the body\'s material and its mass, centre of mass and inertia matrix are worked out from the shape its walls enclose in the mesh (a body of one material) and filled in below. 0: the values below are yours. Changing one of them by hand sets this back to 0.'),
                *axes_fields('body', 'The centre of mass, the inertia matrix, the free directions and the starting velocities are given along x, y, z of the model, '
                             'or in a coordinate system fixed to the body (as a CAD system reports a part\'s mass properties): its origin in the model, its x axis '
                             'and a second direction for its y axis. The acceleration on the body (gravity) is always along the model\'s axes.'),
                _field('physics.bodyMass', 'Mass', 'number', ph.get('bodyMass', 1.0), unit='kg', min=0),
                _field('physics.bodyCentre', 'Centre of mass' + b_in, 'vector', ph.get('bodyCentre', [0.0, 0.0, 0.0]), unit='m'),
                _field('physics.bodyInertia', 'Moments of inertia Ixx, Iyy, Izz' + b_in, 'vector', ph.get('bodyInertia', [1.0, 1.0, 1.0]), unit='kg m2',
                       help='The inertia matrix about the centre of mass, in the directions x, y, z of ' + ('the body\'s system' if b_body else 'the model')
                            + ': the three moments here, the three products below.'),
                _field('physics.bodyInertiaProducts', 'Products of inertia Ixy, Ixz, Iyz', 'vector', ph.get('bodyInertiaProducts', [0.0, 0.0, 0.0]), unit='kg m2',
                       help='The off-diagonal entries of the inertia matrix as they stand in the matrix (for a body symmetric about the coordinate planes: 0).'),
                _field('physics.bodyFreeX', 'Free to travel along ' + b_ax + 'x', 'bool', bool(ph.get('bodyFreeX', True))),
                _field('physics.bodyFreeY', 'Free to travel along ' + b_ax + 'y', 'bool', bool(ph.get('bodyFreeY', True))),
                _field('physics.bodyFreeZ', 'Free to travel along ' + b_ax + 'z', 'bool', bool(ph.get('bodyFreeZ', True))),
                _field('physics.bodyTurnX', 'Free to turn about ' + b_ax + 'x', 'bool', bool(ph.get('bodyTurnX', True))),
                _field('physics.bodyTurnY', 'Free to turn about ' + b_ax + 'y', 'bool', bool(ph.get('bodyTurnY', True))),
                _field('physics.bodyTurnZ', 'Free to turn about ' + b_ax + 'z', 'bool', bool(ph.get('bodyTurnZ', True)),
                       help='Turning is about the centre of mass. One axis free, all three, or none; two is not available. Directions given along the model\'s '
                            'axes hold in space. Given in the body\'s system, the free directions of travel turn with the body (a body free along its own x keeps '
                            'travelling along its own x as it turns): a compiled add-on solver does that (tools/solver/openfoam).'),
                _field('physics.bodyVelocity', 'Starting velocity' + b_in, 'vector', ph.get('bodyVelocity', [0.0, 0.0, 0.0]), unit='m/s'),
                _field('physics.bodyAngularVelocity', 'Starting rate of turning' + b_in, 'vector', ph.get('bodyAngularVelocity', [0.0, 0.0, 0.0]), unit='rad/s'),
                _field('physics.bodyGravity', 'Acceleration on the body (model\'s axes)' if b_body else 'Acceleration on the body', 'vector', ph.get('bodyGravity', [0.0, 0.0, 0.0]), unit='m/s2',
                       help='Gravity on the body\'s mass, for example 0 0 -9.81. The flow here carries no weight, so it gives the body no buoyancy: for a body in a liquid give the weight less the buoyancy, as an acceleration (g times 1 minus fluid density over body density).'),
                _field('physics.bodyRestraints', 'Springs and dampers', 'bool', bool(ph.get('bodyRestraints')),
                       help='Hold the body with a spring (a mooring, a suspension), damp its travel or its turning, or turn it back towards its starting '
                            'attitude with a spring. Each is off at 0.'),
                *(body_restraint_fields(ph, b_in) if ph.get('bodyRestraints') else []),
                _field('physics.bodyRemesh', 'Make the mesh anew as the body moves', 'bool', bool(ph.get('bodyRemesh', True)),
                       help='The mesh between the two distances above stretches as the body moves and gives out at about 50 degrees of turning (measured: non-orthogonality 45 degrees at the start, 61 after 35 degrees, 76 after 53, then the run fails). With this on the run stops by itself in time, a mesh is made with the body where it has got to, the flow is mapped onto it, and the run goes on: the body can go any distance. It needs the case to have been meshed here.'),
                *([_field('physics.bodyRemeshAngle', 'after it has turned by', 'number', ph.get('bodyRemeshAngle', 25.0), unit='deg', min=0,
                          help=('Where another boundary draws the band in, this limit is scaled with the band left against the band as given '
                                '(now %s degrees): near a wall the mesh is made anew more often.' % num(round(body_remesh_limits(ph, body_band(ctx))[0], 3)))
                          if body_band(ctx)['drawn'] else None),
                   _field('physics.bodyRemeshTravel', 'or travelled', 'number', ph.get('bodyRemeshTravel', 0.0), unit='m', min=0,
                          help='0: half the band between the two distances (%s m). Turning and travel count together: a body that does both gets its new mesh before either limit is reached (at about 0.7 of each when it uses them equally).%s'
                          % (num(body_remesh_limits(ph, body_band(ctx))[1]),
                             ' Where another boundary draws the band in, the travel is at most half the band left, whatever is given here, and the angle '
                             'limit is scaled with the band: near a wall the mesh is made anew more often.' if body_band(ctx)['drawn'] else ''))]
                  if ph.get('bodyRemesh', True) else []),
                _field('physics.bodyTest', 'Dry run: moved by the acceleration alone', 'bool', bool(ph.get('bodyTest')),
                       help='The fluid\'s force on the body is left out and only the acceleration above moves it: a way to see the motion, its limits and the mesh round it before the flow is brought in.'),
                *([_field(None, 'Goes on from', 'info', 'the body\'s place at %s s, on a mesh made for it (tools/solver/remesh.py continue)' % num(ph['bodyState'].get('time', 0)))]
                  if ph.get('bodyState') else []),
                _field('physics.bodyInner', 'The mesh moves with the body within', 'number', ph.get('bodyInner', 0.0), unit='m', min=0,
                       help='Cells nearer to the body than this move with it unchanged: keep the boundary layer inside.'),
                _field('physics.bodyOuter', 'and stands still beyond', 'number', ph.get('bodyOuter', 0.0), unit='m', min=0,
                       help='Between the two distances the mesh stretches. The wider this band, the further the body can move before the cells in it degrade. It must end before any other boundary: '
                            'where another boundary (one the body does not touch) is nearer, the band is drawn in to %g of its distance from the body, measured at every new mesh.' % BAND_SHARE),
                *([_field(None, 'Band drawn in', 'info', body_band_text(body_band(ctx)),
                          help='Near a wall the mesh is made anew more often: the limits follow the thinner band, %s degrees of turning and %s m of travel here '
                               '(the angle in proportion to the band left, the travel half of it), so that it keeps the margin beyond them of a band as given.'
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
        speed_help = 'Sets the scale for force coefficients and the starting turbulence.'
    initial.append(_field('initial.referenceSpeed', 'Reference speed', 'number', ini['referenceSpeed'], unit='m/s', min=0,
                          help=speed_help + ' Set 0 to use the fastest starting velocity, inlet velocity or free stream.'))
    if ctx.turbulent:
        initial += [
            _field('initial.intensity', 'Turbulence intensity', 'number', ini['intensity'], unit='-', min=0),
            _field('initial.viscosityRatio', 'Eddy viscosity ratio', 'number', ini['viscosityRatio'], unit='-', min=0),
            _field(None, 'Starts with', 'info', ', '.join('%s = %.3g' % (f, tv[f]) for f in ctx.tfields) or 'no turbulence fields'),
        ]
    if ctx.vof:
        initial = [initial[0], _field('initial.p', 'Pressure at the reference height', 'number', ini['p'], unit=pres_unit,
                                      help='In a closed box the pressure is pinned to this value in the highest cell.')] + initial[2:]
        initial += vof_initial_fields(ctx)
    else:
        initial.append(_field('initial.potentialFlow', 'Start from a potential-flow solution', 'bool', bool(ini['potentialFlow']),
                              help='Solves a quick inviscid flow first, so the run starts from a velocity field that already goes round the body.'))
    sections.append({'id': 'initial', 'title': 'Starting values', 'fields': initial})

    q, tail, ncorr, why = ctx.non_orth(why=True)
    numerics = [
        _field('numerics.accuracy', 'Accuracy', 'choice', nm['accuracy'], options=[['robust', 'Robust (first order)'], ['balanced', 'Balanced (second-order flow, first-order turbulence)'], ['accurate', 'Accurate (second order throughout, low-dissipation velocity scheme: best for drag)']],
               help='Start a hard case on Robust, then switch to Balanced and continue the run.'),
    ]
    if ctx.density_based:
        # the density-based solver's own settings: face flux, stepping and the implicit step's Courant numbers
        numerics += [
            _field('numerics.densityFlux', 'Face flux', 'choice', nm.get('densityFlux', 'central'),
                   options=[['central', 'Central (Kurganov; OpenFOAM\'s shockFluid)'], ['ausm', 'AUSM+-up (upwind, all speeds)'], ['hllc', 'HLLC (upwind)'],
                            ['roe', 'Roe (upwind flux-difference splitting, entropy fix)']],
                   help='How the flow through each face is formed from the states on its two sides. Central is OpenFOAM\'s own shock-capturing flux: robust for strong shocks, but its dissipation scales with the speed of sound, which smears contacts and boundary layers (laminar flat plate at Mach 0.3: skin friction 50 % high). The upwind fluxes keep a contact at rest exactly and give the plate\'s skin friction to 1 %. AUSM+-up stays accurate at low Mach (below about 0.3). Roe (Fluent\'s default) and HLLC give the same results on smooth flow and weak shocks and converge faster with implicit steps; Roe is cured of its sonic-point and bow-shock faults (entropy fix, a more dissipative flux next to strong shocks). They need the add-on densityFluid (tools/solver/openfoam/build.sh) and take two stages per step.'),
        ]
        if ctx.density_flux == 'ausm':
            numerics.append(_field('numerics.densityMachRef', 'Reference Mach number', 'number', nm.get('densityMachRef', 0.0), min=0,
                                   help='AUSM+-up scales its dissipation at low speed with this number: the free stream\'s Mach number. 0 takes it from the fastest inlet, far field or starting velocity (and the frame\'s speed at the outermost point of the mesh), not below 0.1: now %.3g.' % density_mach_ref(ctx)))
        if ctx.density_module and not (ctx.rotating or ctx.sliding or getattr(ctx, 'moved_body', False)):
            numerics.append(_field('numerics.densityOpenBoundaries', 'Open boundaries', 'choice',
                                   nm.get('densityOpenBoundaries', 'fixed'),
                                   options=[['fixed', 'Fixed values (reflect waves)'], ['characteristic', 'Let waves out (characteristic; experimental)']],
                                   help='How pressure outlets, velocity inlets and total-pressure inlets treat sound waves. Let waves out: a wave reaching the boundary leaves (a pressure pulse in a duct comes back at 1 to 2 % of its height against all of it with fixed values), and the set pressure, velocity or total conditions are kept exactly once the flow has settled, so a steady run converges where fixed values keep a channel ringing (Mach 0.1 bump: settled in 1900 iterations against never). Fixed values: the usual conditions. Not in a rotating frame.'))
        if ctx.pseudo:
            # the implicit step and its automatic Courant number (steady runs only)
            numerics.append(_field('numerics.densityStepping', 'Stepping', 'choice', nm.get('densityStepping', 'explicit'),
                                   options=[['explicit', 'Explicit (OpenFOAM\'s steps, Courant number below 1)'], ['implicit', 'Implicit (large steps, the Courant number set by the solver)']],
                                   help='How each iteration moves the flow towards its steady state. Explicit takes small steps (the Courant number below 1) and needs many thousands of iterations. Implicit solves for all cells together and takes steps 20 to 100 times larger, so a steady run converges in hundreds to a few thousand iterations; the solver sets the Courant number itself between the three numbers below. It also forms the face states with a smooth limiter (Venkatakrishnan), with which the residual keeps falling to rounding where the usual limiters stop it at a few per cent (shocks) or a few tenths of a per cent (low speed). Needs the add-on densityFluid (tools/solver/openfoam/build.sh).'))
            if ctx.density_implicit:
                numerics += [
                    _field('numerics.cflStart', 'Courant number at the start', 'number', nm.get('cflStart', 5.0), min=0,
                           help='Where the run starts. From there the solver pushes the number up towards the highest one by itself, as fast as the residual falls, and takes it down when a step turns out too long (too many cells want too large a change, the residual jumps, rises or stops falling, or falls much more slowly than at a lower number). 5 is usual; lower for a start far from the flow\'s state.'),
                    _field('numerics.cflMin', 'Lowest Courant number', 'number', nm.get('cflMin', 1.0), min=0,
                           help='How low the solver may take the number when steps prove too long. 1 is usual.'),
                    _field('numerics.cflMax', 'Highest Courant number', 'number', nm.get('cflMax', 100.0), min=0,
                           help='What the solver aims for: the higher the number, the fewer iterations to convergence. Where a lower number turns out to be the most that is stable, the solver stays there and tries higher again from time to time. 100 is usual.'),
                    _field('numerics.cflMaxUpdate', 'Largest change in one iteration', 'number', nm.get('cflMaxUpdate', 0.2), min=0, max=0.99,
                           help='The most a cell\'s density or pressure may change in one iteration, as a share of its value. A larger change is scaled back in that cell, and when more than one cell in a thousand wants more, the solver lowers the Courant number in proportion; when that many want more than half of it, the Courant number is held. 0.2 is usual; 0 switches the limit off (changes are then held back only to keep density and pressure positive).'),
                ]
    numerics += [
        _field('numerics.gradient', 'Gradient scheme', 'choice', nm.get('gradient', 'auto'), options=[['auto', 'Automatic (least squares for incompressible flow)'], ['gaussLinear', 'Gauss linear'], ['leastSquares', 'Least squares']],
               help='Gauss linear is only first-order accurate where cells change size or shape (cut cells, refinement steps); least squares stays second order there (airfoil drag error halved on the same mesh). Automatic: least squares for incompressible flow, Gauss linear for compressible flow. The pressure gradient itself is always Gauss linear.'),
        _field('numerics.gradientLimiter', 'Gradient limiter', 'number', nm.get('gradientLimiter', 1.0), min=0, max=1,
               help='cellLimited coefficient: 1 limits most (robust, smears), 0 switches the limiter off.'),
        _field('numerics.nonOrthCorrectors', 'Non-orthogonal correctors', 'number', nm['nonOrthCorrectors'], min=-1, integer=True,
               help='-1 chooses from the mesh. Extra pressure solves per step that correct for skewed cell-to-cell directions. A run marched in time (transient or pseudo-time) gets at least one from the mesh choice: it solves the pressure once per step, and without a corrector a spurious pressure spot can form in fine wall layers (2D cylinder at Re 40: drag 20 times too high).'),
        _field(None, 'From the mesh', 'info', ('max non-orthogonality %.0f degrees' % q if q is not None else 'no checkMesh log in the case') + ': %d corrector%s%s, Laplacian "%s"' % (ncorr, '' if ncorr == 1 else 's', ' (%s)' % why if why else '', tail)),
    ]
    if ctx.steady:
        numerics += [
            _field('numerics.residualTarget', 'Stop when residuals fall below', 'number', nm['residualTarget'], min=0),
            _field('numerics.relaxU', 'Relaxation, velocity', 'number', nm['relaxU'], min=0, max=1),
            _field('numerics.relaxP', 'Relaxation, pressure', 'number', nm['relaxP'], min=0, max=1),
        ] + ([_field('numerics.relaxTurbulence', 'Relaxation, turbulence' + (' and energy' if comp else ''), 'number', nm['relaxTurbulence'], min=0, max=1)] if (ctx.tfields or comp) else [])
    elif ctx.pseudo:
        numerics += ([] if ctx.density_implicit else [      # (the implicit step has its own three numbers)
            _field('numerics.pseudoCo', 'Courant number of the pseudo time step', 'number', nm['pseudoCo'], min=0,
                   help='Lower is more robust and slower. 0.3 to 1 is usual.' + ('' if ctx.ph.get('flow') == 'supersonic' else ' This is the number the run starts with.')),
        ]) + ([] if ctx.ph.get('flow') == 'supersonic' else [
            _field('numerics.pseudoCoMax', 'Courant number after the start', 'number', nm.get('pseudoCoMax', 0.0), min=0,
                   help='0: the Courant number stays as it is. Larger than the starting number: once the start is over the pseudo time step is raised to this (growing 2 % per iteration). The start from rest needs the low number; the rest of the run can converge several times faster with a larger one, but how large depends on the case, and too large does not always break the run off: it can settle on a wrong state. Measured on a venturi: with wall layers and turbulence 5 converged in 1600 iterations where 6000 at 0.5 did not; inviscid, 1.5 converged and 2 reached the state and then left it. Watch the mass flow and the forces after the rise.'),
        ] + ([_field('numerics.pseudoRampAfter', 'Raise it after', 'number', nm.get('pseudoRampAfter', 200), unit='iterations', min=1, integer=True)]
             if float(nm.get('pseudoCoMax', 0.0)) > float(nm['pseudoCo']) else [])) + [
            _field('numerics.pressureCorrectors', 'Pressure correctors', 'number', nm['pressureCorrectors'], min=1, integer=True),
        ]
    elif ctx.vof:
        numerics += [
            _field('numerics.outerCorrectors', 'Outer correctors', 'number', nm['outerCorrectors'], min=1, integer=True, help='1 is usual with two fluids: the time step is held to the interface Courant number.'),
            _field('numerics.pressureCorrectors', 'Pressure correctors', 'number', nm['pressureCorrectors'], min=1, integer=True, help='3 is usual with two fluids (set when the flow type is chosen).'),
            _field(None, 'Free surface', 'info', 'phase fraction by MULES with interface compression (vanLeer, 1), 2 corrections per step; '
                   'Euler in time; no momentum predictor (as OpenFOAM\'s damBreak tutorials, 13 and 14)'),
        ]
    else:
        numerics += [
            _field('numerics.timeScheme', 'Time scheme', 'choice', nm['timeScheme'], options=[['Euler', 'Euler (first order, robust)'], ['backward', 'Backward (second order)']]),
            _field('numerics.outerCorrectors', 'Outer correctors', 'number', nm['outerCorrectors'], min=1, integer=True, help='More than 1 allows larger time steps (Courant number above 1).'),
            _field('numerics.pressureCorrectors', 'Pressure correctors', 'number', nm['pressureCorrectors'], min=1, integer=True),
        ]
    sections.append({'id': 'numerics', 'title': 'Numerics', 'fields': numerics})

    if ctx.iterating:
        runf = [
            _field('run.iterations', 'Iterations', 'number', run['iterations'], min=1, integer=True),
            _field('run.writeEvery', 'Save results every', 'number', run['writeEvery'], unit='iterations', min=1, integer=True),
            _field('run.steadyStop', 'Stop when the monitored values are steady', 'bool', bool(run.get('steadyStop', True)),
                   help='The run also ends, with its results saved, once every monitored force, moment, average pressure, temperature and heat flow has stopped changing. It needs at least one of those monitors (Monitors, below). The flow through the open boundaries counts only where it is a result: with pressures given at the inlet and the outlet, not with a given inflow. Residuals often stop falling before they reach their target while the forces have long settled; this ends such a run when its answer is in.'),
        ] + ([
            _field('run.steadyWindow', 'Steady over the last', 'number', run.get('steadyWindow', 300), unit='iterations', min=20, integer=True,
                   help='The run must be at least twice this long.'),
            _field('run.steadyBand', 'Steady within', 'number', run.get('steadyBand', 0.05), unit='%', min=0,
                   help='Largest change over those iterations, as a share of the size of the quantity: of the whole force for its components, of the pressure differences for pressures.'),
        ] if run.get('steadyStop', True) else [])
    else:
        runf = [
            _field('run.endTime', 'End time', 'number', run['endTime'], unit='s', min=0),
            _field('run.deltaT', 'Time step' + (' (first)' if run['adjustTimeStep'] else ''), 'number', run['deltaT'], unit='s', min=0),
            _field('run.adjustTimeStep', 'Adjust the time step to the flow', 'bool', bool(run['adjustTimeStep'])),
        ] + ([_field('run.maxCo', 'Largest Courant number', 'number', run['maxCo'], min=0)] if run['adjustTimeStep'] else []) + (
            [_field('run.maxAlphaCo', 'Largest Courant number at the interface', 'number', run.get('maxAlphaCo', 1.0), min=0,
                    help='The flow through the cells the free surface is in, per time step, over their size. The step is held below both numbers. 1 keeps a sharp surface and is usual (the damBreak tutorials); lower it (0.2 to 0.5) where surface tension leads (small drops, capillary rise).')]
            if run['adjustTimeStep'] and ctx.vof else []) + [
            _field('run.writeInterval', 'Save results every', 'number', run['writeInterval'], unit='s', min=0),
        ]
    runf += [
        _field('run.cores', 'Processor cores', 'number', run['cores'], min=1, max=os.cpu_count() or 1, integer=True,
               help='More than 1 splits the mesh and runs in parallel. This machine has %d logical processors%s. Small meshes run fastest on few cores: allow about 20 000 cells per core or more.'
               % (os.cpu_count() or 1, '' if (os.cpu_count() or 1) <= physical_cores() else ' (%d physical cores; above that the second thread of each core is used)' % physical_cores())),
        _field('run.keepLast', 'Keep only the last saved results', 'number', run['keepLast'], min=0, integer=True, help='0 keeps all.'),
    ]
    sections.append({'id': 'run', 'title': 'Run control', 'fields': runf})

    walls = [p['name'] for p in ctx.patches if ctx.role(p) == 'wall']
    all_patches = [q['name'] for q in ctx.patches]
    monitors = [
        _field('monitors.forcePatches', 'Force and moment on (all ticked walls together)', 'patches', [p for p in mon['forcePatches'] if p in walls], options=walls,
               help='Tick the walls of the whole body. Their force Fx, Fy, Fz (N) and moment Mx, My, Mz (N m) are recorded every step, '
                    'each split into its pressure and friction parts. For one part by itself (a fin, a nose tip, a base) add a "Force and moment" monitor below.'),
    ]
    coefficients = bool(mon.get('coefficients'))
    if mon['forcePatches']:
        monitors += [
            _field('monitors.forceOrigin', 'Moment point', 'vector', mon['forceOrigin'], unit='m'),
            _field('monitors.coefficients', 'Also plot drag, lift and their coefficients', 'bool', coefficients,
                   help='The forces and moments are recorded in newtons whatever is set here, and can be turned into coefficients afterwards '
                        '(Export CSV in the run monitor). Tick this to see Cd and Cl during the run: they are worked out from the recorded '
                        'forces with the reference values below when the plot is drawn, so changing a reference value needs no new run.'),
        ]
    default_density = 'the density of Fluid 1' if ctx.vof else ('the setup reference density' if comp else 'the fluid density')
    if mon['forcePatches'] and coefficients:
        monitors += [
            _field('monitors.dragDirection', 'Drag direction', 'vector', mon['dragDirection']),
            _field('monitors.liftDirection', 'Lift direction', 'vector', mon['liftDirection']),
            _field('monitors.referenceArea', 'Reference area', 'number', mon['referenceArea'], unit='m2', min=0),
            _field('monitors.referenceLength', 'Reference length', 'number', mon['referenceLength'], unit='m', min=0),
        ]
    if coefficients:
        monitors.append(_field('monitors.referenceDensity', 'Reference density', 'number', mon.get('referenceDensity', 0.0),
                               unit='kg/m3', min=0, help='Sets the density used for force coefficients. Set 0 to use %s (%.4g kg/m³).' % (default_density, ctx.rho)))
    # the further monitors: one block each
    for it in monitor_items(ctx):
        base = 'monitors.items.%s.' % it['id']
        monitors.append(_field(None, MONITOR_KINDS[it['kind']], 'info', '', heading=True, action='monitor-remove:' + it['id'], actionLabel='Remove'))
        monitors.append(_field(base + 'name', 'Name', 'text', it['name'], help='The name of this monitor in the plots and in the exported file.'))
        if it['kind'] == 'force':
            monitors += [
                _field(base + 'patches', 'Walls', 'patches', it['patches'], options=walls,
                       help='The walls of this part. Its force and moment are recorded by themselves, beside the total above.'),
                _field(base + 'origin', 'Moment point', 'vector', it['origin'], unit='m',
                       help='The point the moment of this part is taken about (a fin: its hinge or root).'),
            ]
            continue
        regions = monitor_regions(ctx)
        if it['kind'] != 'surface' and len(regions) > 1:
            monitors.append(_field(base + 'region', 'In', 'choice', it['region'], options=regions,
                                   help='The fluid, or one of the solids (conjugate heat transfer).'))
        monitors.append(_field(base + 'field', 'Quantity', 'choice', it['field'],
                               options=monitor_field_options(ctx, it['kind'], it['region'])))
        if it['kind'] in MONITOR_OPERATIONS:
            monitors.append(_field(base + 'operation', 'Value', 'choice', it['operation'], options=MONITOR_OPERATIONS[it['kind']],
                                   help='Average, smallest or largest value, or the integral, over the %s; recorded every step.'
                                        % ('ticked patches' if it['kind'] == 'surface' else 'cells of the region')))
        if it['kind'] == 'surface':
            monitors.append(_field(base + 'patches', 'Patches', 'patches', it['patches'], options=all_patches,
                                   help='The patches taken together as one surface.'))
        elif it['kind'] == 'probe':
            monitors.append(_field(base + 'point', 'Point', 'vector', it['point'], unit='m',
                                   help='x y z of the point, in metres. It must lie inside the mesh of the chosen region; the value of the cell that holds it is recorded.'))
    monitors.append(_field(None, 'Add a monitor', 'add', '', options=[[k, v] for k, v in MONITOR_KINDS.items()],
                           help='Force and moment: on a group of walls of its own (a fin, a nose tip, the base). Value on patches: average, smallest, '
                                'largest or integral of pressure or temperature over patches. Value in a region: the same over the cells of the fluid or '
                                'of a solid (the hottest point of a part, its mean temperature). Value at a point: a probe.'))
    monitors += [
        _field('monitors.flowRates', 'Mass flow through inlets and outlets', 'bool', bool(mon['flowRates'])),
        _field('monitors.pressurePatches', 'Average pressure on', 'patches', [n for n in mon.get('pressurePatches', []) if n in all_patches],
               options=all_patches, help='Tick patches whose area-averaged pressure is recorded every step (for example an inlet, to follow the pressure drop).'),
    ] + ([_field('monitors.yPlus', 'Wall y+ with each saved result', 'bool', bool(mon['yPlus']))] if ctx.turbulent else [])
    if ctx.vof:
        monitors.append(_field(None, 'Volume of fluid 1', 'info', 'the volume of %s in the domain is recorded every step: it stays constant in a closed box (a check that nothing is lost)' % ctx.phase1))
    sections.append({'id': 'monitors', 'title': 'Monitors', 'fields': monitors})
    if scenes_of(model):
        sections.append({'id': 'scenes', 'title': 'Recorded views', 'fields': scene_form_fields(ctx)})

    boundaries = []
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
            fields.append(_field('boundaries.%s.%s' % (p['name'], f['key']), f['label'], f['type'], b[f['key']],
                                 unit=f.get('unit'), help=f.get('help'), options=f.get('options'), min=f.get('min')))
        boundaries.append({
            'patch': p['name'], 'meshType': p['type'], 'faces': p['faces'], 'role': role,
            'roleLabel': ROLES[role]['label'] + (' (%s)' % p['type'] if fixed else '')
            + (', heat to solid ' + p.get('neighbourRegion', '') if is_coupled(p) else ''), 'colour': ROLES[role]['colour'],
            'fixed': fixed, 'fields': fields, 'coupledTo': p.get('neighbourRegion') if is_coupled(p) else None,
        })
    roles = [[k, v['label']] for k, v in ROLES.items() if k not in ('constraint', 'unassigned')
             and (k in VOF_ROLES if ctx.vof else k != 'atmosphere')]
    probs = problems(case, model)
    return {
        'sections': sections, 'boundaries': boundaries, 'roles': roles, 'problems': probs,
        'solids': list(ctx.regions), 'solidMaterials': [[k, v['label']] for k, v in SOLIDS.items() if k != 'custom'],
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
        _field('initial.fill', 'Fluid 1 at the start', 'choice', ini.get('fill', 'level'),
               options=[['level', 'Below a fill level'], ['none', 'Nowhere (only in the regions below)']],
               help='Below a fill level: every cell whose centre lies below that height (against gravity) starts as fluid 1 (%s), the rest as fluid 2 (%s). '
                    'The regions are placed after it, each over the ones before.' % (ctx.phase1, ctx.phase2)),
    ]
    if ini.get('fill', 'level') == 'level':
        out.append(_field('initial.fillLevel', 'Fill level', 'number', ini.get('fillLevel', 0.0), unit='m',
                          help='The height against gravity (for gravity along -z: the z coordinate). It is also the reference height of the pressure: p_rgh is p there.'))
    out.append(_field('initial.regions', 'Regions of one fluid', 'number', ini.get('regions', 0), min=0, max=VOF_REGIONS, integer=True,
                      help='Boxes, spheres or cylinders filled with fluid 1 or fluid 2: a water column, a drop, a bubble (up to %d).' % VOF_REGIONS))
    for i, r in enumerate(vof_regions(ctx), 1):
        b = 'initial.region%d.' % i
        out += [
            _field(b + 'shape', 'Region %d' % i, 'choice', r['shape'], options=[['box', 'Box'], ['sphere', 'Sphere'], ['cylinder', 'Cylinder']]),
            _field(b + 'fluid', 'Region %d: filled with' % i, 'choice', 'phase2' if r.get('fluid') == 'phase2' else 'phase1',
                   options=[['phase1', 'Fluid 1 (%s)' % ctx.phase1], ['phase2', 'Fluid 2 (%s)' % ctx.phase2]]),
        ]
        if r['shape'] == 'box':
            out += [_field(b + 'min', 'Region %d: lowest corner' % i, 'vector', r['min'], unit='m'),
                    _field(b + 'max', 'Region %d: highest corner' % i, 'vector', r['max'], unit='m')]
        elif r['shape'] == 'sphere':
            out += [_field(b + 'centre', 'Region %d: centre' % i, 'vector', r['centre'], unit='m'),
                    _field(b + 'radius', 'Region %d: radius' % i, 'number', r['radius'], unit='m', min=0)]
        else:
            out += [_field(b + 'point1', 'Region %d: one end of the axis' % i, 'vector', r['point1'], unit='m'),
                    _field(b + 'point2', 'Region %d: the other end' % i, 'vector', r['point2'], unit='m'),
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


def set_value(case, model, path, value):
    """Change one value (path as in the form). Returns the new model; the old one is not changed."""
    model = copy.deepcopy(model)
    parts = path.split('.')
    if parts[0] == 'boundaries' and len(parts) == 3 and parts[2] == 'role':
        names = {p['name']: p for p in read_patches(case)}
        if parts[1] not in names:
            raise SetupError('no patch named %s' % parts[1])
        if value not in ROLES or value in ('constraint',):
            raise SetupError('unknown boundary type %s' % value)
        if names[parts[1]]['type'] in CONSTRAINT_TYPES and names[parts[1]]['type'] not in ('symmetry', 'symmetryPlane'):
            raise SetupError('%s is a %s patch: its condition is set by the mesh' % (parts[1], names[parts[1]]['type']))
        if is_coupled(names[parts[1]]) and value != 'wall':
            raise SetupError('%s is the wall shared with a solid region: it stays a wall' % parts[1])
        model['boundaries'].setdefault(parts[1], {})['role'] = value
        return model
    if path in ('monitors.dragDirection', 'monitors.liftDirection', 'monitors.referenceArea', 'monitors.referenceLength',
                'monitors.referenceDensity'):
        # a reference value is given: the coefficients are wanted (their inputs are shown only then)
        model['monitors']['coefficients'] = True
    fld = _find_field(case, model, path)
    if fld is None:
        raise SetupError('no setting %s here' % path)
    v = _coerce(fld, value)
    node = model
    for k in parts[:-1]:
        node = node.setdefault(k, {})
    node[parts[-1]] = v
    # consequences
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
            raise SetupError('the chosen walls do not close the body (they leave it open by %.2g of their area): the mass '
                             'properties cannot be worked out from them; give them by hand, with the density at 0' % r['open'])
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
        absolute = ph['flow'] == 'supersonic' or (ph['flow'] == 'compressible' and ph.get('densityLaw', 'perfectGas') != 'constant')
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
    elif path == 'physics.turbulence' and TURBULENCE[v]['kind'] == 'LES' and model['physics']['time'] != 'transient':
        model['physics']['time'] = 'transient'
    elif re.match(r'^physics\.phase[12]Fluid$', path) and v in FLUIDS and v != 'custom':
        i = path[len('physics.phase')]
        model['physics']['rho' + i], model['physics']['mu' + i] = FLUIDS[v]['rho'], FLUIDS[v]['mu']
    elif re.match(r'^physics\.(rho|mu)[12]$', path):
        model['physics']['phase%sFluid' % path[-1]] = 'custom'
    if path == 'physics.flow':
        vof_switch(model, v)
    return model


def vof_switch(model, flow):
    """What changes with the flow type to or from two fluids with a free surface: such a run is transient, laminar to
    start with (a turbulence model at a free surface needs damping there, which this version does not write), with 3
    pressure correctors (the VoF tutorials); a far field becomes the open boundary to the atmosphere and back."""
    ph = model['physics']
    if flow == 'vof':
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
