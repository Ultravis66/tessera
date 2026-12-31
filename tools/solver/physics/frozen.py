# SPDX-License-Identifier: GPL-3.0-or-later
"""The flow kept as it is while time goes on (OpenFOAM's 'functions' solver): only what is carried by it or worked out from it is
solved, a tracer, the age of the water, monitors. A day of mixing takes minutes once the flow is known."""
import setup as S

ADDITION = ('frozen', 'Frozen flow field', 'The flow is taken from the initial conditions and not solved: only transported quantities (scalars) and monitors advance in time. Initialise it from the result of a completed run.'
            '')
FLOWS = ('incompressible', 'compressible', 'supersonic', 'buoyant')


def fits(ctx):
    return ctx.ph['flow'] in FLOWS and not ctx.regions and not ctx.sliding and not ctx.body and not ctx.moved_body


def context(ctx):
    ctx.sub_solver, ctx.solver, ctx.driven = ctx.solver, 'functions', True


def change(ctx, name, body):
    if name == 'system/controlDict':
        body['subSolver'] = ctx.sub_solver
        body['adjustTimeStep'] = False                 # (this solver knows no Courant number: the step would grow without end)


def problems(ctx, roles, add):
    if ctx.iterating:
        add('error', 'physics.time', 'a frozen flow field requires a transient run: the transported quantities change in time')
    if any(S.px.switched_on(ctx.m, n) for n in ('bodies', 'motion', 'refine')):
        add('error', 'px.frozen.on', 'a frozen flow field cannot be combined with a moving or refined mesh')
    if S.mag((ctx.m.get('initial') or {}).get('U') or [0, 0, 0]) == 0 and not (ctx.m.get('initial') or {}).get('fromCase'):
        add('warning', 'px.frozen.on', 'the initial conditions contain no flow field: initialise this run from the result of a completed run (Initial conditions)')
