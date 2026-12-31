# SPDX-License-Identifier: GPL-3.0-or-later
"""Kinds of physics beside the flows that setup.py itself writes: one module per kind in this folder.

A module is either a *flow* (an entry of the Flow list: it decides the solver) or an *addition* (something put into a
flow that is there already: particles, radiation, a film, a porous block). setup.py knows none of them; it asks this
registry at fixed places. What a module can say, with an example, is in README.md in this folder.

    flows()                the entries for the Flow list
    flow_of(model)         the module of the model's flow, or None for a flow of setup.py
    active(ctx)            the flow's module and the additions switched on, in this order
    ask / each / gather    call a function of the modules, where they have it

Every function of a module is optional: a module has only those it needs.
"""
import copy
import importlib
import sys
import traceback
from pathlib import Path

from . import _wallheat as wall_heat    # noqa: F401  (heat at the walls of a fluid with energy: setup.py asks it)

KEY = 'px'                      # model['px'][<id>]: what a module keeps in the saved setup (paths px.<id>.<key>)
                                # (an id, key or row name holds no dot: the paths of the form are split at them)
# the order in the lists of the form; a module not named here comes after these, by name
ORDER = ('solid', 'solidstress', 'buoyant', 'species', 'flame', 'properties', 'wallheat', 'radiation', 'viscousheat', 'porous', 'scalars', 'compressible_vof', 'multiphase_vof', 'euler', 'driftflux', 'film')

_modules = {}                   # id -> module
_said = set()                   # what the log has been told already
BROKEN = {}                     # module name -> what went wrong when it was loaded (the form says so; nothing else stops)


def _id(module):
    return (getattr(module, 'FLOW', None) or getattr(module, 'ADDITION', None))[0]


def register(module):
    """Take a module in (load() does it for the files of this folder; a test can bring its own)."""
    import setup as S
    if bool(getattr(module, 'FLOW', None)) == bool(getattr(module, 'ADDITION', None)):
        raise ValueError('%s: give either FLOW or ADDITION = (id, label, help)' % module.__name__)
    name = _id(module)
    if '.' in name or name in S.OWN_FLOWS:
        raise ValueError('%s: %s cannot be the id' % (module.__name__, name))
    _modules[name] = module
    for role, r in (getattr(module, 'ROLES', None) or {}).items():
        # a boundary type of its own: its label and colour, and the type the patch needs in the mesh
        if role in S.ROLES and S.ROLES[role].get('physics') != name:
            raise ValueError('%s: the boundary type %s is there already' % (module.__name__, role))
        S.ROLES[role] = {'label': r['label'], 'colour': r['colour'], 'physics': name}
        S.ROLE_PATCH_TYPE[role] = r.get('patch', 'patch')
    return module


def unregister(name):
    import setup as S
    if _modules.pop(name, None):
        for role in [k for k, v in S.ROLES.items() if v.get('physics') == name]:
            S.ROLES.pop(role)
            S.ROLE_PATCH_TYPE.pop(role, None)


def load():
    """Read every module of this folder (called once, at the end of setup.py)."""
    for f in sorted(Path(__file__).parent.glob('[a-z]*.py')):
        try:
            module = importlib.import_module('physics.' + f.stem)
            if getattr(module, 'FLOW', None) or getattr(module, 'ADDITION', None):
                register(module)                    # (a file with neither is a helper of the others)
        except Exception as e:                      # noqa: BLE001  (one faulty module must not close the whole tab)
            BROKEN[f.stem] = '%s: %s' % (type(e).__name__, e)
            traceback.print_exc(file=sys.stderr)


def _sorted(modules):
    return sorted(modules, key=lambda m: (ORDER.index(_id(m)) if _id(m) in ORDER else len(ORDER), _id(m)))


# --------------------------------------------------------------- which ones --
def flows():
    return [m for m in _sorted(_modules.values()) if getattr(m, 'FLOW', None)]


def flow_of(model):
    m = _modules.get(model['physics'].get('flow'))
    return m if m is not None and getattr(m, 'FLOW', None) else None


def offered(ctx):
    """The additions that go with this case and flow."""
    return [m for m in _sorted(_modules.values()) if getattr(m, 'ADDITION', None) and (not hasattr(m, 'fits') or m.fits(ctx))]


def switched_on(model, name):
    return bool(((model.get(KEY) or {}).get(name) or {}).get('on'))


def put_back(case, model):
    """What an addition has changed in the mesh files goes back to what it was once the addition is switched off."""
    for m in _modules.values():
        if hasattr(m, 'put_back') and not switched_on(model, _id(m)):
            m.put_back(case)


def active(ctx):
    return ctx.active


def goes_with_mesh(m):
    """An addition without a switch: it is there whenever fits(ctx) says so (the regions of a mesh that has them)."""
    return bool(getattr(m, 'ALWAYS', False))


def _find(ctx):
    out = [ctx.physics] if ctx.physics else []
    if model_additions(ctx.m) or any(goes_with_mesh(m) for m in _modules.values()):
        out += [m for m in _sorted(_modules.values()) if getattr(m, 'ADDITION', None)
                and (goes_with_mesh(m) or switched_on(ctx.m, _id(m))) and (not hasattr(m, 'fits') or m.fits(ctx))]
    return out


def model_additions(model):
    return [n for n, v in (model.get(KEY) or {}).items() if isinstance(v, dict) and v.get('on')]


def values(ctx, name):
    """What the module <name> keeps in the setup (model['px'][name]) with its defaults filled in. Read only: a change goes
    through setup.set_value, as from the form."""
    module = _modules[name]
    base = module.defaults(ctx.m) if hasattr(module, 'defaults') else {}
    import setup as S
    return S.merge(base, (ctx.m.get(KEY) or {}).get(name) or {})


# --------------------------------------------------------------- asking them --
def ask(ctx, function, *args):
    """The first answer that is not None (an addition before the flow: it changes what is there), or None."""
    for m in reversed(ctx.active):
        f = getattr(m, function, None)
        if f is not None:
            out = f(ctx, *args)
            if out is not None:
                return out
    return None


def each(ctx, function, *args):
    """Call the function of every module that has it, the flow first."""
    for m in ctx.active:
        f = getattr(m, function, None)
        if f is not None:
            f(ctx, *args)


def sections(ctx, form):
    """Every module changes the sections of the form. A module may take a standard one out (the page then leaves it out too);
    the log says once which."""
    for m in ctx.active:
        if hasattr(m, 'sections'):
            before = [s['id'] for s in form]
            m.sections(ctx, form)
            for gone in set(before) - {s['id'] for s in form}:
                if (_id(m), gone) not in _said:
                    _said.add((_id(m), gone))
                    print('the setup %s removes the section "%s" from the form' % (_id(m), gone), file=sys.stderr, flush=True)


def gather(ctx, function, *args):
    """The dictionaries of all modules in one."""
    out = {}
    for m in ctx.active:
        f = getattr(m, function, None)
        if f is not None:
            out.update(f(ctx, *args) or {})
    return out


def gather_list(ctx, function, *args):
    """The lists of all modules in one."""
    out = []
    for m in ctx.active:
        f = getattr(m, function, None)
        if f is not None:
            out += f(ctx, *args) or []
    return out


def through(ctx, function, value, *args):
    """A value handed through all modules, each may give back another one."""
    for m in ctx.active:
        f = getattr(m, function, None)
        if f is not None:
            new = f(ctx, *args, value)
            value = value if new is None else new
    return value


# ------------------------------------------------------ the places setup.py asks --
def context(ctx):
    """At the end of Ctx.__init__: the modules in use, and what they change in the context."""
    ctx.active = _find(ctx)
    each(ctx, 'context')


def own_roles(ctx):
    """The boundary types offered: the flow's own list (roles), else those of one fluid; the additions add theirs."""
    import setup as S
    out = None
    if ctx.physics and hasattr(ctx.physics, 'roles'):
        out = list(ctx.physics.roles(ctx))
    if out is None:
        out = [k for k, v in S.ROLES.items() if 'physics' not in v and (k in S.VOF_ROLES if ctx.vof else k != 'atmosphere')]
    for m in ctx.active:
        if m is not ctx.physics and hasattr(m, 'roles'):
            out += [r for r in m.roles(ctx) if r not in out]
    return out


def boundary_condition(ctx, field, patch, init):
    """What a module gives for one field on one patch, or None (then setup.py's own). What the mesh or the symmetry
    decides is not asked."""
    if not ctx.active or ctx.role(patch) in ('constraint', 'symmetry', 'unassigned'):
        return None
    import setup as S
    return ask(ctx, 'field_bc', field, patch, S.bvalues(ctx, patch), init)


def left_over(ctx):
    """Files in the case that only a flow of this folder writes (its LEFT: patterns) and that is not the flow any more."""
    out = []
    for m in flows():
        for pattern in getattr(m, 'LEFT', ()):
            out += [str(f.relative_to(ctx.case)) for f in sorted(ctx.case.glob(pattern)) if f.is_file()]
    return list(dict.fromkeys(out))


def flow_options():
    return [[m.FLOW[0], m.FLOW[1]] for m in flows()]


def flow_help():
    return ''.join(' %s: %s' % (m.FLOW[1], m.FLOW[2]) for m in flows() if len(m.FLOW) > 2 and m.FLOW[2])


def times(ctx):
    """The entries of the Time list the flow can be run with (None: all)."""
    return getattr(ctx.physics, 'TIMES', None) if ctx.physics else None


def addition_fields(ctx, field):
    """The switches of the additions that go with this flow."""
    return [field('%s.%s.on' % (KEY, _id(m)), m.ADDITION[1], 'bool', switched_on(ctx.m, _id(m)), help=m.ADDITION[2] if len(m.ADDITION) > 2 else None)
            for m in offered(ctx) if not goes_with_mesh(m)]


def instead(ctx, name, how=''):
    """The end of a sentence that names the addition to use here, or '' where it does not go with this flow either."""
    m = next((m for m in offered(ctx) if _id(m) == name), None)
    return ': here use "%s" (Physics)%s' % (m.ADDITION[1], how) if m else ''


def standard_problems(ctx, roles, add):
    """What can be said about every module; then the modules' own."""
    import setup as S
    for name, what in BROKEN.items():
        add('warning', 'physics.flow', 'the setup %s could not be loaded (%s)' % (name, what))
    allowed = times(ctx)
    time = ctx.m['physics']['time']
    if allowed and time not in allowed:
        words = {'steady': 'steady', 'pseudo': 'steady by pseudo-time marching', 'transient': 'transient'}
        add('error', 'physics.time', '%s runs %s only' % (ctx.physics.FLOW[1], ' or '.join(words[t] for t in allowed)))
    on_offer = own_roles(ctx) + ['constraint', 'unassigned']
    for name, r in roles.items():
        if r not in on_offer and (ctx.physics or 'physics' in S.ROLES.get(r, {})):
            add('error', 'boundaries.' + name, '%s: %s is not available here' % (name, S.ROLES.get(r, {}).get('label', r).lower()))
    for n in model_additions(ctx.m):
        if n in _modules and _modules[n] not in ctx.active:
            add('warning', 'physics.flow', '%s is not compatible with this flow model: ignored' % _modules[n].ADDITION[1])
    wall_heat.problems(ctx, add)
    each(ctx, 'problems', roles, add)


def absolute(model):
    """Does the flow's pressure count from vacuum (True), from the surroundings (False)? None: not a flow of this folder."""
    m = flow_of(model)
    if m is None:
        return None
    a = getattr(m, 'ABSOLUTE', getattr(m, 'LIKE', 'incompressible') == 'compressible')
    return bool(a(model) if callable(a) else a)


def switch(case, model, old, new):
    """The Flow list went from old to new: the module left and the module taken up may set the model up."""
    for name, on in ((old, False), (new, True)):
        m = _modules.get(name)
        if m is not None and hasattr(m, 'switch') and old != new:
            m.switch(case, model, on)


def set_value(case, model, path, value):
    """Before a value of a module's own (px.<id>...) is changed: the module may do it itself. -> the new model, or None."""
    parts = path.split('.')
    m = _modules.get(parts[1]) if parts[0] == KEY and len(parts) > 2 else None
    return m.set_value(case, model, path, value) if hasattr(m, 'set_value') else None


def changed(case, model, path, value):
    """After a value of the form changed: what follows from it in the modules (properties filled in, say)."""
    parts = path.split('.')
    if parts[0] == KEY and parts[-1] == 'on' and len(parts) == 3:
        m = _modules.get(parts[1])
        if m is not None and hasattr(m, 'switch'):
            m.switch(case, model, bool(value))
    for name in dict.fromkeys([model['physics'].get('flow')] + model_additions(model) + [n for n, m in _modules.items() if goes_with_mesh(m)]):
        m = _modules.get(name)
        if m is not None and hasattr(m, 'changed'):
            m.changed(case, model, path, value)


# ------------------------------------------------------------- lists of rows --
def rows(ctx, name, key):
    """[(row id, values)] of a list a module keeps (species, phases, injectors), in the order they were added."""
    have = values(ctx, name).get(key) or {}
    return sorted(((k, v) for k, v in have.items() if isinstance(v, dict)), key=lambda kv: (len(kv[0]), kv[0]))


def row_edit(case, model, name, key, action, kind=None, row=None):
    """Add a row to a list (the module's new_row(ctx, key, kind) says what it holds), or remove one. -> the new model."""
    import setup as S
    model = copy.deepcopy(model)
    if name not in _modules or not hasattr(_modules[name], 'new_row'):
        raise S.SetupError('there is no list %s here' % name)
    ctx = S.Ctx(case, model)
    kept = model.setdefault(KEY, {}).setdefault(name, {})
    # (the rows a module starts with are its defaults: taken into the setup before the first change, or a removed one
    # would come back)
    have = {k: v for k, v in (values(ctx, name).get(key) or {}).items()}
    if action == 'add':
        n = 1
        while 'r%d' % n in have:
            n += 1
        have['r%d' % n] = _modules[name].new_row(ctx, key, kind)
    elif action == 'remove':
        if row not in have:
            raise S.SetupError('no such row')
        have[row] = None
    else:
        raise S.SetupError('unknown action %s' % action)
    if hasattr(_modules[name], 'rows_changed'):
        _modules[name].rows_changed(ctx, key, have)
    kept[key] = have
    if hasattr(_modules[name], 'changed'):
        _modules[name].changed(case, model, '%s.%s.%s' % (KEY, name, key), kind if action == 'add' else None)
    return model


def list_fields(field, name, key, title, options, help=None):
    """The last field of a list: choose what to add."""
    return field(None, title, 'add', '', options=options, list='%s.%s' % (name, key), help=help)


def row_head(field, name, key, row, title):
    """The heading of a row, with its Remove button."""
    return field(None, title, 'info', '', heading=True, action='row-remove:%s.%s.%s' % (name, key, row), actionLabel='Remove')


# ------------------------------------------------------------------ buttons --
def act(case, model, name, action, body, bashrc):
    """A button of a module's section (action 'px:<id>:<action>'): module.action(case, model, action, body, bashrc) ->
    (new model or None, what to tell the person)."""
    import setup as S
    m = _modules.get(name)
    if m is None or not hasattr(m, 'action'):
        raise S.SetupError('no action %s here' % action)
    return m.action(case, copy.deepcopy(model), action, body, bashrc)
