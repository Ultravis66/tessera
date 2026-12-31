# Kinds of physics

One file per kind of physics. `tools/solver/setup.py` writes four flows itself (incompressible, compressible,
supersonic, VOF); everything else is a module here. setup.py asks the registry (`__init__.py`) at fixed places and knows
none of the modules by name. A new `.py` file in this folder is found by itself; a name starting with `_` is skipped, and
a file with neither `FLOW` nor `ADDITION` is a helper for the others.

`buoyant.py` is the example. `tests/solver/physics/modules.py` has two more small ones: a flow with a list of phases,
and an addition with a model, a file and a region of its own.

## Two kinds

    FLOW = ('buoyant', 'Buoyant flow (heat and gravity)', 'help for the Flow list')
    ADDITION = ('particles', 'Particles', 'help for its switch')

A **flow** is an entry of the Flow list and decides the solver. An **addition** is a switch in the Physics section, put
into a flow that is there already; it is offered where `fits(ctx)` says so. Several additions can be on at once.

What a module keeps goes into the saved setup under `model['px'][<id>]`, with the form paths `px.<id>.<key>`. Read it
with `ctx.px('<id>')`: the defaults are filled in. Nothing is saved until a person changes something, so other cases
stay as they are. No id, key or row name may hold a dot.

An addition with `ALWAYS = True` has no switch: it is at work wherever `fits(ctx)` says so (`regions.py`: the regions of the mesh).

## Constants of a flow

| | |
|---|---|
| `LIKE` | `'compressible'`: has an energy equation, `T` and thermophysical properties. Default `'incompressible'`. |
| `ABSOLUTE` | Is the pressure counted from vacuum? `True`, `False` or a function of the model. Default: yes if `LIKE` is compressible. |
| `TIMES` | The time treatments it can run, e.g. `('transient',)`. Default: all (`steady`, `pseudo`, `transient`). |
| `FREE_SURFACE` | Flow: `True` when it has a free surface: it takes the gravity, the fill level and the boundaries of the VOF flow (`compressible_vof.py`). |
| `ROLES` | Boundary types of its own: `{'gasInlet': {'label': 'Gas inlet', 'colour': '#...', 'patch': 'patch'}}` (also for additions). |
| `LEFT` | Patterns of the files only this kind writes, `('0/alpha.*', 'constant/phaseProperties')`: taken away when another flow is chosen. |

## Functions, all optional

In the order in which they are called. `ctx` is `setup.Ctx`: the case, the model and what follows from them.

| function | what it does |
|---|---|
| `defaults(model)` | the values of `px.<id>` before anybody changed them |
| `switch(case, model, on)` | the flow was chosen or left, the addition switched: change `model` in place |
| `changed(case, model, path, value)` | any value of the form changed: what follows from it (change `model` in place). After a row was added to a list of the module: path `px.<id>.<key>`, value the kind |
| `fits(ctx)` | addition: does it go with this flow? |
| `context(ctx)` | change the context: see below |
| `roles(ctx)` | flow: all boundary types offered; addition: the ones it adds |
| `boundary_fields(ctx, role, fields)` | the inputs of a boundary type, as a list of `S.F(...)`; give back the new list |
| `sections(ctx, sections)` | the form: `S.section(sections, 'fluid')`, `S.insert_section(sections, 'fluid', {...})`, `S.drop_fields(...)` |
| `start(ctx, init)` | start values per field, in the solver's units: `init['p_rgh'] = init['p']`. A list of three makes a vector field. |
| `field_bc(ctx, field, patch, b, init)` | the condition of one field on one patch as a dictionary; `None`: the standard one. Not asked for symmetry and patches the mesh decides. |
| `field_file(ctx, field)` | a whole field file as text; `None`: the standard one |
| `change(ctx, name, body)` | every dictionary about to be written, as a nested `dict`: change `body` in place. Names as `'system/fvSolution'`, `'0/T'`, `'system/<region>/fvSchemes'` |
| `fv_models(ctx)`, `fv_constraints(ctx)` | entries for `constant/fvModels`, `system/fvConstraints`; those of all modules end up in one file |
| `files(ctx, files)` | add, change or take out files, `{name: text}`; make them with `S.foam_file(class, folder, name, dict)` |
| `region_files(ctx, files)` | the same after the files of a case with solids are in their region folders |
| `problems(ctx, roles, add)` | `add('warning' or 'error', path, text)`. An error does not block: the person can still run. |
| `commands(ctx)` | `[(command, what it does)]` before the first step; log in `log.start.<command>` |
| `monitor_fields(ctx, kind, options)` | the fields offered to a monitor, `[[name, label]]`; give back the new list |
| `old_files(ctx)` | names of files an earlier setup of this kind may have left; those not written any more are taken away (`casefiles.py`) |
| `mesh_files(ctx)`, `written(ctx)` | after all files are written: change the mesh itself (a patch type, an empty patch); `mesh_files` names what will change, a copy is kept |
| `set_value(case, model, path, value)` | a value of a form inside the form (a fluid region): the new model, or `None` when it is not yours |
| `role_words(ctx)` | `{'wall': 'Surface of the solid'}`: other words for boundary types in this flow |
| `settled(ctx)` | `{field: residual}`: a steady run is stopped when the first residuals are below these |
| `shown(ctx)` | for the results page: `{'moveBy': 'D', 'enlarge': 100}` draws the shape moved by a field |
| `results(ctx)` | `{field: (label, unit)}` for the results page and the recorded views |
| `snapshot(ctx)` | what a new snapshot starts with (`cutOrigin`, `cutNormal`, `field`) where the origin of the axes is no good guess |
| `charts(ctx)` | histories of its own on the run page: `[{'id', 'name', 'quantity', 'what', 'unit', 'function', 'file', 'series': [names]}]`, `function` a function object that `change` put into the controlDict, one name per column of its file |
| `new_row(ctx, key, kind)` | what a new row of a list holds, see below |
| `rows_changed(ctx, key, rows)` | a row was added or taken out (`None`): change the others in place where they no longer go together |
| `monitors(ctx, case, thin)` | curves for the run monitor from files of its own function objects: `[{'id', 'name', 'kind', 'quantity', 'unit', 'what', 'series': [{'name', 'time', 'y'}]}]`; `_fluids.history(ctx, case, function, file)` gives the rows, `thin(rows)` fewer of them |
| `fixes_pressure(ctx)` | `True` when one of its boundaries sets the pressure level (free-surface flows) |
| `action(case, model, action, body, bashrc)` | a button with the action `px:<id>:<action>`; gives back `(model or None, text to show)` |

An error in one module when it is loaded is shown as a warning in the form (`BROKEN`); the rest goes on working.

## What `context(ctx)` may set

`solver` (the module `foamRun` loads), `fields` (the files in `0/`), `dims` (`{field: '[1 -1 -2 0 0 0 0]'}` for fields
setup.py does not know), `energy` (`'h'` or `'e'`), `rho`, `nu`, and:

- `pascal`: the solver's pressure is in Pa; else it is divided by the density.
- `driven`: something other than an inlet drives the flow (gravity, a source), so no inlet is no error.
- `pressure_roles`: the boundary types that fix the pressure level. `open_roles`: those the mass flow is recorded for.
- `no_flow`: a solid: no velocity, no pressure; forces, rotation and the snapshot colours of a flow are left out.
- `flux`: the name of the mass flux, `'phi'` or `'rhoPhi'`.
- `region_solvers`: `{'fluid': 'multicomponentFluid', 'film': 'film'}`. The run uses `foamMultiRun` when the case has
  the mesh of a region (`constant/<region>/polyMesh`); making that mesh is up to the module (`action` or `commands`).

Ask `S.openfoam_version()` where OpenFOAM 13 and 14 differ.

## Lists: species, phases, injectors

    def defaults(model):
        return {'phases': {'r1': {'name': 'gas', 'd': 0.003}}}

    def new_row(ctx, key, kind):
        return {'name': 'phase', 'd': 0.001}

    def sections(ctx, sections):
        fields = []
        for row, v in S.px.rows(ctx, 'euler', 'phases'):
            fields += [S.px.row_head(S._field, 'euler', 'phases', row, v['name']),       # heading with Remove
                       S._field('px.euler.phases.%s.d' % row, 'Diameter', 'number', v['d'], unit='m', min=0)]
        fields.append(S.px.list_fields(S._field, 'euler', 'phases', 'Add a phase', [['gas', 'Gas'], ['liquid', 'Liquid']]))
        S.insert_section(sections, 'fluid', {'id': 'euler', 'title': 'Phases', 'fields': fields})

The page draws a new section behind the standard one it follows in the list; `solver.js` needs no change. A module that
fills the section `fluid` with something else than one fluid gives it a title and `plain=True` (no button for solid walls).
The section `rotation` may be left out.

## Before a commit

    python3 -B tests/solver/physics/same_files.py          # the flows of setup.py write the same bytes as before
    python3 -B tests/solver/physics/modules.py --run       # the interface, and the buoyant flow on OpenFOAM 14 and 13

`same_files.py --against <tools/solver of another checkout>` shows the lines that differ. Write the sums anew
(`--keep`) only when a change to the files of an existing flow is meant.
