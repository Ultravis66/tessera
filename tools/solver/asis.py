# SPDX-License-Identifier: GPL-3.0-or-later
"""A case run as it is: set up by hand or by a tutorial of OpenFOAM, not by the form (setup['keep']).

The page edits its files and runs it; the form writes nothing. What a run has to change is little, and a copy of each
file is kept first (casefiles.py): the entry stopAt of controlDict (so that Stop works), startFrom when a run goes on
from saved results, and system/decomposeParDict for another number of cores.

    start(case, model, bashrc)      launch it (run.start does this for such a case)
    tutorials(bashrc)               the example cases of the OpenFOAM installation
    copy_tutorial(...), mesh(...)   a copy of one in a new folder; its mesh with the commands of its own script
"""
import json
import os
import re
import shutil
import signal
import subprocess
import time
from pathlib import Path

import casefiles as CF

# commands of a tutorial's script that make its mesh (what comes after them runs the case)
MESH_COMMANDS = ('blockMesh', 'surfaceFeatures', 'snappyHexMesh', 'extrudeMesh', 'extrudeToRegionMesh', 'topoSet', 'createZones', 'createBaffles',
                 'createPatch', 'createNonConformalCouples', 'refineMesh', 'refineHexMesh', 'mirrorMesh', 'mergeMeshes', 'stitchMesh', 'subsetMesh',
                 'splitMeshRegions', 'splitBaffles', 'transformPoints', 'rotateMesh', 'renumberMesh', 'autoPatch', 'collapseEdges', 'flattenMesh',
                 'zipUpMesh', 'polyDualMesh', 'checkMesh', 'createEngineZones', 'kivaToFoam', 'star3ToFoam', 'mergeOrSplitBaffles')


class CaseError(CF.FilesError):
    pass


def set_entry(case, name, key, value):
    """One entry at the top level of a dictionary, by its text: comments, macros and the rest stay. A missing one is added
    at the end."""
    p = CF.own_path(case, name)
    text = p.read_text(errors='surrogateescape')
    new, n = re.subn(r'(^[ \t]*%s[ \t]+)[^;{}]*;' % re.escape(key), lambda m: m.group(1) + str(value) + ';', text, count=1, flags=re.M)
    if not n:
        new = text.rstrip('\n') + '\n\n%-16s%s;\n' % (key, value)
    if new != text:
        with CF.machine_edit(case, name, 'Run: %s %s' % (key, value)):
            CF._write(p, new.encode(errors='surrogateescape'))
    return new != text


def cores_for(case, cores):
    """Make system/decomposeParDict split the case into this many parts. A dictionary that does already is left alone."""
    if cores < 2 or CF._cores(case) == cores:
        return
    text = CF._text(case, 'system/decomposeParDict')
    method = CF.entry(text, 'method') or CF.entry(text, 'decomposer')
    if text and method in ('scotch', 'ptscotch'):
        set_entry(case, 'system/decomposeParDict', 'numberOfSubdomains', cores)
        return
    # (a method with its own directions, such as hierarchical (2 2 1), fits its own number only)
    import setup as S
    CF.put(case, {'system/decomposeParDict': S.foam_file('dictionary', 'system', 'decomposeParDict', {'numberOfSubdomains': cores, 'method': 'scotch'})},
           why='Run on %d cores' % cores)


def start(case, model, bashrc, mesh=None):
    """Launch the case with the program its controlDict names. -> run.status()"""
    import run as R
    case = Path(case)
    if R.running(case):
        raise R.RunError('the solver is already running on this case')
    about = CF.describe(case)
    if not (case / 'system' / 'controlDict').is_file():
        raise R.RunError('system/controlDict is missing')
    if not about['program']:
        raise R.RunError(CF.NO_PROGRAM)
    if not re.fullmatch(r'\w+', about['program']):
        raise R.RunError('system/controlDict names no program that can be run: %s' % about['program'])
    d = R.rundir(case)
    for f in ('abort', 'stop', 'steady', 'remesh', 'stagesDone', 'stage.json', 'pseudoRamp'):
        (d / f).unlink(missing_ok=True)
    continuing = bool([t for t in R.time_dirs(case) if float(t) != 0])
    cores = max(1, int((model.get('run') or {}).get('cores') or about['cores'] or 1))
    control = CF._text(case, 'system/controlDict')
    if CF.entry(control, 'stopAt') in (None, 'writeNow', 'noWriteNow', 'nextWrite'):
        set_entry(case, 'system/controlDict', 'stopAt', 'endTime')
    if continuing and CF.entry(control, 'startFrom') != 'latestTime':
        set_entry(case, 'system/controlDict', 'startFrom', 'latestTime')
    cores_for(case, cores)
    before = ''
    if not continuing and about['setFields'] and (model.get('run') or {}).get('setFields', True):
        # setFields writes over the start fields: as they are now they can be put back
        CF.keep_before(case, [n for n in CF.listing_names(case) if n.startswith('0/') and (case / n).stat().st_size < CF.BIG], why='Run: setFields changes the start fields')
        before = 'setFields > log.setFields 2>&1 || fail "placing the start values (log.setFields)"'
    regions = '-allRegions' if about['program'] == 'foamMultiRun' or R.multi_region(case) else ''
    script = R.SCRIPT % {
        'aftersplit': '', 'case': case, 'bashrc': bashrc, 'cores': cores, 'log': R.LOG, 'potential': before, 'watch': '', 'bodywatch': '', 'remesh': 'true',
        'cellproc': '', 'meshparts': '', 'redecompose': int(len(list(case.glob('processor[0-9]*'))) != cores or not continuing), 'decomposetimes': '',
        'stagenext': '', 'exe': about['program'], 'regions': regions,
        'mpiroot': ('--allow-run-as-root ' if os.geteuid() == 0 else '') + ('--use-hwthread-cpus' if cores > R.physical_cores() else '')}
    (d / 'run.sh').write_text(script)
    (d / 'run.sh').chmod(0o755)
    with open(case / R.LOG, 'a') as f:
        f.write('\n# ---- run started %s (%d core%s%s), the case as it is\n' % (time.strftime('%Y-%m-%d %H:%M:%S'), cores, '' if cores == 1 else 's',
                                                                                 ', continuing' if continuing else ''))
        if mesh:
            f.write('# ---- on a mesh that did not pass its checks: %s. %s\n' % (mesh['verdict'], mesh['text']))
    (d / 'STATUS').write_text('RUNNING\n')
    p = subprocess.Popen(['setsid', 'bash', str(d / 'run.sh')], stdin=subprocess.DEVNULL, stdout=open(d / 'run.out', 'w'), stderr=subprocess.STDOUT, cwd=str(case))
    (d / 'pid').write_text('%d\n' % p.pid)
    (d / 'run.json').write_text(json.dumps({'started': time.time(), 'cores': cores, 'continued': continuing, 'stages': 0,
                                           **({'mesh': mesh['verdict']} if mesh else {})}))
    return R.status(case)


# --------------------------------------------------------------- tutorials --
def tutorials_dir(bashrc):
    d = Path(str(bashrc)).resolve().parent.parent / 'tutorials'
    return d if d.is_dir() else None


def tutorials(bashrc):
    """[{path, solver, script}] of the example cases of the installation (path: below its tutorials folder)."""
    root = tutorials_dir(bashrc)
    if root is None:
        raise CaseError('this OpenFOAM installation has no tutorials folder')
    out = []
    for f in sorted(root.rglob('system/controlDict')):
        c = f.parent.parent
        out.append({'path': c.relative_to(root).as_posix(), 'mesh': mesh_commands(c, root) != []})
    return out


def _script(case, root=None):
    """The text of the case's own script that makes the mesh (Allmesh, Allrun), or of the folder above it."""
    for name in ('Allmesh', 'Allmesh.pre', 'Allrun.pre', 'Allrun'):
        if (case / name).is_file():
            return (case / name).read_text(errors='replace')
    return ''


def _followed(line):
    """The command of one line of a tutorial's script when it is one of those that make a mesh, else None."""
    m = re.match(r'(?:runApplication|runParallel)?\s*(?:-(?:a|o)\s+|-s\s+\S+\s+)*(\w+)((?:\s+(?:"[\w=(). ,-]*"|[\w./$={}()"-]+))*)$', line)
    if m and m.group(1) in MESH_COMMANDS and '..' not in m.group(2) and '$' not in m.group(2).replace('$FOAM_TUTORIALS', ''):
        return (m.group(1) + m.group(2)).strip()
    # the geometry that several tutorials share, from the installation into the case
    if re.fullmatch(r'cp (?:-f )?\$FOAM_TUTORIALS/resources/[\w/.*-]+ (?:constant|system)/[\w/.-]*', line) and '..' not in line:
        return line
    return None


def mesh_commands(case, root=None):
    """The commands that make the case's mesh: its own Allmesh, else those of its other script, in its order; without one blockMesh."""
    case = Path(case)
    if (case / 'Allmesh').is_file():
        return ['./Allmesh']
    out = [c for c in map(_followed, _lines(_script(case))) if c]
    if any(not c.startswith('cp ') for c in out):
        return out
    return out + ['blockMesh'] if (case / 'system' / 'blockMeshDict').is_file() else []


def _lines(script):
    script = re.sub(r'\\\n\s*', ' ', script)
    return [w for w in (re.sub(r'(^|\s)#.*', '', s).strip() for s in script.splitlines()) if w]


def not_followed(case):
    """What the case's own script does before the solver besides making the mesh: a person has to see to that. -> lines"""
    case, out = Path(case), []
    if (case / 'Allmesh').is_file() and not (case / 'Allrun').is_file():
        return out
    for line in _lines((case / 'Allrun').read_text(errors='replace') if (case / 'Allrun').is_file() else ''):
        if re.search(r'\b(foamRun|foamMultiRun|getApplication)\b', line):
            break
        if _followed(line) or re.match(r'cd "?\$\{0|\. |source |(runApplication |runParallel )?(decomposePar|setFields|\S*Allmesh)\b|rm |\[ -d "?constant/polyMesh', line):
            continue
        out.append(line[:160])
    return out[:12]


def copy_tutorial(bashrc, path, folder, name):
    """A copy of an example case in <folder>/<name>. -> the new case's folder"""
    root = tutorials_dir(bashrc)
    if root is None:
        raise CaseError('this OpenFOAM installation has no tutorials folder')
    src = (root / str(path)).resolve()
    if root.resolve() not in src.parents or not (src / 'system' / 'controlDict').is_file():
        raise CaseError('no such tutorial: %s' % path)
    name = str(name).strip()
    if not re.fullmatch(r'[A-Za-z0-9_.-]+', name) or name.startswith('.'):
        raise CaseError('the name of the new case may contain only letters, digits, _ - .')
    out = Path(folder) / name
    if out.exists() or out.is_symlink():
        raise CaseError('%s exists already: choose another name' % out)
    shutil.copytree(src, out, symlinks=False)
    for d, folders, names in os.walk(out):                      # (the installation's files may be read-only)
        for q in [d] + [os.path.join(d, n) for n in names]:
            os.chmod(q, os.stat(q).st_mode | 0o200)
    # the older programs (legacy/.../icoFoam/cavity): only the folder or the script says which one it is; the copy says so itself
    older = CF.describe(out)
    program = older['program'] or next((w for w in reversed(src.relative_to(root.resolve()).parts[:-1]) if re.fullmatch(r'\w+Foam', w)), '')
    if program and not older['solver'] and not older['regions'] and not CF.entry(CF._text(out, 'system/controlDict'), 'application'):
        with open(out / 'system' / 'controlDict', 'a') as f:
            f.write('\n// added when this tutorial was copied: the program it is for\napplication     %s;\n' % program)
    return out


def mesh(case, bashrc, limit=900):
    """Make the mesh of a copied tutorial. An existing mesh is not touched. -> {commands, log}"""
    case = Path(case)
    if (case / 'constant' / 'polyMesh' / 'faces').exists():
        raise CaseError('this case already has a mesh')
    commands = mesh_commands(case)
    if not commands:
        raise CaseError('this case has no script and no system/blockMeshDict that defines how its mesh is generated')
    log = case / 'log.mesh'
    script = 'source "$1" >/dev/null 2>&1; cd "$2" || exit 1; ' + ' && '.join('{ echo "=== %s"; %s; }' % (c.replace('"', '').replace('$', ''), c) for c in commands)
    with open(log, 'w') as f:
        r = subprocess.Popen(['bash', '-c', script, '-', str(bashrc), str(case)], stdin=subprocess.DEVNULL, stdout=f, stderr=subprocess.STDOUT, start_new_session=True)
        try:
            r.wait(timeout=limit)
        except subprocess.TimeoutExpired:
            os.killpg(r.pid, signal.SIGKILL)            # (the group of its own: the mesher as well, not only the shell)
            r.wait()
            raise CaseError('mesh generation took longer than %d s: stopped (log.mesh)' % limit)
    if r.returncode:
        text = log.read_text(errors='replace')
        said = CF.messages_of(text, case)
        raise CaseError('mesh generation failed at "%s": %s' % ((re.findall(r'^=== (.*)$', text, re.M) or ['?'])[-1],
                                                                said[0]['message'] if said else 'see log.mesh'))
    return {'commands': commands, 'log': 'log.mesh'}
