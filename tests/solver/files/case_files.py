#!/usr/bin/env python3
# SPDX-License-Identifier: GPL-3.0-or-later
"""The files of a case (tools/solver/casefiles.py, asis.py): nothing a person made is lost, nothing outside the case is
touched, a case set up by hand is told from one of the form, and what OpenFOAM says is traced to a file and a line.

    tests/solver/files/case_files.py            no OpenFOAM needed
    tests/solver/files/case_files.py --run      also: a tutorial copied, meshed, tested, spoiled, run and stopped (14 and 13)"""
import hashlib
import os
import shutil
import sys
import tempfile
import time
from pathlib import Path

HERE = Path(__file__).resolve().parent
REPO = HERE.parents[2]
sys.path.insert(0, str(REPO / 'tools' / 'solver'))
sys.path.insert(0, str(HERE.parent / 'physics'))
import asis  # noqa: E402
import casefiles as CF  # noqa: E402
import run as R  # noqa: E402
import setup as S  # noqa: E402
from same_files import box  # noqa: E402

FAIL = []


def check(ok, what):
    print('  %-4s %s' % ('ok' if ok else 'FAIL', what))
    if not ok:
        FAIL.append(what)


def refused(fn, *a, **k):
    try:
        fn(*a, **k)
    except CF.FilesError:
        return True
    return False


def sums(folder):
    return {p.relative_to(folder).as_posix(): hashlib.sha256(p.read_bytes()).hexdigest() for p in sorted(Path(folder).rglob('*'))
            if p.is_file() and '.solver' not in p.relative_to(folder).parts}


HEAD = 'FoamFile\n{\n    format ascii;\n    class dictionary;\n    object %s;\n}\n'


def by_hand(case):
    """A small case as a person might have made it, with files the form knows and files it does not."""
    box(case)
    for name, text in {'system/controlDict': 'solver multiphaseEuler;\napplication foamRun;\nstartFrom startTime;\nstartTime 0;\nstopAt endTime;\nendTime 1;\ndeltaT 0.01;\n',
                       'system/fvSchemes': 'ddtSchemes { default Euler; }\n', 'system/fvSolution': 'PIMPLE { nCorrectors 2; }\n',
                       'constant/phaseProperties': 'phases (air water);\nair { type purePhaseModel; }\nwater { type purePhaseModel; }\n',
                       'constant/g': 'dimensions [0 1 -2 0 0 0 0];\nvalue (0 -9.81 0);\n', '0/p': 'internalField uniform 1e5;\n',
                       '0/U.air': 'internalField uniform (0 0 0);\n'}.items():
        p = Path(case) / name
        p.parent.mkdir(parents=True, exist_ok=True)
        p.write_text(HEAD % name.split('/')[1] + text)
    return Path(case)


def form_over_hand(tmp):
    print('the form writes over a case made by hand')
    case = by_hand(tmp / 'hand')
    before = sums(case)
    model = S.load(case)
    check(CF.foreign(case) and model.get('keep'), 'it opens as a case to be kept as it is')
    about = CF.describe(case)
    check(about['solver'] == 'multiphaseEuler' and about['phases'] == ['air', 'water'], 'its solver and phases are found')
    S.write(case, model)
    now = sums(case)
    check({k: v for k, v in now.items() if k in before} == before and set(now) - set(before) <= {'system/solverSetup.json'}, 'kept as it is, "Write files" changes no file')
    (case / 'system' / 'solverSetup.json').unlink(missing_ok=True)
    model = dict(S.load(case), keep=False)
    S.write(case, model)
    gone = [n for n in before if not (case / n).is_file()]
    check(not gone, 'with the form no file of the case is taken away %s' % gone)
    first = [s for s in CF.sets(case) if s['keep']]
    lost = [n for n, h in before.items() if sums(case).get(n) != h and not any(f['name'] == n and f['sum'] == h for f in first[0]['files'])]
    check(len(first) == 1 and not lost, 'of every file it changed there is a copy %s' % lost)
    S.write(case, model)
    r = CF.put_back(case, first[0]['id'])
    now = sums(case)
    now.pop('system/solverSetup.json', None)
    check(now == before and r['keep'], 'the whole set put back: every file as it was, the new ones gone')
    name = 'constant/phaseProperties'
    CF.save(case, name, 'phases (gas water);\n')
    CF.save(case, name, 'phases (gas oil);\n')
    one = CF.sets(case)[0]
    CF.put_back(case, one['id'], name)
    check((case / name).read_text() == 'phases (gas water);\n', 'one file put back')
    kept = {f['sum'] for s in CF.sets(case) for f in s['files'] if f['name'] == name}
    check(before[name] in kept and hashlib.sha256(b'phases (gas oil);\n').hexdigest() in kept, 'its other two texts are kept too')
    CF.delete(case, name)
    check(not (case / name).exists() and any(f['what'] == 'removed' for f in CF.sets(case)[0]['files']), 'taken away, with a copy')


def edits_of_a_form_case(tmp):
    print('a person edits a file of the form')
    case = tmp / 'form'
    box(case)
    model = S.load(case)
    check(not model.get('keep'), 'a new mesh opens with the form')
    S.write(case, model)
    CF.save(case, 'system/fvSolution', '// mine\n')
    S.write(case, model)
    kept = [f for s in CF.sets(case) for f in s['files'] if f['name'] == 'system/fvSolution' and f['person']]
    check(any(f['sum'] == hashlib.sha256(b'// mine\n').hexdigest() for f in kept), 'written over by the form: the edited text is kept')
    for i in range(CF.KEEP + 8):                        # the setup's own files only: old sets go; a person's stay
        CF.put(case, {'system/controlDict': '// text %d of the setup\n' % i}, why='test %d' % i)
    left = CF.sets(case)
    check(left[0]['why'] == 'test %d' % (CF.KEEP + 7) and len(left) == CF.KEEP + 1 and any(f['person'] for s in left for f in s['files']), 'old copies of the form\'s own files are cleared, a person\'s are not (%d sets)' % len(left))
    S.write(case, model)
    CF.save(case, 'system/controlDict', (case / 'system/controlDict').read_text() + '// mine\n')
    for value in ('writeNow', 'endTime', 'writeNow', 'endTime'):
        R.set_control(case, None, 'stopAt', value)
    check(len([s for s in CF.sets(case) if s['why'].startswith('Run: stopAt')]) == 1, 'Stop and start keep one copy of a person\'s controlDict, not one each')


def outside(tmp):
    print('nothing outside the case')
    case = by_hand(tmp / 'links')
    other = tmp / 'other'
    (other / 'shared').mkdir(parents=True)
    (other / 'secret').write_text('secret\n')
    (other / 'shared' / 'props').write_text('shared\n')
    was = sums(other)
    for bad in ('../other/secret', '0/../../other/secret', '/etc/passwd', 'constant/../../other/secret', '0', '', 'Allrun', '.solver/run.sh', '0/a\nb', '0//p', '0/./p'):
        if not (refused(CF.read, case, bad) and refused(CF.save, case, bad, 'x') and refused(CF.delete, case, bad)):
            check(False, 'refused: %r' % bad)
    check(sums(other) == was, 'names that lead out of the case are refused')
    (case / 'constant' / 'link').symlink_to(other / 'secret')
    (case / 'constant' / 'shared').symlink_to(other / 'shared')
    check(refused(CF.read, case, 'constant/link'), 'a link out of the case is not shown')
    CF.save(case, 'constant/link', 'mine\n')
    CF.save(case, 'constant/shared/props', 'mine\n')
    check(sums(other) == was and (case / 'constant/shared/props').read_text() == 'mine\n', 'an edit through a link changes a copy in the case, not the file outside')
    (case / 'constant' / 'shared2').symlink_to(other / 'shared')
    CF.delete(case, 'constant/shared2/props')
    check(sums(other) == was and not (case / 'constant/shared2/props').exists(), 'nor does taking a file away')
    for bad in ('constant/polyMesh/points', 'system/solverSetup.json'):
        check(refused(CF.save, case, bad, 'x') and refused(CF.delete, case, bad), 'the mesh and the saved setup are not edited: ' + bad)
    check(refused(asis.copy_tutorial, '/opt/openfoam14/etc/bashrc', '../../../etc', tmp, 'x'), 'no tutorial from elsewhere')


def said(tmp):
    """What OpenFOAM 14 and 13 printed for spoiled copies of bubbleColumn, in a folder with a treacherous name."""
    print('what OpenFOAM says')
    case = by_hand(tmp / 'validation_x')
    (case / 'constant/phaseProperties').write_text('phases (air water);\nair\n{\n    type purPhaseModel;\n}\nwater { type purePhaseModel; }\n')
    log = '''Create mesh for time = 0


--> FOAM FATAL IO ERROR: 
Unknown phaseModel type purPhaseModel

Valid phaseModel types are:

2
(
purePhaseModel
reactingPhaseModel
)


file: %s/constant/phaseProperties/air from line 4 to line 4.

    From function static Foam::autoPtr<Foam::phaseModel> Foam::phaseModel::New(const Foam::phaseSystem&, const Foam::word&, bool, Foam::label)
    in file phaseModel/phaseModel/phaseModelNew.C at line 51.

FOAM exiting

''' % case
    m = CF.messages_of(log, case)
    check(len(m) == 1 and m[0]['file'] == 'constant/phaseProperties' and m[0]['line'] == 4, 'file and line of a wrong name %s' % (m[0]['file'] if m else '',))
    check(m and m[0]['valid'] == ['purePhaseModel', 'reactingPhaseModel'] and m[0].get('word') == 'purPhaseModel', 'the valid names, and the word to replace')
    m = CF.messages_of('sigFpe : Enabling floating point exception trapping (FOAM_SIGFPE).\nTime = 1s\nEnd\n', case)
    check(m == [], 'a sound run: nothing to say')
    m = CF.messages_of('#1  Foam::sigFpe::sigHandler(int) at ??:?\nFloating point exception (core dumped)\n', case)
    check(len(m) == 1 and 'floating-point' in m[0]['message'], 'a division by zero is told')
    check(CF.lint('a { b 1; }\nc (1 2);\n') == [] and [n for n, _ in CF.lint('a\n{\n    b 1;\n')] != [] and [n for n, _ in CF.lint('a 1\nb 2;\nc (1 2;\n')] != [], 'brackets')


def binary(tmp):
    print('binary fields')
    case = by_hand(tmp / 'binary')
    head = HEAD.replace('ascii', 'binary') % 'T'
    (case / '0' / 'T').write_bytes((head + '// ' + 'x' * 5000 + '\nboundaryField { a { value nonuniform List<scalar> 2 (').encode() + b'\0' * 16 + b'); } }\n')
    r = CF.read(case, '0/T')
    check(not r['edit'], 'one whose data come late, and are all zero, is not opened for editing')
    check(CF.lint(head + 'x nonuniform List<scalar> 1 (\x5b\x7d);\n') == [], 'and gives no remark on brackets')


def scripts():
    print('the commands of a tutorial\'s own script')
    with tempfile.TemporaryDirectory() as t:
        t = Path(t)
        (t / 'Allrun').write_text('cd ${0%/*} || exit 1    # here\n. $WM_PROJECT_DIR/bin/tools/RunFunctions\n'
                                  'cp $FOAM_TUTORIALS/resources/geometry/a*.obj.gz constant/geometry/\ncp $HOME/x constant/\n'
                                  'runApplication blockMesh -dict $FOAM_TUTORIALS/resources/blockMesh/a\nrunApplication -a transformPoints "scale=(1 0 1)"\n'
                                  'runApplication topoSet; rm -rf $HOME\nblockMesh -dict $(whoami)\nblockMesh -dict ../../x\nrunApplication foamRun\nblockMesh\n')
        got = asis.mesh_commands(t)
        check(got[:3] == ['cp $FOAM_TUTORIALS/resources/geometry/a*.obj.gz constant/geometry/', 'blockMesh -dict $FOAM_TUTORIALS/resources/blockMesh/a',
                          'transformPoints "scale=(1 0 1)"'] and not any(w in ' '.join(got) for w in ('HOME', ';', 'whoami', '..')), 'only plain mesh commands are taken over')
        check('cp $HOME/x constant/' in asis.not_followed(t), 'the rest before the run is told')
        check(CF.describe(t)['program'] == '', 'no solver named: none made up')
        (t / 'Allrun').write_text('runApplication blockMesh\nrunApplication potentialFoam\nrunApplication mhdFoam\n')
        check(CF.describe(t)['program'] == 'mhdFoam', 'an older program is taken from the script')


def with_openfoam(tmp, version):
    bashrc = '/opt/openfoam%s/etc/bashrc' % version
    if not os.path.exists(bashrc):
        print('OpenFOAM %s: not here, skipped' % version)
        return
    print('OpenFOAM %s: bubbleColumn' % version)
    path = next(t['path'] for t in asis.tutorials(bashrc) if t['path'].endswith('bubbleColumn') and 'ultiphaseEuler' in t['path'])
    case = asis.copy_tutorial(bashrc, path, tmp, 'bubble%s' % version)
    asis.mesh(case, bashrc)
    check((case / 'constant/polyMesh/faces').is_file() and not CF.any_mesh(tmp), 'copied and meshed')
    all_before = sums(case)

    def tested():
        CF.start_test(case, bashrc)
        while True:
            r = CF.test_state(case)
            if r['done']:
                return r
            time.sleep(0.3)
    r = tested()
    check(r['passed'] and sums(case) == all_before, 'the test passes and changes nothing in the case')
    text = (case / 'constant/phaseProperties').read_text()
    CF.save(case, 'constant/phaseProperties', text.replace('purePhaseModel', 'purPhaseModel', 1))
    r = tested()
    m = (r['messages'] or [{}])[0]
    check(not r['passed'] and m.get('file') == 'constant/phaseProperties' and 'purePhaseModel' in m.get('valid', []), 'a wrong name: its file and the valid names')
    CF.put_back(case, CF.sets(case)[0]['id'])
    asis.set_entry(case, 'system/controlDict', 'endTime', 0.05)
    asis.set_entry(case, 'system/controlDict', 'writeInterval', 0.05)
    model = S.load(case)
    R.start(case, model, bashrc)
    for _ in range(200):
        if not R.running(case):
            break
        time.sleep(0.3)
    s = R.status(case)
    check(not R.running(case) and '0.05' in R.time_dirs(case), 'the run ends with results at 0.05 s (%s)' % s.get('text'))


if __name__ == '__main__':
    tmp = Path(tempfile.mkdtemp(prefix='casefiles_'))
    try:
        form_over_hand(tmp)
        edits_of_a_form_case(tmp)
        outside(tmp)
        said(tmp)
        binary(tmp)
        scripts()
        if '--run' in sys.argv:
            for v in ('14', '13'):
                with_openfoam(tmp, v)
    finally:
        shutil.rmtree(tmp, ignore_errors=True)
    print('%d failure(s)' % len(FAIL))
    sys.exit(bool(FAIL))
