#!/usr/bin/env python3
# SPDX-License-Identifier: GPL-3.0-or-later
"""A start field that does not fit the mesh, with the real solver: a copied case brings the wall y+ of the mesh it had.

    tests/solver/startup/other_mesh.py            (some seconds)

It is set aside and the run starts; a field that fits stays where it is. Needs OpenFOAM ($OPENFOAM_BASHRC, else /opt/openfoam14)."""
import importlib.util
import os
import re
import shutil
import struct
import sys
import tempfile
from pathlib import Path

HERE = Path(__file__).resolve()
spec = importlib.util.spec_from_file_location('free_stream', HERE.with_name('free_stream.py'))
F = importlib.util.module_from_spec(spec)
spec.loader.exec_module(F)
S, T, check = F.S, F.T, F.check


def yplus(d, more, binary):
    """0/yPlus with so many values more on the body than it has faces"""
    faces = dict(re.findall(r'(\w+)\s*\{[^{}]*?nFaces\s+(\d+);', (d / 'constant/polyMesh/boundary').read_text()))
    n = int(faces['body']) + more
    values = struct.pack('<%dd' % n, *[1.0] * n) if binary else b'1 ' * n
    (d / '0').mkdir(exist_ok=True)
    (d / '0/yPlus').write_bytes(b'FoamFile\n{\n    format      %s;\n    class       volScalarField;\n    object      yPlus;\n}\n\ndimensions      [0 0 0 0 0 0 0];\n\n'
                                b'internalField   uniform 0;\n\nboundaryField\n{\n    farfield\n    {\n        type            calculated;\n        value           uniform 0;\n    }\n'
                                b'    body\n    {\n        type            calculated;\n        value           nonuniform List<scalar> \n%d\n(%s)\n;\n    }\n}\n'
                                % (b'binary' if binary else b'ascii', n, values))


def main():
    root = Path(tempfile.mkdtemp(prefix='other_mesh_'))
    try:
        for name, more, binary in (('binary', 7, True), ('text', -5, False), ('fits', 0, True)):
            d = root / name
            m = S.set_value(d, F.box(d), 'run.cores', 2)
            yplus(d, more, binary)
            m, st, times = T.go(d, m, 4)
            aside, log = (d / '.solver/fieldsOfOldMesh/yPlus').exists(), (d / 'log.foamRun').read_text()
            check(name + ': the run starts and ends', times == ['4'] and st.startswith('FINISHED'), '%s %s' % (st, times))
            if more:
                check(name + ': the old field is set aside, and the log says so', aside and not (d / '0/yPlus').exists() and 'set aside' in log and '0/yPlus' in log)
            else:
                check(name + ': it stays', not aside and (d / '0/yPlus').exists() and 'set aside' not in log)
    finally:
        if T.BAD and os.environ.get('KEEP'):
            print('kept', root)
        else:
            shutil.rmtree(root, ignore_errors=True)
    print('start fields of another mesh: ' + ('FAILED: ' + '; '.join(T.BAD) if T.BAD else 'all passed'))
    return 1 if T.BAD else 0


if __name__ == '__main__':
    sys.exit(main())
