#!/usr/bin/env python3
# SPDX-License-Identifier: GPL-3.0-or-later
"""Check that losing an entire physical wall cannot pass as a complete cut mesh."""
import argparse
import json
from pathlib import Path
import shutil
import subprocess
import tempfile

HERE = Path(__file__).resolve().parent
RUNNER = HERE.parent / 'tools/run_mesher.sh'
HEADER = 'FoamFile { version 2.0; format ascii; class dictionary; object meshDict; }'
RENAME = 'renameBoundary { newPatchNames { body { newName fin; type wall; } } }'
# The wall is two fins 7.5 mm thick and 3.5 mm apart in cells of 100 mm. Left to itself the mesher closes the gap, refines thin
# parts and makes finer cells where a wall is lost: these are off here, or the wall would not be lost.
NO_HELP = 'narrowGaps { maxLevels 0; seal no; }'
NO_PASSES = 'meshQuality { maxRefinementPasses 0; }'


def check(build, root, name, cut, extra, refused, empty_region=False, verdict='PASS '):
    case = root / name
    shutil.copytree(HERE / 'cases/box_sharp_edges/system', case / 'system')
    surface = (HERE / 'fixtures/two_thin_fins.fms').read_text()
    if empty_region:
        # Add a deliberately unused wall declaration without changing any triangle.
        surface = surface.replace('7\n(', '8\n(', 1).replace('body\nwall\n)', 'body\nwall\nunused\nwall\n)', 1)
    (case / 'geometry.fms').write_text(surface)
    (case / 'system/meshDict').write_text(
        f'{HEADER}\nsurfaceFile "geometry.fms";\nmaxCellSize 0.1;\n'
        f'cutCell {{ enabled true; cutThinParts true; thinPartLevels 0; recoverSharpEdges true; {cut} }}\n{NO_HELP}\n{extra}\n')
    result = subprocess.run([RUNNER, case, build, '16', '3', '1'], capture_output=True, text=True)
    summary = json.loads((case / 'run_summary.json').read_text())
    status = (case / 'STATUS').read_text().strip()
    if refused:
        if result.returncode != 2 or 'Input wall body has no faces' not in status:
            raise RuntimeError(f'{name}: expected a named refusal, got {status}')
        if (case / 'constant/polyMesh/faces').exists():
            raise RuntimeError(f'{name}: wrote the rejected mesh')
    elif not status.startswith(verdict):
        raise RuntimeError(f'{name}: {status} {summary.get("error", "")}')
    print(name, status, flush=True)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('build', type=Path)
    build = parser.parse_args().build.resolve()
    with tempfile.TemporaryDirectory(prefix='cut-wall-') as tmp:
        root = Path(tmp)
        check(build, root, 'missing', '', NO_PASSES, True)
        check(build, root, 'found-with-finer-cells', '', '', False)
        check(build, root, 'quality-disabled', '', 'meshQuality { enabled false; }', True)
        check(build, root, 'renamed', '', RENAME + NO_PASSES, True)
        check(build, root, 'optional', 'optionalWallPatches (body);', RENAME, False, empty_region=True)
        # (one patch with walls that are there: the mesh is written, and the wall check says that a part is missing)
        check(build, root, 'merged', '',
              'renameBoundary { defaultName casing; defaultType wall; }', False, verdict='FAIL(wall-missing)')


if __name__ == '__main__':
    main()
