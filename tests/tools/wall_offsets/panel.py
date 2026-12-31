# SPDX-License-Identifier: GPL-3.0-or-later
"""Create a small volume whose top boundary has four adjoining test faces."""
from pathlib import Path
import sys

sys.path.insert(0, str(Path(__file__).resolve().parents[1]/'refill'))
from fixture import write

grid = (-10, -.1, 0, .1, 10)
points = [(x, y, z) for z in (0, -1) for x in grid for y in grid]
faces = {}
for i in range(4):
    for j in range(4):
        a = 5*i + j
        top = [a, a+5, a+6, a+1]
        bottom = [x+25 for x in top]
        shell = [top, bottom[::-1]] + [[u, u+25, v+25, v] for u, v in zip(top, top[1:]+top[:1])]
        for panel in shell:
            faces.setdefault(tuple(sorted(panel)), [panel]).append(i*4+j)
internal = sorted((f for f in faces.values() if len(f) == 3), key=lambda f: f[1:])
wall = [f for f in faces.values() if len(f) == 2 and max(f[0]) < 25]
other = [f for f in faces.values() if len(f) == 2 and max(f[0]) >= 25]
write('points', 'vectorField', ['(%g %g %g)' % p for p in points])
write('faces', 'faceList', ['4(%s)' % ' '.join(map(str, f[0])) for f in internal + wall + other])
write('owner', 'labelList', [str(f[1]) for f in internal + wall + other])
write('neighbour', 'labelList', [str(f[2]) for f in internal])
write('boundary', 'polyBoundaryMesh', [
    f'panel {{ type wall; nFaces {len(wall)}; startFace {len(internal)}; }}',
    f'open {{ type patch; nFaces {len(other)}; startFace {len(internal)+len(wall)}; }}'])
Path('system').mkdir()
Path('system/controlDict').write_text("""FoamFile { format ascii; class dictionary; object controlDict; }
application offsetTest;
startFrom startTime;
startTime 0;
stopAt endTime;
endTime 1;
deltaT 1;
writeInterval 1;
""")
