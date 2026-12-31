# SPDX-License-Identifier: GPL-3.0-or-later
"""Hand-specified test cells for the pre-layer directional walk."""
from pathlib import Path
import sys

sys.path.insert(0, str(Path(__file__).resolve().parents[1]/'refill'))
from fixture import write

points, faces = {}, {}


def prism(cell, x, profile, bottom, top):
    # Counter-clockwise x,z outline, extruded from y=0 to y=1.
    ids = []
    for y in (0, 1):
        for u, z in profile:
            ids.append(points.setdefault((x+u, y, z), len(points)))
    n = len(profile)

    def face(vertices, patch):
        key = tuple(sorted(vertices))
        faces.setdefault(key, [vertices, patch]).append(cell)

    face(ids[:n], 'other')
    face(ids[n:][::-1], 'other')
    for i in range(n):
        j = (i+1) % n
        patch = bottom if i == 0 else top if i == 2 else 'other'
        face([ids[i], ids[n+i], ids[n+j], ids[j]], patch)


# 2 cells across a 1/2 slot, then a touching wedge, a transverse
# wall and an intervening boundary in front of another lid.
prism(0, 0, [(0, 0), (1, 0), (1, .25), (0, .25)], 'floor', None)
prism(1, 0, [(0, .25), (1, .25), (1, .5), (0, .5)], None, 'lid')
prism(2, 2, [(0, 0), (1, 0), (1, .25)], 'floor', 'lid')
prism(3, 4, [(0, 0), (1, 0), (1, 2.25), (0, .25)], 'floor', 'lid')
prism(4, 6, [(0, 0), (1, 0), (1, .25), (0, .25)], 'floor', 'other')
prism(5, 6, [(0, .375), (1, .375), (1, .5), (0, .5)], 'lid', 'other')
internal = [f for f in faces.values() if len(f) == 4]
assert len(internal) == 1
ordered = list(internal)
boundary = []
for patch in ('floor', 'lid', 'other'):
    part = [f for f in faces.values() if f[1] == patch]
    boundary.append(f'{patch} {{ type wall; nFaces {len(part)}; startFace {len(ordered)}; }}')
    ordered.extend(part)
assert len(ordered) == len(faces)
write('points', 'vectorField', ['(%g %g %g)' % p for p in points])
write('faces', 'faceList', [f"{len(f[0])}({' '.join(map(str, f[0]))})" for f in ordered])
write('owner', 'labelList', [str(f[2]) for f in ordered])
write('neighbour', 'labelList', [str(f[3]) for f in internal])
write('boundary', 'polyBoundaryMesh', boundary)
Path('system').mkdir()
Path('system/controlDict').write_text("""FoamFile { format ascii; class dictionary; object controlDict; }
application gapTest;
startFrom startTime;
startTime 0;
stopAt endTime;
endTime 1;
deltaT 1;
writeInterval 1;
""")
