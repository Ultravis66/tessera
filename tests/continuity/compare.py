#!/usr/bin/env python3
# SPDX-License-Identifier: GPL-3.0-or-later
"""Fail on each new or enlarged continuity discrepancy at the same reference ray."""
import argparse
import csv
import gzip
import json
from pathlib import Path

KEY = ('frame', 'slice_index', 'station_index', 'depth_rank')
SIZES = ('uncovered', 'split_gap', 'reversed_width', 'hit_difference')
FIELDS = (*KEY, 'kind', *SIZES)
SETTINGS = ('reference_sha256', 'walls', 'mesh_walls', 'turn', 'origin',
            'sheet', 'airfoil', 'sections', 'rays', 'triangulation')
TOL = 1e-12  # absolute in input units, only to ignore floating point noise


def signature(report):
    # A depth rank denotes an interval in the reference domain. Never match
    # a deficit in one blade to a different blade on the same ray.
    base = {key: report[key] for key in SETTINGS}
    if report.get('sweep'): base['sweep'] = report['sweep']
    base['frames'] = [
        [f.get(key) for key in ('frame', 'rays', 'reference_intervals',
                                'expected_one_sided', 'reference_odd_rays')]
        for f in report['frames']]
    if not sum((f[2] or 0)+(f[3] or 0) for f in base['frames']):
        raise ValueError('no coverage')
    return base


def rows(directory):
    path = directory/'mismatches.csv'
    if path.exists():
        stream = path.open(newline='')
    else:
        stream = gzip.open(directory/'limits.csv.gz', 'rt', newline='')
    with stream:
        yield from csv.DictReader(stream)


def key(row):
    return tuple(row[k] for k in KEY)


def sizes(row):
    return tuple(float(row[k]) for k in SIZES)


def pack(directory, dst):
    """Write a NEW portable reference into an unused directory, never refresh one."""
    dst.mkdir(parents=True, exist_ok=False)
    report = json.loads((directory/'report.json').read_text())
    sig = signature(report)
    with gzip.GzipFile(filename=str(dst/'limits.csv.gz'), mode='wb', mtime=0) as out:
        out.write((','.join(FIELDS)+'\n').encode())
        for r in rows(directory):
            out.write((','.join(r[k] for k in FIELDS)+'\n').encode())
    (dst/'degenerate.csv').write_bytes((directory/'degenerate.csv').read_bytes())
    (dst/'sampling.json').write_text(json.dumps(sig, indent=2)+'\n')


def compare(baseline, current, output):
    config = baseline/'sampling.json'
    expected = (json.loads(config.read_text()) if config.exists() else
                signature(json.loads((baseline/'report.json').read_text())))
    actual = signature(json.loads((current/'report.json').read_text()))
    if expected != actual:
        raise ValueError('incompatible input or scan settings')
    limits = {key(r): (set(r['kind'].split('+')), sizes(r)) for r in rows(baseline)}
    counts = dict(baseline=len(limits), current=0, new=0, larger=0, degenerates=0)
    with output.open('w', newline='') as stream:
        writer = csv.writer(stream)
        writer.writerow([*KEY, 'issue', 'kind', 'x', 'y', 'z', *SIZES,
                         *('off_'+k for k in SIZES)])
        for row in rows(current):
            counts['current'] += 1
            kinds, before = limits.get(key(row), (set(), (0.,)*len(SIZES)))
            now = sizes(row)
            added = set(row['kind'].split('+')) - kinds
            bigger = any(a > b+TOL for a,b in zip(now, before))
            if added or bigger:
                reason = 'new' if added else 'larger'
                counts[reason] += 1
                writer.writerow([*key(row), reason, row['kind'], row['mid_x'],
                                 row['mid_y'], row['mid_z'], *now, *before])
        # Do not identify a geometrical defect by a mesh face number.
        def degenerate(d):
            with (d/'degenerate.csv').open() as f:
                for r in csv.DictReader(f):
                    yield (r['patch'], *(float(r[c]) for c in ('x','y','z','diameter')))
        old = list(degenerate(baseline))
        for rec in degenerate(current):
            found = next((r for r in old if r[0]==rec[0] and
                          all(abs(x-y)<=TOL for x,y in zip(r[1:4],rec[1:4]))
                          and rec[4]<=r[4]+TOL), None)
            if found is None:
                counts['degenerates'] += 1
                writer.writerow(['','','','','degenerate',*rec])
            else:
                old.remove(found)
    return counts


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('off', type=Path)
    parser.add_argument('on', type=Path)
    parser.add_argument('--out', type=Path, required=True)
    a = parser.parse_args()
    counts = compare(a.off, a.on, a.out)
    print(a.on.name, counts)
    raise SystemExit(int(any(counts[k] for k in ('new','larger','degenerates'))))
