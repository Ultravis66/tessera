#!/usr/bin/env python3
# SPDX-License-Identifier: GPL-3.0-or-later
"""Check the rotating-frame null test: a ring duct with no blades, slip walls and uniform axial inflow must
keep uniform axial flow at any frame speed.

    check.py <case>

Reads the latest reconstructed time (binary or ascii fields) and the inlet and outlet mass flow written by the
case's function objects. Prints the measured values and PASS or FAIL."""
import os, re, sys
import numpy as np

def internal(path, vec=False):
    s = open(path, 'rb').read()
    m = re.search(rb'internalField\s+nonuniform\s+List<\w+>\s*(\d+)\s*\(', s)
    if not m:
        u = re.search(rb'internalField\s+uniform\s+\(?([^;]+?)\)?;', s)
        return np.array([float(x) for x in u.group(1).split()]).reshape(1, -1) if vec else np.array([float(u.group(1))])
    n = int(m.group(1)); k = m.end(); w = 3 if vec else 1
    binary = b'format      binary' in s[:600] or re.search(rb'format\s+binary', s[:600])
    if binary:
        a = np.frombuffer(s[k:k + 8 * n * w], dtype='<f8')
    else:
        a = np.array(re.sub(rb'[()]', b' ', s[k:s.index(b';', k)]).split()[:n * w], dtype=float)
    return a.reshape(n, 3) if vec else a

def last_flow(case, name):
    f = os.path.join(case, 'postProcessing', name, '0', 'surfaceFieldValue.dat')
    rows = [l.split() for l in open(f) if l.strip() and not l.startswith('#')]
    return float(rows[-1][1])

def main(case):
    times = sorted((float(t), t) for t in os.listdir(case) if re.fullmatch(r'[0-9.]+', t) and os.path.isdir(os.path.join(case, t)))
    t = times[-1][1]
    U = internal(os.path.join(case, t, 'U'), True); p = internal(os.path.join(case, t, 'p')); T = internal(os.path.join(case, t, 'T'))
    inplane = np.hypot(U[:, 0], U[:, 1]).max()
    pr = (p.max() - p.min()) / p.mean(); Tr = T.max() - T.min(); uz = (U[:, 2].max() - U[:, 2].min()) / abs(U[:, 2].mean())
    mi, mo = abs(last_flow(case, 'flow_inlet')), abs(last_flow(case, 'flow_outlet'))
    checks = [
        ('pressure range / mean', pr, 1e-3),
        ('temperature range [K]', Tr, 0.1),
        ('axial velocity range / mean', uz, 1e-3),
        ('largest velocity across the axis [m/s]', inplane, 0.5),
        ('mass flow, |in - out| / in', abs(mi - mo) / mi, 1e-4),
    ]
    ok = True
    print('time %s, %d cells, axial velocity %.2f m/s, pressure %.0f Pa, mass flow %.4f kg/s' % (t, len(p), U[:, 2].mean(), p.mean(), mi))
    for name, value, limit in checks:
        good = value <= limit; ok = ok and good
        print('  %-40s %.3e  (limit %.0e)  %s' % (name, value, limit, 'ok' if good else 'FAIL'))
    print('PASS' if ok else 'FAIL')
    return 0 if ok else 1

if __name__ == '__main__':
    sys.exit(main(sys.argv[1]))
