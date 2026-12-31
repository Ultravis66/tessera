# SPDX-License-Identifier: GPL-3.0-or-later
"""The names of the quantities in the Results tab and in recorded views: 'p', 'U' (its magnitude), 'U:x', 'sigma:xy', and names
that have a colon of their own ('cloud:alpha', 'thermo:mu', 'cloud:UTrans:x')."""
TENSOR = ('xx', 'yy', 'zz', 'xy', 'yz', 'xz')         # the order VTK keeps a symmetric tensor in
AXES = ('x', 'y', 'z')


def parts(fid):
    """(OpenFOAM's name of the field, the component or ''): only x, y, z or xx, yy, ... after the last colon is a component."""
    name, _, c = str(fid).rpartition(':')
    return (name, c) if name and c in AXES + TENSOR else (str(fid), '')
