# SPDX-License-Identifier: GPL-3.0-or-later
"""The heat of friction inside a fluid with energy (OpenFOAM's fvModel viscousHeating; its energy equation leaves it out)."""
from physics import _zones

ADDITION = ('viscousheat', 'Viscous heating',
            'Viscous dissipation of mechanical energy into heat: relevant for high-viscosity oils, high-speed narrow gaps, bearings, extruders and transonic or supersonic gas flow.')


def fits(ctx):
    return _zones.with_energy(ctx) and not ctx.density_based


def fv_models(ctx):
    return {'viscousHeating': {'type': 'viscousHeating'}}
