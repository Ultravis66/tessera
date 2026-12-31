# SPDX-License-Identifier: GPL-3.0-or-later
"""What a failed solver run's log says in words: the cause and what to change, for the crashes met often enough to
name. The run monitor shows it after "the solver stopped with an error" (tools/solver/run.py status()).

    crash_hint(log_path) -> str or ''

Read from the end of the log (the last 2 MB): a run that stopped with a floating-point exception prints the stack
of each rank, the frames the hint looks for are there, not in a FOAM FATAL ERROR block."""
import re
from pathlib import Path

TAIL_BYTES = 2_000_000

# OpenFOAM's words where a dictionary holds code and it runs as root, and what that means for the person. Every place that
# shows OpenFOAM's errors (test of the files, mesh steps, programs, tutorials, a run) says it with this one sentence.
AS_ROOT = re.compile(r'should not be executed by someone with\s+administrator')
CODE_AS_ROOT = ('OpenFOAM does not compile code contained in a case (#calc, #codeStream, coded conditions and functions) for the administrator '
                '(root), and this program runs as root: start the GUI as an ordinary Linux user, or enter the value directly instead of the code.')

# (pattern in the stack, hint); the first that matches wins, so the specific ones come first
HINTS = [
    (AS_ROOT, CODE_AS_ROOT),
    (re.compile(r'leastSquaresVectors::calcLeastSquaresVectors|leastSquaresVectors::leastSquaresVectors'),
     'Cause: a floating-point exception in the least-squares gradient (leastSquaresVectors) during its set-up: a cell '
     'whose neighbours are nearly coplanar gives a singular matrix (observed for cut cells at a rotor-stator interface). '
     'Remedy: Numerics, Gradient scheme Gauss linear.'),
    (re.compile(r'(?s)sigFpe::sigHandler.*?(GAMG|PCG|PBiCGStab|smoothSolver|fvMatrix.*solve)'),
     'Cause: a floating-point exception in a linear solve: the solution diverged (check the residuals and the forces '
     'in the Monitor before the stop). Remedy: lower the relaxation (pressure 0.2, velocity 0.5; a steady run that '
     'diverges within the first tens of iterations: Numerics, Startup ramping) or the Courant number, Accuracy '
     'robust, or check the mesh for low-quality cells (Mesher, Quality).'),
    (re.compile(r'sigFpe::sigHandler'),
     'Cause: a floating-point exception (a division by zero or a value that grew without bound). Remedy: check the '
     'residuals in the Monitor before the stop; lower the relaxation or the Courant number, or choose Accuracy robust.'),
]


def crash_hint(log):
    """The hint for the crash at the end of the log, or '' when none is recognised or the log is missing."""
    p = Path(log)
    try:
        with p.open('rb') as f:
            f.seek(0, 2)
            size = f.tell()
            f.seek(max(0, size - TAIL_BYTES))
            text = f.read().decode('utf-8', 'replace')
    except OSError:
        return ''
    for pat, hint in HINTS:
        if pat.search(text):
            return hint
    return ''
