#!/usr/bin/env python3
# SPDX-License-Identifier: GPL-3.0-or-later
"""Read the boundary-layer outcome of the mesh written by cartesianMesh."""
import argparse
import json
from pathlib import Path
import re


PASS_SCORE = re.compile(r'^Quality pass (\d+):')
KEPT_PASS = re.compile(r'^Quality loop: kept pass (\d+)\b')
SUFFIXES = {'no-layers': '-NO-LAYERS', 'unsplit': '-LAYERS-UNSPLIT'}


def classify_refinement(text):
    """Use the score line ending each generation to bind events to its pass."""
    current = 'not-attempted'
    passes = {}
    kept = None
    kept_without_layers = False
    completed_without_layers = False
    for line in text.splitlines():
        line = line.strip()
        if match := PASS_SCORE.match(line):
            passes[int(match[1])] = current
            current = 'not-attempted'
            continue
        if match := KEPT_PASS.match(line):
            kept = int(match[1])
            continue
        if line.startswith('Quality loop: the kept mesh has NO boundary layers'):
            kept_without_layers = True
        elif 'completed WITHOUT boundary layers' in line:
            completed_without_layers = True
        elif line.startswith('Starting refining boundary layers') and current == 'not-attempted':
            current = 'unsplit'
        elif line.startswith('Finished refining boundary layers'):
            current = 'completed'
        elif 'INITIAL REFBL ROLLBACK:' in line:
            # A successful attempt can be followed by retries. The explicit
            # rollback is the point at which the macro layer is restored.
            current = 'unsplit'

    if kept is not None:
        scope = 'kept-pass'
        state = 'no-layers' if kept_without_layers else passes.get(kept, 'unknown')
    elif passes:
        scope = 'unconfirmed'
        state = 'unknown'
    else:
        scope = 'single-generation'
        state = 'no-layers' if completed_without_layers else current
    return {'scope': scope, 'keptPass': kept, 'state': state, 'statusSuffix': SUFFIXES.get(state, '')}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('log', type=Path)
    parser.add_argument('--json', action='store_true', help='include selected pass and outcome')
    args = parser.parse_args()
    result = classify_refinement(args.log.read_text(errors='replace'))
    print(json.dumps(result) if args.json else result['statusSuffix'])


if __name__ == '__main__':
    main()
