#!/bin/bash
# SPDX-License-Identifier: GPL-3.0-or-later
# Random blocks with squashed faces through flatFaces::fold (random_blocks.C): nothing broken, and next to none left.
#   check_random_blocks.sh BUILD_DIR [FIRST LAST [PROCESSES [OUT.tsv]]]      seeds FIRST to LAST (default 1 to 6000)
#   check_random_blocks.sh BUILD_DIR -one SEED | -reduce SEED CODE ...       arguments of random_blocks (see there)
set -e

here=$(cd "$(dirname "$0")" && pwd)
build=$(cd "${1:?Usage: check_random_blocks.sh BUILD_DIR [FIRST LAST [PROCESSES [OUT.tsv]]]}" && pwd)
shift
procs=$(( ($(nproc) + 1)/2 ))
work=$(mktemp -d)
trap 'rm -rf -- "$work"' EXIT

source "$(cat "$build/openfoam_bashrc")" >/dev/null 2>&1 || true
export LD_LIBRARY_PATH="$build/lib${LD_LIBRARY_PATH:+:$LD_LIBRARY_PATH}" OMP_NUM_THREADS=1
"$WM_CXX" -std=c++17 -O2 -D_GLIBCXX_ASSERTIONS -DNoRepository -DNoSizeType -DUSE_OMP -fopenmp \
    "-DWM_$WM_PRECISION_OPTION" "-DWM_LABEL_SIZE=$WM_LABEL_SIZE" \
    "-DCFMESH_OF_VERSION=$WM_PROJECT_VERSION" \
    "-I$build/src/meshLibrary/lnInclude" \
    "-I$WM_PROJECT_DIR/src/OpenFOAM/lnInclude" \
    "-I$WM_PROJECT_DIR/src/OSspecific/POSIX/lnInclude" \
    "-I$WM_PROJECT_DIR/src/triSurface/lnInclude" \
    "-I$WM_PROJECT_DIR/src/meshTools/lnInclude" \
    "$here/random_blocks.C" -L"$build/lib" -Wl,-rpath,"$build/lib" -lmeshLibrary \
    -L"$FOAM_LIBBIN" -Wl,-rpath,"$FOAM_LIBBIN" -ltriSurface -lOpenFOAM -o "$work/random_blocks"
case ${1:-1} in -*) "$work/random_blocks" -work "$work/run" "$@"; exit ;; esac

first=${1:-1} last=${2:-6000} out=${4:-$work/out.tsv}
"$work/random_blocks" -first "$first" -last "$last" -procs "${3:-$procs}" -out "$out" -work "$work/run" 2> "$work/said.txt"
python3 -B - "$out" $((last - first + 1)) <<'P'
import collections, sys

rows = [line.rstrip('\n').split('\t') for line in open(sys.argv[1])]
seeds = collections.defaultdict(list)
for row in rows:
    for code in row[1].split(','):
        if code != 'ok' and not code.startswith('i_'):
            seeds[code].append(row[0])
# (left, slow, or a cell next to nothing that changed: counted. Anything else must not happen at all)
counted = {'LEFTFLAT', 'LEFTEDGE', 'WALLPOINTLOST', 'POINTLOST', 'VOLUME', 'CELLVOLUME', 'SLOW'}
# (not those with cells without volume, flag F: a repair of these is luck)
squashed, left = (sum(int(row[3].split()[k]) for row in rows if 'F' not in row[7]) for k in (0, 1))
print(f'{len(rows)} random blocks: {squashed} squashed faces, {left} left')
wrong = {code: s for code, s in seeds.items() if code not in counted}
if len(rows) != int(sys.argv[2]):
    wrong['missing'] = [f'(only {len(rows)} of {sys.argv[2]} there)']
for code, s in sorted(wrong.items()):
    print(f'WRONG: {code} in {len(s)}, such as {" ".join(s[:5])}')
if left > 0.005*squashed:
    wrong['left'] = left
    print(f'WRONG: too many left, such as in seed {" ".join(seeds["LEFTFLAT"][:5])}')
print('FAILED' if wrong else 'passed')
sys.exit(bool(wrong))
P
