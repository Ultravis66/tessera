#!/usr/bin/env bash
# SPDX-License-Identifier: GPL-3.0-or-later
# Usage: tests/tools/check_cavity_refill.sh build-of14
set -eo pipefail
export VIEW=$(realpath "${1:?Supply a Tessera build directory}")
test -x "$VIEW/bin/meshFaceTets"
root=$(cd "$(dirname "$0")" && pwd)
source "$(cat "$VIEW/openfoam_bashrc")" >/dev/null 2>&1 || :
: "${WM_PROJECT_DIR:?Could not load OpenFOAM}"
export LD_LIBRARY_PATH="$VIEW/lib:$LD_LIBRARY_PATH" OMP_NUM_THREADS=1 OMP_THREAD_LIMIT=1
scratch=$(mktemp -d)
trap 'rm -rf -- "$scratch"' EXIT
cp -r "$root"/refill/{Make,refillTest.C,surfaceTest.C} "$scratch/"
cd "$scratch"
wmake >build.log 2>&1 || { tail -30 build.log; exit 1; }
for fixture in wall_tiles wall_tile_row wall coupled joint rollback regional hybrid separator volume volume_fans shared_fans shared_seam shared_stagger shared_batch shared_chain shared_chain_auto shared_chain_step shared_chain_ridge shared_corner variable_front variable_ribbon variable_step variable_deep variable_tile variable_transition variable_core variable_transition_batch saddle column chain long oversize; do
    mkdir "$fixture"
    cd "$fixture"
    python3 "$root/refill/fixture.py" "$fixture"
    "$VIEW/bin/meshFaceTets" >before.log
    test "$(wc -l < faceTetFailures.csv)" -gt 1
    trace=()
    if [ "$fixture" = variable_transition ] || [ "$fixture" = variable_core ]; then
        trace=(env CFMESH_TRACE_STACKS=1)
    fi
    "${trace[@]}" ../refillTest >repair.log 2>&1 || { rc=$?; echo "$fixture failed ($rc)"; tail -15 repair.log; exit 1; }
    if [ "$fixture" = variable_transition ] || [ "$fixture" = variable_core ]; then
        # Check the protected-cap rejection, including its precise reason.
        # Preserve the caller's environment for the later timed batch.
        awk '/^Variable front at/ {
            for (i=1; i<NF; i++) val[$i]=$(i+1)
            if (val["spacing"] != val["railRoom"] + val["outsideFootprint"] + val["wallSpacing"] + val["childVolume"] + val["transitionVolume"]) exit 1
            if (val["transitionVolume"] > 0 && val["firstTransitionRatio"] > 0) found=1
            delete val
        }
        END { if (!found) exit 1 }' repair.log || { tail -15 repair.log; exit 1; }
        if [ "$fixture" = variable_core ]; then grep -q ' coreStop ' repair.log; fi
    fi
    if [ "$fixture" = wall_tiles ] || [ "$fixture" = wall_tile_row ]; then
        grep -q 'Wall triangulation: .* 1 accepted' repair.log
    elif [ "$fixture" = coupled ]; then
        grep -q 'Transfer preserved the marked feature and non-wall patch' repair.log
    elif [ "$fixture" = separator ]; then
        grep -q 'Interior repartition: 1 accepted' repair.log
    elif [ "$fixture" = shared_seam ]; then
        grep -q 'Shared partition labels and areas retained' repair.log
    elif [ "$fixture" = shared_fans ]; then
        grep -q 'Shared edge advanced through pentagon and quad fans' repair.log
    elif [ "$fixture" = shared_stagger ]; then
        grep -q 'Shared stagger advanced through two and four rows' repair.log
    elif [ "$fixture" = shared_corner ]; then
        grep -q 'Adjacent wall edges projected through healthy neighbour' repair.log
    elif [ "$fixture" = shared_chain_ridge ]; then
        grep -q 'Rejected off-surface chord without changing' repair.log
        grep -q 'Opposite failed panels reached connected fallback' repair.log
        echo "Off-surface chord rejected before two-point recovery on OpenFOAM $WM_PROJECT_VERSION"
    elif [ "$fixture" = shared_chain_auto ] || [ "$fixture" = shared_chain_step ]; then
        grep -q 'Opposite failed panels reached connected fallback' repair.log
    elif [[ "$fixture" =~ ^variable_(ribbon|step|deep|tile|transition|core)$ ]]; then
        grep -q 'Variable fronts rebuilt 1 groups' repair.log
    elif [[ "$fixture" =~ ^(shared_batch|shared_chain|variable_front|variable_transition_batch)$ ]]; then
        message='Shared batch rebuilt 144 pairs'
        if [ "$fixture" = shared_chain ]; then message='Shared chain rebuilt 144 triples'; fi
        if [ "$fixture" = variable_front ]; then message='Variable fronts rebuilt 96 groups'; fi
        if [ "$fixture" = variable_transition_batch ]; then message='Variable fronts rebuilt 144 groups'; fi
        grep "$message, team 1," repair.log
        sha256sum constant/polyMesh/{boundary,faces,neighbour,owner,points} > serial.sha256
        # Optional list of team sizes for scaling measurements. Regenerate
        # the faulty input each time. All five output files must match.
        read -r -a teams <<< "${TESSERA_SHARED_THREADS:-4}"
        for nt in "${teams[@]}"; do
            [[ "$nt" =~ ^[1-9][0-9]*$ ]]
            # A mesh written by the last trial has face sets as well as
            # points and faces. Start with an empty case for each team.
            next=$(mktemp -d "$scratch/team.XXXXXXXX")
            mkdir "$next/$fixture"
            cd "$next/$fixture"
            python3 "$root/refill/fixture.py" "$fixture"
            "$VIEW/bin/meshFaceTets" >before.log
            OMP_NUM_THREADS=$nt OMP_THREAD_LIMIT=$nt OMP_DYNAMIC=false "$scratch/refillTest" >parallel.log 2>&1 || {
                rc=$?; tail -15 parallel.log; exit "$rc";
            }
            grep "$message, team $nt," parallel.log
            if [ "$fixture" = shared_batch ]; then
                test "$(grep -c 'Could not find a boundary region for vertex' parallel.log)" -eq 5
                test "$(grep -c 'further boundary-region warnings suppressed' parallel.log)" -eq 1
            fi
            sha256sum -c --quiet "$scratch/$fixture/serial.sha256"
            cd "$scratch/$fixture"
        done
    elif [ "$fixture" = volume_fans ]; then
        grep -q 'Volume repair through split caps: 1 of 1' repair.log
    elif [ "$fixture" = volume ]; then
        grep -q 'Wall volume regeneration: 1 of' repair.log
    fi
    if [ "$fixture" = rollback ]; then
        grep -q 'Joint trial rolled back' repair.log
        echo "Joint trial rolled back on OpenFOAM $WM_PROJECT_VERSION"
        cd ..
        continue
    fi
    if [ "$fixture" = oversize ]; then
        grep -q 'Oversize group unchanged' repair.log
        echo "Oversize group declined on OpenFOAM $WM_PROJECT_VERSION"
        cd ..
        continue
    fi
    "$VIEW/bin/meshFaceTets" >after.log
    for file in faceTetFailures boundaryEdgeFailures boundaryPointFailures; do
        test "$(wc -l < "$file.csv")" -eq 1 || { head "$file.csv"; exit 1; }
    done
    checkMesh >ordinary.log
    grep -q 'Mesh OK' ordinary.log || { tail -20 ordinary.log; exit 1; }
    echo "$fixture passed on OpenFOAM $WM_PROJECT_VERSION"
    cd ..
done
