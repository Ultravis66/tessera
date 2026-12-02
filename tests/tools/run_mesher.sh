#!/bin/bash
# SPDX-License-Identifier: GPL-3.0-or-later
# Run cartesianMesh (and checkMesh) on a case with crash and stall detection.
#
#   tests/tools/run_mesher.sh <case dir> <build prefix> [threads] [timeout minutes] [stall minutes]
#
# Writes <case>/STATUS (one line) and exits with:
#   0 mesher finished, checkMesh passed      1 mesher finished, checkMesh failed
#   2 mesher exited with an error            3 mesher killed: crash signal
#   4 timeout                                5 stalled: log stopped growing
#   6 stopped by the user (<case>/STOP)      7 stopped: the machine ran out of memory
# Memory guard: the mesher is stopped when less than 4 percent of the machine's memory is
# available and the mesher itself holds more than half of it (MEMORY_GUARD=0 turns it off;
# MEMORY_MIN_FREE_PCT and MEMORY_MESHER_PCT change the two limits).
# Results also go into <case>/run_summary.json (EXTENDED=1 adds checkMesh -allGeometry -allTopology).
# The OpenFOAM bashrc resets FOAM_USER_* variables, so it is sourced first.
if [ "$#" -lt 2 ] || [ ! -d "$1" ] || [ ! -d "$2" ]; then
    echo "Usage: $0 <existing case> <build prefix> [threads] [timeout minutes] [stall minutes]" >&2
    exit 2
fi
CASE=$(readlink -f "$1"); PREFIX=$(readlink -f "$2"); THREADS=${3:-16}
# where this script is, resolved before the change into the case folder (called by a relative
# path, the tools below were looked for under the case and silently not run: no checkMesh
# numbers, warnings or layer report in the summary)
HERE=$(dirname "$(readlink -f "$0")")
TIMEOUT_MIN=${4:-90}; STALL_MIN=${5:-20}
# the OpenFOAM the build was made with (build.sh records it), else 13
BASHRC=$(cat "$PREFIX/openfoam_bashrc" 2>/dev/null || echo /opt/openfoam13/etc/bashrc)
source "$BASHRC" >/dev/null 2>&1
export OMP_NUM_THREADS=$THREADS LD_LIBRARY_PATH=$PREFIX/lib:$LD_LIBRARY_PATH
cd "$CASE" || exit 2
SUMMARY_TOOL="$HERE/../../tools/summary/add_checkmesh.py"
# record STATUS (and checkMesh results, if any) in run_summary.json, then exit
GAP_TOOL="$HERE/../../tools/summary/add_gapfill.py"
# record STATUS, checkMesh results and (with gapFill) the cells across each gap
LAYER_TOOL="$HERE/../../tools/summary/layer_report.py"
REFINEMENT_TOOL="$HERE/../../tools/summary/layer_refinement_status.py"
# and, when this run made a mesh, the boundary layers it has (measured: first layer, ratio, stack)
finish() {
    python3 "$SUMMARY_TOOL" . 2>/dev/null || true
    [ "$1" -le 1 ] && [ -d constant/polyMesh ] && python3 "$GAP_TOOL" . "$PREFIX/bin/meshDebug" > log.gapFill 2>&1 || true
    if [ "$1" -le 1 ] && [ -f constant/polyMesh/faces ] && [ "${LAYER_REPORT:-1}" != 0 ]; then
        if [ -f .layerReport.json ]; then
            # measured beside the mesh check (below): into the summary
            python3 -c 'import json,sys
s=json.load(open("run_summary.json")) if __import__("os").path.exists("run_summary.json") else {}
s["layerReport"]=json.load(open(".layerReport.json")).get("layerReport", {})
open("run_summary.json","w").write(json.dumps(s, indent=1))' 2>/dev/null || true
        else
            python3 "$LAYER_TOOL" . --into run_summary.json > log.layerReport 2>&1 || true
        fi
    fi
    rm -f .layerReport.json .checking
    exit "$1"
}
# Every derived report belongs to one invocation, including early refusals on
# a reused case. Keep the existing mesh until the mesher writes its successor.
rm -f STATUS STOP .checking .layerReport.json run_summary.json \
    boundary_acceptance.json boundary_acceptance.json.tmp log.boundaryAcceptance \
    log.checkMesh log.checkMesh.all log.gapFill log.layerReport || exit 2
mem_total=$(awk '/^MemTotal:/ {print $2}' /proc/meminfo)
start=$(date +%s)
# MESHER_EXE: another mesher of the build (cartesian2DMesh for 2D cases); the log keeps its name
/usr/bin/time -v -o log.time "$PREFIX/bin/${MESHER_EXE:-cartesianMesh}" > log.cartesianMesh 2>&1 &
pid=$!
last_size=-1; last_change=$(date +%s); verdict=""
while kill -0 $pid 2>/dev/null; do
    sleep 5
    now=$(date +%s)
    if [ -f STOP ]; then verdict="STOPPED"; pkill -P $pid; kill $pid; break; fi
    if [ "${MEMORY_GUARD:-1}" != "0" ]; then
        mem_avail=$(awk '/^MemAvailable:/ {print $2}' /proc/meminfo)
        mem_mesher=$(ps -o rss= --ppid $pid 2>/dev/null | awk '{s+=$1} END {print s+0}')
        if (( mem_avail * 100 < mem_total * ${MEMORY_MIN_FREE_PCT:-4} && mem_mesher * 100 > mem_total * ${MEMORY_MESHER_PCT:-50} )); then
            verdict="MEMORY"; mem_at=$mem_mesher; pkill -P $pid; kill $pid; break
        fi
    fi
    size=$(stat -c %s log.cartesianMesh 2>/dev/null || echo 0)
    [ "$size" != "$last_size" ] && { last_size=$size; last_change=$now; }
    if (( now - start > TIMEOUT_MIN*60 )); then verdict="TIMEOUT"; pkill -P $pid; kill $pid; break; fi
    if (( now - last_change > STALL_MIN*60 )); then verdict="STALLED"; pkill -P $pid; kill $pid; break; fi
done
wait $pid; code=$?
# a stop request that killed the mesher directly
[ -z "$verdict" ] && [ -f STOP ] && verdict="STOPPED"
mesh_code=$(grep -oP 'Exit status: \K\d+' log.time 2>/dev/null)
signal=$(grep -oP 'Command terminated by signal \K\d+' log.time 2>/dev/null)
elapsed=$(grep -oP 'Elapsed \(wall clock\) time \(h:mm:ss or m:ss\): \K\S+' log.time 2>/dev/null)
memory=$(grep -oP 'Maximum resident set size \(kbytes\): \K\d+' log.time 2>/dev/null)
if [ -n "$verdict" ]; then
    took="$(( ($(date +%s)-start)/60 )) min $(( ($(date +%s)-start)%60 )) s"
    case "$verdict" in
        STOPPED) rm -f STOP; echo "STOPPED by the user after $took" > STATUS; finish 6 ;;
        MEMORY)  echo "MEMORY: stopped after $took at $(( mem_at/1048576 )) GB of $(( mem_total/1048576 )) GB - the mesh asked for needs more memory than this machine has (cell sizes too small for the size of the domain)" > STATUS; finish 7 ;;
        TIMEOUT) echo "$verdict after $took" > STATUS; finish 4 ;;
        *)       echo "$verdict after $took" > STATUS; finish 5 ;;
    esac
fi
if [ -n "$signal" ]; then echo "CRASH signal $signal ($elapsed)" > STATUS; finish 3; fi
if [ "${mesh_code:-$code}" != "0" ]; then
    reason=$(grep -m1 '^Mesh generation refused:' log.cartesianMesh)
    if [ -z "$reason" ]; then
        reason=$(grep -m1 -A2 'FOAM FATAL' log.cartesianMesh | tr '\n' ' ')
    fi
    echo "ERROR exit ${mesh_code:-$code} ($elapsed): ${reason:0:160}" > STATUS
    finish 2
fi
# The mesh is written: from here on only checks run (the GUI shows the mesh while they do).
touch .checking
# The checks after the mesher each use one core and only read the mesh: the mesh check that decides
# STATUS, the extended check (EXTENDED=1) and the layer report run side by side (463 000 cells:
# 12 + 16 + 10 s one after the other, 16 s together). Together they hold about twice the
# mesher's own peak memory (2.6 million cells: mesh check 1.7 GB, extended check 3.6 GB, layer report
# 1.9 GB against the mesher's 3.7 GB), so they run one after the other when less than three times that is free
# (CHECKS_SIDE_BY_SIDE=0: always one after the other).
rm -f .layerReport.json
# A tool may print its normal verdict and then fail during output or cleanup.
# Keep that failure in the log so standalone JSON re-parsing agrees with STATUS.
run_check_mesh() {
    checkMesh "$@" && return 0
    local rc=$?
    echo "checkMesh exited with code $rc"
    return "$rc"
}
side=""; bg=""; extended_pid=""
mem_free=$(awk '/^MemAvailable:/ {print $2}' /proc/meminfo)
if [ "${CHECKS_SIDE_BY_SIDE:-1}" != 0 ] && [ -n "$memory" ] && [ -n "$mem_free" ] && [ "$mem_free" -ge $((3 * memory)) ]; then
    side=1
    if [ "${EXTENDED:-0}" = 1 ]; then
        checkMesh -constant -allGeometry -allTopology -writeSets -writeSurfaces -surfaceFormat vtk > log.checkMesh.all 2>&1 &
        extended_pid=$!
        bg="$bg $extended_pid"
    fi
    if [ -f constant/polyMesh/faces ] && [ "${LAYER_REPORT:-1}" != 0 ]; then
        python3 "$LAYER_TOOL" . --into .layerReport.json > log.layerReport 2>&1 &
        bg="$bg $!"
    fi
fi
if [ -n "$side" ] && [ "${EXTENDED:-0}" = 1 ]; then
    # the extended check writes the surfaces of the failing faces (it finds every set this one
    # does): two checks at once must not write the same files
    run_check_mesh -constant > log.checkMesh 2>&1
else
    run_check_mesh -constant -writeSurfaces -surfaceFormat vtk > log.checkMesh 2>&1
fi
check_code=$?
if [ -f STOP ]; then
    [ -n "$bg" ] && kill $bg 2>/dev/null
    rm -f STOP .layerReport.json; echo "STOPPED by the user during the mesh check" > STATUS; finish 6
fi
cells=$(grep -oP '^\s*cells:\s+\K\d+' log.checkMesh)
skew=$(grep -oP 'Max skewness = \K[0-9.eE+-]+' log.checkMesh)
nskew=$(grep -oP '\K\d+(?= highly skew faces)' log.checkMesh)
north=$(grep -oP 'non-orthogonality Max: \K[0-9.eE+-]+' log.checkMesh)
severe=$(grep -oP 'severely non-orthogonal \(> 70 degrees\) faces: \K\d+' log.checkMesh)
failed=$(grep -oP 'Failed \K\d+(?= mesh checks)' log.checkMesh)
passes=$(grep -cE '^Quality pass [0-9]+:' log.cartesianMesh)
if [ "$check_code" -ne 0 ]; then
    result="FAIL(checkMesh-exit-$check_code)"
elif [ -z "$failed" ] && grep -qx 'Mesh OK\.' log.checkMesh && grep -qx End log.checkMesh; then
    result=PASS
else
    result="FAIL(${failed:-incomplete})"
fi
# Report the layer outcome of the mesh written by the quality loop.
# A preceding or subsequent refinement attempt can belong to another pass.
result="$result$(python3 "$REFINEMENT_TOOL" log.cartesianMesh)"
# EXTENDED=1: also run the extended checks (tracked, not gating)
# (-writeSets: the set sizes are the true face counts; checkMesh's "Error in
#  face tets: N faces" line counts failed tests, up to three per face)
if [ -n "$side" ]; then
    for check_pid in $bg; do
        wait "$check_pid"
        rc=$?
        if [ "$check_pid" = "$extended_pid" ] && [ "$rc" -ne 0 ]; then
            echo "checkMesh exited with code $rc" >> log.checkMesh.all
        fi
    done
elif [ "${EXTENDED:-0}" = 1 ]; then
    run_check_mesh -constant -allGeometry -allTopology -writeSets -writeSurfaces -surfaceFormat vtk > log.checkMesh.all 2>&1
fi
if [ -e system/boundaryAcceptance.json ] || [ -L system/boundaryAcceptance.json ]; then
    if ! python3 "$HERE/../../tools/summary/boundary_acceptance.py" . > log.boundaryAcceptance 2>&1; then
        if [ "$result" = PASS ]; then result="FAIL(boundary-acceptance)"; fi
    fi
fi
echo "$result cells=$cells maxSkew=$skew skewFaces=${nskew:-0} maxNonOrtho=$north severe70=${severe:-0} qualityPasses=$passes time=$elapsed memKB=$memory" > STATUS
[ "$result" = PASS ] && finish 0 || finish 1  # PASS-NO-LAYERS / -LAYERS-UNSPLIT count as failures
