#!/bin/bash
# SPDX-License-Identifier: GPL-3.0-or-later
# hunt.sh SEED K N: share K of N (0 ... N-1) of the random meshes of SEED, in the background, on all processors of this machine.
# hunt.sh wait:     waits up to 9 minutes, then says how far it is; with the last run, the whole result. Repeat until it says DONE.
here=$(cd "$(dirname "$0")" && pwd); T=$(cd "$here/../.." && pwd); O=$T/work/hunt
if [ "$1" = wait ]; then
    for i in $(seq 1 107); do [ -f "$O/rc" ] && break; sleep 5; done
    if [ -f "$O/rc" ]; then echo "DONE, exit code $(cat "$O/rc")"; cat "$O/out.txt"; else echo "running: $(tail -n 1 "$O/out.txt" | cut -c1-200)"; fi
    exit 0
fi
[ $# = 3 ] || { sed -n 3,4p "$0"; exit 1; }
[ -x "$T/build-of14/bin/cartesianMesh" ] || bash "$here/setup.sh" || exit 1
rm -rf -- "$O"; mkdir -p "$O"; jobs=$(( $(nproc)/2 )); [ $jobs -ge 1 ] || jobs=1
nohup bash -c "python3 -B '$T/tests/regression/random_runs.py' $1 --part $2/$3 --build-dir '$T/build-of14' --jobs $jobs --threads 2 \
    --minutes ${MINUTES:-15} --work '$O' > '$O/out.txt' 2>&1; echo \$? > '$O/rc'" > /dev/null 2>&1 &
echo "started: seed $1, share $2 of $3, $jobs at a time"
