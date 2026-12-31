#!/bin/bash
# SPDX-License-Identifier: GPL-3.0-or-later
# setup.sh: unpacks tessera-runtime.tar.xz (see make_runtime.sh) to where the tests look for it: OpenFOAM to /opt/openfoam14 (left
# alone if there is one), the mesher to build-of14 of this checkout. Needs root; once for each machine.
set -e
here=$(cd "$(dirname "$0")" && pwd); T=$(cd "$here/../.." && pwd)
W=$(mktemp -d); trap 'rm -rf -- "$W"' EXIT; tar -C "$W" -xJf "$here/tessera-runtime.tar.xz"
if [ ! -d /opt/openfoam14 ]; then mkdir -p /opt; cp -a "$W/opt/openfoam14" /opt/; fi
rm -rf -- "$T/build-of14"; cp -a "$W/build-of14" "$T/build-of14"
for l in "$W"/compat/*.so*; do n=$(basename "$l"); ldconfig -p | grep -q "^[[:space:]]*$n " || cp "$l" "$T/build-of14/lib/$n"; done
[ -x /usr/bin/time ] || cp "$W/compat/time" /usr/bin/time
python3 -c 'import numpy' 2>/dev/null || pip3 install -q numpy 2>/dev/null || pip3 install -q --break-system-packages numpy
echo "the mesher of $(head -1 "$W/VERSION"), $(nproc) processors, $(awk '/MemTotal/{printf "%.0f", $2/1048576}' /proc/meminfo) GB of memory"
if (source /opt/openfoam14/etc/bashrc > /dev/null 2>&1; export LD_LIBRARY_PATH=$T/build-of14/lib:$LD_LIBRARY_PATH
    ldd "$T/build-of14/bin/cartesianMesh" "$FOAM_APPBIN/checkMesh" | grep 'not found'); then echo "LIBRARIES ARE MISSING"; exit 1; fi
echo ready
