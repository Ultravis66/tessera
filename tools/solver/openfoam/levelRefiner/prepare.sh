#!/bin/bash
# SPDX-License-Identifier: GPL-3.0-or-later
# Make the source of the refiner in this directory (a copy of openfoam/levelRefiner, see build.sh): OpenFOAM's own refiner, taken
# from the installation it is built for, under another name, with the function in protected.C in place of its own and with the
# choice of cells in jumps.C beside its own. Also: it reports a change of the mesh in every step in which the load balancing may move cells
# between the processes (balanceInterval). Without a change reported the solver keeps its face fluxes as they are, and those are wrong
# after the move (OpenFOAM 14: a gas at 293 K fell to 150 K in one step); with one it makes them anew and corrects them.
#   prepare.sh <src of OpenFOAM>
set -e
FROM=$1/fvMeshTopoChangers/refiner
for e in H C; do sed 's/\brefiner\b/levelRefiner/g; s/refiner_fvMeshTopoChanger/levelRefiner_fvMeshTopoChanger/g' "$FROM/refiner_fvMeshTopoChanger.$e" > levelRefiner_fvMeshTopoChanger.$e; done
awk '
    function file(name,  line) { while ((getline line < name) > 0) print line }
    /^#include/ { last = NR }
    { text[NR] = $0 }
    END {
        for (i = 1; i <= NR; i++) {
            s = text[i]
            if (s ~ /^void Foam::fvMeshTopoChangers::levelRefiner::calcProtectedCells$/) { file("protected.C"); skip = 1; n++ }
            if (skip) { if (s ~ /^}/) skip = 0; continue }
            if (s ~ /^        if \(dict_.isDict\("refinementRegions"\)\)$/) {
                print "        PackedBoolList keptCells(mesh().nCells());"
                print "        if (dict_.found(\"jumpFields\"))\n        {\n            maxRefinement = markJumps(mesh(), dict_, refineCells, keptCells);\n        }"
                sub(/if/, "else if", s); a++
            }
            if (s ~ /^    return hasChanged;$/) {
                print "    return hasChanged || (Pstream::parRun() && dict_.found(\"balanceInterval\")\n     && mesh().time().timeIndex() % max(dict_.lookup<label>(\"balanceInterval\"), label(1)) == 0);"; d++; continue
            }
            print s
            if (s ~ /^            extendMarkedCells\(refineCells\);$/) { print "            extendMarkedCells(keptCells);"; b++ }
            if (s ~ /^        PackedBoolList refinableCells\(refineCells\);$/) {
                print "        forAll(keptCells, celli)\n        {\n            if (keptCells.get(celli))\n            {\n                refineCells.set(celli, 1);\n            }\n        }"; c++
            }
            if (i == last) { print ""; file("jumps.C") }
        }
        if (n != 1 || a != 1 || b != 1 || c != 1 || d != 1) {
            print "prepare.sh: this version of OpenFOAM has another refiner: the places to change were found " n + 0 ", " a + 0 ", " b + 0 ", " c + 0 " and " d + 0 " times" > "/dev/stderr"; exit 1
        }
    }
' levelRefiner_fvMeshTopoChanger.C > made.C
mv made.C levelRefiner_fvMeshTopoChanger.C
