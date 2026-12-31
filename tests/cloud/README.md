# Random meshes on machines without OpenFOAM

`tests/regression/random_runs.py` meshes the regression shapes with random cell sizes and layers. One seed is 784 meshes: half an
hour for all 32 threads of a desktop. Shared among several small machines, a seed takes nothing of it. They need no OpenFOAM
installation and no compiler: the part of OpenFOAM the tests use and the finished mesher come in one file of 17 MB.

On the machine with OpenFOAM 14 and the build in `build-of14`:

    tests/cloud/make_runtime.sh            # writes tests/cloud/tessera-runtime.tar.xz (not in git, but in the branch for these machines)

On each of the others (Ubuntu 22.04 or later, x86-64, root), in a checkout with that file:

    bash tests/cloud/setup.sh              # once: OpenFOAM to /opt/openfoam14, the mesher to build-of14
    bash tests/cloud/hunt.sh 15 0 8        # share 0 of 8 of the meshes of seed 15, in the background
    bash tests/cloud/hunt.sh wait          # waits up to 9 minutes, says how far it is; again until it says DONE

The same seed gives the same meshes on every machine: a mesh that went wrong there is made here with

    tests/regression/random_runs.py 15 --combos cut_legacyE pocket_folded_columns

(With `--part` left out, the settings of a mesh are the same: they depend on the seed, the combination and the shape only.)
