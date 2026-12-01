#!/usr/bin/env python3
# SPDX-License-Identifier: GPL-3.0-or-later
"""Stage five wing-in-sphere cases in a fresh case directory."""
import argparse
import shutil
import sys
from pathlib import Path
from tempfile import TemporaryDirectory

REPO = Path(__file__).resolve().parents[2]
SYSTEM = REPO / "tests/regression/cases/naca0012_offset_layers/system"
SURFACE = Path("constant/triSurface/naca0012_wing_solid.fms")
WALLS = ("upper", "lower", "tip")
VARIANTS = {
    "A0_cut_nolayers": (True, "", 0),
    "A_cut_cp": (True, "constraintPlanner", 14),
    "B0_snap_nolayers": (False, "", 0),
    "B_snap_cp": (False, "constraintPlanner", 14),
    "C_offset": (True, "offsetLayers", 20),
}


def mesh_dict(cut, method, layers):
    rename = "".join(f"        {name} {{ newName {name}; type wall; }}\n" for name in WALLS)
    refinements = "".join(f"    {name} {{ cellSize 0.01; }}\n" for name in WALLS)
    text = f"""FoamFile {{ version 2.0; format ascii; class dictionary; object meshDict; }}

surfaceFile "{SURFACE.as_posix()}";
maxCellSize 0.5;
minCellSize 0.01;
renameBoundary
{{
    newPatchNames
    {{
{rename}        farfield {{ newName farfield; type patch; }}
    }}
}}
localRefinement
{{
{refinements}    farfield {{ cellSize 0.5; }}
}}
objectRefinements
{{
    region1
    {{
        type box;
        centre (0 0 0);
        lengthX 0.05;
        lengthY 0.05;
        lengthZ 1.25;
        cellSize 0.0025;
    }}
}}
"""
    if cut:
        text += "cutCell { enabled true; }\n"
    if layers:
        requests = "".join(f"        {name} {{ nLayers {layers}; }}\n" for name in WALLS)
        first = "    maxFirstLayerThickness 0.0001;\n" if method == "offsetLayers" else ""
        text += f"""boundaryLayers
{{
    boundaryLayerArchitecture {method};
    thicknessRatio 1.25;
    patchBoundaryLayers
    {{
{requests}    }}
    layerCellRows 3;
{first}}}
"""
    return text


def stage(root):
    sys.path.insert(0, str(REPO / "tools/validation"))
    from wing_solid import Model, wing

    root.mkdir(parents=True)
    with TemporaryDirectory(dir=root) as temporary:
        stl = Path(temporary) / "wing.stl"
        geometry = stl.with_suffix(".fms")
        wing(-0.6, 0.6).write(stl)
        model = Model.load(stl)
        model.apply("add_sphere", centre=(4, 0, 0), radius=12, name="farfield", type="patch")
        model.write(geometry, feature_angle=30)

        control = (SYSTEM / "controlDict").read_text().replace("writeFormat ascii", "purgeWrite 0; writeFormat binary")
        control = control.replace("writePrecision 8", "writePrecision 17").replace("timePrecision 8", "timePrecision 6")
        for variant, settings in VARIANTS.items():
            case = root / variant
            (case / SURFACE).parent.mkdir(parents=True)
            shutil.copyfile(geometry, case / SURFACE)

            system = case / "system"
            system.mkdir()
            for name in ("fvSchemes", "fvSolution"):
                shutil.copyfile(SYSTEM / name, system / name)
            (system / "controlDict").write_text(control)
            (system / "meshDict").write_text(mesh_dict(*settings))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("root", type=Path, help="new directory for the five cases")
    args = parser.parse_args()
    stage(args.root)


if __name__ == "__main__":
    main()
