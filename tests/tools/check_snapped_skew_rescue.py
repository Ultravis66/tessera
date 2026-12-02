#!/usr/bin/env python3
# SPDX-License-Identifier: GPL-3.0-or-later
"""Check a kept cartesianMesh mesh and its snapped-skew rescue.

    python3 tests/tools/check_snapped_skew_rescue.py BASELINE RESCUED

Use a pre-rescue snapshot and the final case from the same run for exact
coordinate comparison. Each needs constant/polyMesh and ordinary log.checkMesh.
Patch dictionaries must agree apart from the startFace addresses. Point and
face sets are taken from the kept mesh. Sets produced by checkMesh
or meshDebug after meshing are excluded using the available logs.
"""
import argparse
from decimal import Decimal, InvalidOperation
import math
from pathlib import Path
import re
import shlex
import sys

import numpy as np

TOOLS = Path(__file__).resolve().parents[2] / "tools"
sys.path[:0] = [str(TOOLS / "summary"), str(TOOLS / "schema")]
from add_checkmesh import parse  # noqa: E402
from foamdict import Parser  # noqa: E402
from layer_report import read_labels  # noqa: E402
from surface_fidelity import _header_end, read_faces_flat, read_list  # noqa: E402


def require(condition, message):
    if not condition:
        raise ValueError(message)


def completed_log(path, executable):
    log = path.read_text(errors="replace")
    invocation = re.search(r"^Exec\s*:\s*(.+)$", log, re.M)
    args = shlex.split(invocation[1]) if invocation else []
    require(args and Path(args[0]).name == executable, f"{path}: expected {executable}")
    require(log.rstrip().endswith("\nEnd") and "FOAM FATAL" not in log,
            f"{path}: unfinished or fatal {executable} run")
    return log, args[1:]


def mesh_quality(case):
    path = case / "log.checkMesh"
    log, args = completed_log(path, "checkMesh")
    require(not {"-allGeometry", "-allTopology", "-meshQuality", "-noTopology"}.intersection(args)
            and re.findall(r"^Time = (.+)$", log, re.M) == ["constant"]
            and "Checking topology..." in log.splitlines()
            and "Checking geometry..." in log.splitlines(),
            f"{path}: expected ordinary checkMesh on the constant mesh")
    quality = parse(log)
    angle = re.search(r"non-orthogonality Max:\s*([0-9.eE+-]+)\s+average:\s*([0-9.eE+-]+)", log)
    version = re.search(r"Version:\s*(\S+)", log)
    require(angle and version and quality["maxSkew"] is not None and math.isfinite(quality["maxSkew"]),
            f"{path}: missing version or quality metrics")
    skew_error = re.search(r"^\s*\*{3}Max skewness = \S+, [1-9]\d* highly skew faces", log, re.M)
    maximum, average = Decimal(angle[1]), Decimal(angle[2])
    # OpenFOAM defaults to six significant digits. The average can show more
    # digits than the maximum when the stream drops trailing zeroes.
    digits = max(6, len(maximum.as_tuple().digits), len(average.as_tuple().digits))
    rounding = Decimal("0.5").scaleb(maximum.adjusted() + 1 - digits)
    return quality, maximum, rounding, version[1], bool(skew_error)


def selection_labels(path):
    data = path.read_bytes()
    start = _header_end(data)
    count = re.search(rb"(\d+)\s*\(", data[start:])
    require(count is not None, f"{path}: missing selection size")
    # OpenFOAM 13 and 14 can write text labels under a binary topoSet header.
    ascii_labels = re.match(rb"([\d\s-]*)\)", data[start + count.end():])
    size = int(count[1])
    if ascii_labels:
        labels = np.fromstring(ascii_labels[1].strip(), dtype=np.int64, sep=" ")
        if len(labels) == size:
            return labels
    labels = read_labels(path)
    require(len(labels) == size, f"{path}: invalid selection size")
    return labels


def unoriented_polygon(coords):
    # A face set records membership without a start vertex or orientation.
    vertices = tuple(map(tuple, coords))
    first = min(vertices)
    forms = []
    for i, vertex in enumerate(vertices):
        if vertex == first:
            rooted = vertices[i:] + vertices[:i]
            forms.extend((rooted, (rooted[0],) + rooted[:0:-1]))
    return min(forms)


def mesh_selections(case, points, offsets, faces, names):
    generated_sets = set()
    for path in case.glob("log.checkMesh*"):
        if path.is_file():
            generated_sets.update(re.findall(r"\bWriting [^\n]+? to set (\w+)",
                                             path.read_text(errors="replace")))
    gap_log = case / "log.gapFill"
    if gap_log.is_file() and re.search(r"^gapFill .+: \d+/\d+ faces",
                                      gap_log.read_text(errors="replace"), re.M):
        # The summary runner captures meshDebug output and only prints the gap counts.
        generated_sets.add("gapCellsOffTarget")
    selected = {}
    for path in sorted((case / "constant/polyMesh/sets").glob("*")):
        if not path.is_file() or path.name in generated_sets:
            continue
        if names is not None and path.name not in names:
            continue
        with path.open("rb") as stream:
            header = stream.read(1024)
        kind = re.search(rb"\bclass\s+(pointSet|faceSet)\s*;", header)
        if not kind:
            continue
        labels = selection_labels(path)
        if kind[1] == b"pointSet":
            require(np.all((0 <= labels) & (labels < len(points))), f"{path}: invalid point labels")
            coords = points[labels]
            selected[path.name] = ("point", coords[np.lexsort((coords[:, 2], coords[:, 1], coords[:, 0]))])
        else:
            require(np.all((0 <= labels) & (labels < len(offsets) - 1)), f"{path}: invalid face labels")
            polygons = [unoriented_polygon(points[faces[offsets[f]:offsets[f + 1]]]) for f in labels]
            selected[path.name] = ("face", sorted(polygons))
    return selected


def read_patch_dicts(path):
    parser = Parser(path.read_text())
    if parser.peek()[1] == "FoamFile":
        parser.take()
        require(parser.take()[1] == "{", f"{path}: invalid boundary header")
        parser.dict_body()
    _, count = parser.take()
    require(count is not None and count.isdecimal() and parser.take()[1] == "(",
            f"{path}: invalid boundary patch list")
    patches = {}
    for _ in range(int(count)):
        kind, name = parser.take()
        require(kind in {"word", "string"} and name not in patches and parser.take()[1] == "{",
                f"{path}: invalid or duplicate boundary patch {name}")
        entries = parser.dict_body()
        require(isinstance(entries.get("type"), str) and all(
            isinstance(entries.get(key), int) and entries[key] >= 0 for key in ("startFace", "nFaces")
        ), f"{path}: invalid type or face range for patch {name}")
        patches[name] = entries
    require(parser.take()[1] == ")", f"{path}: boundary patch count does not match the list")
    return patches


def patch_metadata(entries):
    metadata = {key: value for key, value in entries.items()
                if key not in {"type", "nFaces", "startFace"}}
    # A word list can be written as (group), 1(group) or List<word> 1(group).
    groups = metadata.get("inGroups")
    if isinstance(groups, list):
        values = groups[1:] if groups[:1] == ["List<word>"] else groups
        if (len(values) == 2 and isinstance(values[0], int)
                and isinstance(values[1], list) and values[0] == len(values[1])):
            metadata["inGroups"] = values[1]
    return metadata


def boundary_snapshot(case, selection_names=None):
    mesh = case / "constant/polyMesh"
    points = read_list(mesh / "points", "points")
    offsets, labels = read_faces_flat(mesh / "faces")
    patches = read_patch_dicts(mesh / "boundary")
    require(patches, f"{mesh}: missing boundary patches")
    # Give each boundary vertex a label based on its first appearance across patches.
    # This preserves connectivity and orientation while allowing global renumbering.
    start = next(iter(patches.values()))["startFace"]
    boundary_labels = labels[offsets[start]:]
    _, first, inverse = np.unique(boundary_labels, return_index=True, return_inverse=True)
    boundary_ids = first[inverse]
    result = {}
    for name, patch in patches.items():
        a, b = patch["startFace"], patch["startFace"] + patch["nFaces"]
        lo, hi = offsets[a], offsets[b]
        ids = boundary_ids[lo - offsets[start]:hi - offsets[start]]
        result[name] = (patch["type"], patch_metadata(patch), np.diff(offsets[a:b + 1]),
                        ids, points[labels[lo:hi]])
    return result, mesh_selections(case, points, offsets, labels, selection_names)


def compare_snapshots(baseline, rescued):
    before, old_sets = boundary_snapshot(baseline)
    after, new_sets = boundary_snapshot(rescued, old_sets.keys())
    errors = []
    if list(before) != list(after):
        errors.append("boundary patch names or order changed")
    for name in sorted(before.keys() & after.keys()):
        old_type, old_metadata, old_sizes, old_ids, old_coords = before[name]
        new_type, new_metadata, new_sizes, new_ids, new_coords = after[name]
        if old_type != new_type:
            errors.append(f"{name}: patch type changed from {old_type} to {new_type}")
        changed = sorted(key for key in old_metadata.keys() | new_metadata.keys()
                         if old_metadata.get(key) != new_metadata.get(key))
        if changed:
            errors.append(f"{name}: boundary metadata changed ({', '.join(changed)})")
        if not np.array_equal(old_sizes, new_sizes) or not np.array_equal(old_ids, new_ids):
            errors.append(f"{name}: boundary face connectivity or order changed")
        if not np.array_equal(old_coords, new_coords):
            detail = ""
            if old_coords.shape == new_coords.shape:
                detail = f" (max component delta {np.max(np.abs(old_coords - new_coords)):.6g})"
            errors.append(f"{name}: boundary face coordinates or order changed{detail}")
    for name, (old_kind, old) in old_sets.items():
        if name not in new_sets:
            errors.append(f"{name}: original {old_kind} set is missing")
            continue
        new_kind, new = new_sets[name]
        if old_kind != new_kind:
            errors.append(f"{name}: set type changed from {old_kind} to {new_kind}")
            continue
        equal = np.array_equal(old, new) if old_kind == "point" else old == new
        if not equal:
            errors.append(f"{name}: {old_kind}-set geometry changed ({len(old)} -> {len(new)} members)")
    require(not errors, "\n".join(errors))
    sizes = {"point": {}, "face": {}}
    for name, (kind, entries) in old_sets.items():
        sizes[kind][name] = len(entries)
    return sum(len(patch[2]) for patch in before.values()), sizes


def check(baseline, rescued):
    before, original, original_rounding, version, skew_error = mesh_quality(baseline)
    after, final, final_rounding, candidate_version, _ = mesh_quality(rescued)
    require(version == candidate_version, "OpenFOAM versions differ")
    require(before["failedChecks"] == 1 and skew_error, "baseline did not fail only the skewness check")
    require(after["ok"], "rescued mesh did not pass ordinary checkMesh")
    mesher, _ = completed_log(rescued / "log.cartesianMesh", "cartesianMesh")
    require("Retrying with fixed boundary faces" in mesher and after["cells"] is not None
            and f"Validity gate: repaired mesh written ({after['cells']} cells)" in mesher,
            "cartesianMesh did not report writing the rescued mesh")
    lower_bound = final - final_rounding
    upper_bound = max(Decimal(70), original + original_rounding)
    require(lower_bound <= upper_bound,
            f"max non-orthogonality {final} exceeds max(70, {original}) at log precision")
    n_faces, selections_by_kind = compare_snapshots(baseline, rescued)
    print(f"OF{version}: skewness {before['maxSkew']:.10g} -> {after['maxSkew']:.10g}, "
          f"non-orthogonality {original} -> {final}, {n_faces} identical ordered boundary faces "
          "with unchanged patch metadata")
    for kind, sets in selections_by_kind.items():
        selections = ", ".join(f"{name} ({size})" for name, size in sets.items())
        print(f"Identical {kind} sets: " + (selections or "none present"))


def main():
    parser = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    parser.add_argument("baseline", type=Path)
    parser.add_argument("rescued", type=Path)
    args = parser.parse_args()
    try:
        check(args.baseline, args.rescued)
    except (OSError, ValueError, IndexError, InvalidOperation) as error:
        parser.exit(1, f"{error}\n")


if __name__ == "__main__":
    main()
