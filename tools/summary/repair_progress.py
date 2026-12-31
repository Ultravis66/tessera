# SPDX-License-Identifier: GPL-3.0-or-later
"""Summarise wall repair rounds from log.cartesianMesh without opening the mesh.

New progress records include the cumulative budget charge. Older logs expose
step times and at most the worst wall location, not a complete set of sites.
A splice is a separate operation. A quality recheck is not a new round.
"""
import argparse
import json
import math
import re
from pathlib import Path


_STEP = re.compile(r"Step (\w+) took (\S+) s")
_WINDOW = re.compile(r"Remesh window: (\d+) grid cells, round (\d+) places")
_SPLICE = re.compile(r"Remesh window: the whole mesh put together, (\d+) cells")
_DAMAGE = re.compile(r"Wall check: DAMAGED WALL: (\d+) wall faces")
_INVALID = re.compile(r"Wall check: (\d+) faces or cells that checkMesh would reject")
_WORST = re.compile(r"worst by (\S+) cells \((\S+) m\), at \(([^)]+)\) on (\S+)")
_ALLOWANCE = re.compile(r"Wall allowance: patch=(\S+) at=\(([^)]+)\) metres=(\S+) cells=(\S+)")
_PASS = re.compile(r"Quality pass (\d+):")
_FINAL_COST = re.compile(
    r"Quality loop: the repair budget of this mesh is used up \((\S+) whole meshes"
    r"(?: since [^,]+, (\S+) in all)?")
_FIELDS = re.compile(r"(\w+)=(\S+)")
_PREFIXES = ("Step ", "Wall check:", "Wall allowance:", "Repair progress:",
             "Remesh window:", "Quality pass ", "Quality loop: the repair budget", "Create time", "ClockTime =")


def _number(value):
    x = float(value)
    if not math.isfinite(x) or x < 0:
        raise ValueError
    return x


def _count(value):
    i = int(value)
    if i < 0:
        raise ValueError
    return i


def _point(value):
    x, y, z = map(float, value.split())
    if not all(math.isfinite(v) for v in (x, y, z)):
        raise ValueError
    return [x, y, z]


def _marker(line, details):
    values = dict(_FIELDS.findall(line))
    kind = values["kind"]
    if kind not in ("whole", "window", "splice"):
        raise ValueError
    row = dict(details, kind=kind, cells=_count(values["cells"]),
               wallFaces=_count(values["wallFaces"]),
               predictedInvalid=_count(values["predictedInvalid"]),
               seconds=_number(values["seconds"]),
               cumulativeCostMeshes=_number(values["costMeshes"]))
    row["pass"] = _count(values["pass"])
    for key in ("places", "stage"):
        if key in values:
            row[key] = _count(values[key])
    if values.get("siteHash") not in (None, "-", "0", "none"):
        row["siteHash"] = values["siteHash"]
    row["measured"] = values.get("measured", "1") not in ("0", "false", "no")
    if not row["measured"]:
        row["wallFaces"] = None
    if not row["wallFaces"]:
        row.pop("worst", None)
    return row


def _summarise(rounds, source, allowances, clock):
    # A stalled round has a positive count no lower than the best so far
    # in this quality pass. This is descriptive, not an early-stop rule.
    # Match worst locations by patch and coordinates, never on count alone.
    seen_sets, places, times = {}, {}, {}
    previous = best = pass_id = None
    previous_cost = 0
    for index, row in enumerate(rounds):
        row["round"] = index + 1
        if row["pass"] != pass_id:
            previous = best = None
            pass_id = row["pass"]
        if "cumulativeCostMeshes" in row:
            cost = row["cumulativeCostMeshes"]
            row["costMeshes"] = (cost - previous_cost
                                 if previous_cost is not None and cost >= previous_cost else None)
            previous_cost = cost
        else:
            row["costMeshes"] = None
            previous_cost = None
        for name, seconds in row.get("steps_s", {}).items():
            times[name] = times.get(name, 0) + seconds
        row["repeated"] = False
        row.setdefault("measured", True)
        if row["wallFaces"] is None:
            row.update(total=None, trend="unknown", stalled=False)
            continue
        total = row["wallFaces"] + row["predictedInvalid"]
        row["total"] = total
        row["trend"] = ("start" if previous is None else
                        "improved" if total < previous else
                        "worse" if total > previous else "unchanged")
        row["stalled"] = bool(total and best is not None and total >= best)
        previous = total
        best = total if best is None else min(best, total)
        if total and row.get("siteHash") and row.get("places", 1):
            key = (row["siteHash"], row.get("places"))
            hits = seen_sets.setdefault(key, [])
            row["repeated"] = bool(hits)
            hits.append(row["round"])
        if row.get("worst"):
            site = row["worst"]
            key = (site["patch"], *site["at"])
            hits = places.setdefault(key, [])
            row["worstRepeated"] = bool(hits)
            if not row.get("siteHash"):
                row["repeated"] = bool(hits)
            hits.append(row["round"])

    repeated = [dict(patch=key[0], at=list(key[1:]), rounds=hits, hits=len(hits))
                for key, hits in places.items() if len(hits) > 1]
    repeated.sort(key=lambda site: -site["hits"])
    repeated_sets = [dict(siteHash=key[0], places=key[1], rounds=hits, hits=len(hits))
                     for key, hits in seen_sets.items() if len(hits) > 1]
    timed = [r for r in rounds if r["seconds"] is not None]
    return dict(source=source, rounds=rounds, roundCount=len(rounds),
                repairRounds=max(0, len(rounds)-1),
                wholeRounds=sum(r["kind"] == "whole" for r in rounds),
                windowRounds=sum(r["kind"] == "window" for r in rounds),
                spliceRounds=sum(r["kind"] == "splice" for r in rounds),
                octreeReuses=sum(bool(r.get("octreeReused")) for r in rounds),
                timedRounds=len(timed), clockTime_s=clock,
                elapsed_s=sum(r["seconds"] for r in timed) if timed else None,
                repairTime_s=sum(r["seconds"] for r in timed if r["round"] > 1) if timed else None,
                costMeshes=rounds[-1].get("cumulativeCostMeshes") if rounds else None,
                steps_s=times, allowances=allowances, repeatedPlaces=repeated,
                repeatedSiteSets=repeated_sets,
                stalledCostMeshes=(sum(r["costMeshes"] for r in rounds if r["stalled"])
                                    if rounds and all(r["costMeshes"] is not None for r in rounds)
                                    else None),
                stalledRounds=sum(r["stalled"] for r in rounds),
                stalledTime_s=sum(r["seconds"] for r in timed if r["stalled"]) if timed else None,
                repeatedRounds=sum(r["repeated"] for r in rounds),
                unchangedRounds=sum(r["trend"] == "unchanged" and r["total"] > 0 for r in rounds))


def analyse(lines):
    """Read one log stream. When runs are appended, use only the last run."""
    markers, legacy, allowances = [], [], []
    details, steps = {}, {}
    clock = None
    pass_id = 0
    structured = reused = False
    for line in lines:
        if not line.startswith(_PREFIXES):
            continue
        try:
            if line.startswith("Create time"):
                markers, legacy, allowances = [], [], []
                details, steps = {}, {}
                clock, pass_id, structured, reused = None, 0, False, False
            elif line.startswith("Repair progress:"):
                structured = True
                allowances.clear()
                pending, details, steps = details, {}, {}
                if reused:
                    pending["octreeReused"] = True
                    reused = False
                markers.append(_marker(line, pending))
            elif line.startswith("Wall allowance:"):
                match = _ALLOWANCE.match(line)
                if match:
                    patch, at, metres, cells = match.groups()
                    allowances.append(dict(patch=patch, at=_point(at),
                                           metres=_number(metres), cells=_number(cells)))
            elif line.startswith("ClockTime ="):
                clock = _number(line.split()[2])
            elif line.startswith("Quality loop: the repair budget"):
                if legacy and (match := _FINAL_COST.match(line)):
                    legacy[-1]["cumulativeCostMeshes"] = _number(match[2] or match[1])
            elif line.startswith("Quality pass "):
                if match := _PASS.match(line):
                    pass_id = int(match[1]) + 1
            elif line.startswith("Step "):
                if not (match := _STEP.match(line)):
                    continue
                name, seconds = match.groups()
                if name == "start":
                    details, steps = {}, {}
                    if reused:
                        details["octreeReused"] = True
                        reused = False
                    allowances.clear()
                steps[name] = _number(seconds)
                if name == "boundaryLayerRefinement" and "steps_s" not in details:
                    details.update(steps_s=steps, seconds=sum(steps.values()))
                    if not structured and "wallFaces" in details:
                        legacy.append({"pass": pass_id, "kind": "whole", "predictedInvalid": 0,
                                       **details})
            elif line.startswith("Remesh window:"):
                if line.startswith("Remesh window: reused the unchanged surface and octree"):
                    reused = True
                elif match := _WINDOW.match(line):
                    details.update(kind="window", gridCells=int(match[1]), windowPlaces=int(match[2]))
                elif match := _SPLICE.match(line):
                    details, steps = dict(kind="splice", cells=int(match[1])), {}
                elif (details.get("kind") == "splice" and "wallFaces" in details
                      and not structured and line.startswith("Remesh window: the whole mesh has ")):
                    legacy.append({"pass": pass_id, "seconds": None, "predictedInvalid": 0, **details})
                    details = {}
            elif line.startswith("Wall check:"):
                if match := _DAMAGE.match(line):
                    details["wallFaces"] = int(match[1])
                    if where := _WORST.search(line):
                        cells, metres, at, patch = where.groups()
                        details["worst"] = dict(patch=patch, at=_point(at), cells=_number(cells),
                                                metres=_number(metres))
                elif match := _INVALID.match(line):
                    details["predictedInvalid"] = int(match[1])
                    details.setdefault("wallFaces", 0)
                elif line.startswith("Wall check: of "):
                    details.setdefault("wallFaces", 0)
        except (ValueError, KeyError, IndexError, OverflowError):
            # A truncated or malformed record must not become a zero-damage round.
            continue
    rows = markers if structured else legacy
    if not rows and not allowances:
        return {}
    return _summarise(rows, "markers" if structured else "legacy", allowances, clock)


def repair_progress(case):
    """Return repairProgress for the case's current mesher log, or an empty dict."""
    path = Path(case)
    if path.is_dir():
        path /= "log.cartesianMesh"
    try:
        with path.open(encoding="utf-8", errors="replace") as stream:
            return analyse(stream)
    except OSError:
        return {}


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("case", type=Path, help="case directory or log.cartesianMesh file")
    args = parser.parse_args()
    print(json.dumps(repair_progress(args.case), allow_nan=False, indent=2))
