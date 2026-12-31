# Mesher GUI and AI integration — specification (draft for review)

Status, 2026-11-18: Phase 0 built; Phases 1-3 built as a first version (gui/, see
gui/README.md). 2026-11-26: the assistant also works the Pre-processor (prep_inspect,
prep_apply, new_case) and the Solve tab (solver_get, solver_explain, solver_problems,
solver_status; at write access solver_set, solver_write, solver_start, solver_stop); see
"Pre-processing and solver tools" below. Platform change: no trame/PyVista (installing them was not possible here);
the server uses the Python standard library and the system VTK, the client three.js.

## Goals

* Set up, run and inspect meshes without editing meshDict by hand.
* Every setting explained where it is entered (hover help), validated before a run.
* An AI assistant (Claude or GPT) that can read the case, explain it, and change it on
  request, through well-defined tools rather than by reading logs.
* The C++ mesher stays a command-line program. The GUI and the AI are clients of it.

## Decisions

| Topic | Decision | Why |
|---|---|---|
| Platform | trame + PyVista (VTK), rendering on the workstation. Default: a desktop window (trame's native-window mode); the same app can be opened in a browser | 10M-cell meshes stay on the workstation; one code base for both modes |
| Privacy | The server listens on localhost only. Remote access is off unless switched on, and then only through a private channel (SSH tunnel or a private network such as Tailscale) plus an access token; never on a public address | nobody else can see or reach it |
| Settings | One machine-readable schema drives the GUI, the AI and the docs | one source of truth; a test catches keys the code reads but nobody documented, and the reverse |
| Experimental settings | Separate tab, labelled EXPERIMENTAL | never mixed with stable settings |
| AI | MCP server with a small tool set; the GUI chat panel uses the same tools | works with Claude Code, Claude Desktop and Codex/GPT alike |
| Runs | Every run in a new timestamped folder; changes are proposals shown as diffs | nothing is overwritten; every change is reviewable and undoable |
| Look | Black background, light-blue element edges, muted patch colours, turbo colour map for quality contours; light theme as a toggle | "improved old-school Fluent" |

## Phase 0 — foundations (no GUI)

### 0.1 Settings schema

File: `schema/meshDict.schema.yaml`. One entry per key the mesher reads (about 200 today;
about 75 are documented in docs/MESHDICT.md).

```yaml
- key: maxCellSize
  path: /                       # dictionary path; "/" is the top level
  type: scalar
  units: m
  default: null                 # required
  range: {min: 0, exclusiveMin: true}
  tier: basic                   # basic | advanced | experimental | deprecated
  tab: Mesh size
  summary: Largest cell size in the domain.
  help: >
    Cells away from refinement regions and surfaces have this size. Halving it
    multiplies the cell count by about 8.
  readAt: [<file>:<line>]       # filled in by the schema scan

- key: boundaryLayerArchitecture
  path: /boundaryLayers
  type: enum
  values:
    legacy:            {label: Legacy, help: Original cfMesh layer generation with snapped cells.}
    legacyEnhanced:    {label: Legacy enhanced, help: The original cfMesh generator, made robust (default).}
    constraintPlanner: {label: Constraint planner, help: Plans layer heights from geometric constraints before growing.}
    offsetLayers:      {label: Offset layers, help: Clips the core at the layer front, or snaps it onto that front, and builds columns back to the wall.}
  default: legacyEnhanced
  tier: basic
  tab: Boundary layers
  summary: Which boundary-layer method to use.
  readAt: [...cartesianMeshGeneratorHelpers.H:537, ...refineBoundaryLayers.C:460]

- key: cfmitchV57QuadFanEscape
  path: /boundaryLayers
  type: bool
  default: false
  tier: experimental
  tab: Experimental
  summary: Quad-fan escape for blocked layer columns.
  appliesWhen: {boundaryLayerArchitecture: constraintPlanner}
  readAt: [...refineBoundaryLayers.C:534]
```

Fields: `key`, `path`, `type` (scalar, label, bool, word, enum, list, dict, patchList,
patchPairList), `units`, `default`, `range`, `values` (enum), `tier`, `tab`, `summary`
(one line, shown next to the input), `help` (hover text), `appliesWhen` (only shown when
the condition holds), `readAt` (where the code reads it), `since`/`replacedBy` for
deprecated keys.

Per-patch dictionaries (patchBoundaryLayers, localRefinement, objectRefinements, renameBoundary,
patchRoles) are described once as templates whose instances are keyed by patch name.

Checks (`tests/schema/check_schema.py`, run with the regression suite):
1. every key the C++ reads is in the schema (static scan of found/lookup/lookupOrDefault calls);
2. every schema key is read somewhere, unless its tier is deprecated;
3. every example meshDict in tests/ validates against the schema;
4. docs/MESHDICT.md is regenerated from the schema and matches.

Validation command: `tools/meshdict validate <case>` prints errors (wrong type, out of
range, unknown key, deprecated key, key that does not apply to the chosen method) with
the schema's help text.

### 0.2 Run summary

The mesher writes `run_summary.json` at the end of every run (also on failure, as far as
it got); `run_mesher.sh` adds the checkMesh results. Written by the mesher itself, not
parsed from the log, so log wording can change freely.

```json
{
  "status": "PASS",
  "case": "/path/to/cases/propeller",
  "build": {"commit": "5d0bcd0", "threads": 24},
  "cells": 10427617,
  "time_s": 900.5,
  "steps": [{"name": "templateGeneration", "s": 11.4}, {"name": "boundaryLayerRefinement", "s": 257.4}],
  "qualityPasses": [
    {"pass": 0, "validityErrors": 0, "faceTets": 7238, "aboveTarget": 3, "maxSkew": 3.569,
     "worst": {"skew": [0.8169, -0.2659, -0.1199]}},
    {"pass": 1, "validityErrors": 0, "faceTets": 7213, "aboveTarget": 0, "maxSkew": 3.236}
  ],
  "keptPass": 1,
  "layers": {"propeller": {"requested": 15, "coveragePct": 96.2}, "farfield": {"requested": 0}},
  "checkMesh": {
    "regular":  {"ok": true, "maxSkew": 3.236, "maxNonOrtho": 77.8},
    "extended": {"failed": 5, "faceTets": 10596, "smallDeterminant": 544455, "concave": 126854,
                 "lowWeight": 1080, "lowVolRatio": 225}
  },
  "problemSets": {"faceTets": "sets/faceTetFaces.vtk", "skew": "sets/skewFaces.vtk"}
}
```

Problem sets: the faces/cells behind each failure written as small VTK files
(checkMesh -writeSets vtk, plus the mesher's own face-tet set), so the viewer can show
"where" in one click.

### 0.3 MCP tools

One Python MCP server (`tools/mesher_mcp/`). All paths are confined to the configured
work root; cases outside it are read-only.

| Tool | Input | Output |
|---|---|---|
| `list_cases` | — | cases with last status, cells, time |
| `get_settings` | case | the meshDict as JSON, annotated with tier/units/summary |
| `explain_setting` | key | schema entry: what it does, default, range, interactions |
| `validate` | case | validation errors with help text |
| `propose_change` | case, edits (key → value), reason | diff + validation result; nothing written |
| `apply_change` | proposal id | new case folder with the change; returns its path |
| `run_mesh` | case, threads, passes | job id (runs under run_mesher.sh) |
| `run_status` | job id | phase, elapsed, last step, STATUS when done |
| `quality_report` | case | run_summary.json |
| `locate` | case, problem kind, n | worst n locations with coordinates and patch (the viewer flies to them) |
| `compare_runs` | case A, case B | settings diff + metric diff table |

Rules: `apply_change` always creates a new folder (never edits in place); runs go through
the watchdog; no tool deletes anything.

### Phase 0 acceptance

* Schema covers every key read by the code; check_schema passes; MESHDICT.md generated.
* Propeller and Rotor37 runs write a run_summary.json matching the actual logs.
* From Claude Code: "why is the propeller's max skewness 3.57 in pass 0, and what would
  you change?" is answered with tools only (no log reading), and the proposed change
  validates and runs.

### Phase 0 status

| Part | Where | State |
|---|---|---|
| Key scan, schema, docs merge | tools/schema/{scan_keys,make_skeleton,classify,apply_docs}.py, schema/ | 236 settings; all 108 basic/advanced documented; 128 experimental not yet |
| meshDict reader/writer | tools/schema/foamdict.py | round-trips the propeller and Rotor37 meshDicts (comments are not kept on write) |
| Validator | tools/schema/validate.py | dead keys, types, ranges, enums, appliesWhen, experimental in use |
| Schema checks | tests/schema/check_schema.py | passing |
| run_summary.json | source/meshLibrary/utilities/runSummary, tools/summary/add_checkmesh.py, run_mesher.sh | written after every pass; watchdog adds STATUS and checkMesh (EXTENDED=1 for -allGeometry -allTopology) |
| MCP server | tools/mesher_mcp/server.py | all 11 tools, stdio, no dependencies; tested end to end (propose, apply, run, status, report, compare) |

Not yet: problem sets as VTK files for the viewer; locate covers skewness only
(face-tet locations need the sets); docs for the experimental settings.

Register the MCP server:

    claude mcp add mesher -- python3 /path/to/repo/tools/mesher_mcp/server.py

## Phase 1 — viewer (read-only)

Tabs on the left: **Geometry** (surface patches, feature edges), **Mesh** (boundary
surface, layer count, quality contours), **Quality** (problem sets, worst-cell list:
click to fly there), **Runs** (history, compare).

* Display: black background; element edges light blue (#6FC3FF), patch faces muted
  (low saturation), selected patch highlighted; turbo colour map; per-object transparency
  slider; light theme toggle.
* Slice plane: interactive plane widget; "crinkle" mode shows whole cells cut by the
  plane (default), "cut" mode shows the planar section; colour by quality on the slice.
* Right-click on a patch: isolate / hide / show all; colour by quality on this patch;
  show layer coverage; jump to worst cell; (Phase 2) set role, layers, refinement.
* Large meshes: only surfaces, slices and problem sets are extracted, on the server; the
  full volume is never sent to the browser.

## Phase 2 — settings and runs

* Settings tabs follow the schema `tab` field: Mesh size, Refinement, Boundary layers,
  Patches, Quality, Output, and **Experimental** (red header, "Experimental: may change or
  be removed"). Advanced settings collapsed by default.
* Each input: label, value, units, a "?" with the schema help on hover; invalid values
  marked before running; settings that do not apply to the chosen method are hidden.
* Boundary-layer method picker: cards (Legacy enhanced, Constraint
  planner) with a short description each.
* Run button: starts a run in a new folder, live progress (step, pass, elapsed), STATUS at
  the end, results loaded into the viewer automatically.

## Phase 3 — AI panel

Right-hand panel. Chat backed by the Phase 0 tools; the model sees a compact case summary
(patches, sizes, chosen methods, last run_summary) on every turn. Proposed changes appear
as a diff card with Apply / Reject; applying creates a new case folder. "Show me" answers
drive the viewer (locate → camera). Model choice: Claude or GPT, configured by API key.

## Non-goals

* No GUI code inside the C++ mesher.
* No cloud services; everything runs on the workstation.
* Not a CFD pre/post-processor beyond mesh inspection.

## Split of work

Phase 0: Claude (it touches mesher output and needs knowledge of every key).
Phases 1-3: Codex from this spec, Claude reviewing.

## Geometry and the 3D view (2026-11-19)

The assistant can look at a case's input surface through tools computed on
this machine; it receives numbers, never the triangles:

| Tool | What it returns |
|---|---|
| geometry_summary | patches (triangles, area, bounding box, edge lengths, target wall cell size), open and non-manifold edges, sharp edges per patch, patch junctions with turn angles |
| geometry_gaps | narrow gaps between patches where they face each other, the narrowest places and how many target cells fit across |
| geometry_measure | distance between two points or patches, with the closest points |
| geometry_at | patches near a point (distance, closest point, normal) and the nearest sharp edge or patch junction |
| layer_coverage | boundary-layer coverage of a meshed case by wall area, per wall patch: share with at least one layer and with all requested layers, mean layer count, first-cell height, stack thickness |
| viewer | shows things in the 3D view with the reply: highlight patches, markers, camera, or a proposed refinement shape (a pending edit the user drags, applies or rejects) |

The geometry tools send surface facts (sizes, gaps, coordinates) to the chosen
provider: for CUI geometry use a provider cleared for CUI, or no assistant.

## Pre-processing and solver tools (2026-11-26)

The same safety model as the mesher tools: read access looks and previews, write access acts,
and the system prompt tells the assistant to propose first and act only after the user agrees.

| Tool | Access | What it does |
|---|---|---|
| prep_inspect | read | a geometry file or a case's surface: patches, size, checks; with operations a preview, nothing written |
| prep_apply | write | the Pre-processor's operations on a file or a case's surface, the result in `<work root>/.preprocess/<name>.fms` (where the tab's export puts it), optionally a new case from it; never replaces a file or a case |
| new_case | write | a new case from a geometry file, as the GUI's New case dialog makes it |
| solver_get | read | the Solve tab's form: sections, fields (path, label, value, unit, choices), boundary conditions, problems, how the walls were meshed; one section in full with help |
| solver_explain | read | help, limits and choices of one setting |
| solver_problems | read | errors (stop the files being written) and warnings |
| solver_status | read | running or not, steps, residuals, Courant number, last monitored values, steady stop |
| solver_set | write | changes setup values in place through the setup tool (all or nothing), returns what changed, fields that appeared or went, problems |
| solver_write | write | writes the OpenFOAM files; refused while there are errors or a run |
| solver_start / solver_stop | write | starts the run (on the cores set in the setup; refused unless the files match the setup) or stops it. A mesh that did not pass its checks is no refusal: it comes back under `warnings` |

The pre-processing tools work on a surface of their own (gui/prep.py takes a session); the
surface open in the Pre-processor tab is not touched. The solver tools go through
tools/solver/setup.py and run.py in the order the Solve tab's endpoints use them, so the tab
shows the assistant's changes; the chat reply tells the browser to reload the Solve tab
(a "refresh" entry in the 3D-view action queue) and to refresh the case list after a new case.
Tests: tests/gui/assistant_tools.py.

## Working on its own (2026-12-30)

The owner's decision: the assistant may do what a developer's agent does, except change Tessera's own code.

| Tool | Access | What it does |
|---|---|---|
| solver_rows | write | the lists of a setup (porous regions, sources, fans, species, injectors, monitors, stages): list, add with values, remove; all or nothing |
| look_at_picture | read | gives the model the picture itself: of a case, of the 3D view (viewer action `picture`, then this), of a script |
| script_run, script_status | full | a Python script in a locked room (bubblewrap); writes only into `<work root>/.assistant/work` |
| web_read | full | a public page as text (Claude with a key uses Anthropic's search and fetch instead; Claude Code and Codex their own search) |
| github | full | publishes a folder of the assistant's, each time after a yes on the page |
| notes | full | text files that stay; they stand in the instructions of the next conversation |
| wait_for | full | waits for a mesh, a run or a script without a request to the model |

**The conversation** (gui/conversation.py) lives in the server and is worked on in a thread; the page asks for news every second
(`/api/chat/news`). Its instructions and tools are fixed when it starts and it only ever grows at the end: models bind their thinking to
what stood before it, and the caches need it. The case selected on the page therefore stands in the messages. Another model or access level
goes on from the plain text. Long conversations: Anthropic sums them up itself; for the others old tool results are left out.

**The lock** does not rest on the instructions. (1) A script sees the disk read-only and has no network. (2) No tool writes outside the case
folders. (3) The solver and the mesher are not locked in, so an assistant must not get code to run through them: its values are
refused when they contain OpenFOAM code, its own folder holds no cases, and a case with code, commands or foreign libraries is
not started for it (`no_code`, `no_code_in_case` in tools/mesher_mcp/server.py). (4) These rules hold for a model used with a
key, whose tools run in the GUI's own process, as for a CLI (`as_ai`). (5) The tools of full access cannot be called through
`/api/tool/`.

Tests: tests/gui/test_assistant_engine.py (conversation, providers, rules; with stand-ins), tests/gui/test_assistant_abilities.py
(the locked room, web, GitHub, notes, waiting).
