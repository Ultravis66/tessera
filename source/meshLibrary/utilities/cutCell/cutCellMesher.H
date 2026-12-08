/*---------------------------------------------------------------------------*\
  Tessera: a cartesian mesher for OpenFOAM, based on cfMesh
  Copyright (C) 2026 Mitchell Stolk
  SPDX-License-Identifier: GPL-3.0-or-later
-------------------------------------------------------------------------------
License
    This file is part of Tessera.

    Tessera is free software; you can redistribute it and/or modify it
    under the terms of the GNU General Public License as published by the
    Free Software Foundation; either version 3 of the License, or (at your
    option) any later version.

    Tessera is distributed in the hope that it will be useful, but WITHOUT
    ANY WARRANTY; without even the implied warranty of MERCHANTABILITY or
    FITNESS FOR A PARTICULAR PURPOSE.  See the GNU General Public License
    for more details.

    You should have received a copy of the GNU General Public License
    along with Tessera.  If not, see <http://www.gnu.org/licenses/>.
\*---------------------------------------------------------------------------*/

/*---------------------------------------------------------------------------*\
Class
    Foam::cutCellMesher

Description
    Cut-cell (trimmed-cell) boundary for the cartesian mesher: instead of
    moving the outer octree cells onto the surface, the cells crossed by the
    surface are clipped by it, so the wall faces lie on the geometry and the
    cells behind them keep their cartesian shape.

        cutCell
        {
            enabled        true;
            snapFraction   0.2;    // points closer to the surface than this
                                   // times the local cell size are pushed
                                   // off it to that distance (no slivers,
                                   // no pinched cells)
            // repair targets and final gate: see repairSettings
        }

    Algorithm (serial, on the extracted octree mesh that still contains the
    cells crossed by the surface):
      1. signed distance at every point from the nearest surface point and
         its angle-weighted pseudo-normal (the surface decides the side; the
         octree only where the nearest point lies on an open seam);
      2. points within snapFraction x local size are pushed off the surface;
      3. every face is clipped once (Sutherland-Hodgman on the signed
         distance), so neighbouring cells agree; edge cut points are found by
         root-finding the true distance along the edge (they lie on the
         geometry);
      4. every cell is closed by the loop(s) of its clipped faces' open edges
         (the cut faces, on the surface); a cell whose fluid part is in
         several pieces becomes several cells; cells that cannot be closed
         cleanly (pinched loops) are dropped;
      5. fragments are removed and the wall made a closed surface;
      6. local repair (repairCutMesh): faces that would fail checkMesh are
         removed by merging cells, combining coplanar faces, moving free
         points or absorbing small wall cells, scored with checkMesh's own
         formulas;
      7. the mesh is rebuilt; boundary faces take the patch of the nearest
         surface triangle.
    After the boundary layers, finalRepair runs the same repair on the
    finished mesh (patches and types kept).

    Feature edges and corners are not recovered (they are cut straight
    through by the local cut faces).

SourceFiles
    cutCellMesher.C
    cut() runs its stages in order, each a private member function in the
    file of its name, included by cutCellMesher.C: cutSurfaceData.H,
    cutDistanceField.H, cutClipCells.H, cutLinePoints.H (with cutFaceSplits.H,
    the splitting of the cut faces), cutCloseCells.H, cutEdgeCells.H,
    cutPlanesAndRepair.H, cutLayerColumns.H (with cutLayerFans.H). The data
    they hand on to each other are the structs in cutCellStages.H.

\*---------------------------------------------------------------------------*/

#ifndef cutCellMesher_H
#define cutCellMesher_H

#include "polyMeshGen.H"
#include "dictionary.H"
#include <functional>

namespace Foam
{

class triSurf;

class meshOctree;

class cutCellMesher
{
public:

    using wallDistanceTest = std::function<bool(const point&, label, scalar)>;

    //- repair of faces that would fail checkMesh
    struct repairSettings
    {
        scalar maxSkew;         // target skewness (checkMesh fails above 4)
        scalar maxNonOrtho;     // target non-orthogonality, degrees
        scalar dropFraction;    // invalid cells smaller than this fraction of
                                // their largest neighbour may be dropped
        scalar absorbFraction;  // wall cells smaller than this fraction of
                                // their largest neighbour may be absorbed
                                // into the wall when nothing else works
        scalar absorbInvalidFraction;   // the same for inverted cells
        scalar maxAspect;       // target aspect ratio (checkMesh fails above 1000)
        label rounds;
        bool moves;             // move free grid points
        bool groupMerges;       // merge three cells
        bool keepManifold;      // absorbing keeps the wall a closed surface
        scalar minVolumeFraction;   // a cell smaller than this fraction of its
                                // largest neighbour is treated like a bad
                                // face: merged with a neighbour where that
                                // passes (0: off). Tiny cut cells set the
                                // time step of an explicit solver and stall
                                // a density-based one.
        std::vector<scalar> columnDepth;    // by mesh patch: a wall cell on the
                                // patch at least this tall is a whole
                                // layer column and is not absorbed (0, or
                                // an empty list: no limit)
        bool keepBoundaryFaces = false;  // topology-only rescue of a snapped mesh
        bool convexBoundaryCombines = false;    // boundary faces of merged
                                // cells are not combined into a face with
                                // a corner turning back (set where layer
                                // columns will stand on them)
        std::vector<char> uniteSmallOn{};     // by mesh patch: on these patches a
                                // cell's small boundary faces are united
                                // with a larger one beside them first (a
                                // curved surface given by flat facets cuts a
                                // cell's boundary into strips along the
                                // facets' edges; on a sliding interface a
                                // narrow strip is covered badly by the faces
                                // of the other side)
        scalar uniteSmallFraction = 0.25;   // small: under this share of the
                                // area the cell has on the patch
        scalar uniteSmallAngleDeg = 30;     // united only with a face within this
                                // angle of it
        bool uniteFacePieces = false;   // before anything else: the pieces of
                                // one face (between the same two cells, in
                                // one plane, sharing an edge) that score
                                // above target are united. A small piece
                                // of the face between two large flat cells
                                // is highly skewed by itself; merging the
                                // cells to be rid of it leaves cells that
                                // do not line up with those stacked on them
        bool keepSharpEdges = false;    // a cell whose wall faces meet at more
                                // than 30 degrees (it holds a sharp edge
                                // of the surface) is not absorbed unless
                                // it is badly broken
        bool smallCellsOnly = false;    // only cells under minVolumeFraction of
                                // their largest neighbour are looked at (of
                                // the cells with a reference volume, which
                                // caps what a neighbour counts for; a
                                // negative one: judged against that volume
                                // alone), and each is merged with the one
                                // such neighbour that gives the best merged
                                // cell, if that is good enough for how small
                                // it is; nothing else is changed. The pass
                                // over the cells outside the offset layers,
                                // once their columns stand
                                // (layerOuterCellFraction_)
        scalar maxWallRepairDistance = 0;   // metres, zero disables the geometric veto
        wallDistanceTest withinWallDistance{};
    };

private:

    polyMeshGen& mesh_;
    const meshOctree& octree_;
    scalar snapFraction_;
    repairSettings repair_;
    bool splitAtJunctions_;     // split cut faces where they cross patches
    bool exactFlatBoundaries_;  // flat boundaries are cut by their plane, not the distance field
    bool cutThinParts_;         // grid edges that pass through a thin part are cut twice
    bool recoverSharpEdges_;    // cut lines follow the triangles round sharp edges

    //- keep cells that no face joins to the main flow region (pockets inside
    //- overlapping bodies, closed cavities): for cases with several regions
    bool keepDisconnectedRegions_;

    //- boundary layers built from the cut (offsetLayers): per surface patch
    struct layerSpec
    {
        label n = 0;            // number of layers (0: none)
        scalar ratio = 1.2;     // growth ratio
        scalar first = 0;       // first cell height
        scalar target = 0;      // asked total thickness (0: none); readLayers
                                // turns it into first and ratio
        scalar total() const;   // thickness of the whole stack
    };
    std::vector<layerSpec> layers_;     // empty: no offset layers

    //- per surface patch: layers of a sheet method are asked for on it
    //- (setSheetLayers; empty: none)
    std::vector<char> sheetLayered_;

    //- offset layers in a gap: the share of the room between a layered wall
    //- and a wall facing it that the layers may take (0: no limit)
    scalar layerGapShare_;

    //- offset layers at sharp convex edges (knife edges): the thickness at
    //- the edge in cells there (0: no limit), its growth per distance from
    //- the edge, and the angle between the walls' normals from which an
    //- edge counts
    scalar layerEdgeThickness_;
    scalar layerEdgeThinFrom_;
    scalar layerEdgeSlope_;
    scalar layerEdgeAngleDeg_;

    //- offset layers that end at a sharp convex edge with a wall that has none (a rim): how many
    //- cells beside the edge the wall is left without layers (0: a tenth of the layers at the edge)
    scalar layerRimClear_;

    //- offset layers: an O-grid fan of wedge columns round such edges
    bool layerEdgeFans_;

    //- offset layers: fans also round sharp edges that do not run along a
    //- grid direction, in blocks between planes across the edge
    bool layerEdgeFansOblique_;

    //- ... only from this layer thickness on, in cells at the edge
    scalar layerEdgeFansFrom_;
    //- with the fans in blocks: a column beside a block standing on less than this share of a grid face
    //- joins the column behind it (0: off)
    scalar layerFanSideFraction_ = 0.5;

    //- offset layers: a column whose layer cells would lean more than this
    //- (degrees between the stacking direction and the layer faces' normal),
    //- or would not be valid, is made as one cell without layers
    scalar layerMaxSkewDeg_;
    //- columns at least this many times taller than wide keep layers where a single cell would be poor
    scalar layerTallColumn_;

    //- offset layers: the feet of the columns on the wall are evened out by
    //- this many sweeps (0: each stands on the nearest wall point), and a
    //- foot moves at most this share of its column's height
    label layerFootSweeps_ = 20;
    scalar layerFootMaxTurn_ = 0.3;

    //- offset layers: a column standing on less than this share of its
    //- grid cell's face is merged into a neighbouring column
    scalar layerMinColumnFraction_;

    //- offset layers: once the columns stand, a cell outside the layers that
    //- the cut left smaller than this fraction of its largest neighbour
    //- outside the layers is merged with a neighbouring cell
    //- (boundaryLayers/minOuterCellFraction, 0: off). Where the layers'
    //- outer edge crosses a grid cell near one of its corners, what is left
    //- of the cell is a tetrahedron of down to 0.2^3/6 = 0.0013 of the cell
    //- (the points are pushed 0.2 of a cell off the cut), between neighbours
    //- a hundred to a thousand times its volume. Merged before the columns
    //- are built (cutCell/minCellVolumeFraction) the faces the columns
    //- stand on are fused and the columns come out uneven; afterwards the
    //- layers are not touched.
    scalar layerOuterCellFraction_ = 0;

    //- offset layers: where neither layers nor one cell fit under a face of
    //- the layers' outer edge, the grid cell above it reaches down to the
    //- wall (no: the face stays a wall face, the layer thickness off the wall)
    bool layerOpenFailedColumns_ = false;

    //- offset layers: a face whose points all lie on the layers' outer edge
    //- is a face of that edge, also where its centre lies nearer the wall
    //- (a face across a thin edge)
    bool layerCapByPoints_ = true;

    //- offset layers: a face of the outer edge under which nothing fits is
    //- built as one cell together with a face next to it; and the side of a
    //- cell without layers that lies on the boundary is one face
    bool layerJoinFailedColumns_ = true;

    //- offset layers: where a layered wall meets a flat boundary at a
    //- shallow angle and leans over the flow, the hairs of the outer edge's
    //- points in that boundary stand square to the wall instead of in the
    //- boundary, and one closing cell per face fills the wedge between the
    //- column's side, the boundary and the wall (cutLayerColumns.H)
    bool layerJunctionCells_ = true;

    //- offset layers: a wall face that runs across a sharp concave edge
    //- between two layered walls, with feet on both (where the layers' outer
    //- edge was not divided over the edge: beside a sharp convex edge, a
    //- blade's leading or trailing edge at its root), has the corner under
    //- it as a cell of its own, with one face on each wall; where that cell
    //- would not be valid the corner is part of the column's cell at the
    //- wall, and where that is not valid either the face stays as it was;
    //- hairs and columns do not change (cutLayerColumns.H)
    bool layerCornerCells_ = true;

    //- offset layers: a sharp concave edge between two layered walls (a
    //- step, a junction without fillet) is followed: the faces of the
    //- layers' outer edge over it are divided midway between the walls and
    //- the dividing points stand on the edge. Sharp: the walls' normals this
    //- many degrees apart or more.
    bool layerConcaveEdges_ = true;
    scalar layerConcaveAngleDeg_ = 60;

    //- Seams (boundaryLayers/concaveSeamReach, 0 turns it off): the open rim
    //- of a layered wall that ends on another layered wall without sharing
    //- its points (a blade standing on a hub whose triangles do not match the
    //- blade's) is a concave edge too, though no edge of the triangulation
    //- joins the two walls. The other wall has to lie within this share of
    //- the layer thickness (or of the cell there, if smaller) of the rim.
    scalar layerSeamReach_ = 0.3;

    //- the layers asked for on every surface patch (boundaryLayers settings)
    static std::vector<layerSpec> readLayers
    (
        const dictionary& meshDict,
        const triSurf& surf,
        const bool report
    );

    //- the stages of cut() and the data they hand on to each other
    //- (cutCellStages.H; each stage in the file of its name)
    struct surfaceData;
    struct gridData;
    struct cutMeshData;
    void cutSurfaceData(surfaceData& surface, gridData& grid);
    void cutDistanceField(surfaceData& surface, gridData& grid);
    void cutClipCells(const surfaceData& surface, const gridData& grid, cutMeshData& cutMesh);
    struct cutLineData;
    void cutLinePoints(const surfaceData& surface, const gridData& grid, cutMeshData& cutMesh, cutLineData& cutLines);
    void cutCloseCells(const gridData& grid, cutMeshData& cutMesh, cutLineData& cutLines);
    void cutEdgeCells(const cutLineData& cutLines, cutMeshData& cutMesh);
    void cutPlanesAndRepair(const surfaceData&, const gridData&, cutMeshData&, const cutLineData&, bool physicalCoordinates);
    struct layerFanData;
    void cutLayerFans(const surfaceData& surface, cutMeshData& cutMesh, layerFanData& fans);
    void cutLayerColumns(const surfaceData& surface, cutMeshData& cutMesh);

public:

    cutCellMesher(polyMeshGen&, const meshOctree&, const dictionary& settings);

    //- offset layers: the number of layers asked for on a surface patch (0:
    //- none, or another layer method), and the share of a gap the layers of
    //- one wall may take (boundaryLayers/maxGapFraction)
    static label offsetLayerCount(const dictionary& meshDict, const triSurf& surf, const word& patch);
    static scalar offsetLayerGapShare(const dictionary& meshDict);
    //- thickness of the offset-layer stack asked for on a surface patch (0: none)
    static scalar offsetLayerThickness(const dictionary& meshDict, const triSurf& surf, const word& patch);

    //- whether cut cells are used: cutCell { enabled true; } or the
    //- offsetLayers boundary-layer method, which is built on them
    static bool enabled(const dictionary& meshDict);

    //- whether boundaryLayers { boundaryLayerArchitecture offsetLayers; }
    static bool offsetLayers(const dictionary& meshDict);

    //- build the boundary layers from the cut: the cells are cut where the
    //- distance to a layered wall equals the layer thickness, and every cut
    //- face is extruded back to the wall and split (settings: boundaryLayers
    //- nLayers, thicknessRatio, maxFirstLayerThickness, patchBoundaryLayers)
    void setOffsetLayers(const dictionary& meshDict);

    //- the patches that get layers of a sheet method (legacyEnhanced,
    //- constraintPlanner) after the cut: boundaryLayers nLayers and
    //- patchBoundaryLayers, less excludedPatches and terminationPatches
    void setSheetLayers(const dictionary& meshDict);

    //- the smallest cut cell kept, as a fraction of its grid cell (see
    //- repairSettings::minVolumeFraction)
    void setMinVolumeFraction(const scalar f) { repair_.minVolumeFraction = f; }

    //- clip the mesh by the surface (replaces the mesh)
    void cut(bool physicalCoordinates = true);

    //- every boundary face takes the patch of the nearest surface triangle
    static void assignPatches(polyMeshGen&, const meshOctree&);

    //- repair settings from the cutCell dictionary
    static repairSettings readRepair(const dictionary& settings);

    //- Offset layers that could not be kept: a place on the wall and the
    //- height of the layers there. failedLayerSpots: collected while a mesh
    //- is made (a face of the layers' outer edge that got no column, a whole
    //- column absorbed by the final repair; either leaves a lump of wall as
    //- high as the layers). layerRetreatSpots: where the next cut thins the
    //- layers (to a tenth, growing by knifeEdgeSlope times the distance
    //- beyond one such height). nextLayerRetreat moves the first into the
    //- second and returns how many places were added (0: none, or the
    //- rounds boundaryLayers/retreatFromFailedColumns allows are used up),
    //- for the caller to mesh again.
    //- layerRefineSpots: the places of the last round where thinning gains
    //- nothing, for the caller to refine the cells at instead (see
    //- nextLayerRetreat); lastKnifeEdges: the sharp convex edges of the
    //- layered walls the last cut found, which tell such a place.
    //- clear: the radius within which the layers are taken away at the place (they failed there again
    //- although they were thinned: boundaryLayers/retreatClear), 0 where they are thinned
    struct layerRetreat { point at; scalar depth; scalar full; scalar h = 0; scalar clear = 0; label src = 0; label round = -1; };     // (full: the layers' thickness asked for on that wall, 0 if not known; h: the size of the grid cells there, 0 if not known; clear: no layers within that distance; src: what noted it, 0 the wall check, 1 a face without a column, 2 a column absorbed by the final repair; round: the round of the retreat that made it a place, -1 for a failure not made a place)
    static std::vector<layerRetreat>& failedLayerSpots();
    static std::vector<layerRetreat>& layerRetreatSpots();
    static std::vector<layerRetreat>& layerRefineSpots();
    static std::vector<std::pair<point, point>>& lastKnifeEdges();
    static bool& layerRetreatRefine();          // boundaryLayers/retreatRefinement
    static bool& layerRetreatClear();           // boundaryLayers/retreatClear
    static scalar& layerRetreatSlope();         // boundaryLayers/knifeEdgeSlope (the reach of a place)
    static label& layerRetreatRounds();         // rounds allowed (from the settings)
    static label& layerRetreatLeft();           // places noted by the last mesh that no round was left for
    static label& layerRetreatKeepRounds();     // (with layerRetreatUndone) the rounds whose refinement stays, -1: all but the last
    static label nextLayerRetreat();
    //- A round that made the wall worse is taken back (see nextLayerRetreat).
    //- lastWallCheck: what the wall check found on the last mesh, the faces
    //- that stand off a wall with offset layers by more than 0.15 of the
    //- layers' thickness and how far the farthest wall point stands off the
    //- surface (0, 0 before the check has run). layerRetreatUndone: set by
    //- nextLayerRetreat when it took the last round back; the caller drops
    //- the refinement it added for that round and meshes once more.
    static std::pair<label, scalar>& lastWallCheck();
    static bool& layerRetreatUndone();

    //- the patches of the surface that were in the distance field of the last
    //- cut (the walls and every other boundary that is not a flat one cut
    //- exactly), for the wall check of the finished mesh
    static List<bool>& lastCutRegions();

    //- the patches of closed bodies sticking out through the boundary of the
    //- domain that lay wholly past it in the last cut (the far end of a bar
    //- through the boundary, as a patch of its own): they get no faces, and
    //- a wall among them is not a missing wall
    static wordList& lastPatchesPastBoundary();

    //- the same local repair on a finished mesh (after the boundary
    //- layers): merges, interior point moves, absorbing wall cells; patches
    //- and their types are kept. Returns whether the mesh changed.
    //- layerThickness: the thickness of the offset layers by mesh patch name
    //- (entries name -> thickness); with it, whole layer columns are kept
    static bool finalRepair(polyMeshGen&, const dictionary& settings, const dictionary* layerThickness = nullptr);

    //- On targeted patches with disconnected pieces, test flatness per piece.
    static bool finalRepair
    (
        polyMeshGen&, const dictionary& settings, const dictionary* layerThickness,
        const labelList& targetedPatches, const wallDistanceTest& = {}
    );

    //- Retry a skew-only failure using interior topology changes. Preserve
    //- boundary face order, coordinates and supported point/face selections. On rejection
    //- the input mesh remains unchanged.
    static bool repairSnappedSkew
    (
        polyMeshGen&, const dictionary& settings, scalar& finalSkew
    );

private:
    static bool finalRepairImpl
    (
        polyMeshGen&, const dictionary&, const dictionary*,
        const labelList&, bool keepBoundaryFaces, scalar& finalSkew, const wallDistanceTest&
    );
};

} // End namespace Foam

#endif
