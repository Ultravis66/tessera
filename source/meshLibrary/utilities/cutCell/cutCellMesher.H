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

#include <atomic>
#include "polyMeshGen.H"
#include "dictionary.H"
#include <memory>
#include <functional>
#include <unordered_map>
#include <map>
#include <vector>

namespace Foam
{

class triSurf;

class meshOctree;

class cutCellMesher
{
public:

    using wallDistanceTest = std::function<bool(const point&, label, scalar)>;

    // A planar, layered end of a protected taper and the two side
    // regions meeting it. The final pass maps these to mesh patches.
    struct taperTip
    {
        point x;
        vector normal;
        scalar reach, tol;
        label end, side1, side2;
    };
    bool bareTaper() const { return bareTaper_; }
    const std::vector<taperTip>& taperTips() const { return taperTips_; }
    static label splitTipWalls(polyMeshGen&, const std::vector<taperTip>&, const wallDistanceTest&);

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
        label rimPatch = -1;    // a part of a larger mesh: the patch of its faces to the rest. They are no wall: not
                                // judged as one, and they and their cells stay as they are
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
        bool bareTaper = false;  // a stack ends on the recovered thin part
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
        std::vector<char> sharpOn;      // keepSharpEdges by mesh patch (empty: all)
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
        scalar acceptedSkew = 4;    // more skewed faces than this are noted (acceptedSkewness)
        scalar maxWallRepairDistance = 0;   // metres, zero disables the geometric veto
        wallDistanceTest withinWallDistance{};
        bool limitDents = false;            // no cell is taken out at the wall where that leaves a point of the
                                            // wall further off the surface than the wall check lets pass
        scalar askedAbsorb = 0.25, askedAbsorbInvalid = 1;  // the two absorb fractions of the settings, where
                                            // keepWallCells has set those above to 0
        bool nextMesh = false;              // with limitDents: what cannot be mended is a place for the next mesh
                                            // (a round on a window): fewer rounds and looks at it here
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
    bool bareSharpEdges_ = false;   // with offset layers: on the walls that have none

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
    bool bareTaper_ = false;
    std::vector<taperTip> taperTips_;
    scalar layerPartFraction_;  // share of half the part thickness at a tapered edge (0: off)
    scalar layerEdgeSlope_;
    scalar layerEdgeAngleDeg_;

    //- offset layers that end at a sharp convex edge with a wall that has none (a rim): how many
    //- cells beside the edge the wall is left without layers (0: a tenth of the layers at the edge)
    scalar layerRimClear_;
    bool layerTaperToBare_;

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
    scalar layerRetreatOneCell_;
    //- where the layers thin to nothing beside a wall without layers, a column under this share of the
    //- thickness asked for is one cell (0: the layers squeezed into it, as before)
    scalar layerRimOneCell_;
    scalar layerRetractRatio_;
    //- Repartition outer rows first when repairing an ordinary offset column.
    bool layerPreserveFirst_ = false;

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
    void cutFanEnds(const surfaceData& surface, cutMeshData& cut, layerFanData& fans);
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
    //- the same for every surface patch, by its index (one pass over the
    //- surface, not one per patch)
    static scalarList offsetLayerThicknesses(const dictionary& meshDict, const triSurf& surf);
    //- and the number of layers
    static scalarList offsetLayerRows(const dictionary& meshDict, const triSurf& surf);

    //- whether cut cells are used: cutCell { enabled true; } or the
    //- offsetLayers boundary-layer method, which is built on them
    static bool enabled(const dictionary& meshDict);

    //- whether boundaryLayers { boundaryLayerArchitecture offsetLayers; }
    static bool offsetLayers(const dictionary& meshDict);

    //- the same with cutCell { enabled no; } written out: offset layers on a snapped mesh. They are made from the sheet
    //- of cells of the other methods, moved out to the thickness asked for
    static bool snappedOffsetLayers(const dictionary& meshDict);

    //- writes them into the settings as such a sheet
    static void offsetLayersFromSheet(dictionary& meshDict);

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
    struct layerRetreat { point at; scalar depth; scalar full; scalar h = 0; scalar clear = 0; label src = 0; label round = -1; bool lost = false; scalar stack = 0; };     // (full: the layers' thickness asked for on that wall, 0 if not known; h: the size of the grid cells there, 0 if not known; clear: no layers within that distance; src: what noted it, 0 the wall check, 1 a face without a column, 2 a column absorbed by the final repair; round: the round of the retreat that made it a place, -1 for a failure not made a place)
    static std::vector<layerRetreat>& failedLayerSpots();
    static std::vector<layerRetreat>& layerRetreatSpots();
    static std::vector<layerRetreat>& layerRefineSpots();
    //- where sheet layers (constraintPlanner, legacyEnhanced) are left out, within three cells of each: the wall was not
    //- right there with them
    static std::vector<layerRetreat>& sheetBareSpots();
    //- faces that would fail checkMesh in the last cut mesh, before any layers (-1: not known)
    static label& lastCutFailures();
    //- whether the layers of legacyEnhanced are planned from now on, as constraintPlanner does: with the heights of the
    //- dictionary cells stayed that are not valid
    static bool& sheetLayersPlanned();
    //- the first cell of the layers on each surface patch (without a name: on the others) when offset layers take over
    //- from a sheet method whose mesh stayed not valid; empty: they do not
    static std::map<word, scalar>& offsetLayersInstead();
    //- (stack: with no thickness of its own in full, that of the layers there, for the size of a window)
    //- (lost: a place where the mesh leaves out part of the wall, missingWall.H)
    //- layers asked to be T thick: what the places of layerRetreatSpots and layerBareSpots leave of them at x
    static scalar thicknessAfterRetreat(const point& x, const scalar T);
    //- The surface triangles on parts that are thinner than the cells once their layers are gone, as the last octree
    //- found them (thick: the part; cell: the grid cell the wall asks for; T: the layers of each side; strip: the same
    //- number for all that hang together. Thin is less than across cells, cutCell/thinPartCells; the cells may get
    //- levels finer than the wall asks for, cutCell/thinPartLevels, but not smaller than smallestRefinedCell)
    struct thinWithoutLayers
    {
        struct part { label tri; point a, b, c; scalar thick, cell, T; label strip = -1; };
        std::vector<part> parts;
        std::vector<label> partOf;      // for each triangle of the surface, or -1
        label nStrips = 0, levels = 0;
        scalar across = 1;
        const part* on(const label tri) const
        {
            return tri >= 0 && tri < label(partOf.size()) && partOf[tri] >= 0 ? &parts[partOf[tri]] : nullptr;
        }
        //- thinner than cells of size h without its layers, and those can still be halved
        bool canRefine(const part& p, const scalar h) const;
        //- and safely enough to do it for half a cell of missing wall: the layers are not many of the finer cells thick
        bool refinesWell(const part& p, const scalar h) const;
        //- where to make the cells one level finer (h: those there now) for the places that are lost: round the place,
        //- and along the strip there as far as it is thin with the layers left now, but not far
        std::vector<layerRetreat> finerFor(const std::vector<layerRetreat>& places) const;
    };
    static thinWithoutLayers& lastThinWithoutLayers();
    //- meshQuality/minRefinementCellSize
    static scalar& smallestRefinedCell();
    static std::vector<std::pair<point, point>>& lastKnifeEdges();
    //- Aligned runs of sharp edges within reach of a failed layer stack.
    //  Use the same selection for thin-part refinement and for the cut.
    struct taperSegment
    {
        label a, b;
        scalar h, stack;
        scalar trimA = 0, trimB = 0;
        bool recover = false;
    };
    static void failedLayerEdges
    (
        const triSurf& surf, std::vector<taperSegment>& candidates,
        const scalar slope, const std::vector<char>* seam = nullptr
    );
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

    //- Damaged wall: the faces of walls on the last mesh with a point off the
    //- input surface by more than half the grid cell there (wall check). Such
    //- a face is a lump, a pocket or a cut-off edge, not a chord of the
    //- surface. places: the nearest point of the surface to each, with how far
    //- off it stands (depth) and the cell (h). cells: the worst depth/h.
    struct wallDamage
    {
        struct offset
        {
            word patch;
            point at;
            scalar depth, h, area, patchArea;
        };
        std::vector<offset> allowances;
        label faces = 0, unresolved = 0, predictedInvalid = 0;
        label touching = 0;     // places where the boundary is no closed surface (counted in faces too)
        label missing = 0;      // places where the mesh leaves out part of the wall, and how deep in cells
        scalar missingCells = 0;
        label holes = 0;        // points of the surface that lie in a hole through a part thinner than its cells
        label missingBare = 0;  // of the places, those on walls without offset layers: such parts can be kept
        label checked = 0, off = 0;     // boundary faces measured, and those more than a twentieth of their size off
        label missingInFaces = 0;   // those of them counted in faces too (a large mesh, while rounds can mend them)
        // Where a snapped mesh has lost most of a patch (a slab thinner than its cells has none in it): the size of
        // the cells that would fit there
        struct finer { point at; scalar radius, cellSize; };
        std::vector<finer> lost;
        bool lostPatch = false;     // a whole patch of the surface, or most of one, is not in the mesh
        // Zero defects and no wall measurement are distinct outcomes.
        bool measured = false;
        scalar farthest = 0, cells = 0;
        point at = point(0, 0, 0);
        word patch;
        std::vector<layerRetreat> places;
        std::vector<label> dents;   // the faces that stand off by two and a half cells at most (cut cells: wallDents.H)
        std::vector<label> standing;    // every face that stands off, in the order of places
        // the faces that stand off by less than that, but by more than a twentieth of their size and of the layers'
        // thickness: a column of the layers is missing there and the wall steps into them. No damage, but reported
        label steps = 0;
        scalar stepDistance = 0;
        point stepAt = point(0, 0, 0);
        word stepPatch;
        //- is this mesh's wall nearer the surface than b's? (fewer damaged
        //- faces only counts where the worst of them is not much worse)
        //- metres: by the distance itself, not in cells of the grid there. (Passes of the quality loop of a snapped
        //- mesh: in the cells of half the size that one asks for at the wall the same distance counts twice.)
        bool betterThan(const wallDamage& b, const bool metres = false) const
        {
            if( (faces == 0) != (b.faces == 0) ) return faces == 0;
            const scalar cells = metres ? farthest : this->cells, bCells = metres ? b.farthest : b.cells;
            // (a quarter of the faces or fewer does count while the worst is under three times as far off: of a
            // turbine's 11336 faces at 2.4 cells and 756 at 4.4 the many were kept, and its stages began there)
            if( 4*faces <= b.faces && cells < 3*bCells ) return true;
            if( 4*b.faces <= faces && bCells < 3*cells ) return false;
            if( mag(cells - bCells) > 0.25*max(cells, bCells) ) return cells < bCells;
            return faces != b.faces ? faces < b.faces : cells < bCells;
        }
    };
    static wallDamage& lastWallDamage();
    //- no sheet layers from now on where the wall is off the surface (sheetBareSpots): five cells to each side of a place, and
    //- twice as far where there were none already. round: a number for the places of this call. Returns how many
    static label leaveBare(const wallDamage& wall, const label round);
    //- the cells the last final repair left that checkMesh rejects, or whose faces are more skewed than the
    //- mesh may be (of a mesh large enough for windows they count as damaged places: without layers there, or
    //- with thinner ones, they are gone)
    static std::vector<point>& lastInvalidPlaces();
    //- that skewness: meshQuality/maxAcceptableSkewness, checkMesh's 4 where the quality loop is off. (Four faces
    //- at 3.92 failed a high-lift wing of 11 million cells after every other place on it was mended.)
    static scalar& acceptedSkewness();

    //- The part of the domain a round of the retreat or a stage of the
    //- fallback is made on: the grid cells round the places where the last
    //- mesh failed, not the whole grid again. Only the mesh asked for at the
    //- end is whole. outer: the cells that are cut; core: where failures and
    //- the wall check count, far enough inside that the open rim of the
    //- window (grid faces with no cell behind them) does not reach them.
    class remeshWindow
    {
        struct ball { point at; scalar heart, core, layers, outer; };
        std::vector<ball> balls_;
        std::unordered_map<unsigned long long, std::vector<label>> bins_;
        point lo_ = point(0, 0, 0), hi_ = point(0, 0, 0);
        scalar bin_ = 0;
        unsigned long long key(const label i, const label j, const label k) const
        {
            return ((unsigned long long)(i) << 42) | ((unsigned long long)(j) << 21) | (unsigned long long)(k);
        }
        bool within(const point& x, scalar ball::*radius) const;
    public:
        bool active() const { return !balls_.empty(); }
        void clear() { balls_.clear(); bins_.clear(); }
        //- (share: of the usual width, for what one column changes)
        void set(const std::vector<layerRetreat>& places, const scalar share = 1);
        //- how far the window round one place goes
        static scalar reach(const layerRetreat& place, const scalar share) { remeshWindow w; w.set({place}, share); return w.balls_[0].outer; }
        label size() const { return balls_.size(); }
        bool inHeart(const point& x) const { return within(x, &ball::heart); }     // (half the core: what the place itself changes)
        bool inCore(const point& x) const { return within(x, &ball::core); }
        //- where the walls get their layers
        bool inLayers(const point& x) const { return within(x, &ball::layers); }
        bool inOuter(const point& x) const { return within(x, &ball::outer); }
    };
    static remeshWindow& window();
    //- The size of the mesh, in cells, from which rounds are made on windows (CFMESH_RETREAT_WINDOWS; 0: never)
    static label windowsFrom();
    //- In the meshes the windows are for, the repair gives every place the same rounds whatever is elsewhere
    //- in the mesh: rs.rounds, then as many again for the faces and cells checkMesh rejects alone. (Otherwise
    //- it goes on everywhere while one such cell is left anywhere. On a rotor of 18.7 M cells three of them
    //- kept it at all places for 30 rounds more; the windows round the failed places, without those three,
    //- stopped after ten, and what had no damage there had some in the whole mesh, at other places each time.)
    static bool& localRepairRounds();

    //- The cells of a mesh kept apart from it: all of them, or of a window those where the walls have their
    //- layers. Faces one after the other (the points of f from start[f]), seen from own outwards; patch -1
    //- inside, -2 a face whose other cell was not kept.
    struct meshPiece
    {
        std::vector<point> P;
        std::vector<label> start, pts, own, nei, patch;
        label nCells = 0;
        wordList names, types;
        remeshWindow window;
        // (while a window is put in: the faces and points of the whole mesh these are, and counts)
        std::vector<label> oldFace, oldPoint;
        label nFromWindow = 0, nSeam = 0, nGrown = 0;
    };
    static std::shared_ptr<meshPiece> takePiece(const polyMeshGen&, const remeshWindow*);
    //- The whole mesh from the last whole one and the windows made after it, in their order: in the core of
    //- a window its cells, elsewhere those before it. They are joined at faces both have; false where such
    //- faces cannot be found round a window, and the mesh is as it was. (The piece of the whole is used up.) (Every series of windows used
    //- to end with the whole mesh made again, 5 minutes on a propeller of 19 million cells, twice: to find the
    //- cells of the windows in it, and 16 damaged wall faces none of them had.)
    static bool splicePieces(polyMeshGen&, meshPiece& whole, const std::vector<std::shared_ptr<meshPiece>>& windows);
    //- finalRepair changes nothing and only measures
    static bool& repairOnlyChecks();

    //- What to do where no round of the retreat could keep the layers and the
    //- wall is left damaged (boundaryLayers/layerFallback). The caller makes
    //- the mesh again
    //-   1: with the failed stacks ended at the aligned sharp edges
    //-      (knifeEdgePartFraction 1, where it was 0),
    //-   2: with no layers at the places still damaged (layerBareSpots): the
    //-      wall is cut there like one without layers, and the layers grow
    //-      back beside it by knifeEdgeSlope,
    //- and keeps whichever mesh has the soundest wall. A mesh without damage
    //- never gets here.
    static bool& layerFallback();               // boundaryLayers/layerFallback
    static bool& layerEdgeFallback();           // stage 1 is on
    //- the repair takes no cell out at the wall, for a mesh it left a few dents in. Without offset layers:
    //- none whose removal leaves a point of the wall farther from the surface than the wall check lets pass
    //- (limitDents). With them: none at all (as absorbFraction 0 and absorbInvalidFraction 0).
    static bool& keepWallCells();

    //- the final repair takes out at the wall only the cells that leave no dent in it
    static bool& noNewDents();

    //- how many faces the last final repair left that checkMesh would reject
    static label& lastFinalFailures();

    //- Whether the repair since this was set to false left a cell alone because taking it out would leave a dent
    //- (limitDents). If not, the repair with every cell it may take does the same.
    static std::atomic<bool>& dentRefused();
    //- the balls (at, clear) where keepWallCells holds; none: everywhere. (A rotor of 18.7 M cells: the last
    //- round of its windows kept the wall cells at three places and left no damage; in the whole mesh they
    //- were then kept everywhere, and 36 wall faces that had been sound for ten rounds stood off.)
    static std::vector<layerRetreat>& keepWallPlaces();
    static bool keepWallCellsAt(const point&);

    //- the wall patch the last cut lost most of because it is thinner than its cells (less than 0.4 of its
    //- area in the mesh, more than half of it on parts thinner than a cell; not a sliver of a patch, under ten
    //- cell faces lost)
    struct missingPart
    {
        word patch;
        scalar share = 1;
        bool lost() const { return patch.size() > 0; }
        bool nearlyAll() const { return lost() && share < 0.1; }
    };
    static missingPart& lastMissingPart();
    //- by patch: the share of its area on parts thinner than the cells there (set by each cut)
    //- and the size of those cells
    static std::vector<scalar>& thinShare();
    static std::vector<scalar>& thinCellSize();
    //- without offset layers: cut parts thinner than a cell against the triangles (as cutThinParts and
    //- recoverSharpEdges yes), for a mesh that lost one
    static bool& keepThinParts();
    //- Has the last mesh lost wall that keeping thin parts brings back? (Not for a sharp edge cut back a little under
    //- offset layers: those rounds have finer cells for it)
    static bool lostThinPart()
    {
        return lastMissingPart().lost() || lastWallDamage().missingBare > 0 || lastWallDamage().holes > 0;
    }
    //- whether a mesh that leaves out part of the wall is to be made again with those parts kept
    static bool mayKeepThinParts(const dictionary& meshDict);
    //- What the calling program makes the mesh again for, and the generator can see long before the mesh is done: wall
    //- that the cut left out (then with keepThinParts), wall that the repair before the layers damaged (then with
    //- keepWallCells). It stops there, and stoppedEarly() of the generator says so. (The layers of a propeller were
    //- made, smoothed, split and repaired three times: twice on a wall that was known to be wrong from the start.)
    struct earlyStops { bool missingWall = false, damagedWall = false; };
    static earlyStops& stopEarly();
    static std::vector<layerRetreat>& layerBareSpots();     // stage 2 (clear: the radius without layers)
    //- the columns of the last mesh that were made by moving their feet along the wall (cutLayerColumns.H), and the
    //- places where that is not done again (within clear): the wall was damaged there. (A column made so is none that
    //- failed, and the rounds do not thin the layers for it: at the edge of a propeller's blade they went round it
    //- to the end, where they had mended the wall in one round before)
    static std::vector<point>& lastMovedColumns();
    static std::vector<layerRetreat>& keepFeetSpots();
    //- the columns of the last mesh that do not fit and whose feet were left where they are for such a place
    static std::vector<layerRetreat>& columnsNotMoved();
    //- the gaps of a layered patch to itself (a bore, a slot): points of the surface and how wide the gap is there
    static std::vector<std::pair<label, scalar>>& ownGaps()
    {
        static std::vector<std::pair<label, scalar>> gaps;
        return gaps;
    }

    //- the walls in gaps too narrow for the layers, as the last octree found them (narrowGaps): triangles of the
    //- surface. They get none, and the layers grow from there by knifeEdgeSlope times the distance along the wall
    struct gapWalls { std::vector<label> triangles; unsigned long long stamp = 0; };
    static gapWalls& bareInGaps();
    //- places with the grid cell size (h) their mesh was made with, for the wall check of a mesh put together
    //- from windows while the octree at hand is another's
    static std::vector<layerRetreat>& wallCheckSizes();
    //- the cell size asked for on each region of the surface (by patchCellSize, localRefinement ..), the largest where
    //- parts of it have others. The octree has finer cells than that where a part is thin or a round added some
    static std::vector<scalar>& sizesAsked()
    {
        static std::vector<scalar> sizes;
        return sizes;
    }
    //- knifeEdgePartFraction as set, or 1 in stage 1
    static scalar partFraction(const dictionary& boundaryLayers);
    //- whether stage 1 would change anything with these settings
    static bool edgeFallbackCanAct(const dictionary& boundaryLayers);

    //- everything the retreat remembers between meshes (nextLayerRetreat)
    struct retreatMemory
    {
        label roundsDone = 0;
        bool afterRound = false;
        std::vector<layerRetreat> spotsBeforeRound;
        std::pair<label, scalar> checkBeforeRound = std::pair<label, scalar>(0, 0);
        std::vector<layerRetreat> bestSpots;
        std::pair<label, scalar> bestCheck = std::pair<label, scalar>(-1, 0);
        label bestRound = -1, bestHigh = -1, bestMissing = -1;
        bool bestDamaged = false;
        bool remaking = false, remade = false;
        label nFailedBeforeRound = -1;
        scalar sumBeforeRound = 0;
        std::vector<layerRetreat> notTheLayers, highBefore, madeLumps;
    };
    static retreatMemory& layerRetreatMemory();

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
        const labelList& targetedPatches, const wallDistanceTest& = {}, bool bareTaper = false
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
        const labelList&, bool keepBoundaryFaces, scalar& finalSkew, const wallDistanceTest&,
        bool bareTaper = false
    );
};

} // End namespace Foam

#endif
