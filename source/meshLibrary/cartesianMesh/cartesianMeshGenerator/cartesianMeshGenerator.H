/*---------------------------------------------------------------------------*\
  =========                 |
  \\      /  F ield         | cfMesh: A library for mesh generation
   \\    /   O peration     |
    \\  /    A nd           | Author: Franjo Juretic (franjo.juretic@c-fields.com)
     \\/     M anipulation  | Copyright (C) Creative Fields, Ltd.
-------------------------------------------------------------------------------
License
    This file is part of cfMesh.

    cfMesh is free software; you can redistribute it and/or modify it
    under the terms of the GNU General Public License as published by the
    Free Software Foundation; either version 3 of the License, or (at your
    option) any later version.

    cfMesh is distributed in the hope that it will be useful, but WITHOUT
    ANY WARRANTY; without even the implied warranty of MERCHANTABILITY or
    FITNESS FOR A PARTICULAR PURPOSE.  See the GNU General Public License
    for more details.

    You should have received a copy of the GNU General Public License
    along with cfMesh.  If not, see <http://www.gnu.org/licenses/>.

Class
    cartesianMeshGenerator

Description
    Creates cartesian mesh from the octree

SourceFiles
    cartesianMeshGenerator.C

\*---------------------------------------------------------------------------*/

#ifndef cartesianMeshGenerator_H
#define cartesianMeshGenerator_H

#include <utility>
#include "polyMeshGen.H"
#include "cutCellMesher.H"
#include "Map.H"
#include "HashSet.H"
#include "boolList.H"
#include "IOdictionary.H"
#include <functional>
#include <vector>
#include <array>
#include <memory>
#include <map>
#include "workflowControls.H"
#include "meshQualityTypes.H"
#include "sourceSymmetryPlanes.H"
//#include "volFields.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{

struct CFMitchOFHardQuality;

// Forward declarations
class triSurf;
class boundaryLayers;
class meshOctree;
class Time;

/*---------------------------------------------------------------------------*\
                           Class cartesianMeshGenerator Declaration
\*---------------------------------------------------------------------------*/

struct missingWall;

class cartesianMeshGenerator
{
    // Private data
        //- reference to Time
        const Time& db_;

        //- pointer to the surface
        const triSurf* surfacePtr_;

        //- pointer to the modified surface
        const triSurf* modSurfacePtr_;

        //- IOdictionary containing information about cell sizes, etc..
        IOdictionary meshDict_;

        // Source pieces for the final named boundary patches, including
        // sharp-edge splits, shared by polygon and stack repairs.
        std::vector<std::vector<label>> surfaceRegionsByPatch() const;

        // Check the actual saved candidate separately from cut-cell retreat.
        void tracePatchArea(const char*) const;
        //- (CFMESH_TRACE_CONTACTS) where the boundary is no closed surface
        void traceContacts(const char*) const;
        //- wall points at one place that parts of the cells there do not share: made one
        label joinCoincidentPoints();
        //- points where cells of the flow touch that share no face there: each group of them gets its own
        //  (alone: not those on an edge of the boundary with other than two faces)
        label separateTouchingPoints(const bool alone);

        //- where two walls touch in a point or along an edge from outside: a small cell there goes to the wall
        //  (edgesOnly: only at edges of the boundary with other than two faces)
        label closePinches(const scalar skewness, const bool edgesOnly = false);

        //- before the layers of a snapped mesh, once they failed: the same two repairs where two walls touch
        //  along an edge. Returns whether the mesh was changed
        bool mendTouchingWallsForLayers();

        //- join strips of wall faces with a skewness above this to the
        //- wall face of the same cell in whose plane they lie
        label joinWallSlivers(const scalar target);

    public:

        //- pairs of wall faces of one cell on the same points, facing each other: both removed
        label removeWallFlaps();

        //- a mesh without cut cells: how far its walls stand from the input. The result goes to the summary and
        //- into cutCellMesher::lastWallDamage(), where the quality loop looks for it
        void measureSnappedWalls(const bool written) const;

        //- does the mesh about to be written follow its surface everywhere (shapeCheck.H)? Into the log and the
        //- summary; it changes nothing
        void checkShape() const;

        //- where a snapped mesh has lost most of a patch, added to the damage of the last measurement
        void findLostPatches() const;

        //- Snapped cells: are these places, more than a few, all but all in corners too narrow for any cell? Finer
        //  cells stand off there as well, and more of them
        bool cornersTooNarrow(const std::vector<cutCellMesher::layerRetreat>& places) const;
        //- mark the sharp edges of a surface that names none, for a snapped mesh
        void markSharpEdges();
        //- the wall points of a snapped mesh that stand off the input surface, back onto it. True: some were moved
        bool mendSnappedWalls();

        //- The points of a snapped wall that had to stay off the surface, once more on the mesh about to be written:
        //- nothing is left that could need the room. No face gets worse than those given
        void wallPointsBackAtLast
        (
            const scalar maxSkew, const scalar maxNonOrtho, const label faceTets, const label nDamaged
        );

        //- boundary faces that lie on another patch of the surface than their own go to that one. True if any did
        bool facesToTheirPatches(const std::vector<label>& found, const std::vector<std::vector<label>>& regions);

        //- neighbouring wall points in one place are moved apart along the
        //- wall, or joined (spreadPoints.H). Whether any were joined
        bool spreadCrowdedPoints();

        //- the wall points where layers end (blNoBlEdgePoints_ and the three
        //- beside it), by their numbers among the boundary points: to be
        //- found again whenever the boundary has changed
        void findLayerBorders();

        //- join points of damaged wall faces that no move takes onto the
        //- surface with a point beside them (wallFolds.H)
        bool joinStandingPoints
        (
            const std::vector<label>& found, const std::vector<std::vector<label>>& regions, const dictionary& cutSettings
        );

        //- a snapped mesh that ends bluntly between two walls at a sharp angle: its last points go on to the edge
        bool drawIntoSharpEdges();

        //- a snapped mesh with cells the mesh check rejects, or a face above the skewness aimed at: the last repair of cut
        //- cells on those, without taking any away at the wall. True if the mesh changed
        //- (onPart: on a part of the mesh, see restOfMesh; the wall is not looked at)
        bool repairSnappedCells
            (const label errors, const scalar skewness, const scalar nonOrtho, const bool toLimit = false, const bool onPart = false);

        //- the settings the mesh is made with
        const dictionary& meshDict() const { return meshDict_; }

    private:


        //- Physical-height walls in the numbering used by final mesh repair.
        labelList finalHeightPatches_;

        //- the piece of the input that each triangle is of, where patches with a ragged border are meshed as one
        //- (raggedPatches.H); empty where none are
        std::vector<label> namedRegion_;
        word nameOfInput(const label region) const;
        void joinRaggedPatches(labelList& cutFrom, labelList& kind);
        void nameFacesAsInput();

        // Source region to written patch after the actual boundary merge.
        HashTable<word> patchDestinations_;

        //- The refinement zones of the user: objectRefinements without those that the rounds add
        dictionary zonesAsked_;
        wordHashSet finalLayerNames_;
        bool bareTaper_ = false;
        std::vector<cutCellMesher::taperTip> taperTips_;

        // Internal surface names belonging to the selected original wall.
        wordList closedWallParts_;


        //- pointer to the octree
        meshOctree* octreePtr_;

        //- the settings the octree was made from (see keepOctree)
        std::string madeFrom_;
        //- the settings the surface was made from: those without objectRefinements
        std::string surfaceFrom_;
        label globalLevel_ = -1;                // (of the octree's largest cells)
        bool madeWithTaper_ = false;            // the octree is finer where layers failed at thin edges

        //- mesh
        polyMeshGen mesh_;
        sourceSymmetryPlanes symmetryPlanes_;

        // Trace only. Exact orientation-independent coordinates survive
        // renumbering. A moved face counts as a different geometry.
        using QuadKey=std::array<scalar,12>;
        std::map<QuadKey,std::string> quadOrigin_;
        // Diagnostic sample. Match a bad panel with a healthy adjacent
        // one and follow uniquely identifying triples of corners.
        using Anchor=std::array<scalar,9>;
        std::map<Anchor,label> quadAnchors_;
        void traceQuads(const char*,const CFMitchOFHardQuality&);

        //- workflow controller
        workflowControls controller_;

        //- BL/BL junction points passed from boundaryLayers to refineBoundaryLayers
        labelHashSet blblJunctionPoints_;
        labelHashSet blblAcuteCornerPoints_;
        boolList blRampSeedPoints_; //- finite ramp seeds from BL+BL+neutral corners
        labelList vtFaceRing_;
        labelHashSet blGapActionPoints_;
        wordList     blGapLoserPatchNames_;

        // Final BL-height scale at simple BL/neutral contacts.
        // Keys are stable mesh-point labels, not boundary-point indices.
        Map<scalar> blNeutralLayerScaleAtMeshPoint_;

        // ========================================================
        // CFMITCH stable macro-BL lineage.
        //
        // Unlike blNeutralEdgePoints_ these are GLOBAL mesh-point
        // labels and therefore survive boundary-point readdressing.
        //
        // base -> top is the exact macro extrusion pair.
        // ========================================================

        labelHashSet blNeutralBaseMeshPoints_;

        Map<label> blNeutralBaseWallPatchAtMeshPoint_;

        Map<label> blMacroTopForBaseMeshPoint_;

        //- layerCellRows: the layer generator's scale of the sheet's
        //- thickness, by the label of the wall point
        Map<scalar> blLayerScaleAtWallPoint_;

        //- of those, the wall points where the scale is only for a sharp
        //- edge between two patches with layers
        labelHashSet blScaledForSharpEdge_;

        //- layer split: the layer cells (by boundary face) that are left
        //- whole because a cell cut from them had a negative volume, and
        //- the number of times the split was made again for it
        Map<label> blSplitKeepWhole_;
        label blSplitAttempt_;

        //- layer split: the cells left whole in the last split that was
        //- valid, whether there was one, and whether that one is final
        Map<label> blSplitLastValid_;
        bool blSplitHadValid_;
        bool blSplitNoMore_;
        bool blSplitPlain_;
        bool blSplitLocal_ = false;
        bool recoveredLocalLayers_ = false;

        //- layer split: per patch name, the number of layers its sheet can
        //- carry (layerCellRows)
        std::map<word, label> blPatchLayerLimit_;

        //- by the number of a boundary face: fewer layers where a gap has no
        //- room for those asked for (layerCellRows)
        Map<label> blFaceLayerLimit_;

        //- the layers are one cell yet, still to be divided: no wall face may be cut and no wall point joined with another
        bool layersWhole_ = false;

        //- BL/no-BL transition edge points (boundary-point indices)
        //- passed from boundaryLayers to post-BL mapper instances
        //- to exclude from generic nearest-surface projection
        labelHashSet blNoBlEdgePoints_;

        //- BL-side patch index per interface point
        //- used for patch-constrained projection instead of global search
        Map<label> blNoBlPointPatch_;

        //- BL/neutral edge points (blade/periodic junctions)
        labelHashSet blNeutralEdgePoints_;

        //- BL-side patch per neutral edge point
        Map<label> blNeutralPointPatch_;

        //- mesh points inside the boundary layer (from refineBoundaryLayers)
        labelLongList blPoints_;

        //- Set when boundary-layer generation failed and was rolled back
        bool blGenerationFailed_ = false;
        label nPointsBeforeBL_;
        scalarField blLayerScale_;

        //- true if optimiseFinalMesh() rejected and rolled back final untangle
        bool finalUntangleRejected_;

        //- the mesh was given up half made: cutCellMesher::stopEarly
        bool stoppedEarly_ = false;

        //- boundary layers are switched off at these mesh points (filled by
        //- generateBoundaryLayersSafely when an attempt's topology fails)
        labelHashSet blRetrySuppressPoints_;

        //- True when optimizer output is improved but still contains
        //  residual negVol cells. Surface re-projection/snap is unsafe,
        //  but BL/refBL may still proceed under its own validation guards.
        bool reprojUnsafe_ = false;
        //- Coarse history label for this mesh at pipeline exit.
        //- Set during optimiseFinalMesh(); read by harness log.
        MeshHistory meshHistory_ = MeshHistory::CleanNatural;
        //- bad pyramid faces from gate2 diagnostic in optimiseFinalMesh()
        //- fed forward to refBoundaryLayers() for pre-refBL seed retraction
        labelHashSet postOptBadFaces_;
        labelHashSet postOptimizerReprojBlockedPts_;

    // Private member functions
        //- trace global bad face indices to boundary-local bfI seed faces
        //- for pre-refBL retraction via forceSingleLayerAtFaces()
        labelHashSet traceToSeedFaces
        (
            const labelHashSet& badFaces,
            const label nRings = 1
        );
        //- create cartesian mesh
        void createCartesianMesh();

        //- prepare mesh surface
        void surfacePreparation();

        //- map mesh to the surface and untangle surface
        void mapMeshToSurface();

        //- capture edges and corners
        void extractPatches();

        //- map points at feature edges and corners
        void mapEdgesAndCorners();

        //- optimise surface mesh
        void optimiseMeshSurface();

        //- add boundary layers
        //- Detect tight proximity/gap regions between BL patches and
        //- suppress BL locally through boundaryLayers::setGapPoints().
        void detectGapPoints(boundaryLayers& bl);
        void detectTripleJunctions(boundaryLayers& bl);
        void snapSurfaceBeforeBLRefinement();

        //- With meshQuality: split boundary faces along sharp convex edges of
        //- layered walls so the layer cells across them differ in width
        label splitFacesAtSharpEdges
        (
            const labelHashSet& excludeCells,
            std::vector<std::pair<label, labelList>>& record
        );

        //- Patches that get boundary layers (meshDict)
        labelHashSet layeredPatches() const;

        //- Crease split + layers; retry without the split, then fall back
        //- to no layers, restoring the mesh after each failure
        void generateBoundaryLayersSafely();

        //- Snapped mesh, layers still one cell thick: where the wall is off the surface and mending does not help, no
        //- layers, made again from the mesh before them
        void withoutLayersWhereWallIsOff();
        void noteWallWithLayers();

        //- how far from such a place there are no layers
        static scalar bareReach(const cutCellMesher::layerRetreat& s) { return Foam::max(3*s.h, 2*s.depth); }

        //- postBLSnap, where the points may be moved
        void snapBeforeLayerSplit();

        //- the layer steps of original cfMesh (boundaryLayerArchitecture
        //- legacy), in cartesianMeshGeneratorLegacyLayers.C
        void legacyGenerateBoundaryLayers();
        void legacyOptimiseFinalMesh();
        void legacyProjectSurfaceAfterBackScaling();
        void legacyRefBoundaryLayers();

        // Pipeline steps called by generateMesh (in order)
        void edgeExtractionStep();
        void meshOptimisationStep();

        void boundaryLayerRefinementStep();
        void finaliseMesh();

        // Stages of finaliseMesh (cartesianMeshGeneratorFinalise.C)
        bool auditFinalAddressing(const word& stage);
        void splitEdgeGeometryPass();
        void validateBeforeRenumber();
        void mergePeriodicFaceFans();
        void renumberAndRenameBoundaries();
        void postRenameNegativeCellRescue();
        void reportLayerCoverage();

        void generateBoundaryLayers();

        //- refine boundary layers
        void refBoundaryLayers();

        //- mesh optimisation
        void optimiseFinalMesh();

        //- the wall points that this took off the walls go back onto them, as far as their cells allow
        void goBackToWall();

        //- The wall points that stayed off the surface then: where they are and where they belong
        std::vector<std::pair<point, point>> leftOffWall_;

        //- the mesh and what the steps of the layers note by its numbers, to go back to; and that before the layers of a
        //- snapped mesh, until they are split
        struct layerState;
        std::shared_ptr<layerState> beforeLayers_;

        //- snapped mesh with layers one cell thick: the centres of the wall faces that have them, once these were looked at
        std::vector<point> layeredWall_;
        bool layeredWallKnown_ = false;

        //- re-project points back on the surface mesh after back-scaling
        void projectSurfaceAfterBackScaling();

        //- replace boundaries
        void replaceBoundaries();

        //- renumber the mesh
        void renumberMesh();
        //- 1 for each cell round those faces, that many rings of them, with whole columns of layer cells and that many more
        std::vector<char> cellsRound(const labelHashSet& failed, const label rings, const label ringsAfter) const;
        //- The local repairs of a large mesh work on the cells round the faces that fail, taken out of it: they mend one
        //- cell in a hundred, and every step numbered and measured all of them.
        struct restOfMesh
        {
            enum { ofRest, ofPart, rimOwnedByRest, rimOwnedByPart };
            pointField points; faceList faces; cellList cells;
            label nPoints = 0, nFaces = 0, nCells = 0, nInternal = 0;
            wordList names, types;
            labelList starts, sizes;
            std::vector<char> in, kind;             // which cells are in the part; what each face is
            std::vector<label> rim;                 // the faces between the part and the rest
        };
        static const char* const rimOfPart;         // name and type of the patch the rim is meanwhile
        std::unique_ptr<restOfMesh> takePart(std::vector<char>&& in);
        bool putPartBack(restOfMesh&, const bool keep = true);
        bool rimFits(const restOfMesh&, std::vector<label>&, std::vector<label>&, const char* after) const;
        //- The part that the repairs of a pass work on (startOnPart), until finishQuality; whether it could be put back
        std::unique_ptr<restOfMesh> rest_;
        bool partFitted_ = true;

        //- generate mesh
        void generateMesh();

        //- Disallow default bitwise copy construct
        cartesianMeshGenerator(const cartesianMeshGenerator&);

        //- Disallow default bitwise assignment
        void operator=(const cartesianMeshGenerator&);

public:

    // Constructors

        //- Construct from time
        cartesianMeshGenerator(const Time&);

        //- Construct, adding objectRefinements on top of those in meshDict
        //- (used by the quality loop; meshDict on disk is not modified)
        cartesianMeshGenerator(const Time&, const dictionary& extraRefinements);
        cartesianMeshGenerator
        (
            const Time&, const dictionary&, bool allowLocalRepair, bool standardSheet = false
        );

    // Destructor

        ~cartesianMeshGenerator();


    // Member Functions

        //- A face whose OpenFOAM skewness exceeds a threshold
        struct skewSite
        {
            label face;
            point centre;
            scalar cellSize;
            scalar skewness;
            bool contact = false;
        };

        const sourceSymmetryPlanes& symmetryPlanes() const { return symmetryPlanes_; }
        void constrainSymmetryPlanes(const bool exact = false) { symmetryPlanes_.apply(mesh_, exact); }

        //- Total cell volume and face count of every boundary patch, used to
        //- check that a remeshing pass still covers the whole domain
        void domainSummary(scalar& volume, labelList& patchSizes) const;

        //- Per-patch area fractions and area-weighted first-height quantiles.
        //  The final written-mesh layer report remains authoritative.
        struct sheetPatch
        {
            word name;
            scalar area=0, covered=0, full=0, overCap=0;
            scalar h05=0, h50=0, h95=0;
        };
        std::vector<sheetPatch> sheetPatches() const;

        //- Whether a mesher that goes leaves its surface and octree to the next one with the same settings
        static void keepOctree(const bool yes);

        //- the number of cells of the mesh as it stands
        label nCells() const { return mesh_.cells().size(); }
        label nBoundaryFaces() const { return mesh_.faces().size() - mesh_.nInternalFaces(); }

        //- the mesh was given up half made, for the next one (cutCellMesher::stopEarly)
        bool stoppedEarly() const { return stoppedEarly_; }

        //- is it a large mesh with offset layers that lacks its wall in a few places only? The rounds make those again
        bool fewPlacesLost() const;

        //- Cut cells: has the wall a few damaged faces, such as the repair leaves where it takes a cell out? (A few: a
        //  hundred, or one in five hundred of the boundary faces of a larger mesh. More than that: a part thinner than
        //  its cells along its length, a sharp trailing edge. Nor at a hole in the input surface, which the mesh
        //  closes somewhere.)
        bool fewDamagedWalls(const cutCellMesher::wallDamage& damage) const
        {
            return damage.faces && damage.faces <= max(label(100), nBoundaryFaces()/500)
                && distanceToOpenSeam(damage.at) >= 2*damage.farthest;
        }

        //- the mesh as it stands, or what of it belongs to a window (cutCellMesher::takePiece)
        std::shared_ptr<cutCellMesher::meshPiece> piece(const cutCellMesher::remeshWindow* w) const
        {
            return cutCellMesher::takePiece(mesh_, w);
        }

        //- in place of the window's mesh the whole one, put together from the last whole mesh and the windows
        //- made since, and checked as a mesh just made is; false, and nothing changed, where they do not meet
        bool spliceWindows
        (
            cutCellMesher::meshPiece& whole,
            const std::vector<std::shared_ptr<cutCellMesher::meshPiece>>& windows
        );

        //- the share of its cells for which a point of the cell is taken (a sample of them)
        template<class Take>
        scalar shareOfCells(const Take& take) const
        {
            const cellListPMG& cells = mesh_.cells();
            const faceListPMG& faces = mesh_.faces();
            const pointFieldPMG& points = mesh_.points();
            const label step = max(label(1), label(cells.size()/100000));
            label n = 0, taken = 0;
            for( label c = 0; c < label(cells.size()); c += step, ++n )
                if( cells[c].size() && take(points[faces[cells[c][0]][0]]) ) ++taken;
            return n ? scalar(taken)/n : scalar(0);
        }

        //- Widest gap along open seams of the input surface (edges with only
        //- one triangle), 0 for a closed surface. The octree must not be
        //- refined to cells this small, or the outside region leaks inside.
        scalar surfaceGapSize() const;

        //- Distance from a point to the nearest open seam of the input
        //- surface (GREAT for a closed surface)
        scalar distanceToOpenSeam(const point&) const;

        //- Size of the octree cell a point lies in: the size of the cells the
        //- mesh was made from there, whatever layers or cuts made of them
        //- (0 where it is not known)
        scalar octreeCellSizeAt(const point&) const;

        //- the middle height of the cells on the wall, for each patch of the surface (and without a name: of them all)
        std::map<word, scalar> wallCellHeights() const;

        //- Move interior points around faces above the given skewness
        //- (skewnessSmoother). Undone if any validity measure worsens.
        //- Returns the number of points moved.
        label reduceSkewness(const scalar threshold, const label maxSweeps = 20);

        //- the damaged wall faces and the open cells after a step (CFMESH_TRACE_WALLS)
        void traceWalls(const char* stage) const;
        void tracePlace(const char* stage) const;
        void traceCrowded(const char* stage) const;
        void traceFlat(const char* stage) const;

        //- Negative cells + inverted face pyramids + faces at >= 90 degrees
        //- non-orthogonality, as checkMesh counts them
        label hardErrorCount() const;

        //- Cell not closed, as checkMesh judges it (openness > 1e-6)
        bool cellIsOpen(const label cellI) const;
        static bool cellIsOpen(const polyMeshGen& mesh, const label cellI);

        //- Cells of the mesh that are open (cellIsOpen)
        label openCellCount() const;

        //- Maximum face skewness, as checkMesh computes it
        scalar maxSkewness() const;

        //- False if layers were requested but could not be generated
        bool recoveredLocalLayers() const { return recoveredLocalLayers_; }
        bool hasBoundaryLayers() const { return !blGenerationFailed_; }

        //- Snapped mesh: whether there are layers to leave out at the places of this round of sheetBareSpots
        bool layersAtBareSpots(const label round) const;

        //- Faces failing OpenFOAM's face-tet decomposition test (checkMesh
        //- -allGeometry). Thin layer cells next to warped faces fail the
        //- shared base-point test; splitting such a face into a triangle fan
        //- around its average point fixes it. Kept only if the failures drop
        //- and nothing else gets worse. Returns faces split.
        //- 'last': the repair after the cut-cell repair, which also takes
        //- the thin faces, looks for the fan point off the face's normal
        //- line, and keeps each cell's largest angle and skewness within
        //- what the mesh already has. 'alone' (with 'last'): a second
        //- round over the faces still failing, each split around the first
        //- point (by margin) whose split alone leaves its cells no worse.
        label repairFaceTets
        (
            const scalar targetSkewness,
            const bool last = false,
            const bool alone = false,
            const CFMitchOFHardQuality* measured = nullptr
        );

        //- Faces failing the face-tet test
        label faceTetFailures() const;


        //- Thin layer cells bent along a fold (their centre lies outside the
        //- cell, so no face triangulation passes the face-tet test): split
        //- each such column, wall to core, into two prisms along the wall
        //- face's fold diagonal. No point moves. Columns next to a new
        //- problem are left whole. Returns columns split.
        //- skewMode: columns next to faces above the skewness target instead
        //- (e.g. where blade and hub layers meet); each column's diagonal is
        //- the one that lowers the local skewness most, tried locally. Layer
        //- heights, and so the wall distance of the first cells, are kept.
        label splitFoldedColumns
        (
            const scalar targetSkewness,
            const bool skewMode = false
        );

        struct topologyStats
        {
            label tested = 0, divided = 0, joined = 0, contracted = 0, groups = 0;
            label initial = 0;
            label stackTrials = 0, stacks = 0, stackCells = 0, sectors = 0;
            label stackFaces = 0, panelStacks = 0, stackStarts = 0;
            label separatedEdges = 0, neighbourStarts = 0, columnRepairs = 0, columnCells = 0;
            label pairedJoins = 0, retiledFaces = 0, optimizedFaces = 0;
            label collapsedColumns = 0, restoredColumns = 0, restoredLayers = 0, restoredFaces = 0;
            label irregularStarts = 0, irregularFits = 0, adjustedWallPoints = 0;
            label irregularPanels = 0, irregularRegions = 0, irregularWalls = 0;
            label irregularJoins = 0, balancedPanels = 0, thickenedFaces = 0;
            label slideFits = 0, panelFlips = 0, cavityGroups = 0;
            label cavityTrials = 0, weldedEdges = 0, flatTriangles = 0, planePoints = 0;
            label straightPoints = 0, straightRepairs = 0;
            label adaptiveColumns = 0, refills = 0, refillCells = 0, refillFaces = 0, refillTrials = 0;
            label clearanceSites = 0, clearanceTargets = 0, wallTargetsMissed = 0;
            label coupledFits = 0, coupledPoints = 0, wallSplits = 0;
            label jointTrials = 0, jointRepairs = 0, jointWalls = 0;
            label regionalTrials = 0, regionalRepairs = 0, regionalBands = 0, regionalFaces = 0;
            label surfaceSites = 0, surfaceTrials = 0, surfaceRepairs = 0;
            label rowTrials = 0, regrownRows = 0, rowPoints = 0;
            label hybridTrials = 0, hybridRepairs = 0, hybridPyramids = 0, hybridTets = 0, hybridFaces = 0;
            label sourceSites = 0, sourceNoCut = 0;
            label sourceLayouts = 0, sourceShape = 0;
            label sourceDistance = 0, sourceClearance = 0;
            label sourceFits = 0, sourceCreases = 0;
            label sourceHubs = 0, foldedCandidates = 0;
            label foldedCaps = 0, sharedStrips = 0;
            label sharedCandidates = 0, sharedTrials = 0;
            label sharedFanTrials = 0, sharedFanRepairs = 0;
            label sharedRepairedFaces = 0, sharedWorkers = 0;
            label sharedRejectSurface = 0, sharedRejectCells = 0;
            label sharedStaggeredCandidates = 0, sharedStaggered = 0;
            label chainCandidates = 0, chainTrials = 0, chainRepairs = 0;
            label chainRepairedFaces = 0, chainStaggered = 0;
            label chainRejectSurface = 0, chainRejectCells = 0, chainWorkers = 0;
            label frontCandidates = 0, frontTrials = 0, frontRepairs = 0;
            label frontRepairedFaces = 0, frontMaxColumns = 0, frontColumns = 0;
            label frontDoubleTrials = 0, frontDoubleRepairs = 0, frontSurfaceFits = 0;
            label frontWorkers = 0, frontRejectSurface = 0, frontRejectCells = 0;
            label volumeRejectedSurface = 0, volumeRejectedShellError = 0;
            label volumeRejectedVolumeError = 0, volumeRejectedInvalid = 0;
            label volumeRejectedFaceTet = 0, volumeRejectedWeight = 0;
            label volumeRejectedAngle = 0, volumeRejectedSkew = 0;
            label volumeRejectedDepth = 0;
            label volumeSites = 0, volumeTrials = 0, volumeRepairs = 0;
            label volumeCells = 0, volumeFaces = 0, volumeCrossings = 0;
            label unequalBands = 0, coreSites = 0, coreTrials = 0;
            label coreRepairs = 0, coreCells = 0, coreFaces = 0;
            label jointInterfaces = 0, jointPoints = 0, jointMovedRepairs = 0;
            label jointMovedWalls = 0, deepWallOffsets = 0;
            label multiTrials = 0, multiRefills = 0, multiParents = 0, multiCells = 0, multiFaces = 0;
            double maxSpacingRatio = 0, irregularSeconds = 0;
            double restoreSeconds = 0;
            double neighbourSeconds = 0;
            double stackSeconds = 0;
            double seconds = 0;
        };

        //- Everything the quality loop ranks a pass by, from one whole-mesh
        //- evaluation: faces above the target (with local size), maximum
        //- skewness, regular checkMesh errors (negative cells, inverted
        //- pyramids, faces >= 90 deg, open cells) and face-tet failures
        struct passQuality
        {
            topologyStats topology;
            std::vector<point> contactSites;
            label badLinks = -1;               // -1 when not measured in this pass
            bool tetAtJunction = false;
            std::vector<point> tetSites;       // small residual regions only
            std::vector<skewSite> sites;        // faces above the skewness target
            std::vector<skewSite> errorSites;   // inverted pyramids, faces at >= 90
                                                // degrees, faces of negative cells
            std::vector<skewSite> squashedSites;    // faces without area that the last step will not get rid of
            scalar maxSkew = 0;
            scalar maxNonOrtho = 0;
            label errors = 0;
            label faceTets = 0;
            // internal faces between cells of very different size across the
            // face: the nearer cell centre under a twentieth of the way from
            // one centre to the other (the mesh check's interpolation weight
            // under 0.05), and the smallest such weight
            label lowWeightFaces = 0;
            scalar minWeight = 0.5;
        };
        passQuality evaluatePass(const scalar targetSkewness) const;
        // Rebuild only the remaining failing face neighbourhoods in 3D.
        topologyStats reconstructLocalTopology(const labelHashSet&, scalar targetSkewness);
        // Conforming retessellation through all matching layers and the
        // two end transitions. Run only on residual defects in 3D.
        void restoreCollapsedColumns(const labelHashSet&, scalar, topologyStats&);
        bool refillCavities(const labelHashSet&, scalar, topologyStats&);
        bool regenerateLayers(const labelHashSet&, scalar, topologyStats&);
        void rebuildLayerStacks(const labelHashSet&, scalar, topologyStats&);
        // Repair coupled cell stars before verifying the entire wall.
        label separateBoundarySectors(scalar target);
        bool rebuildIrregularRegions(const labelHashSet&, scalar, topologyStats&);
        bool straightenSymmetryRows(const labelHashSet&, scalar, topologyStats&);
        bool repairProjectedSeams(const labelHashSet&, scalar, topologyStats&);
        bool constrainedRepair(const labelHashSet&, scalar, topologyStats&);
        bool trimStraightEdges(const labelHashSet&, scalar, topologyStats&);
        bool rebuildNeighbours(const labelHashSet&, scalar, topologyStats&);

        static label refitRescuedCells(polyMeshGen&, const labelHashSet&, scalar);
        static label finishValidityRepair(polyMeshGen&, scalar);
        passQuality finishQuality(const scalar targetSkewness);

        //- A large snapped mesh: from here to finishQuality the mesh is the cells round the faces that fail (see restOfMesh).
        //- False: too many of them, or none; the mesh is the whole one
        bool startOnPart(const scalar targetSkewness);
        //- Whether finishQuality could put the part back. If not, the mesh is the whole one as it was at startOnPart
        bool partFitted() const { return partFitted_; }
        //- The whole mesh as it was at startOnPart (after an exception)
        void leavePart();
        passQuality passFromQuality(const CFMitchOFHardQuality&) const;
        label relaxWarpedCaps(labelHashSet&, const scalar targetSkewness);

        //- Cut cells only: the local repair of faces that would fail
        //- checkMesh, run again after the quality loop's own repairs (they
        //- can re-break a cut mesh). Returns whether the mesh changed.
        bool cutCellFinalRepair(const bool last = false);

        //- Cut cells with sheet layers: that repair, and the one of the wall, before the layers stand on it
        //  (false: it left wall damaged that the next mesh is to do without, cutCellMesher::stopEarly)
        bool repairBeforeLayers();

        //- Cut cells: does the cut leave out part of the wall, for which the mesh is to be made again?
        //- how many of the places where wall is missing lie on walls without offset layers
        label placesWithoutLayers(const missingWall& found) const;
        bool cutLeftOutWall() const;

        //- moves the points of the wall faces given, dents up to a cell deep in the wall of cut cells, back onto the
        //- input surface. before: where they were
        bool mendDamagedWalls
        (
            const std::function<void()>& check, const std::vector<std::vector<label>>& regions,
            const dictionary& cutSettings, const size_t nSpots, const bool last
        );
        //- wall faces that checkMesh rejects because one of their points stands out like a spike: that point goes back
        //- between its neighbours, on the surface. How many points moved
        label flattenWallSpikes(const labelHashSet& bad);

        bool mendWallDents
        (
            const std::vector<label>& found,
            const std::vector<std::vector<label>>& regions, const dictionary& cutSettings,
            std::vector<std::pair<label, point>>& before, const bool atOnce = false
        );

        //- Snapped mesh, layers still one cell thick: the wall points that could not go back one by one go back all at
        //- once, and the cells beside them are untangled. Kept where it is better for that. In steps: a part of the way at a
        //- time, the cells untangled after each
        bool settleWall(const std::vector<std::vector<label>>& regions, const dictionary& cutSettings, const label nSteps);

        //- Parts of the mesh that share no cell: each of them alone, its cells with an error put right by small moves of their
        //- points (cellPolish). Gives the points of each part that moved, with where they were
        std::vector<std::unordered_map<label, point>> polishParts
        (
            const std::vector<labelHashSet>& parts, const std::vector<std::vector<label>>& regions, const scalar skewness, std::vector<label>& left
        );

        //- These cells of a snapped mesh, a few here and there: put right by small moves of their points where that works.
        //- True if none of them has an error left
        bool polishCells(const labelHashSet& bad, const scalar skewness);

        //- Validity and quality counts over a set of cells and their faces
        //- (OpenFOAM formulas), for checking a repair only where it acted
        struct regionQuality
        {
            label negativeCells = 0;
            label pyramidFaces = 0;     // faces with an inverted pyramid
            label errorNonOrth = 0;     // faces at >= 90 degrees
            label severeNonOrth = 0;    // faces above 70 degrees
            label aboveTarget = 0;      // faces above the skewness target
            scalar maxSkew = 0;
            scalar maxNonOrtho = 0;     // degrees
            label faceTets = 0;         // faces failing the face-tet test
            label openCells = 0;

            //- No count that matters for validity is higher than in 'b', and
            //- skewness does not rise above max(b, target)
            bool noWorseThan(const regionQuality& b, const scalar target) const
            {
                return negativeCells <= b.negativeCells
                    && pyramidFaces <= b.pyramidFaces
                    && errorNonOrth <= b.errorNonOrth
                    && severeNonOrth <= b.severeNonOrth
                    && aboveTarget <= b.aboveTarget
                    && openCells <= b.openCells
                    && maxSkew <= Foam::max(b.maxSkew, target) + 1e-9;
            }
        };
        // Extra measurements for local point trials. Volumes follow the
        // order of the same incident cell set before and after each trial.
        struct trialMetrics
        {
            labelHashSet bad;
            scalarField volumes, weights;
            scalar minWeight = 0.5;
            label lowWeights = 0;
        };
        regionQuality evaluateRegion
        (
            const labelHashSet& cells,
            const scalar targetSkewness,
            std::map<label, regionQuality>* perCell = nullptr,
            trialMetrics* trial = nullptr
        ) const;
        //- The same in another mesh: a part of this one where a change is tried
        static regionQuality evaluateRegion
        (
            const polyMeshGen& mesh,
            const labelHashSet& cells,
            const scalar targetSkewness,
            std::map<label, regionQuality>* perCell = nullptr,
            trialMetrics* trial = nullptr
        );

        //- Skew sites from an evaluation that collected fan data
        std::vector<skewSite> sitesFrom(const CFMitchOFHardQuality&) const;

        //- Faces above the given skewness, with the local cell size there
        std::vector<skewSite> skewSites(const scalar threshold) const;

        // Check the selected closed bodies and prepare local boxes for a bounded retry.
        bool assessClosedWall
        (
            const word& region, scalar tolerance, label attempt, scalar minimumSize,
            dictionary& boxes, HashTable<word>& protectedPatches
        ) const;

        //- First required input wall whose written destination has no faces
        word missingRequiredCutWall() const;

        //- Where patches without a face in the mesh meet those that have some: finer cells may open the way there
        void borderOfEmptyPatches(std::vector<cutCellMesher::wallDamage::finer>& places) const;

        //- Write the mesh
        void writeMesh();
};


// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace Foam

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

#endif

// ************************************************************************* //
