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

#include "polyMeshGen.H"
#include "Map.H"
#include "HashSet.H"
#include "boolList.H"
#include "IOdictionary.H"
#include <vector>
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

        //- Physical-height walls in the numbering used by final mesh repair.
        labelList finalHeightPatches_;

        // Source region to written patch after the actual boundary merge.
        HashTable<word> cutPatchDestinations_;

        // Internal surface names belonging to the selected original wall.
        wordList closedWallParts_;


        //- pointer to the octree
        meshOctree* octreePtr_;

        //- mesh
        polyMeshGen mesh_;
        sourceSymmetryPlanes symmetryPlanes_;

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

        //- boundary layers are switched off at these mesh points (filled by
        //- generateBoundaryLayersSafely when an attempt's topology fails)
        labelHashSet blRetrySuppressPoints_;

        //- True when optimizer output is improved but still contains
        //  residual negVol cells. Surface re-projection/snap is unsafe,
        //  but BL/refBL may still proceed under its own validation guards.
        bool reprojUnsafe_;
        //- Coarse history label for this mesh at pipeline exit.
        //- Set during optimiseFinalMesh(); read by harness log.
        MeshHistory meshHistory_;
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

        //- re-project points back on the surface mesh after back-scaling
        void projectSurfaceAfterBackScaling();

        //- replace boundaries
        void replaceBoundaries();

        //- renumber the mesh
        void renumberMesh();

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
        cartesianMeshGenerator(const Time&, const dictionary&, bool allowLocalRepair);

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
        };

        const sourceSymmetryPlanes& symmetryPlanes() const { return symmetryPlanes_; }
        void constrainSymmetryPlanes() { symmetryPlanes_.apply(mesh_); }

        //- Total cell volume and face count of every boundary patch, used to
        //- check that a remeshing pass still covers the whole domain
        void domainSummary(scalar& volume, labelList& patchSizes) const;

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

        //- Move interior points around faces above the given skewness
        //- (skewnessSmoother). Undone if any validity measure worsens.
        //- Returns the number of points moved.
        label reduceSkewness(const scalar threshold, const label maxSweeps = 20);

        //- Negative cells + inverted face pyramids + faces at >= 90 degrees
        //- non-orthogonality, as checkMesh counts them
        label hardErrorCount() const;

        //- Cell not closed, as checkMesh judges it (openness > 1e-6)
        bool cellIsOpen(const label cellI) const;

        //- Maximum face skewness, as checkMesh computes it
        scalar maxSkewness() const;

        //- False if layers were requested but could not be generated
        bool recoveredLocalLayers() const { return recoveredLocalLayers_; }
        bool hasBoundaryLayers() const { return !blGenerationFailed_; }

        //- Faces failing OpenFOAM's face-tet decomposition test (checkMesh
        //- -allGeometry). Thin layer cells next to warped faces fail the
        //- shared base-point test; splitting such a face into a triangle fan
        //- around its average point fixes it. Kept only if the failures drop
        //- and nothing else gets worse. Returns faces split.
        label repairFaceTets(const scalar targetSkewness);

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

        //- Everything the quality loop ranks a pass by, from one whole-mesh
        //- evaluation: faces above the target (with local size), maximum
        //- skewness, regular checkMesh errors (negative cells, inverted
        //- pyramids, faces >= 90 deg, open cells) and face-tet failures
        struct passQuality
        {
            std::vector<skewSite> sites;        // faces above the skewness target
            std::vector<skewSite> errorSites;   // inverted pyramids, faces at >= 90
                                                // degrees, faces of negative cells
            scalar maxSkew = 0;
            scalar maxNonOrtho = 0;
            label errors = 0;
            label faceTets = 0;
        };
        passQuality evaluatePass(const scalar targetSkewness) const;

        //- Cut cells only: the local repair of faces that would fail
        //- checkMesh, run again after the quality loop's own repairs (they
        //- can re-break a cut mesh). Returns whether the mesh changed.
        bool cutCellFinalRepair();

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
        regionQuality evaluateRegion
        (
            const labelHashSet& cells,
            const scalar targetSkewness,
            std::map<label, regionQuality>* perCell = nullptr
        ) const;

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

        //- Write the mesh
        void writeMesh() const;
};


// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace Foam

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

#endif

// ************************************************************************* //
