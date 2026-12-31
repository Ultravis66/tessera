/*---------------------------------------------------------------------------*\
  Tessera: a cartesian mesher for OpenFOAM, based on cfMesh
  Copyright (C) 2026 Mitchell Stolk
  SPDX-License-Identifier: GPL-3.0-or-later
  This file is part of Tessera, free software under the GNU General Public
  License version 3 or (at your option) any later version: see COPYING.
\*---------------------------------------------------------------------------*/

/*---------------------------------------------------------------------------*\
    The data the stages of cutCellMesher::cut() hand on to each other.

    cut() runs its stages in order (cutSurfaceData.H, cutDistanceField.H, ...);
    each stage is a private member function of cutCellMesher that takes the data
    it reads (const) and the data it changes or fills as these structs, and
    opens with references to the parts it uses, so the stage body reads as it
    did when the stages were fragments of one long function. The queries that
    several stages ask (the signed distance to the surface, the distance to the
    layers' outer edge, the knife edges near a point, the splitting of a cut
    face) are member functions of the struct that holds their data.

    Included by cutCellMesher.C only.
\*---------------------------------------------------------------------------*/

//- what is known of the surface: orientation, normals, flat patches, the
//- flat boundaries cut exactly by their plane, the offset layers per patch,
//- walls facing each other across a gap, and the sharp edges the layers
//- treat apart. Filled by cutSurfaceData.H and cutDistanceField.H.
struct cutCellMesher::surfaceData
{
    // the mesher's octree and surface (under the names the queries use)
    const meshOctree& octree_;
    // the octree's cubes kept for its nearest-triangle searches while the
    // cut is made (the octree does not change meanwhile; the same results)
    const meshOctreeSearchTreeScope searchTree_;
    const triSurf& surf;
    const pointField& sp;
    // the surface's edges by number: those of each triangle (its side k: corner k to corner k + 1), and
    // the triangles at each, ascending
    const VRWGraph& triEdges;
    const VRWGraph& edgeTris;
    const label nTri;
    const label nSurfPatches;
    const scalar layerEdgeSlope_;
    const scalar layerRimClear_;

    // ---- orientation: per triangle its flip against its piece (connected
    // across shared edges) and its piece; per piece whether it is closed and
    // its orientation (into the domain)
    std::vector<scalar> triFlip;
    std::vector<label> triComp;
    label nComp = 0, nTriFlipped = 0;
    std::vector<char> compClosed;                   // per piece: every edge is shared by exactly two triangles
    std::vector<scalar> compOrient;

    // ---- flat boundaries cut exactly by their plane: their triangles take
    // no part in the distance field
    std::vector<char> clipTri;
    boolList cutRegion;                             // the patches in the distance field
    label nClipPlanes = 0;
    bool taperAtPlane = false;  // continue a recovered taper through the symmetry cut
    std::unordered_set<unsigned long long> seamEdge;      // edges where the distance field's surface stops at such a boundary
    std::vector<char> seamVertex;
    std::vector<char> clipRegion;
    std::vector<vector> clipNormal;                 // into the domain
    // a sharp edge of the walls that ends on such an edge (in the vertex this
    // is stored for): its two triangles t1, t2 and, for each, the direction
    // in its plane, square to the edge, that leads across the edge away from
    // the triangle
    struct seamWedge { label t1, t2; vector m1, m2; };
    std::unordered_map<label, seamWedge> seamWedges;
    scalar surfSize = 0;
    scalar clipTol = 0;

    // ---- normals: face, angle-weighted vertex, edge pseudo-normals (per edge
    // of the surface; enHas: it has a triangle that is in the distance field)
    std::vector<vector> fn;
    std::vector<vector> vn;
    std::vector<vector> en;
    std::vector<char> enHas;

    // ---- bodies that overlap (set up in cutDistanceField.H)
    bool hiddenActive = false;
    std::vector<char> maybeHidden;                  // per triangle: inside the box of another body
    std::vector<char> compBody;                     // per piece: a closed body
    // closed bodies that stick out through the closed piece of the surface
    // that encloses the domain (found in cutSurfaceData.H at flat boundaries
    // cut by their plane, the others in cutDistanceField.H)
    std::vector<char> compKind;                     // per piece, by the patch types meshDict gives: 2 all its patches are walls, 1 some are not, 0 a type is not given
    //- do the patch types alone say that piece c is a body and piece e the boundary of the domain?
    bool bodyByTypes(const label c, const label e) const
    {
        return c < label(compKind.size()) && e < label(compKind.size()) && compKind[c] == 2 && compKind[e] == 1;
    }
    std::vector<label> compEnclosure;               // per piece: the enclosing piece such a body sticks out through, or -1
    label nThroughBodies = 0;
    boolList pastRegion;                            // per patch: all of it on such bodies and past the boundary of the domain
    // the solid angle one piece's triangles fill as seen from a point: a tree
    // over the triangles, a far group of them counted as one dipole
    struct pieceWindingTree
    {
        struct node { point c; scalar r2; vector dipole; label first, last, left, right; };
        std::vector<node> nodes;
        std::vector<label> order;
    };
    std::vector<std::shared_ptr<const pieceWindingTree>> compWind;  // per piece: built for those bodies and enclosing pieces
    //- the trees made so far of the pieces of this surface, for the next mesh of it
    static std::vector<std::shared_ptr<const pieceWindingTree>>& keptWind()
    {
        static std::vector<std::shared_ptr<const pieceWindingTree>> kept;
        return kept;
    }
    std::vector<std::vector<label>> compTris;
    std::vector<point> compMin, compMax;

    // ---- offset layers per patch
    bool offsetLayers = false;
    boolList layeredRegion;
    std::vector<scalar> thick;
    scalar maxThick = 0;

    // ---- surface patches that lie in one plane: a point of the patch, its
    // unit normal, how far its corners lie off the plane
    std::vector<char> flatRegion;
    std::vector<point> flatPoint;
    std::vector<vector> flatNormal;
    std::vector<scalar> flatResidual;

    // ---- layers in a gap: the walls each layered patch keeps clear of
    scalar gapKappa = 0;
    boolList gapPartner;
    boolList gapFacing;      // gapPartner, and flat patches inside the domain whatever their type (gap detection only)
    std::vector<boolList> keepClear;
    std::vector<char> hasKeepClear;

    // ---- layers at a knife edge. Round a sharp convex edge of a layered
    // wall (a trailing edge, a thin blade's edge, the corners of a blunt
    // base) the layers' outer edge is an arc of radius T while the wall
    // under it is a line: where T is large against the cells the columns
    // there have a wall face that is a small part of their outer face, are
    // refused as pinched and made as single cells the height of the whole
    // stack (NACA 0012 with 22 layers: every wall cell of the last 2 % of
    // the chord). So the stack thins towards such an edge: at a foot the
    // distance dE from the edge the thickness is at most
    // knifeEdgeThickness x (cell size at the edge) + knifeEdgeSlope x dE.
    // The edges (found once the surface is oriented, cutDistanceField.H)
    // are kept as segments in a hash grid of the size of the reach, each
    // with the normals of its two walls (into the flow) and the direction
    // midway between the walls, away from the solid (the columns use them:
    // a hair that stands on such an edge must leave it where both walls
    // see it, cutLayerColumns.H).
    std::vector<point> keA, keB;
    std::vector<vector> keN1, keN2, keOut;
    // Sharp concave edges between two layered walls (a step, a junction
    // without fillet): the ends, the unit normal of the plane midway between
    // the walls (through the edge), the direction in that plane into the
    // flow, the cell size there, the layer thickness, and the line an edge
    // belongs to (edges that continue each other). See cutLayerFans.H.
    std::vector<point> ceA, ceB;
    std::vector<vector> ceMid, ceOut;
    std::vector<scalar> ceH, ceThick;
    std::vector<label> ceVa, ceVb, ceLine;
    std::unordered_map<unsigned long long, std::vector<label>> ceGrid;
    scalar ceCell = 0;
    point ceOrigin = vector::zero;
    // for the fans (cutLayerFans.H): the directions that run from the edge
    // into each wall, the direction across the middle of the fan, whether
    // the fan is wide enough for a ray in its middle; and the edges joined
    // into lines: the line of each, where it starts along it, and which way
    // round it runs (lineLength: of a closed line, else 0)
    std::vector<vector> keS1, keS2, keMid;
    // (keFan: the edge runs along a grid direction, so the points of the
    // layers' outer edge round it lie in grid planes across it and the hairs
    // of each plane meet in one point of the edge: only there is a fan made.
    // Round an oblique or curved edge the feet of a wedge's hairs lie apart
    // along the edge, and its cells next to the edge are needles sheared
    // along it: 240 faces over 70 degrees on a wedge at 17 degrees to the
    // grid, 6 without fans.)
    std::vector<char> keBisect, keFlip, keFan;
    std::vector<label> keVa, keVb, keLine;
    std::vector<scalar> keT0, keLineLength;
    // for fans round edges that do not run along the grid (keFan 2): the
    // cell size at each edge, and for each line its whole length and the
    // spacing of the planes across it that divide its fan into blocks
    std::vector<scalar> keH, keLineTotal, keLineStep;
    std::vector<scalar> keThick;        // the layer thickness asked for at each edge (the thicker of its two walls)
    // whether a line begins / ends in a corner, where other sharp edges
    // meet it (its fan then ends at a plane across the edge there)
    std::vector<char> keLineCorner0, keLineCorner1;
    // the edges of each line in order, and the point of a line at a place along it
    std::vector<std::vector<label>> keLineEdges;
    // the fan as an angle: it turns about keAxis (along the edge) from the
    // normal of wall 1 by kePhi to the normal of wall 2; keBands: the
    // number of bands of at most 45 degrees a fan in blocks is divided
    // into (a block of thin layers that turns further does not see its own
    // centre from the ends of its inner faces)
    std::vector<vector> keAxis;
    std::vector<scalar> kePhi;
    std::vector<label> keBands;
    // For the fans in blocks along a line of several edges (a curved
    // sharp edge on a faceted surface): the normals of the two walls and
    // the direction of the line at the two ends of each edge, each the
    // mean with the next edge of the line, and the number of bands of the
    // whole line. Between them the frame of the fan is interpolated, so a
    // ray is one smooth surface along the line. (With each edge's own
    // normals a ray jumps by several degrees from edge to edge, and the
    // side of a block along it is not convex: 95 of 149 blocks of a lens
    // with a rim of 72 edges failed for that.)
    std::vector<vector> keN1a, keN1b, keN2a, keN2b, keAxA, keAxB;
    // the next edge of its line at each end of an edge, where the line turns there (-1: the line ends,
    // or goes on straight): the plane across the line at such a vertex halves the turn (fanShare)
    std::vector<label> keTurnA, keTurnB;
    // the length of each edge along its line, as the places along the line count it: its own length, or on
    // a fan in blocks whose line turns, stretched so that the vertices where the line turns lie at whole steps
    std::vector<scalar> keLen;
    std::vector<label> keLineBands;
    std::vector<scalar> keTmin;
    // Edges of a protected taper with a physical end wall, and the
    // corresponding taperTips_ index at each end vertex of the surface.
    std::vector<label> tipFans;
    std::unordered_map<label, label> tipAtVertex;
    // Maximum stack at surface vertices on the taper of a thin part.
    std::vector<scalar> partCap;
    scalar partLimit(const point& foot, const label tri, const scalar T) const;
    bool keLimit = false;
    std::unordered_map<unsigned long long, std::vector<label>> keGrid;
    scalar keCell = 0;
    point keOrigin = vector::zero;

    explicit surfaceData(const cutCellMesher& mesher);

    // ---- queries (cutSurfaceData.H)
    //- the face, vertex and edge normals (again after the orientation changes)
    void buildNormals();
    //- the pseudo-normal of a triangle's face (0), edge (1-3) or vertex (4-6)
    vector pseudoNormal(const label t, const label feature) const;
    //- is that feature on the edge where the distance field's surface stops
    //- at an exactly cut flat boundary?
    bool seamFeature(const label tri, const label feature) const;
    //- where a sharp edge of the walls ends in that feature: the distance of
    //- x to the two walls of the edge continued past its end (only: to those
    //- of these patches), whether x is in the flow by them, and the direction
    //- in which the signed distance grows
    bool seamWedgeAt(const label tri, const label feature, const point& x, const boolList* only,
                     scalar& d, bool& fluid, vector* grad = nullptr) const;
    //- is x inside a closed body other than piece own (or, next to a body
    //- that sticks out through the enclosing piece, past that piece)?
    bool insideOtherBody(const point& x, const label t) const;
    //- builds the tree for the solid angle of piece c
    void buildPieceWinding(const label c);
    //- the winding number of the closed piece c about x: 1 inside it, 0
    //- outside, whichever way its triangles face
    scalar pieceWinding(const label c, const point& x) const;
    scalar signedWinding(const label c, const point& x) const;
    //- is x past the enclosing piece e, where no flat boundary cut by its
    //- plane does the cutting?
    bool pastEnclosure(const point& x, const label e) const;
    //- is x inside a closed body that sticks out through the enclosing piece?
    bool insideThroughBody(const point& x) const;
    //- finds the patches of the bodies that stick out which have nothing
    //- inside the domain (pastRegion), once those bodies are known
    void findRegionsPastBoundary();
    //- signed distance by the surface alone (+ along the pseudo-normal)
    scalar rawSignedF(const point& p, point& nearest, label& tri, label& feature,
                      const label maxWidenings = 10) const;
    scalar rawSigned(const point& p, point& nearest, label& tri) const;
    //- the point of a line of knife edges at a place along it
    point linePoint(const label line, scalar t) const;
    //- the place of x round the fan of edge e in bands, and along its line in steps
    void fanPlace(const label e, const point& x, scalar& bands, scalar& steps) const;
    //- the angle of x in the fan of edge e, from the normal of wall 1
    scalar fanAngle(const label e, const point& x) const;
    //- the place of x along the line of edge e
    scalar lineParam(const label e, const point& x) const;
    //- the share of x along edge e of a fan in blocks, between the planes across the line at its two
    //  ends (e becomes the edge of its line that x lies beside); beyond: how far x lies beyond the end
    //  it is held at, along the edge (0 between the planes)
    void fanShare(label& e, const point& x, scalar& u, scalar& beyond) const;
    //- whether the line turns at an end of edge e (the share along e is then not the foot of a perpendicular)
    bool fanTurns(const label e) const { return e < label(keTurnA.size()) && (keTurnA[e] >= 0 || keTurnB[e] >= 0); }
    //- the edge of e's line and the share along it at place t of the line (from e, through the vertices
    //  where the line turns); beyond: how far t lies beyond the end the walk stops at, along the line
    void lineAt(label& e, const scalar t, scalar& u, scalar& beyond) const;
    // ---- places the layers retreat from (cutCellMesher::layerRetreatSpots):
    // in a hash grid of the size of their reach
    std::vector<point> rtAt;
    std::vector<scalar> rtDepth;
    std::vector<scalar> rtKeep;         // (the thickness kept there, if more than a tenth: at a knife edge)
    std::vector<scalar> rtClear;        // (the radius within which the layers are taken away there; 0: thinned)
    std::vector<scalar> rtH;            // (the size of the grid cells there)
    std::unordered_map<unsigned long long, std::vector<label>> rtGrid;
    scalar rtCell = 0;
    point rtOrigin = vector::zero;
    //- the layer thickness T at a foot, thinned towards those places (T0: the patch's whole thickness)
    scalar retreatLimit(const point& foot, const scalar T, const scalar T0, scalar* cell = nullptr) const;
    // ---- rims: the edges where a layered wall ends at a sharp convex edge with a wall that has no
    // layers (cutDistanceField.H), in a hash grid of the size of their reach
    std::vector<point> rmA, rmB;
    // The first rims are recovered tapers, recorded before ordinary
    // bare patch junctions. Keep the component of each taper.
    std::vector<label> taperPiece;
    bool nearTaper(const point& x, scalar margin = 0, label tri = -1) const;
    bool bareTaper(const point& x) const;
    // Translation into the input for a section just beyond a symmetry plane.
    vector taperShift(const point& x, scalar h) const;
    std::vector<scalar> rmClear;        // (how far beside the edge the wall is left without layers: rimClearCells cells there)
    std::unordered_map<unsigned long long, std::vector<label>> rmGrid;
    // (the boxes of rmGrid with a taper in them, by a hash of 17 bits: nearly every point asked about is near none)
    std::vector<unsigned long long> taperBoxes;
    static size_t taperBox(const unsigned long long key) { return size_t(key*0x9E3779B97F4A7C15ULL >> 47); }
    scalar rmCell = 0;
    point rmOrigin = vector::zero;
    //- the same rims in boxes within boxes, for rimLimit: it is asked for some five times on every edge the cut
    //- crosses, and a cell of the grid above holds every rim within the reach of the layers (plates with round
    //- holes and layers as thick as the holes are wide: hundreds of rims each time, a third of the whole mesh's time)
    struct rimPiece { point a; vector ab; scalar len2, clear; };
    struct rimBox { point lo, hi; scalar clear; label first, n, next; };  // (n: its rims from first; 0: two boxes, at + 1 and next)
    std::vector<rimPiece> rmPieces;
    std::vector<rimBox> rmBoxes;
    void boxRims();
    //- the layer thickness T at a foot, thinned towards those edges (T0: the patch's whole thickness)
    scalar rimLimit(const point& foot, const scalar T, const scalar T0) const;
    //- the size of the grid cells at the rim that limits the layers most at a foot (GREAT: no rim near)
    scalar rimCellSize(const point& foot) const;
    //- whether the layers of patch pl have thinned to nothing at a foot (beside such an edge, or where the
    //- retreat took them away): the wall is cut there like one without layers
    bool thinnedOut(const point& foot, const label pl, const label tri) const;
    //- whether the layers at a foot are thinner than asked on purpose: towards a rim, or a place they retreat from
    bool thinnedOnPurpose(const point& foot, const label pl) const
    {
        const scalar T = thick[pl];
        return (rtCell > 0 && retreatLimit(foot, T, T) < T) || (rmCell > 0 && rimLimit(foot, T, T) < T);
    }
    //- the thickness below which layers count as thinned to nothing
    scalar noLayers(const label pl) const { return 1e-3*thick[pl]; }
    //- the key of a cell of the edges' hash grid
    unsigned long long keKey(const label i, const label j, const label k) const;
    //- the layer thickness T at a foot, thinned towards a knife edge
    scalar edgeLimit(const point& foot, const scalar T) const;
    //- the knife edge a point of the wall lies on (within tol), or -1
    label knifeEdgeAt(const point& foot, const scalar tol) const;
    //- the same among the edges with a fan only (a corner where a fan's line ends among edges without one)
    label fanEdgeAt(const point& foot, const scalar tol) const;
    //- every line of knife edges a point of the wall lies on, with its place along it
    void knifeLinesAt(const point& foot, const scalar tol, std::vector<std::pair<label, scalar>>& out) const;
    //- the layer thickness of patch pl at x (less in a gap and at a knife edge)
    scalar limitedThickness(const point& x, const point& foot, const label tri, const label pl) const;
    //- distance to the nearest layered wall minus its layer thickness there (patchL: that wall's
    //- patch, or -1 if none is within reach or its layers have thinned to nothing there; nearL: the
    //- patch in that last case too)
    scalar layerDistance(const point& x, const label tri, const scalar s,
                         point& nearestL, label& patchL, scalar* thickL = nullptr, label* nearL = nullptr) const;

    // ---- queries (cutLinePoints.H)
    //- the region of the cut surface nearest x: a patch, or nSurfPatches for
    //- the layers' outer edge
    label regionAt(const point& x) const;
    //- the plane of region r near x: a point on it, its unit normal, the distance to it
    bool regionPlane(const label r, const point& x, point& onIt, vector& n, scalar& distToIt) const;
};


//- the grid being cut (the octree mesh: its points are pushed off the
//- surface in place) and what is known at its points
struct cutCellMesher::gridData
{
    pointFieldPMG& points;
    const faceListPMG& faces;
    const cellListPMG& cells;
    const labelList& own;
    const label nPoints;
    const label nFaces;
    const label nCells;

    std::vector<scalar> hP;             // local size per point: shortest edge touching it
    std::vector<char> beyondPlane;      // per point: past an exactly cut flat boundary

    // ---- the distance field (cutDistanceField.H): per point the signed
    // distance that is cut (to the layers' outer edge where a wall has
    // layers; > 0 in the fluid) and the distance to the surface itself
    std::vector<scalar> phi;
    std::vector<scalar> raw;

    explicit gridData(polyMeshGen& mesh);
};


//- the new mesh as the stages build it: its points, the grid faces clipped
//- (cutClipCells.H), its faces with owner and neighbour (cutCloseCells.H,
//- changed by every stage after it), their patches (cutPlanesAndRepair.H),
//- and the counts the report at the end of cut() prints
struct cutCellMesher::cutMeshData
{
    //- the points: the grid's, then the cut points, then every point the
    //- later stages put in
    std::vector<point> P;

    // ---- cutClipCells.H
    label thinFirst = 0, thinEnd = 0;   // the cut points of thin parts, in pairs, are P[thinFirst .. thinEnd)
    std::vector<poly> clipped;          // per grid face: what is left of it in the fluid (empty: none)
    std::map<label, poly> clipped2;     // the second part of a face that a thin part cuts in two
    label nClampedCuts = 0, nThinEdges = 0, nThinOdd = 0, nThinFaces = 0, nCutFaces = 0, nLineFaces = 0;

    // ---- cutCloseCells.H: the new mesh. Its faces, each with its owner and
    // neighbour cell (-1 and nfBoundary: a boundary face), and per cell the
    // volume of the grid cell it was cut from
    label nNewCells = 0;
    std::vector<poly> nf;
    std::vector<label> nfOwn, nfNei;
    std::vector<char> nfBoundary;
    std::vector<scalar> refVol;
    label nDropped = 0, nPinched = 0, nSplit = 0, nCut = 0;

    // ---- cutEdgeCells.H
    label nReflexSplits = 0, nReflexKept = 0, nEdgePointsMade = 0;

    // ---- cutPlanesAndRepair.H: the patch of every face (boundary faces; a
    // face of the layers' outer edge takes its wall's patch and is a capFace),
    // and the names of the patches
    wordList patchNames;
    std::vector<label> nfPatch;
    std::vector<char> capFace;

    // ---- cutLayerColumns.H: the columns made as one cell without layers,
    // each with the cell of the cut that stands on it (for the pass over the
    // small cells outside the layers, cutCellMesher::cut)
    std::vector<std::pair<label, label>> singleColumns;
    // per entry of singleColumns: the layer thickness asked for its wall
    std::vector<scalar> singleColumnThickness;

    //- the two cut points of one edge through a thin part (the solid lies between them)
    bool thinPair(const label u, const label v) const;

    ~cutMeshData()
    {
        freeInnerLists(clipped, clipped.size());
        freeInnerLists(nf, nf.size());
    }
};


//- the fans round the sharp edges of the layered walls (cutLayerFans.H): the
//- feet that the points made on the layers' outer edge must stand on
struct cutCellMesher::layerFanData
{
    //- an outer-edge point made or chosen there -> its foot on the sharp edge
    std::unordered_map<label, point> forcedFoot;
    //- a ray between two caps shared by all three walls at a physical end
    std::map<label, point> endFoot;
    //- an outer-edge point over a wall beside a fan in blocks whose line turns -> its foot on that wall
    std::unordered_map<label, point> carriedFoot;
    //- the fans in blocks: the place of each point of the outer edge near
    //- such an edge, along its line in steps (t) and round it in bands (a).
    //- corner: for a point beyond the ends of the fans in a corner (its
    //- nearest wall point is the corner itself), the surface vertex there;
    //- such a point is in no fan, and stands on the corner
    struct fanCoord { label line, e; scalar t, a; label corner = -1; };
    std::unordered_map<label, fanCoord> fanAt;
    //- an outer-edge point -> its foot on a sharp concave edge
    std::unordered_map<label, point> ridgeFoot;
};


//- the points put into the cut lines (junctions between patches, points on
//- sharp edges; cutLinePoints.H) and the splitting of a cell's cut face along
//- them (cutFaceSplits.H)
struct cutCellMesher::cutLineData
{
    // what the queries below use
    const surfaceData& surface;
    const pointField& sp;
    const faceListPMG& faces;
    const cellListPMG& cells;
    const labelList& own;
    std::vector<point>& P;              // the cut mesh's points (the splits add corner points)

    // ---- cutLinePoints.H
    std::unordered_map<label, label> regionOfPoint;     // the region of a point, once asked (pointRegion)
    bool sharpEdges = false;            // cutCell/recoverSharpEdges (with offset layers: on the walls without)
    std::unordered_map<label, std::vector<label>> sharpAt;      // surface point: the other ends of its sharp edges
    std::unordered_map<label, vector> sharpPointNormal;         // surface point: sum of its triangles' unit normals
    std::unordered_map<label, unsigned long long> sharpEdgeOfPoint;     // the cut-line points on sharp edges: their surface edge
    std::vector<char> isJunction;       // by point label
    label nTraced = 0, nTraceCorners = 0, nTraceFailed = 0;
    label nFeatureSplits = 0, nFeatureVertices = 0, nFeatureKept = 0;
    label nJunctionPoints = 0, nJunctionRecovered = 0;
    // why a junction point stayed on the straight cut line
    label nJNotOnSurface = 0, nJParallel = 0, nJNoPlane = 0, nJTooFar = 0, nJOutsideFace = 0;
    // and of those: put onto the wall without layers where the layers' outer edge runs into it
    label nJOntoWall = 0;
    label nJNearRim = 0, nJRimOutside = 0, nJMerged = 0, nJCrossed = 0;

    // ---- cutFaceSplits.H
    std::unordered_map<label, label> pointOfSurfacePoint;  // a corner point of the surface put into a cut face: its point
    label nJunctionSplits = 0, nJunctionKept = 0, nJunctionCorners = 0;

    cutLineData(const surfaceData& surface, const gridData& grid, cutMeshData& cutMesh)
    :
        surface(surface),
        sp(surface.sp),
        faces(grid.faces),
        cells(grid.cells),
        own(grid.own),
        P(cutMesh.P)
    {}

    //- the region of point v of the cut mesh (surfaceData::regionAt, remembered)
    label pointRegion(const label v);
    //- a cut face with points on sharp edges split along those edges as they
    //- run through its cell c (false: not split)
    bool splitAlongSharpEdges(const poly& loop, const label c, std::vector<poly>& out);
    //- the cut face of cell cellI as one face per patch (or flat part)
    std::vector<poly> splitJunction(const poly& loop, const label cellI);
    //- whether splitJunction has anything to look at: a point of the loop on a sharp edge or at a junction
    //  (where not, it gives the loop back, and counts and adds nothing)
    bool splitsAt(const poly& loop) const;
};


// ************************************************************************* //
