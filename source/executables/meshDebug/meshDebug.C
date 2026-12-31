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
Application
    meshDebug

Description
    Mesh debugging data for the mesher GUI's Debug tab and for AI assistants,
    as JSON, with OpenFOAM's own quality functions (values match checkMesh).

    -catalog <file>
        Every face/cell set in constant/polyMesh/sets (checkMesh -writeSets
        problem sets) plus faces above -skew (default 3.5): name, kind, count
        and the worst -limit elements (default 300) with centre, value, patch.

    -probe <file> -cells "(c ...)" -faces "(f ...)" [-rings 1]
        The listed cells (and the cells of the listed faces) with -rings rings
        of face neighbours: points, faces (points, owner, neighbour, patch,
        centre, area, skewness, non-orthogonality in degrees, face-tet result),
        cells (centre, volume, faces). Enough geometry to analyse a problem
        without the rest of the mesh.

    -gapCells <file> -gapPatches "(from to)" [-target N]
        Cells across a gap: from every face of patch 'from', a ray along the
        face's inward normal is followed cell by cell until it reaches patch
        'to'. Reports the count distribution and gap lengths. With -target,
        faces whose count differs from N are written to the face set
        gapCellsOffTarget (shown in the GUI Debug tab).

Usage
    meshDebug -case <dir> -catalog out.json
    meshDebug -case <dir> -probe out.json -cells "(123)" -rings 1

\*---------------------------------------------------------------------------*/

#include "argList.H"
#include "Time.H"
#include "polyMesh.H"
#include "primitiveMeshCheck.H"
#include "polyMeshTetDecomposition.H"
#include "flatFaces.H"
#include "faceSet.H"
#include "cellSet.H"
#include "OFstream.H"
#include "IFstream.H"
#include "mathematicalConstants.H"

namespace
{
    // radians to degrees (same in OpenFOAM 13 and 14; 14 moved radToDeg)
    inline Foam::scalar toDegrees(const Foam::scalar r)
    {
        return r*180.0/Foam::constant::mathematical::pi;
    }
}
#include "IStringStream.H"

#include <algorithm>
#include <map>
#include <fstream>
#include <sstream>
#include <vector>

using namespace Foam;

namespace
{

std::string num(const scalar v)
{
    if (!std::isfinite(v)) return "null";
    std::ostringstream os;
    os.precision(10);
    os << v;
    return os.str();
}

std::string vec(const vector& v)
{
    return "[" + num(v.x()) + "," + num(v.y()) + "," + num(v.z()) + "]";
}

std::string str(const std::string& s)
{
    std::string out = "\"";
    for (const char c : s)
    {
        if (c == '"' || c == '\\') out += '\\';
        out += c;
    }
    return out + "\"";
}

} // End anonymous namespace


int main(int argc, char *argv[])
{
    argList::noParallel();
    argList::addOption("catalog", "file", "write the problem catalogue");
    argList::addOption("probe", "file", "write the neighbourhood of cells/faces");
    argList::addOption("cells", "(labels)", "cells to probe");
    argList::addOption("faces", "(labels)", "faces to probe");
    argList::addOption("rings", "n", "rings of neighbours (default 1)");
    argList::addOption("skew", "value", "skewness threshold of the catalogue (default 3.5)");
    argList::addOption("limit", "n", "elements per catalogue entry (default 300)");
    argList::addOption("gapCells", "file", "count the cells across a gap (JSON)");
    argList::addOption("gapPatches", "(from to)", "the two patches facing each other");
    argList::addOption("target", "n", "cells wanted across the gap");
    #include "setRootCase.H"
    #include "createTime.H"
    #include "createPolyMesh.H"

    const labelList& own = mesh.faceOwner();
    const labelList& nei = mesh.faceNeighbour();
    const label nInternal = mesh.nInternalFaces();
    #if CFMESH_OF_VERSION >= 14
    const polyBoundaryMesh& patches = mesh.boundary();
#else
    const polyBoundaryMesh& patches = mesh.boundaryMesh();
#endif

    // The GUI requests a separate gap report per named clearance. Avoid
    // computing three full-volume diagnostics again on every such walk.
    // The independent meshFaceTets decision in the runner still applies.
    scalarField skew, ortho;
    labelHashSet badTets;
    if (!args.optionFound("gapCells") || args.optionFound("catalog") || args.optionFound("probe"))
    {
        skew = meshCheck::faceSkewness
        (
            mesh, mesh.points(), mesh.faceCentres(), mesh.faceAreas(), mesh.cellCentres()
        );
        ortho = meshCheck::faceOrthogonality(mesh, mesh.faceAreas(), mesh.cellCentres());
        polyMeshTetDecomposition::checkFaceTets
        (
            mesh, polyMeshTetDecomposition::minTetQuality, false, &badTets
        );
    }
    auto nonOrtho = [&](const label facei)
    {
        return facei < nInternal
            ? toDegrees(Foam::acos(min(scalar(1), max(scalar(-1), ortho[facei]))))
            : scalar(0);
    };
    auto patchName = [&](const label facei) -> word
    {
        if (facei < nInternal) return word("internal");
        return patches[patches.whichPatch(facei)].name();
    };

    if (args.optionFound("catalog"))
    {
        const scalar threshold = args.optionLookupOrDefault<scalar>("skew", 3.5);
        const label limit = args.optionLookupOrDefault<label>("limit", 300);
        OFstream os(args.optionRead<fileName>("catalog"));
        os  << "{\"cells\":" << mesh.nCells() << ",\"faces\":" << mesh.nFaces()
            << ",\"entries\":[";

        // one catalogue entry: elements sorted by value, worst first
        bool first = true;
        auto entry = [&](const word& name, const word& kind, const word& measure,
                         const labelList& ids, const scalarField& value)
        {
            std::vector<label> order(ids.size());
            for( label i = 0; i < label(order.size()); ++i ) order[i] = i;
            std::sort(order.begin(), order.end(),
                      [&](label a, label b) { return value[a] > value[b]; });
            os  << (first ? "" : ",") << "{\"name\":" << str(name).c_str()
                << ",\"kind\":\"" << kind.c_str() << "\",\"measure\":\"" << measure.c_str()
                << "\",\"count\":" << ids.size() << ",\"items\":[";
            first = false;
            for (label k = 0; k < min(limit, label(order.size())); ++k)
            {
                const label i = order[k];
                const label id = ids[i];
                const point c = kind == "face" ? mesh.faceCentres()[id] : mesh.cellCentres()[id];
                os  << (k ? "," : "") << "{\"id\":" << id << ",\"at\":" << vec(c).c_str()
                    << ",\"value\":" << num(value[i]).c_str();
                if (kind == "face")
                    os << ",\"patch\":" << str(patchName(id)).c_str();
                os << "}";
            }
            os  << "]}";
        };

        // faces above the skewness threshold
        {
            DynamicList<label> ids;
            DynamicList<scalar> v;
            forAll(skew, facei)
                if (skew[facei] > threshold) { ids.append(facei); v.append(skew[facei]); }
            entry("skewness > " + name(threshold), "face", "skewness", ids, scalarField(v));
        }
        // face-tet failures (value: worst of skewness, for ordering)
        {
            labelList ids = badTets.toc();
            Foam::sort(ids);
            scalarField v(ids.size());
            forAll(ids, i) v[i] = skew[ids[i]];
            entry("faceTetFailures", "face", "skewness", ids, v);
        }
        // faces squashed to a line, by the test of meshFaceTets (value: their length)
        {
            DynamicList<label> ids;
            DynamicList<scalar> v;
            forAll(mesh.faces(), facei)
            {
                const face& g = mesh.faces()[facei];
                if (!flatFaces::squashed(mesh.points(), g)) continue;
                scalar l2;
                vector area;
                flatFaces::measure(mesh.points(), g, l2, area);
                ids.append(facei);
                v.append(Foam::sqrt(l2));
            }
            if (ids.size()) entry("squashedFaces", "face", "length", ids, scalarField(v));
        }
        // the sets written by checkMesh -writeSets
        const fileName setDir = mesh.time().path()/"constant"/"polyMesh"/"sets";
        const fileNameList names = readDir(setDir, fileType::file);
        for (const fileName& f : names)
        {
            const word setName = f.name();
            if (setName == "lowQualityTetFaces") continue;   // same as faceTetFailures
            autoPtr<faceSet> fs;
            autoPtr<cellSet> cs;
            // the class from the FoamFile header (point sets are skipped)
            std::string cls;
            {
                std::ifstream in((setDir/setName).c_str());
                std::string line;
                for (int n = 0; n < 40 && std::getline(in, line); ++n)
                {
                    const std::size_t at = line.find("class");
                    if (at == std::string::npos) continue;
                    std::istringstream ls(line.substr(at + 5));
                    ls >> cls;
                    if (!cls.empty() && cls.back() == ';') cls.pop_back();
                    break;
                }
            }
            IOobject io(setName, "constant", polyMesh::meshSubDir/"sets", mesh,
                        IOobject::MUST_READ, IOobject::NO_WRITE, false);
            if (cls == "faceSet") fs.reset(new faceSet(io));
            else if (cls == "cellSet") cs.reset(new cellSet(io));
            else continue;
            if (fs.valid())
            {
                labelList ids = fs().toc();
                Foam::sort(ids);
                scalarField v(ids.size());
                const bool angle = setName == "nonOrthoFaces";
                forAll(ids, i) v[i] = angle ? nonOrtho(ids[i]) : skew[ids[i]];
                entry(setName, "face", angle ? "nonOrtho" : "skewness", ids, v);
            }
            else if (cs.valid())
            {
                labelList ids = cs().toc();
                Foam::sort(ids);
                scalarField v(ids.size());
                forAll(ids, i)
                {
                    scalar m = 0;
                    for (const label facei : mesh.cells()[ids[i]]) m = max(m, skew[facei]);
                    v[i] = m;
                }
                entry(setName, "cell", "skewness", ids, v);
            }
        }
        os << "]}" << nl;
        Info<< "catalogue written" << endl;
    }

    if (args.optionFound("gapCells"))
    {
        const wordList gp(args.optionRead<wordList>("gapPatches"));
        if (gp.size() != 2)
            FatalErrorInFunction << "-gapPatches needs two patch names" << exit(FatalError);
        const label pA = patches.findIndex(gp[0]);
        const label pB = patches.findIndex(gp[1]);
        if (pA < 0 || pB < 0)
            FatalErrorInFunction << "patch " << (pA < 0 ? gp[0] : gp[1]) << " not found" << exit(FatalError);
        const label target = args.optionLookupOrDefault<label>("target", 0);
        const label limit = args.optionLookupOrDefault<label>("limit", 300);
        const pointField& pts = mesh.points();
        const faceList& faces = mesh.faces();
        const vectorField& fC = mesh.faceCentres();
        const vectorField& fA = mesh.faceAreas();

        // smallest t > tMin where the ray p0 + t d crosses face f (fan triangles)
        auto cross = [&](const label f, const point& p0, const vector& d, const scalar tMin)
        {
            scalar best = GREAT;
            const face& fc = faces[f];
            forAll(fc, i)
            {
                const point& a = fC[f];
                const point& b = pts[fc[i]];
                const point& c = pts[fc.nextLabel(i)];
                const vector e1 = b - a, e2 = c - a;
                const vector h = d ^ e2;
                const scalar det = e1 & h;
                if (mag(det) < VSMALL) continue;
                const vector s = p0 - a;
                const scalar u = (s & h) / det;
                if (u < -1e-9 || u > 1 + 1e-9) continue;
                const vector q = s ^ e1;
                const scalar v = (d & q) / det;
                if (v < -1e-9 || u + v > 1 + 1e-9) continue;
                const scalar tt = (e2 & q) / det;
                if (tt > tMin && tt < best) best = tt;
            }
            return best;
        };

        const polyPatch& A = patches[pA];
        std::vector<label> count(A.size(), -1);
        std::vector<scalar> gapLen(A.size(), -1);
        // Read the lazily built addressing before entering the parallel region.
        const auto& cells = mesh.cells();
        const label firstB = patches[pB].start();
        const label lastB = firstB + patches[pB].size();
        std::vector<label> ends(A.size(), -1);
        // crossing distances along the ray for a sample of faces (cell heights)
        const label sampleEvery = max(label(1), A.size()/40);
        std::vector<std::vector<scalar>> profile(A.size()/sampleEvery + 1);
        #ifdef _OPENMP
        #pragma omp parallel for schedule(dynamic,64) if(A.size()>=512)
        #endif
        forAll(A, i)
        {
            const label f0 = A.start() + i;
            const point p0 = fC[f0];
            const vector d = -fA[f0] / max(mag(fA[f0]), VSMALL);
            const scalar eps = 1e-9 * Foam::sqrt(mag(fA[f0]));
            label c = own[f0], entry = f0, n = 1;
            scalar t = 0;
            for (label step = 0; step < 10000; ++step)
            {
                label exitFace = -1;
                scalar tNext = GREAT;
                for (const label g : cells[c])
                {
                    if (g == entry) continue;
                    const scalar tt = cross(g, p0, d, t + eps);
                    if (tt < tNext) { tNext = tt; exitFace = g; }
                }
                if (exitFace < 0) break;
                if (i % sampleEvery == 0) profile[i/sampleEvery].push_back(tNext);
                t = tNext;
                if (exitFace >= nInternal)
                {
                    ends[i] = exitFace;
                    if (exitFace < firstB || exitFace >= lastB) break;
                    // Match gapFill::cellsAcross. A transverse exit or a
                    // neighbour sharing a corner does not span a passage.
                    const scalar area = mag(fA[exitFace]);
                    if (area <= VSMALL || (d & fA[exitFace]) < 0.5*area)
                    {
                        ends[i] = -2;
                        break;
                    }
                    bool adjacent = false;
                    for (const label a : faces[f0])
                        for (const label b : faces[exitFace])
                            if (a == b) adjacent = true;
                    if (adjacent) { ends[i] = -3; break; }
                    count[i] = n;
                    gapLen[i] = t;
                    break;
                }
                c = own[exitFace] == c ? nei[exitFace] : own[exitFace];
                entry = exitFace;
                ++n;
            }
        }

        std::map<label, label> hist;
        std::map<word, label> other;
        label reached = 0, off = 0, firstMiss = -1;
        scalar cMin = GREAT, cMax = 0, cSum = 0, gMin = GREAT, gMax = 0;
        faceSet offSet(mesh, "gapCellsOffTarget", A.size() / 4 + 1);
        std::vector<label> offList;
        forAll(A, i)
        {
            if (count[i] < 0)
            {
                if (firstMiss < 0) firstMiss = A.start()+i;
                const word reason = ends[i] >= nInternal ? patches[patches.whichPatch(ends[i])].name()
                    : word(ends[i] == -3 ? "sharedVertex" : ends[i] == -2 ? "transverse" : "lost");
                ++other[reason];
                continue;
            }
            ++reached;
            ++hist[count[i]];
            cMin = min(cMin, scalar(count[i])); cMax = max(cMax, scalar(count[i])); cSum += count[i];
            gMin = min(gMin, gapLen[i]); gMax = max(gMax, gapLen[i]);
            if (target > 0 && count[i] != target)
            {
                ++off;
                offSet.insert(A.start() + i);
                offList.push_back(i);
            }
        }
        // worst first: farthest from the target
        std::stable_sort(offList.begin(), offList.end(), [&](const label a, const label b)
            { return mag(count[a] - target) > mag(count[b] - target); });

        OFstream os(args.optionRead<fileName>("gapCells"));
        os  << "{\"from\":" << str(gp[0]).c_str() << ",\"to\":" << str(gp[1]).c_str()
            << ",\"target\":" << target << ",\"faces\":" << A.size()
            << ",\"reached\":" << reached << ",\"offTarget\":" << off;
        if (firstMiss >= 0)
            os << ",\"firstMiss\":" << vec(fC[firstMiss]).c_str();
        if (reached)
            os  << ",\"cells\":{\"min\":" << num(cMin).c_str() << ",\"max\":" << num(cMax).c_str()
                << ",\"mean\":" << num(cSum / reached).c_str() << "}"
                << ",\"gap\":{\"min\":" << num(gMin).c_str() << ",\"max\":" << num(gMax).c_str() << "}";
        os  << ",\"histogram\":{";
        bool first = true;
        for (const auto& kv : hist) { os << (first ? "" : ",") << "\"" << kv.first << "\":" << kv.second; first = false; }
        os  << "},\"endedElsewhere\":{";
        first = true;
        for (const auto& kv : other) { os << (first ? "" : ",") << str(kv.first).c_str() << ":" << kv.second; first = false; }
        os  << "},\"worst\":[";
        for (size_t k = 0; k < offList.size() && label(k) < limit; ++k)
        {
            const label i = offList[k];
            os  << (k ? "," : "") << "{\"face\":" << A.start() + i << ",\"cells\":" << count[i]
                << ",\"gap\":" << num(gapLen[i]).c_str() << ",\"centre\":" << vec(fC[A.start() + i]).c_str() << "}";
        }
        os  << "],\"profiles\":[";
        bool firstP = true;
        for (label i = 0; i < A.size(); i += sampleEvery)
        {
            if (count[i] < 0) continue;
            os  << (firstP ? "" : ",") << "{\"face\":" << A.start() + i << ",\"crossings\":[";
            for (size_t k = 0; k < profile[i/sampleEvery].size(); ++k) os << (k ? "," : "") << num(profile[i/sampleEvery][k]).c_str();
            os  << "]}";
            firstP = false;
        }
        os  << "]}" << nl;
        if (target > 0)
        {
            offSet.write();
            Info<< "faceSet gapCellsOffTarget: " << offSet.size() << " faces" << endl;
        }
        Info<< "gap " << gp[0] << " -> " << gp[1] << ": " << reached << " of " << A.size()
            << " faces reach " << gp[1];
        if (reached) Info<< ", cells across " << cMin << " .. " << cMax << " (mean " << cSum / reached << ")";
        Info<< endl;
    }

    if (args.optionFound("probe"))
    {
        labelHashSet cells;
        if (args.optionFound("cells"))
            for (const label c : args.optionRead<labelList>("cells")) cells.insert(c);
        if (args.optionFound("faces"))
            for (const label f : args.optionRead<labelList>("faces"))
            {
                cells.insert(own[f]);
                if (f < nInternal) cells.insert(nei[f]);
            }
        const labelHashSet seeds(cells);
        const label rings = args.optionLookupOrDefault<label>("rings", 1);
        for (label r = 0; r < rings; ++r)
        {
            labelHashSet grow(cells);
            for (const label c : cells.toc())
                for (const label f : mesh.cells()[c])
                {
                    grow.insert(own[f]);
                    if (f < nInternal) grow.insert(nei[f]);
                }
            cells = grow;
        }
        labelList cellList = cells.toc();
        Foam::sort(cellList);
        labelHashSet faceSetH;
        for (const label c : cellList)
            for (const label f : mesh.cells()[c]) faceSetH.insert(f);
        labelList faceList = faceSetH.toc();
        Foam::sort(faceList);
        labelHashSet pointSetH;
        for (const label f : faceList)
            for (const label p : mesh.faces()[f]) pointSetH.insert(p);
        labelList pointList = pointSetH.toc();
        Foam::sort(pointList);

        OFstream os(args.optionRead<fileName>("probe"));
        os  << "{\"seeds\":[";
        labelList seedList = seeds.toc();
        Foam::sort(seedList);
        forAll(seedList, i) os << (i ? "," : "") << seedList[i];
        os  << "],\"rings\":" << rings << ",\"points\":{";
        forAll(pointList, i)
            os << (i ? "," : "") << "\"" << pointList[i] << "\":" << vec(mesh.points()[pointList[i]]).c_str();
        os  << "},\"faces\":[";
        forAll(faceList, k)
        {
            const label f = faceList[k];
            os  << (k ? "," : "") << "{\"id\":" << f << ",\"points\":[";
            forAll(mesh.faces()[f], j) os << (j ? "," : "") << mesh.faces()[f][j];
            os  << "],\"owner\":" << own[f] << ",\"neighbour\":" << (f < nInternal ? nei[f] : -1)
                << ",\"patch\":" << str(patchName(f)).c_str()
                << ",\"centre\":" << vec(mesh.faceCentres()[f]).c_str()
                << ",\"area\":" << vec(mesh.faceAreas()[f]).c_str()
                << ",\"skewness\":" << num(skew[f]).c_str()
                << ",\"nonOrtho\":" << num(nonOrtho(f)).c_str()
                << ",\"faceTetFails\":" << (badTets.found(f) ? "true" : "false") << "}";
        }
        os  << "],\"cells\":[";
        forAll(cellList, k)
        {
            const label c = cellList[k];
            os  << (k ? "," : "") << "{\"id\":" << c << ",\"seed\":" << (seeds.found(c) ? "true" : "false")
                << ",\"centre\":" << vec(mesh.cellCentres()[c]).c_str()
                << ",\"volume\":" << num(mesh.cellVolumes()[c]).c_str() << ",\"faces\":[";
            forAll(mesh.cells()[c], j) os << (j ? "," : "") << mesh.cells()[c][j];
            os  << "]}";
        }
        os  << "]}" << nl;
        Info<< "probe written: " << cellList.size() << " cells, " << faceList.size() << " faces" << endl;
    }

    Info<< "End" << endl;
    return 0;
}
